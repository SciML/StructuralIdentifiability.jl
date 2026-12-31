"""
    vector_field_along(derivation, directions)

Returns the vector field obtained by applying `derivation` to each element of
`directions`.
"""
function vector_field_along(derivation::Dict{T, U}, directions::AbstractVector) where {T, U}
    new_vector_field = Dict{
        AbstractAlgebra.Generic.FracFieldElem{T},
        AbstractAlgebra.Generic.FracFieldElem{T},
    }()
    for func in directions
        df = diff_frac(func, derivation)
        new_vector_field[func] = df
    end
    return new_vector_field
end

function julia_name_key(name)
    parsed = Meta.parse("var" * repr(name); raise = false)
    return parsed isa Symbol ? string(parsed) : name
end

function fresh_name(base, used, reserved)
    suffix = endswith(base, "(t)") ? "(t)" : ""
    stem = chopsuffix(base, suffix)
    for i in Iterators.countfrom(1)
        name = i == 1 ? base : string(stem, "_", i, suffix)
        key = julia_name_key(name)
        key in used || key in reserved || return name
    end
    return
end

function suggest_names(ode, new_states, new_params)
    reserved = Set(julia_name_key(string(v)) for v in gens(parent(ode)))
    used = Set{String}()
    names = String[]
    for (defs, originals, prefix, suffix) in (
            (new_states, ode.x_vars, "X", "(t)"), (new_params, ode.parameters, "a", ""),
        )
        for (i, def) in enumerate(defs)
            if def in originals
                name = string(def)
                julia_name_key(name) in used && (name = fresh_name(name, used, reserved))
            else
                dependencies = intersect(vars(def), originals)
                name = if length(dependencies) == 1
                    original = string(only(dependencies))
                    string(first(original), '\u0303', chop(original; head = 1, tail = 0))
                else
                    string(prefix, i, suffix)
                end
                name = fresh_name(name, used, reserved)
            end
            push!(used, julia_name_key(name))
            push!(names, name)
        end
    end
    return append!(names, string.(vcat(ode.u_vars, ode.y_vars)))
end

"""
    reparametrize_with_respect_to(ode, new_vars)

Reparametrizes the `ode` using the given new variables.

## Input

- `ode`: an ODE model.
- `new_vars`: a vector of new variables as fractions in `parent(ode)`.
"""
function reparametrize_with_respect_to(ode, new_vars)
    contains_states(poly::MPolyRingElem) = any(x -> degree(poly, x) > 0, ode.x_vars)
    contains_states(func) = contains_states(numerator(func)) || contains_states(denominator(func))
    new_vars_contains_states = filter(contains_states, new_vars)
    @debug """
    Original states: $(ode.x_vars)
    Original params: $(ode.parameters)
    New variables that contain states: $(new_vars_contains_states)"""
    new_states = new_vars_contains_states
    new_params = setdiff(new_vars, new_vars_contains_states)
    @debug """
    Reparametrizing with respect to:
    New states: $new_states
    New params: $new_params"""
    return reparametrize_with_respect_to(ode, new_states, new_params)
end

"""
    reparametrize_with_respect_to(ode, new_states, new_params)

Same as `reparametrize_with_respect_to(ode, new_vars)`,
but with the new states and new parameters specified separately.
"""
function reparametrize_with_respect_to(ode, new_states, new_params)
    @assert length(new_states) > 0
    poly_ring = base_ring(parent(first(new_states)))
    # Compute the new dynamics in terms of the original variables.
    # Paying attenton to the order..
    new_vector_field = vector_field_along(ode.x_equations, new_states)
    @debug "New vector field:\n$new_vector_field"
    new_states = collect(keys(new_vector_field))
    sort!(new_states, by = f -> something(findfirst(in(vars(f)), ode.x_vars), length(ode.x_vars) + 1))
    new_dynamics = [new_vector_field[new_state] for new_state in new_states]
    # Express the new dynamics in terms of new states and new parameters.
    outputs = [ode.y_equations[output] for output in ode.y_vars]
    generating_funcs = vcat(
        new_states,
        new_params,
        ode.u_vars .// one(poly_ring),
        ode.y_vars .// one(poly_ring),
    )
    to_be_reduced_funcs = vcat(new_dynamics, outputs .// one(poly_ring))
    n_active_generators =
        (length(generating_funcs) - length(ode.u_vars) - length(ode.y_vars))
    tag_names = vcat(
        gen_tag_names(n_active_generators, "Internal"),
        gen_tag_names(length(ode.u_vars), "Input"),
        gen_tag_names(length(ode.y_vars), "Output"),
    )
    @debug """
    Tag names: 
    $tag_names
    Generating functions:
    $generating_funcs
    Functions to be reduced:
    $to_be_reduced_funcs
    """
    membership, new_dynamics_all, implicit_relations, new_vars =
        check_constructive_field_membership(
        RationalFunctionField(generating_funcs),
        to_be_reduced_funcs;
        tag_names = tag_names,
    )
    @assert all(membership)
    ring_of_tags = parent(first(keys(new_vars)))
    tags = gens(ring_of_tags)
    tag_inputs = tags[(n_active_generators + 1):(end - length(ode.y_vars))]
    tag_outputs = tags[(end - length(ode.y_vars) + 1):end]
    new_dynamics_states = new_dynamics_all[1:length(new_states)]
    new_dynamics_outputs = new_dynamics_all[(length(new_states) + 1):end]
    new_outputs = Dict(
        output => dynamic for (output, dynamic) in zip(tag_outputs, new_dynamics_outputs)
    )
    # Old inputs map one to one to new inputs.
    new_inputs = empty(tags)
    if !isempty(ode.u_vars)
        new_inputs = tag_inputs
    end
    @debug """
    New state dynamics:
    $new_dynamics_states
    New output dynamics:
    $new_dynamics_outputs
    New inputs:
    $new_inputs"""
    # Construct the new vector field.
    new_vars_vector_field = empty(ode.x_equations)
    for i in 1:length(new_states)
        state = tags[i]
        new_vars_vector_field[state] = new_dynamics_states[i]
    end
    @info "Converting variable names to human-readable ones"
    ring_output, _ = polynomial_ring(
        base_ring(ring_of_tags),
        suggest_names(ode, new_states, new_params),
        internal_ordering = Nemo.internal_ordering(ring_of_tags),
    )
    new_vars_vector_field = Dict(
        parent_ring_change(var_old, ring_output, matching = :byindex) =>
            parent_ring_change(var_expr, ring_output, matching = :byindex) for
            (var_old, var_expr) in new_vars_vector_field
    )
    new_inputs = map(
        var_old -> parent_ring_change(var_old, ring_output, matching = :byindex),
        new_inputs,
    )
    new_outputs = Dict(
        parent_ring_change(var_old, ring_output, matching = :byindex) =>
            parent_ring_change(var_expr, ring_output, matching = :byindex) for
            (var_old, var_expr) in new_outputs
    )
    new_vars = Dict(
        parent_ring_change(var_old, ring_output, matching = :byindex) => var_expr for
            (var_old, var_expr) in new_vars
    )
    implicit_relations = map(
        var_old -> parent_ring_change(var_old, ring_output, matching = :byindex),
        implicit_relations,
    )
    @assert parent(first(keys(new_vars_vector_field))) ==
        base_ring(parent(first(values(new_vars_vector_field)))) ==
        parent(first(keys(new_outputs))) ==
        base_ring(parent(first(values(new_outputs)))) ==
        parent(first(keys(new_vars)))
    @assert base_ring(parent(first(values(new_vars)))) == parent(ode)
    return new_vars_vector_field, new_inputs, new_outputs, new_vars, implicit_relations
end

function reparametrization_display_names(ode)
    variables = gens(parent(ode))
    time_dependent = Set(vcat(ode.x_vars, ode.u_vars, ode.y_vars))
    names = map(variables) do var
        name = julia_name_key(var in time_dependent ? chopsuffix(string(var), "(t)") : string(var))
        valid = name != "t" && !all(==('_'), name) &&
            Meta.parse(name * "'(t)"; raise = false) == :($(Symbol(name))'(t))
        return valid ? name : nothing
    end

    reserved = Set(names)
    used = Set{String}()
    aliases = Dict{String, String}()
    for (i, (var, name)) in enumerate(zip(variables, names))
        if isnothing(name) || name in used
            name = fresh_name(something(name, "v$i"), used, reserved)
        end
        push!(used, name)
        aliases[string(var)] = var in time_dependent ? name * "(t)" : name
    end
    return aliases
end

function show_reparametrization(out, reparam)
    ode = reparam.new_ode
    aliases = reparametrization_display_names(ode)
    display_ode = rename_variables(ode, aliases)
    equations = split(rstrip(sprint(show, display_ode), '\n'), "\n")
    if !isempty(display_ode.u_vars)
        right_hand_sides = Iterators.flatten((values(display_ode.x_equations), values(display_ode.y_equations)))
        used_vars = Iterators.flatten(vars(rhs) for rhs in right_hand_sides)
        for u in setdiff(display_ode.u_vars, used_vars)
            equations[1] *= " + 0 * $u"
        end
    end

    println(out, "\n• Reparametrized ODE:\n")
    if length(display_ode.u_vars) > 1
        reserved = Set(chopsuffix(name, "(t)") for name in values(aliases))
        model = fresh_name("model", (), reserved)
        input_names = [chopsuffix(string(u), "(t)") for u in display_ode.u_vars]
        println(out, "ode = let\n  $model = @ODEmodel(\n    ", join(equations, ",\n    "), "\n  )")
        println(out, "  $model.u_vars .= [", join(input_names, ", "), "]\n  $model\nend\n")
    else
        println(out, "ode = @ODEmodel(\n  ", join(equations, ",\n  "), "\n)\n")
    end

    println(out, "• Variable definitions:\n")
    for v in gens(parent(ode))
        definition = reparam.new_vars[v]
        marker = string(v) == string(definition) ? "" : "  (new)"
        println(out, "  ", aliases[string(v)], " := ", definition, marker)
    end

    if !isempty(reparam.implicit_relations)
        participants = mapreduce(vars, union, reparam.implicit_relations)
        println(out, "• These variables are not independent:\n    $(join((aliases[string(v)] for v in participants), ", "))", "\n")
    end

    return nothing
end

"""
    reparametrize_global(ode, options...)

Finds a reparametrization of `ode` in terms of globally identifiabile functions.
The printed model uses aliases for invalid or conflicting names and preserves
the declared inputs and their order, including inputs absent from the equations.

Returns a tuple (`new_ode`, `new_vars`, `implicit_relations`), such that:
- `new_ode` is the reparametrized ODE system
- `new_vars` is a mapping from the new variables to the original ones
- `relations` is the array of implicit algebraic relations among `new_vars`.
  Usually, `relations` is empty.

## Options

The function accepts the following optional arguments.

- `seed`: A float in the range from 0 to 1, random seed (default is `seed = 42`). 
- `prob_threshold`: The probability of correctness (default is `prob_threshold = 0.99`).
- `loglevel`: the level of logs to be displayed (default is `Logging.Info`).
- `cmp`: A comparator for rational functions. For two rational functions `f1`
    and `f2`, `cmp(f1, f2)` should be `true` if `f1` is simpler than `f2`.
    By default, `StructuralIdentifiability.cmp_default(ode)` is used.

## Example

```jldoctest; setup = :(using Logging, StructuralIdentifiability; StructuralIdentifiability.restart_logging(loglevel = Logging.Error))
julia> using StructuralIdentifiability

julia> ode = @ODEmodel(
           x1'(t) = a * x1(t) - b*x1(t)*x2(t),
           x2'(t) = -c * x2(t) + d*x1(t)*x2(t),
           y(t) = x1(t)
       );

julia> new_ode, new_vars, relations = reparametrize_global(
           ode; loglevel = Logging.Error
       );
```

Notice that the `new_ode` is fully identifiabile, and has `1` less parameter
compared to the original one.
"""
function reparametrize_global(
        ode::ODE{P};
        prob_threshold = 0.99,
        seed = 42,
        cmp = cmp_default(ode),
        loglevel = Logging.Info,
    ) where {P}
    restart_logging(loglevel = loglevel)
    return with_logger(_si_logger[]) do
        return _reparametrize_global(ode, prob_threshold = prob_threshold, seed = seed, cmp = cmp)
    end
end

function _reparametrize_global(ode::ODE{P}; prob_threshold = 0.99, seed = 42, cmp = cmp_default(ode)) where {P}
    Random.seed!(seed)
    id_funcs = _find_identifiable_functions(
        ode,
        with_states = true,
        simplify = :strong,
        prob_threshold = prob_threshold,
        cmp = cmp,
    )
    ode_ring = parent(ode)
    @assert base_ring(parent(first(id_funcs))) == ode_ring
    @info "Constructing a new parametrization"
    new_vector_field, new_inputs, new_outputs, new_vars, implicit_relations =
        reparametrize_with_respect_to(ode, id_funcs)
    new_ring = parent(first(keys(new_vector_field)))
    new_x_vars = filter(v -> haskey(new_vector_field, v), gens(new_ring))
    new_y_vars = filter(v -> haskey(new_outputs, v), gens(new_ring))
    new_ode = ODE{P}(new_x_vars, new_y_vars, new_vector_field, new_outputs, new_inputs)
    reparam = (new_ode = new_ode, new_vars = new_vars, implicit_relations = implicit_relations)
    @info (show_reparametrization(stdout, reparam); "Done!")
    return reparam
end

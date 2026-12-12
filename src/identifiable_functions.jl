"""
    find_identifiable_functions(ode::ODE; options...)

Finds all functions of parameters/states that are identifiable in the given ODE
system.

## Options

This function takes the following optional arguments:
- `with_states`: When `true`, also reports the identifiabile functions in the
    ODE states. Default is `false`.
- `simplify`: The extent to which the output functions are simplified. Stronger
  simplification may require more time. Possible options are:
  - `:standard`: Default simplification.
  - `:weak`: Weak simplification. This option is the fastest, but the output
    functions can be quite complex.
  - `:strong`: Strong simplification. This option is the slowest, but the output
  functions are nice and simple.
  - `:absent`: No simplification.
- `known_ic`: a list of functions whose initial conditions are assumed to be known,
  then the returned identifiable functions will be functions of parameters and
  initial conditions, not states (this is an experimental functionality).
- `prob_threshold`: A float in the range from 0 to 1, the probability of correctness. Default
  is `0.99`.
- `cmp`: A comparator for rational functions. For two rational functions `f1`
    and `f2`, `cmp(f1, f2)` should be `true` if `f1` is simpler than `f2`.
    By default, `StructuralIdentifiability.cmp_default(ode)` is used.
- `seed`: The rng seed. Default value is `42`.
- `loglevel` - the minimal level of log messages to display (`Logging.Info` by default)
- `output_saturation` - if the output saturation should be applied to models with inputs (`true` by default)

## Example

```jldoctest; setup = :(using Logging; Logging.disable_logging(Logging.Info);)
julia> using StructuralIdentifiability
  
julia> ode = @ODEmodel(
           x0'(t) = -(a01 + a21) * x0(t) + a12 * x1(t),
           x1'(t) = a21 * x0(t) - a12 * x1(t),
           y(t) = x0(t)
       );

julia> identifiable_functions = find_identifiable_functions(ode; loglevel = Logging.Error);

julia> length(identifiable_functions)
2
```

"""
function find_identifiable_functions(
        ode::ODE{T};
        known_ic::Vector{<:ExtendedFraction{T}} = Vector{ExtendedFraction{T}}(),
        prob_threshold::Float64 = 0.99,
        seed = 42,
        with_states = false,
        simplify = :standard,
        rational_interpolator = :VanDerHoevenLecerf,
        loglevel = Logging.Info,
        cmp = cmp_default(ode),
        output_saturation = true,
    ) where {T <: MPolyRingElem{QQFieldElem}}
    restart_logging(loglevel = loglevel)
    reset_timings()
    return with_logger(_si_logger[]) do
        if isempty(known_ic)
            return _find_identifiable_functions(
                ode,
                prob_threshold = prob_threshold,
                seed = seed,
                with_states = with_states,
                simplify = simplify,
                rational_interpolator = rational_interpolator,
                cmp = cmp,
                output_saturation = output_saturation,
            )
        else
            id_funcs = _find_identifiable_functions_kic(
                ode,
                known_ic,
                prob_threshold = prob_threshold,
                seed = seed,
                simplify = simplify,
                rational_interpolator = rational_interpolator,
                cmp = cmp,
                output_saturation = output_saturation,
            )
            # renaming variables from `x(t)` to `x(0)`
            return replace_with_ic(ode, id_funcs)
        end
    end
end

function _find_identifiable_functions(
        ode::ODE{T};
        prob_threshold::Float64 = 0.99,
        seed = 42,
        with_states = false,
        simplify = :standard,
        rational_interpolator = :VanDerHoevenLecerf,
        cmp = cmp_default(ode),
        output_saturation = true,
    ) where {T <: MPolyRingElem{QQFieldElem}}
    Random.seed!(seed)
    @assert simplify in (:standard, :weak, :strong, :absent)
    runtime_start = time_ns()
    if isempty(ode.parameters) && !with_states
        @warn """
        There are no parameters in the given ODE, thus no identifiabile
        functions.
        Use `find_identifiable_functions` with keyword `with_states=true` to
        compute the functions with the ODE states included."""
        bring = parent(ode)
        id_funcs = [one(bring)]
        return id_funcs
    end
    half_p = 0.5 + prob_threshold / 2
    id_funcs = initial_identifiable_functions(
        ode,
        prob_threshold = half_p,
        with_states = with_states ? :yes : :no,
        rational_interpolator = rational_interpolator,
        cmp = cmp,
        output_saturation = output_saturation,
    )

    bring = parent(ode)
    to_ode(f) = parent_ring_change(f, bring)
    if with_states
        id_funcs = map(to_ode, id_funcs)
    end

    # If simplification is needed
    if simplify !== :absent
        if isempty(id_funcs)
            id_funcs = [one(bring)]
        end
        # Keep the comparator's arguments in the caller's ring even when the
        # interpolation itself only needs the parameters.
        compare = with_states ? cmp : (f, g) -> cmp(to_ode(f), to_ode(g))
        id_funcs = simplified_generating_set(
            RationalFunctionField(id_funcs),
            prob_threshold = half_p,
            seed = seed,
            simplify = simplify,
            rational_interpolator = rational_interpolator,
            cmp = compare,
        )
    end
    if !with_states
        id_funcs = map(to_ode, id_funcs)
    end
    _runtime_logger[:id_total] = (time_ns() - runtime_start) / 1.0e9
    _runtime_logger[:are_id_funcs_polynomial] = all(isone ∘ denominator, id_funcs)
    @info "The search for identifiable functions concluded in $(_runtime_logger[:id_total]) seconds"

    return id_funcs
end

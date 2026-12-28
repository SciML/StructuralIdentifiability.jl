import Base.push!

#----------------------------------------------------------------------------------------------------

"""
    monomial_compress(io_equation, ode)

Compresses an input-output equation for the rank computation
Input:
- `io_equation` - input-output equation
- `ode` - the corresponding ODE model

Output:
- pair (coeffs, terms) such that:
    - sum of `coeffs[i] * terms[i] = io_equation`
    - `coeffs` involve only parameters, `terms` involve only inputs and outputs
    - length of the representation is the smallest possible
"""
function monomial_compress(io_equation, ode::ODE)
    return monomial_compress(io_equation, ode.parameters)
end

function monomial_compress(io_equation, params::Array{<:MPolyRingElem, 1})
    params_xs = isempty(params) ? empty(params) : gens(parent(first(params)))
    # Pre-compute param string names for faster lookup
    param_names = Set(var_to_str(p, xs = params_xs) for p in params)
    other_vars = [v for v in gens(parent(io_equation)) if !(var_to_str(v) in param_names)]
    coeffdict = extract_coefficients(io_equation, other_vars)
    expvect = collect(keys(coeffdict))
    coeffs = collect(values(coeffdict))
    termlist = map(x -> prod(other_vars .^ x), expvect)

    # Use typed arrays instead of Array{Any, 1}
    P = eltype(coeffs)
    T = eltype(termlist)
    if isempty(coeffs)
        return (P[], T[])
    end
    basis_cs = Vector{P}()
    basis_ps = Vector{T}()
    sizehint!(basis_cs, length(coeffs))
    sizehint!(basis_ps, length(coeffs))
    pivot_to_idx = Dict{Vector{Int}, Int}()
    sizehint!(pivot_to_idx, length(coeffs))

    if base_ring(first(coeffs)) isa AbstractAlgebra.Field
        C = typeof(leading_coefficient(first(coeffs)))
        basis_inv_lcs = Vector{C}()
        sizehint!(basis_inv_lcs, length(coeffs))
        for (c, p) in zip(coeffs, termlist)
            while !iszero(c)
                ev = AbstractAlgebra.leading_exponent_vector(c)
                idx = get(pivot_to_idx, ev, 0)
                if idx == 0
                    push!(basis_cs, c)
                    push!(basis_ps, p)
                    push!(basis_inv_lcs, inv(leading_coefficient(c)))
                    pivot_to_idx[ev] = length(basis_cs)
                    break
                end
                coef = leading_coefficient(c) * basis_inv_lcs[idx]
                c = c - coef * basis_cs[idx]
                basis_ps[idx] = basis_ps[idx] + coef * p
            end
        end
    else
        for (c, p) in zip(coeffs, termlist)
            while !iszero(c)
                ev = AbstractAlgebra.leading_exponent_vector(c)
                idx = get(pivot_to_idx, ev, 0)
                if idx == 0
                    push!(basis_cs, c)
                    push!(basis_ps, p)
                    pivot_to_idx[ev] = length(basis_cs)
                    break
                end
                coef = leading_coefficient(c) // leading_coefficient(basis_cs[idx])
                c = c - coef * basis_cs[idx]
                basis_ps[idx] = basis_ps[idx] + coef * p
            end
        end
    end

    return (basis_cs, basis_ps)
end

#----------------------------------------------------------------------------------------------------

# A data structure for storing exponent vectors as a trie in order
# to reduce the number of multiplications when computing many monomials
# in `massive_eval`
mutable struct ExpVectTrie
    depth::Int
    subtries::Dict{Int, ExpVectTrie}

    function ExpVectTrie(depth::Int)
        return new(depth, Dict{Int, ExpVectTrie}())
    end
end

function Base.push!(t::ExpVectTrie, vect::Vector{Int}; index = length(vect))
    if t.depth == 0
        if index != 0
            throw(DomainError("Inserting too long vector"))
        end
        return nothing
    end

    f = vect[index]
    if !(f in keys(t.subtries))
        t.subtries[f] = ExpVectTrie(t.depth - 1)
    end
    push!(t.subtries[f], vect, index = index - 1)
    return nothing
end

function _get_max_below!(
        best_below::Vector{Int},
        cur_below::Vector{Int},
        t::ExpVectTrie,
        vect::Vector{Int},
        index::Int,
        cur_diff::Int,
        min_diff::Int,
        stop_at::Int,
    )
    if t.depth == 0
        if cur_diff < min_diff
            copyto!(best_below, cur_below)
            return cur_diff
        end
        return min_diff
    end
    v = vect[index]
    for (k, sub) in t.subtries
        last_diff = v - k
        if 0 <= last_diff && cur_diff + last_diff < min_diff
            cur_below[index] = k
            min_diff = _get_max_below!(
                best_below, cur_below, sub, vect, index - 1,
                cur_diff + last_diff, min_diff, stop_at
            )
            if min_diff <= stop_at
                return min_diff
            end
        end
    end
    return min_diff
end

"""
    get_max_below(t, vect)

Input:
- `t` - a trie with exponent vectors
- `vect` - yet another exponent vector

Output:
- a pair `(d, v)` where `v` is a vector in the trie which is componentwise ≤ `vect` and the difference `d` is as small as possible
"""
function get_max_below(t::ExpVectTrie, vect::Vector{Int}; index = length(vect))
    if t.depth == 0
        return (0, Int[])
    end
    best_below = Vector{Int}(undef, index)
    cur_below = Vector{Int}(undef, index)
    min_diff = _get_max_below!(
        best_below, cur_below, t, vect, index, 0, typemax(Int), 0
    )
    if min_diff == typemax(Int)
        return (nothing, nothing)
    end
    return (min_diff, best_below)
end

#----------------------------------------------------------------------------------------------------

function _eval_poly_homogeneous(p, cache::Dict{Vector{Int}, PS}, R) where {PS}
    if iszero(p)
        return zero(R)
    elseif length(p) == 1 && isone(leading_coefficient(p))
        return deepcopy(cache[AbstractAlgebra.leading_exponent_vector(p)])
    end
    res = zero(R)
    for (exp, coef) in zip(exponent_vectors(p), coefficients(p))
        v = cache[exp]
        if isone(coef)
            res = AbstractAlgebra.add!(res, res, v)
        else
            res = AbstractAlgebra.add!(res, res, coef * v)
        end
    end
    return res
end

function _eval_poly_generic(p, cache, R)
    res = zero(R)
    for (exp, coef) in zip(exponent_vectors(p), coefficients(p))
        res = res + coef * cache[exp]
    end
    return res
end

"""
    massive_eval(polys, eval_dict)

Input:
- `polys` - a list of polynomials
- `eval_dict` - dictionary from variables to the values. Missing values are treated as zeroes

Output:
- a list of values of the polynomials

Evaluates a list of polynomials at a point. Assumes that multiplications are relatively expensive
(like in truncated power series) so all the monomials are precomputed first and the values of monomials
of lower degree are cached and used to compute the values of the monomials of higher degree
"""
function massive_eval(polys, eval_dict)
    R = parent(first(values(eval_dict)))
    point = [get(eval_dict, v, zero(R)) for v in gens(parent(first(polys)))]
    n = length(point)

    monomials = Set{Vector{Int}}()
    for p in polys
        for exp in exponent_vectors(p)
            push!(monomials, exp)
        end
    end

    PS = typeof(one(R))
    cache = Dict{Vector{Int}, PS}()
    sizehint!(cache, length(monomials) + n + 1)
    zero_exp = zeros(Int, n)
    cache[zero_exp] = one(R)
    cached_monoms = ExpVectTrie(n)
    push!(cached_monoms, zero_exp)

    for i in 1:n
        var_exp = zeros(Int, n)
        var_exp[i] = 1
        cache[var_exp] = point[i]
        push!(cached_monoms, var_exp)
    end

    best_below = Vector{Int}(undef, n)
    cur_below = Vector{Int}(undef, n)
    remaining = Vector{Int}(undef, n)
    computed = Vector{Int}(undef, n)

    for exp in sort!(collect(monomials), by = sum)
        if !haskey(cache, exp)
            copyto!(remaining, exp)
            fill!(computed, 0)
            rem_sum = sum(remaining)
            first_step = true
            local monom_val::PS
            while rem_sum > 0
                if first_step
                    d = _get_max_below!(
                        best_below, cur_below, cached_monoms, remaining, n, 0, typemax(Int), 1
                    )
                    monom_val = cache[best_below]
                    first_step = false
                    @inbounds for j in 1:n
                        b = best_below[j]
                        remaining[j] -= b
                        computed[j] += b
                    end
                    rem_sum = d
                else
                    cached_rem = get(cache, remaining, nothing)
                    if !isnothing(cached_rem)
                        monom_val = monom_val * cached_rem
                        key = copy(exp)
                        cache[key] = monom_val
                        push!(cached_monoms, key)
                        break
                    end
                    d = _get_max_below!(
                        best_below, cur_below, cached_monoms, remaining, n, 0, typemax(Int), 0
                    )
                    monom_val = monom_val * cache[best_below]
                    @inbounds for j in 1:n
                        b = best_below[j]
                        remaining[j] -= b
                        computed[j] += b
                    end
                    rem_sum = d
                    key = copy(computed)
                    cache[key] = monom_val
                    push!(cached_monoms, key)
                end
            end
        end
    end

    coeff_ring = base_ring(parent(first(polys)))
    if typeof(one(coeff_ring) * one(R)) === PS
        if polys isa AbstractArray
            results = Vector{PS}(undef, length(polys))
            for (idx, p) in enumerate(polys)
                results[idx] = _eval_poly_homogeneous(p, cache, R)
            end
            return results
        else
            results = Vector{PS}()
            for p in polys
                push!(results, _eval_poly_homogeneous(p, cache, R))
            end
            return results
        end
    end
    return collect(_eval_poly_generic(p, cache, R) for p in polys)
end

#----------------------------------------------------------------------------------------------------

"""
    wronskian(io_equations, ode)

Input:
- `io_equations` - a set of io-equations in the form of the `Dict` as returned by `find_ioequations`
- `ode` - the `ODE` object

Output:
- a list of Wronskians evaluated at a point modulo prime

Computes the Wronskians of `io_equations`
"""
@timeit _to function wronskian(
        io_equations::Dict{P, P},
        ode::ODE{P},
    ) where {P <: MPolyRingElem}
    @debug "Compressing monomials"
    termlists = [monomial_compress(ioeq, ode)[2] for ioeq in values(io_equations)]
    @debug "Matrix sizes $(map(length, termlists))"

    # estimating the required order of truncation
    ord = max(map(length, termlists)...) + length(ode.x_vars)

    # reducing everything modulo prime
    PRIME = 2^31 - 1
    F = Nemo.Native.GF(PRIME)
    polyring_red, gens_red =
        Nemo.polynomial_ring(F, map(var_to_str, gens(parent(termlists[1][1]))))
    termlists =
        [map(p -> parent_ring_change(p, polyring_red), tlist) for tlist in termlists]
    ode_red = reduce_ode_mod_p(ode, PRIME)

    @debug "Computing power series solution up to order $ord"
    # Element types are spelled out because TimerOutputs v1's `@timeit` boxes the locals
    # these comprehensions capture; without them an empty `u_vars` yields `Dict{Any, Any}`.
    Pred = elem_type(polyring_red)
    ps = power_series_solution(
        ode_red,
        Dict{Pred, Int}(p => rand(1:(PRIME - 1)) for p in ode_red.parameters),
        Dict{Pred, Int}(x => rand(1:(PRIME - 1)) for x in ode_red.x_vars),
        Dict{Pred, Vector{Int}}(
            u => [rand(1:(PRIME - 1)) for i in 0:ord] for u in ode_red.u_vars
        ),
        ord,
    )

    @debug "Computing the derivatives of the solution"
    ps_ext = Dict{MPolyRingElem, Nemo.fpAbsPowerSeriesRingElem}() # Generic.AbsSeries}()
    for v in vcat(ode_red.y_vars, ode_red.u_vars)
        cur_ps = ps[v]
        for i in 0:length(ode_red.x_vars)
            ps_ext[str_to_var(var_to_str(v) * "_$i", polyring_red)] = cur_ps
            cur_ps = ps_diff(cur_ps)
        end
    end

    @debug "Constructing Wronskians"
    result = []
    for tlist in termlists
        n = length(tlist)
        evaled = massive_eval(tlist, ps_ext)
        S = Nemo.matrix_space(F, n, n)
        W = zero(S)
        for (i, ps) in enumerate(evaled)
            for j in 1:n
                W[i, j] = coeff(ps, j - 1)
            end
        end
        push!(result, W)
    end

    return result
end

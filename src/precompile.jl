let P = Nemo.fpMPolyRingElem, T = Nemo.fpFieldElem
    precompile(ps_ode_solution, (Vector{P}, Dict{P, T}, Dict{P, Vector{T}}, Int))
end

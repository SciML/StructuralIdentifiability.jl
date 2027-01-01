include(joinpath(@__DIR__, "..", "shared", "test_setup.jl"))

# Test that the following pipeline works:
# ODE -> IO equations -> raw identifiable functions -> RFF -> MQS -> (maybe specialize) -> ideal generators
import Groebner

@testset "Raw Generators of RFF" begin
    # SIWR
    ode = StructuralIdentifiability.@ODEmodel(
        S'(t) = mu - bi * S(t) * I(t) - bw * S(t) * W(t) - mu * S(t) + a * R(t),
        I'(t) = bw * S(t) * W(t) + bi * S(t) * I(t) - (gam + mu) * I(t),
        W'(t) = xi * (I(t) - W(t)),
        R'(t) = gam * I(t) - (mu + a) * R(t),
        y(t) = k * I(t)
    )

    io_eqs = StructuralIdentifiability.find_ioequations(ode)
    id_funcs = StructuralIdentifiability.extract_identifiable_parameters(
        io_eqs,
        ode,
    )
    bring = parent(numerator(first(id_funcs)))

    param_ring, _ = polynomial_ring(
        base_ring(bring),
        map(string, ode.parameters),
        internal_ordering = Nemo.internal_ordering(bring),
    )

    rff = RationalFunctionField(id_funcs)

    # Part 1: mod p and specialized
    # `2^62 + 135` is a literal `Int` only on 64-bit; on 32-bit it wraps around to 135.
    # Build the same prime from a `ZZ`, using the word-size field when it fits as before.
    prime = ZZ(2)^62 + 135
    p = Nemo.Native.GF(fits(Int, prime) ? Int(prime) : prime)
    StructuralIdentifiability.ParamPunPam.reduce_mod_p!(rff.oms, p)
    point = rand(
        p,
        length(Nemo.gens(StructuralIdentifiability.ParamPunPam.parent_params(rff.oms))),
    )
    eqs = StructuralIdentifiability.ParamPunPam.specialize_mod_p(rff.oms, point)
    gb = Groebner.groebner(eqs, ordering = Groebner.DegRevLex())
    # GB is linear
    @test length(gb) == length(gens(parent(eqs[1])))
    expected = 9220151
    str = join(map(string, eqs), ",")
    @info "" length(str)
    @test abs(length(str) - expected) / expected * 100 < 5

    # Part 2: over Q
    eqs = fractionfree_generators_raw(rff.oms)[1]
    expected = 14652203
    str = join(map(string, eqs), ",")
    @info "" length(str)
    @test abs(length(str) - expected) / expected * 100 < 5
end

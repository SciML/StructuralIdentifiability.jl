include(joinpath(@__DIR__, "..", "shared", "test_setup.jl"))

@testset "Massive evaluation test" begin
    R, (x, y) = Nemo.polynomial_ring(Nemo.QQ, ["x", "y"])

    # Homogeneous control
    polys = [zero(R), x + 1, x^2 + 3x + 5]
    @test StructuralIdentifiability.massive_eval(polys, Dict(x => Nemo.QQ(2))) ==
        [Nemo.QQ(0), Nemo.QQ(3), Nemo.QQ(15)]

    # Mixed-ring evaluation (QQ polynomial at ZZ point promotes to QQ)
    p_half = Nemo.QQ(1, 2) * x + 1
    @test StructuralIdentifiability.massive_eval([p_half], Dict(x => Nemo.ZZ(3))) ==
        [Nemo.QQ(5, 2)]
    @test StructuralIdentifiability.massive_eval(
        [x^2, p_half], Dict(x => Nemo.ZZ(3))
    ) == [Nemo.QQ(9), Nemo.QQ(5, 2)]
    @test StructuralIdentifiability.massive_eval(
        [zero(R), p_half], Dict(x => Nemo.ZZ(3))
    ) == [Nemo.ZZ(0), Nemo.QQ(5, 2)]

    # Repeatable unsized iterators (homogeneous and mixed-ring)
    filt = Iterators.filter(!iszero, [x, zero(R), x^2])
    @test StructuralIdentifiability.massive_eval(filt, Dict(x => Nemo.QQ(2))) ==
        [Nemo.QQ(2), Nemo.QQ(4)]
    filt_mixed = Iterators.filter(!iszero, [zero(R), p_half])
    @test StructuralIdentifiability.massive_eval(filt_mixed, Dict(x => Nemo.ZZ(3))) ==
        [Nemo.QQ(5, 2)]

    # Mixed-parent tuple (ZZ poly followed by QQ poly) and shaped 2x2 matrix -> flat Vector
    Z, (z, w) = Nemo.polynomial_ring(Nemo.ZZ, ["x", "y"])
    @test StructuralIdentifiability.massive_eval((z^2, p_half), Dict(z => Nemo.ZZ(3))) ==
        [Nemo.ZZ(9), Nemo.QQ(5, 2)]
    mat_polys = reshape([x^2, p_half, zero(R), x], 2, 2)
    mat_res = StructuralIdentifiability.massive_eval(mat_polys, Dict(x => Nemo.ZZ(3)))
    @test mat_res isa AbstractVector
    @test mat_res == [Nemo.ZZ(9), Nemo.QQ(5, 2), Nemo.ZZ(0), Nemo.ZZ(3)]
    prod_gen = (p for (p, _) in Iterators.product([x, x^2], [1]))
    prod_res = StructuralIdentifiability.massive_eval(prod_gen, Dict(x => Nemo.QQ(2)))
    @test prod_res isa AbstractVector
    @test prod_res == [Nemo.QQ(2), Nemo.QQ(4)]

    # Mutable Nemo power series: monic outputs must not alias caller input or siblings
    F = Nemo.Native.GF(2^31 - 1)
    Rp, (xp, yp) = Nemo.polynomial_ring(F, ["xp", "yp"])
    PS, t = Nemo.power_series_ring(F, 10, "t"; model = :capped_absolute)
    s = 1 + 2t + 3t^2
    saved = deepcopy(s)
    res = StructuralIdentifiability.massive_eval(
        [xp, xp, xp * yp + 1], Dict(xp => s, yp => 1 + t)
    )
    @test res[1] == saved
    @test res[2] == saved
    @test res[3] == saved * (1 + t) + 1
    Nemo.add!(res[1], res[1], one(PS))
    @test s == saved
    @test res[2] == saved
    @test res[1] == saved + 1
end

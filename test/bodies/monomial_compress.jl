include(joinpath(@__DIR__, "..", "shared", "test_setup.jl"))

@testset "Monomial compression test" begin
    R, (v1, v2, v3, v4) = Nemo.polynomial_ring(Nemo.QQ, ["v1", "v2", "v3", "v4"])
    tests = [
        v1 + v2 - 2,
        v4 + v4 * v1 - 3 * v2 * v4,
        (v1 + v2 + v2^2) * (v3 + v4),
        (v1 + v2^2) * (v3^3 + v4) - 7 * (v1 - 3 - v2) * (v3 - v4^2 - v3^2),
    ]

    for t in tests
        a, b = StructuralIdentifiability.monomial_compress(t, [v1, v2])
        s = 0
        for (x, y) in zip(a, b)
            s += parent_ring_change(x, parent(t)) * parent_ring_change(y, parent(t))
        end
        @test s == t
    end

    # Exact field pivot collision: two proportional coefficient polynomials compress to 1 pair
    t_prop = (v1 + 2 * v2) * v3 + (3 * v1 + 6 * v2) * v4
    c_prop, p_prop = StructuralIdentifiability.monomial_compress(t_prop, [v1, v2])
    @test length(c_prop) == 1
    @test parent_ring_change(c_prop[1], R) * parent_ring_change(p_prop[1], R) == t_prop

    # Non-field base ring (ZZ): non-unit leading coefficient without pivot collision
    Rz, (az, xz) = Nemo.polynomial_ring(Nemo.ZZ, ["a", "x"])
    t_zz = 2 * az * xz
    c_zz, p_zz = StructuralIdentifiability.monomial_compress(t_zz, [az])
    @test length(c_zz) == 1
    @test parent_ring_change(c_zz[1], Rz) * parent_ring_change(p_zz[1], Rz) == t_zz
end

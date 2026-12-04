using Test, ClarkYIcing

@testset "Pressure coefficient and pressure integration" begin
    @test pressure_coefficient(110., 100., 2., 5.) ≈ 0.4
    @test_throws ArgumentError pressure_coefficient(1., 0., 1., 0.)
    x, y = [0., 2., 2., 0.], [0., 0., 3., 3.]
    f = pressure_force(x, y, fill(7., 4))
    @test f.fx ≈ 0 atol=1e-14
    @test f.fy ≈ 0 atol=1e-14
    # Green's theorem: pressure gradient (a,b) gives force -area*(a,b).
    f = pressure_force(x, y, 0.3 .* x .+ 0.7 .* y .+ 4.)
    @test f.fx ≈ -1.8 atol=2e-14
    @test f.fy ≈ -4.2 atol=2e-14
    @test_throws ArgumentError pressure_force(reverse(x), reverse(y), zeros(4))
    @test_throws ArgumentError pressure_force(x, y, [0., NaN, 0., 0.])
    r = lift_drag(2., 3., 90.)
    @test r.cl ≈ -2. atol=1e-14
    @test r.cd ≈ 3. atol=1e-14
end

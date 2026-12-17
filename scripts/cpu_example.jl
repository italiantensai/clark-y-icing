using ClarkYIcing
x, y = [0., 2., 2., 0.], [0., 0., 3., 3.]
f = pressure_force(x, y, 0.3 .* x .+ 0.7 .* y)
println("CPU example: pressure-only force = ", f, "; analytic force = (fx=-1.8, fy=-4.2)")

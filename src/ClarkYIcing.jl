module ClarkYIcing
export pressure_coefficient, pressure_force, lift_drag

function pressure_coefficient(p, p_inf, rho, speed)
    all(isfinite, (p, p_inf, rho, speed)) && rho > 0 && speed > 0 ||
        throw(ArgumentError("finite pressure, positive density and speed are required"))
    (p - p_inf) / (0.5rho * speed^2)
end

"""Pressure force on a CCW closed polygon, with coordinates divided by chord.
Cp is linearly interpolated on each edge; repeated closing vertex is omitted.
Returns pressure-only coefficients in chord axes; no viscous shear is included.
"""
function pressure_force(x, y, cp)
    n = length(x)
    n >= 3 && length(y) == length(cp) == n || throw(ArgumentError("inconsistent polygon arrays"))
    all(isfinite, x) && all(isfinite, y) && all(isfinite, cp) || throw(ArgumentError("nonfinite input"))
    area = sum(x[i] * y[mod1(i + 1, n)] - y[i] * x[mod1(i + 1, n)] for i in 1:n) / 2
    area > 0 || throw(ArgumentError("counterclockwise vertices required"))
    fx, fy = 0.0, 0.0
    for i in 1:n
        j = mod1(i + 1, n)
        mean_cp = (cp[i] + cp[j]) / 2
        fx -= mean_cp * (y[j] - y[i])
        fy += mean_cp * (x[j] - x[i])
    end
    (; fx, fy)
end

function lift_drag(fx, fy, alpha_deg)
    all(isfinite, (fx, fy, alpha_deg)) || throw(ArgumentError("finite forces and angle required"))
    s, c = sincosd(alpha_deg)
    (; cl = fy * c - fx * s, cd = fx * c + fy * s)
end
end

"""
The functions of the expression language (spec/README.md), under their web names.

Each takes and returns `Float64`s, and gives NaN where a value is undefined, as the other
backends do; Julia's own `sqrt(-1.0)`, `log(-1.0)`, `sin(Inf)` and `(-1.0)^0.5` throw.
Conditions are 1 or 0.
"""
module Web

using NaNMath: NaNMath, acos, acosh, asin, atanh, cos, log, log2, pow, sin, sqrt, tan

less(a, b) = Float64(a < b)
less_equal(a, b) = Float64(a <= b)
greater(a, b) = Float64(a > b)
greater_equal(a, b) = Float64(a >= b)
equal(a, b) = Float64(a == b)
not_equal(a, b) = Float64(a != b)
both(a, b) = Float64(a != 0 && b != 0)
either(a, b) = Float64(a != 0 || b != 0)
ind(condition) = condition

fract(s) = s - floor(s)

# As in GLSL. Julia's own clamp differs where low > high.
clamp(s, low, high) = min(max(s, low), high)
function smoothstep(low, high, s)
    r = clamp((s - low) / (high - low), 0.0, 1.0)
    return r * r * (3.0 - 2.0 * r)
end
step(edge, s) = isnan(edge) || isnan(s) ? NaN : Float64(s >= edge)
mix(a, b, s) = a * (1 - s) + b * s
round(s) = trunc(s + copysign(0.5, s))
inversesqrt(s) = 1 / sqrt(s)
H(s, edge=0.0) = smoothstep(-0.01, 0.01, s - edge)

# Bump and Gauss with the coordinates made explicit.
function bump(x, y, mx, my, radius)
    rsq = ((x - mx)^2 + (y - my)^2) / radius^2
    return rsq < 1 ? exp(1 - 1 / (1 - rsq)) : 0.0
end

function gauss(x, y, mx, my, sx, sy, rho)
    dx, dy = (x - mx) / sx, (y - my) / sy
    q = (dx^2 / 2 + dy^2 / 2 - rho * dx * dy) / (1 - rho^2)
    return exp(-q) / (2 * pi * sx * sy * sqrt(1 - rho^2))
end

end

using VisualPDEResearch: Compiled, evaluate, expand_spatial_functions, parse_expression

"""Evaluate an expression both ways: by itself, and compiled into a loop."""
function value(text, dimension=1; names...)
    parsed = expand_spatial_functions(parse_expression(text, string.(keys(names))), dimension)
    values = Dict{Symbol,Any}(k => Float64(v) for (k, v) in pairs(names))
    compiled = Compiled(parsed)
    out = zeros(1)
    compiled.loop(out, 1:1, (values[a] for a in compiled.args)...)
    @test isequal(out[1], evaluate(parsed, values)) || out[1] ≈ evaluate(parsed, values)
    return out[1]
end

@testset "operators bind as on the web" begin
    @test value("-2^2") == -4
    @test value("2^3^2") == 512
    @test value("2^-1") == 0.5
    @test value("-u*v^2 + 0.5*(1.0 - u)"; u=2, v=3) == -18.5
    @test value("1 - 2 - 3") == -4
    @test value("12/2/3") == 2
    @test value("2.*x + .5e1"; x=3) == 11
    @test value("ind(x < 1 || x > 1 && x < 3)"; x=3) == 0
    @test value("ind((x < 1 || x > 1) && x < 2)"; x=0) == 1
    @test value("ind(x != 0) + ind(x == 2)"; x=2) == 2
end

@testset "the user's names shadow constants, and may be Julia keywords" begin
    @test value("e + 1"; e=2) == 3
    @test value("e + pi") ≈ exp(1) + pi
    @test value("end + lambda"; :end => 1, :lambda => 2) == 3
end

@testset "undefined values are NaN" begin
    for text in ("(-1)^0.5", "sqrt(x)", "log(x)", "sin(1/0)", "asin(2)")
        @test isnan(value(text; x=-1))
    end
end

@testset "the web's functions" begin
    @test value("H(s)"; s=0.005) ≈ 0.84375
    @test value("H(s, 1)"; s=1) ≈ 0.5
    @test value("min(x, 0.6) + max(x, 0.2, 0.4)"; x=0.5) ≈ 1
    @test value("Bump(1, 5, 1)"; x=1.5) ≈ exp(1 - 4 / 3)
    @test value("Bump(1, 1)", 2; x=1.5, y=1, L_y=2) ≈ exp(1 - 4 / 3)
    @test value("Bump(1, 1)"; x=3) == 0
    sx, sy, rho, zx, zy = 0.5, 0.8, 0.3, 0.3 / 0.5, -0.2 / 0.8
    density =
        exp(-(zx^2 - 2rho * zx * zy + zy^2) / (2 * (1 - rho^2))) / (2pi * sx * sy * sqrt(1 - rho^2))
    @test value("Gauss(0, 0, 0.5, 0.8, 0.3)", 2; x=0.3, y=-0.2) ≈ density
end

@testset "malformed expressions are refused: $text" for text in (
    "",
    "2u",
    "u +",
    "(u",
    "u)",
    "u, v",
    "x ? 1",
    "u = 1",
    "mystery(1)",
    "sin(1, 2)",
    "u[x]",
    "u[x, y, x]",
    "u[u[x, y], y]",
    "_u",
    "u.v",
)
    @test_throws ArgumentError parse_expression(text, ["u", "v"])
end

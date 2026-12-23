# Derivatives of expressions, and equations that use the time step (docs/decisions/0018).

using VisualPDEResearch: evaluate, parse_expression

const X = 0:0.1:1

"""A model of u = x^2 y^2 + x, with its own normal derivatives on each side."""
function cubic_in_2d(reaction)
    values = ("-(2*x*y^2 + 1)", "2*x*y^2 + 1", "-2*x^2*y", "2*x^2*y")
    species = [("u", reaction, "x^2*y^2 + x", condition.("neumann", values))]
    return model(species, no_diffusion(1); bounds=[[0, 2], [0, 1]])
end

@testset "$written is $same" for (written, same) in (
    "(u)_x" => "u_x",
    "(u)_xx" => "u_xx",
    "(u)_xf" => "u_xf",
    "(u)_xb" => "u_xb",
    "(u)_xf2" => "u_xf2",
    "(u_x)_x" => "(u)_xx",
    "((u)_xf)_xb" => "u_xx",
    "(3*u + x)_x" => "3*u_x + 1",
    "(sin(x))_x" => "sin(dx/2)/(dx/2)*cos(x)",
    "sin(x)_x" => "(sin(x))_x",
    "(u_xx)_xx" => "u_xxxx",
)
    sides = (NEUMANN, PERIODIC, condition("dirichlet", "1"))
    for side in sides, grid_type in ("vertex", "web")
        spec = single("$written - ($same)", "cos(2*pi*x) + x*(1 - x)"; side)
        @test maximum(abs, rate(ode_of(spec, 0.1; grid_type))) < 1e-8
    end
end

@testset "the flux form is that of diffusion on the $grid_type grid" for grid_type in
                                                                         ("vertex", "web")
    # On a periodic domain, whose ends need no half cells. The coefficient is read between the
    # nodes, rather than averaged.
    wave = "2 + cos(2*pi*x)"
    differences = map((0.025, 0.0125)) do spacing
        written = single("((1 + u^2)*u_x)_x", wave; side=PERIODIC)
        solved = single("0", wave; side=PERIODIC, diffusion="1 + u^2")
        maximum(abs, -(rate.(ode_of.((written, solved), spacing; grid_type))...))
    end
    @test order(differences) > 1.9
end

@testset "$name is exact for quadratics up to the ends" for name in
                                                            ("u_xf2", "u_xb2", "(u)_xx + 2*x - 2")
    sides = [NEUMANN, condition("neumann", "2")]
    spec = model([("u", name, "x^2", sides)], no_diffusion(1))
    @test rate(ode_of(spec, 0.1)) ≈ 2 .* X atol = 1e-11
    # Dirichlet values are extrapolated quadratically. v reads u's derivative at the ends.
    ends = [DIRICHLET, condition("dirichlet", "1")]
    species = [("u", "0", "x^2", ends), ("v", name, "0", [NEUMANN, NEUMANN])]
    @test rate(ode_of(model(species, no_diffusion(2)), 0.1))[10:end] ≈ 2 .* X atol = 1e-11
end

@testset "mixed derivatives are right at sides and corners" begin
    of(reaction) = rate(ode_of(cubic_in_2d(reaction), 0.25))
    @test of("u_xy") ≈ of("4*x*y") atol = 1e-10
    @test of("(u_y)_x") ≈ of("4*x*y") atol = 1e-10
    @test maximum(abs, of("(x*u_y)_x - x*u_xy - u_y")) < 1.6 * 0.25^2
    # A periodic axis meets another condition at its corners.
    sides = [PERIODIC, PERIODIC, NEUMANN, condition("neumann", "2*y*sin(pi*x)")]
    reaction = "u_xy - $(sinpi(0.25) / 0.25)*2*y*cos(pi*x)"
    spec =
        model([("u", reaction, "sin(pi*x)*y^2", sides)], no_diffusion(1); bounds=[[0, 2], [0, 1]])
    @test maximum(abs, rate(ode_of(spec, 0.25))) < 1e-10
end

@testset "derivatives mirror at the edge of a mask" begin
    # The domain ends at the node at 0.4, where u = x^2 has slope 0.8.
    sides = [NEUMANN, condition("neumann", "0.8")]
    of(reaction; kwargs...) = model([("u", reaction, "x^2", sides)], no_diffusion(1); kwargs...)
    ode = ode_of(masked(of("u_xf2 - 2*x"), "x < 0.45"), 0.1)
    @test maximum(abs, rate(ode)) < 1e-12
    cut = rate(ode_of(masked(of("(u*u_x)_x"), "x < 0.45"), 0.1))
    @test cut ≈ rate(ode_of(of("(u*u_x)_x"; bounds=[[0, 0.4]]), 0.1))
end

@testset "derivatives read only the inside of a mask" begin
    # A disc has nodes whose diagonal neighbour alone is outside, where the field is zero.
    spec = single("abs(u_xy) + abs((u)_xxyy)", "5"; bounds=[[0, 2], [0, 1]])
    ode = ode_of(masked(spec, "0.2 - (x - 1)^2 - (y - 0.5)^2"), 0.1)
    @test maximum(abs, rate(ode)) < 1e-9
end

@testset "derivatives move the coordinates within functions" begin
    f(x) = exp(-(x - 0.5)^2)
    expected = (f.(X .+ 0.05) .- f.(X .- 0.05)) ./ 0.1
    written = "(exp(-(x - 0.5)^2))_x"
    @test rate(ode_of(single(written, "0"), 0.1)) ≈ expected
    @test initial(single("0", written), 0.1) ≈ expected
    spec = single("(f)_x", "0")
    spec["substitutions"] = Dict("f" => "Bump(0.5, 0, 0.4)")
    centred = rate(ode_of(spec, 0.1))
    @test centred ≈ -reverse(centred)
    @test maximum(abs, centred) > 1
    # A value elsewhere is read elsewhere again, and an integral is the same everywhere.
    @test rate(ode_of(single("(u[x/2, y])_x", "x"), 0.1))[2:(end-1)] ≈ fill(0.5, 9)
    @test rate(ode_of(single("(x*Int(u))_x", "2"), 0.1)) ≈ fill(2, 11)
end

@testset "the Jacobian's sparsity covers derivatives of expressions" begin
    bounds = [[0, 2], [0, 1]]
    spec = single("(u*(u_xx)_y)_x + u_yf2", "x*y"; diffusion="1 + (u*u_x)_y", bounds)
    ode = ode_of(spec, 0.125)
    @test count(jacobian_sparsity(ode)) < 0.9 * length(ode.y0)^2
    @test outside_pattern(spec, 0.125) == 0
end

@testset "a nonlinear diffusion written as a derivative is solved by $method" for method in
                                                                                  ("RK45", "BDF")
    # The Barenblatt solution of u_t = (u u_x)_x, before it reaches the ends.
    front = "max(1 - (x - 0.5)^2/0.04, 0)"
    solution(reaction, diffusion) =
        solve(ode_of(single(reaction, front; diffusion, t_end=0.004), 0.02); method).fields["u"]
    @test solution("(u*u_x)_x", "0")[:, end] ≈ solution("0", "u")[:, end] atol = 1e-3
end

@testset "what has no derivative is refused" begin
    for (reaction, reason) in (
        "(WhiteNoise)_x" => "Random fields",
        "(u)_y" => "no y",
        "u_xy" => "no y",
        "(u))_x" => "unexpected",
        "(u)_z2" => "unknown derivative",
        "(mystery)_x" => "mystery",
    )
        @test_throws reason ode_of(single(reaction, "0"), 0.1)
    end
    side = condition("neumann", "(u^2)_x")
    @test_throws "can't be used here" ode_of(single("0", "0"; side), 0.1)
end

@testset "functions are those of GLSL" begin
    of(text, s) = evaluate(parse_expression(text), Dict(:s => Float64(s)))
    @test of.("clamp(s, 0, 0.5)", [-1, 0.25, 2]) == [0, 0.25, 0.5]
    @test of("clamp(s, 1, 0)", 0.5) == 0
    @test of.("smoothstep(0, 1, s)", [-1, 0.25, 0.5, 2]) == [0, 0.15625, 0.5, 1]
    s = [-2.5, -0.4, 0.5, 1.7, NaN]
    @test isequal(of.("step(0.5, s)", s), [0, 0, 1, 1, NaN])
    @test isequal(of.("round(s)", s) .+ 0.0, [-3, 0, 1, 2, NaN])
    @test isequal(of.("trunc(s)", s) .+ 0.0, [-2, 0, 0, 1, NaN])
    s = s[1:4]
    @test of.("mix(2, 4, s)", s) ≈ 2 .+ 2s
    @test of.("log2(exp2(s)) + asinh(sinh(s))", s) ≈ 2s
    @test of.("atanh(tanh(s)) + acosh(cosh(s))", s) ≈ s .+ abs.(s)
    @test of.("inversesqrt(exp2(s))^2", s) ≈ 2 .^ -s
    @test of.("fract(s)", [-0.25, 1.75, 2]) == [0.75, 0.75, 0]
    @test of.("pow(s, 3)", [-2, 3]) == of.("s^3", [-2, 3]) == [-8, 27]
    @test isnan(of("pow(s, 1/3)", -8))
    @test of("atan(-1, s) + atan(1)", 1) ≈ 0 atol = 1e-15
    @test of("atan(1, s)", -1) ≈ 3pi / 4
end

@testset "dt is the length of each step" begin
    # u' = dt adds h^2 in a step of length h. The outputs shorten some steps.
    ode = ode_of(single("dt", "0"; t_end=1), 0.5)
    for method in ("forwardEuler", "midpoint", "rungeKutta4")
        solution = solve(ode; method, dt=0.1, output_times=[0.25, 1])
        @test solution.fields["u"][1, :] ≈ [0.1^2 * 2 + 0.05^2, 0.1^2 * 9 + 0.05^2 * 2]
        @test Dict(solution.options)["dt"] == 0.1
    end
    relaxed = ode_of(single("-u/dt", "1 + x"), 0.1)
    solution = solve(relaxed; method="forwardEuler", dt=0.03, output_times=[0, 0.05])
    @test maximum(abs, solution.fields["u"][:, end]) < 1e-15
end

@testset "only fixed steps solve equations that use them" begin
    spec = single("-u/dt", "1")
    ode = ode_of(spec, 0.1)
    @test Dict(solve(ode; dt=0.1).options)["method"] == "rungeKutta4"
    for method in ("RK45", "BDF")
        @test_throws "fixed steps" solve(ode; method)
    end
    @test_throws "pass its value" rate(ode)
    @test_throws "time step" ODEProblem(ode)
    # Neither an initial nor a boundary value has a step.
    for wrong in (single("0", "dt"), single("0", "0"; side=condition("neumann", "dt")))
        @test_throws "only be used in the equations" ode_of(wrong, 0.1)
    end
    # A parameter may have the name.
    spec["parameters"] = Dict("dt" => Dict("value" => "2"))
    @test rate(ode_of(spec, 0.5)) ≈ fill(-0.5, 3)
end

@testset "a parameter $name shadows the built-in name in derivatives" for name in (
    "dx",
    "WhiteNoise",
    "RAND",
)
    species = [("u", "($name*x*u)_x + $name*u", "x^2", [NEUMANN, NEUMANN])]
    spec = model(species, [["0"]]; parameters=Dict(name => "3"))
    ode = discretise(Problem(spec); spacing=0.1)
    x = ode.grid.axes[1][2:(end-1)]
    @test isempty(ode.noisy)
    @test rate(ode)[2:(end-1)] ≈ @. 9 * x^2 + 1.5 * 0.1^2 + 3 * x^2
end

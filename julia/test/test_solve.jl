using OrdinaryDiffEqTsit5: Tsit5

@testset "the heat equation converges at second order on the $grid_type grid" for grid_type in
                                                                                  ("vertex", "web")
    decay = exp(-4pi^2 * 0.1)
    # On the web grid the sides end half a cell beyond the outermost nodes, where the browser
    # puts the boundary, so only a periodic problem keeps second order.
    sides = grid_type == "web" ? [PERIODIC, PERIODIC] : [NEUMANN, NEUMANN]
    spec = model([("T", "0", "cos(2*pi*x)", sides)], [["1"]])
    exact(t, x) = exp(-4pi^2 * t) * cos(2pi * x)
    errors = [max_error(spec, h, exact; grid_type) for h in (0.05, 0.025, 0.0125)]
    @test order(errors) ≈ 2 atol = 0.1
    @test errors[end] < 0.01 * decay
end

@testset "variable diffusion with mixed boundary data converges at second order" begin
    # u = exp(-t) cos(x) solves u_t = ((1+x) u_x)_x + exp(-t) (sin(x) + x cos(x)).
    sides = [condition("dirichlet", "exp(-t)"), condition("neumann", "-exp(-t)*sin(1)")]
    spec = model([("u", "exp(-t)*(sin(x) + x*cos(x))", "cos(x)", sides)], [["1 + x"]])
    errors = [max_error(spec, h, (t, x) -> exp(-t) * cos(x)) for h in (0.1, 0.05, 0.025)]
    @test order(errors) ≈ 2 atol = 0.15
end

@testset "periodic and Dirichlet sides in 2D converge at second order" begin
    sides = [PERIODIC, PERIODIC, DIRICHLET, DIRICHLET]
    species = [("u", "0", "cos(2*pi*x)*sin(pi*y)", sides)]
    spec = model(species, [["1"]]; bounds=[[0, 1], [0, 1]], t_end=0.02)
    exact(t, x, y) = exp(-5pi^2 * t) * cos(2pi * x) * sin(pi * y)
    errors = [max_error(spec, h, exact) for h in (0.1, 0.05, 0.025)]
    @test order(errors) ≈ 2 atol = 0.15
end

@testset "derivatives of a quadratic" begin
    sides = [DIRICHLET, condition("dirichlet", "1")]
    for (name, expected) in
        ("u_x" => x -> 2x, "u_xx" => x -> 2.0, "u_xb" => x -> 2x - 0.1, "u_xf" => x -> 2x + 0.1)
        ode = discretise(Problem(model([("u", name, "x^2", sides)], [["0"]])); spacing=0.1)
        @test rate(ode) ≈ expected.(ode.grid.axes[1][2:(end-1)]) atol = 1e-10
    end
end

@testset "a ghost condition gives the value beyond the end" begin
    sides = [condition("ghost", "7"), NEUMANN]
    ode = discretise(Problem(model([("u", "u_x", "0", sides)], [["0"]])); spacing=0.25)
    @test rate(ode) ≈ [-14, 0, 0, 0, 0]
end

@testset "a periodic species beside one that isn't converges at second order" begin
    # u_t = u_xx + w, where w = x doesn't match at the ends. The mean of u grows like t / 2.
    species = [("u", "w", "0", [PERIODIC, PERIODIC]), ("w", "0", "x", [NEUMANN, NEUMANN])]
    spec = model(species, [["1", "0"], ["0", "0"]])
    # The Fourier series of x on [0, 1], each term decaying at its own rate.
    exact(t, x) =
        t / 2 -
        sum(sin(2pi * k * x) * (1 - exp(-(2pi * k)^2 * t)) / (pi * k * (2pi * k)^2) for k in 1:200)
    errors = [max_error(spec, h, exact) for h in (0.1, 0.05, 0.025)]
    @test order(errors) ≈ 2 atol = 0.15
end

@testset "$method converges at its order" for (method, expected) in (
    "forwardEuler" => 1,
    "adamsBashforth2" => 2,
    "midpoint" => 2,
    "rungeKutta4" => 4,
)
    # The steps don't divide the output intervals, so steps are shortened.
    spec = model([("u", "-u + cos(t)", "1", [NEUMANN, NEUMANN])], [["0"]]; t_end=0.5)
    exact(t, x) = (cos(t) + sin(t) + exp(-t)) / 2
    output_times = range(0, 0.5, 8)
    errors = [max_error(spec, 0.5, exact; method, dt, output_times) for dt in (0.03, 0.015, 0.0075)]
    @test order(errors) ≈ expected atol = 0.15
end

@testset "BDF agrees with RK45, and other SciML solvers work" begin
    ode = discretise(Problem(heat()); spacing=0.05)
    reference = solve(ode; rtol=1e-9, atol=1e-11).fields["T"]
    @test solve(ode; method="BDF", rtol=1e-9, atol=1e-11).fields["T"] ≈ reference atol = 1e-6
    other = solve(ODEProblem(ode), Tsit5(); reltol=1e-9, abstol=1e-11)
    @test fields(ode, 0.1, other.u[end])["T"] ≈ reference[:, end] atol = 1e-6
end

@testset "the sparsity pattern covers the Jacobian" begin
    robin = condition("robin", "u*w")
    species = [
        ("u", "u_x*w_y", "sin(3*x + y)", [PERIODIC, PERIODIC, DIRICHLET, robin]),
        ("w", "u*w", "cos(x*y)", [NEUMANN, condition("ghost", "u"), PERIODIC, PERIODIC]),
    ]
    spec = model(species, [["1 + w_x", "u"], ["0", "1"]]; bounds=[[0, 1], [0, 1]])
    ode = discretise(Problem(spec); spacing=1 / 6)
    pattern = jacobian_sparsity(ode)
    base = rate(ode)
    for j in eachindex(ode.y0)
        y = copy(ode.y0)
        y[j] += 1e-3
        changed = findall(abs.(rate(ode, y) - base) .> 1e-12)
        @test all(pattern[changed, j])
    end
    @test count(pattern) < length(pattern) / 2
end

@testset "the sparsity pattern holds only what an equation reads" begin
    # Itself, its four neighbours and the other species. More would slow the factorisation down.
    sides = fill(PERIODIC, 4)
    species = [("u", "u^2*v", "x", sides), ("v", "-u^2*v", "1", sides)]
    spec = model(species, [["1", "0"], ["0", "1"]]; bounds=[[0, 1], [0, 1]])
    pattern = jacobian_sparsity(discretise(Problem(spec); spacing=0.1))
    @test all(==(6), sum(Int.(pattern); dims=2))
end

@testset "the right-hand side allocates far less than one field" begin
    sides = fill(PERIODIC, 4)
    species = [("u", "u^2*v - u", "sin(x)", sides), ("v", "-u^2*v", "1", sides)]
    spec = model(species, [["1", "0"], ["0", "1 + u"]]; bounds=[[0, 1], [0, 1]])
    ode = discretise(Problem(spec); spacing=0.01)
    dydt = similar(ode.y0)
    rhs!(dydt, ode, 0.0, ode.y0)
    @test (@allocated rhs!(dydt, ode, 0.0, ode.y0)) < sizeof(dydt) / 20
end

@testset "parameters and bounds may refer to others" begin
    spec = heat(; parameters=Dict("a" => "2*b", "b" => "3"))
    spec["domain"]["bounds"] = [["-L_x/2", "-L_x/2 + a"]]
    @test extrema(discretise(Problem(spec)).grid.axes[1]) == (-3, 3)
end

@testset "mistakes are reported" begin
    ode = discretise(Problem(heat()); spacing=0.1)
    @test_throws ArgumentError solve(ode; output_times=[0.05, 0.01])
    @test_throws ArgumentError solve(ode; output_times=[0, 0.2])
    @test_throws ArgumentError solve(ode; method="mystery")
    @test_throws ArgumentError solve(ode; method="midpoint") # with no dt
    @test_throws "positive" solve(ode; method="midpoint", dt=0)
    @test_throws "may be too large" solve(ode; method="forwardEuler", dt=0.05, t_end=100)
    @test_throws ArgumentError discretise(Problem(heat()); grid_type="mystery")
    @test_throws ArgumentError discretise(Problem(heat(; parameters=Dict("a" => "b", "b" => "a"))))
    @test_throws ArgumentError discretise(Problem(heat(; bounds=[[1, 0]])))
    @test_throws ArgumentError solve(discretise(Problem(heat(; t_end=nothing))))
    undefined = model([("u", "mystery", "0", [NEUMANN, NEUMANN])], [["0"]])
    @test_throws "mystery" discretise(Problem(undefined))
end

"""The rates by the general method, which models without a kernel use."""
function general_rates(ode, t, y)
    rates = similar(y)
    set_state!(ode, t, y, nothing)
    for i in ode.dynamic
        set_rate!(ode, i)
        gather!(rates, ode.blocks[i], ode.rate, ode.runs[i])
    end
    return rates
end

@testset "one loop gives the general method's rates on the $grid_type grid" for grid_type in
                                                                                ("vertex", "web")
    robin, ghost = condition("robin", "u*v"), condition("ghost", "x*u")
    sides = (
        ([DIRICHLET, robin, NEUMANN, ghost], [NEUMANN, DIRICHLET, robin, NEUMANN]),
        ([PERIODIC, PERIODIC, NEUMANN, robin], [PERIODIC, PERIODIC, DIRICHLET, robin]),
        (fill(PERIODIC, 4), fill(PERIODIC, 4)),
    )
    diffusion = [["1 + u*v", "0.1"], ["x*y", "2"]]
    for (of_u, of_v) in sides, spacing in (0.05, 0.3)
        species = [
            ("u", "u_x*v + u_yb*v_yy + t*H(x - 0.5)", "sin(3*x + y)", of_u),
            ("v", "(u*v_x)_y + (v)_xf2 - v^3", "cos(x*y)", of_v),
        ]
        spec = model(species, diffusion; bounds=[[0, 1], [0, 1.2]])
        spec["species"][2]["timescale"] = "1 + u^2"
        ode = discretise(Problem(spec); spacing, grid_type)
        @test !isnothing(ode.kernel)
        y = ode.y0 .+ 0.1 .* sin.(eachindex(ode.y0) .^ 2)
        @test rhs!(similar(y), ode, 0.3, y) ≈ general_rates(ode, 0.3, y) rtol = 1e-12
    end
end

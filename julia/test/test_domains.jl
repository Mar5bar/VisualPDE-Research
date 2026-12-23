# Algebraic species and masked domains (docs/decisions/0010).

both(side) = [side, side]
field(ode, name="u") = fields(ode, ode.t0, ode.y0)[name]

@testset "a biharmonic term through an algebraic species converges at second order" begin
    # u_t = -w_xx with w = u_xx, so cos(kx) decays at the rate k^4.
    species = [("u", "0", "cos(2*pi*x)", both(PERIODIC)), ("w", "0", "0", both(PERIODIC))]
    spec = with_algebraic(model(species, [["0", "-1"], ["1", "0"]]; t_end=5e-4), "w")
    exact(t, x) = exp(-(2pi)^4 * t) * cos(2pi * x)
    @test order([max_error(spec, h, exact) for h in (0.1, 0.05, 0.025)]) ≈ 2 atol = 0.1
end

@testset "algebraic species are evaluated in the order they depend on each other" begin
    # a needs b, which is listed after it. b's timescale divides its equation.
    species = [(n, r, "1", both(NEUMANN)) for (n, r) in ("u" => "-a", "a" => "b + 1", "b" => "4*u")]
    spec = with_algebraic(model(species, no_diffusion(3)), "a", "b")
    spec["species"][3]["timescale"] = "2"
    ode = discretise(Problem(spec); spacing=0.25)
    @test all(field(ode, "a") .≈ 3)
    @test rate(ode) ≈ fill(-3, 5)
end

@testset "algebraic species that depend on each other in a cycle are refused" begin
    species = [(n, r, "1", both(NEUMANN)) for (n, r) in ("u" => "-a", "a" => "b", "b" => "a_x")]
    spec = with_algebraic(model(species, no_diffusion(3)), "a", "b")
    @test_throws "cycle: a, b" discretise(Problem(spec))
end

@testset "a mask that cuts a box gives the smaller box" begin
    # Nodes are 0.1 apart. Neumann and Robin conditions act on the last node inside, and Dirichlet
    # values on the first node outside, so each mask gives the box [0, 0.5].
    for (side, diffusion, indicator) in (
        (condition("neumann", "1 + t"), "1 + u", "x < 0.55"),
        (condition("robin", "1 - u"), "1 + u", "0.55 - x"),
        # Coefficients aren't read outside, so only a uniform one matches exactly.
        (condition("dirichlet", "2 + t"), "3", "x < 0.45"),
    )
        species = [("u", "u*u_x", "2 + x", both(side))]
        solution(spec) = solve(discretise(Problem(spec); spacing=0.1); rtol=1e-9).fields["u"]
        whole = solution(masked(model(species, [[diffusion]]), indicator))
        half = solution(model(species, [[diffusion]]; bounds=[[0, 0.5]]))
        @test whole[1:6, :] ≈ half rtol = 1e-7
    end
end

@testset "a Neumann mask one node wide balances the two fluxes" begin
    # A single node is a cell of width h, gaining (g_left + g_right) / h.
    sides = [condition("neumann", "1"), condition("neumann", "2")]
    spec = masked(model([("u", "0", "5", sides)], [["3"]]), "abs(x - 0.5) < 0.05")
    @test rate(discretise(Problem(spec); spacing=0.1)) ≈ [3 * (1 + 2) / 0.1]
end

function disk(side; reaction="0", initial="1", diffusion="1")
    species = [("u", reaction, initial, fill(side, 4))]
    spec = model(species, [[diffusion]]; bounds=[[-1, 1], [-1, 1]], t_end=0.3)
    return masked(spec, "0.64 - x^2 - y^2")
end

@testset "heat in a masked disk converges" begin
    # J_0(kr) decays at the rate k^2 when its first zero is on the boundary.
    spec = disk(DIRICHLET; initial="1 - (x^2 + y^2)/0.64")
    exact = (2.404825557695773 / 0.8)^2
    errors = map((0.1, 0.05, 0.025)) do spacing
        ode = discretise(Problem(spec); spacing)
        u = solve(ode; output_times=[0.2, 0.3], method="BDF").fields["u"]
        abs(log(maximum(u[:, :, 1]) / maximum(u[:, :, 2])) / 0.1 - exact)
    end
    # The staircase puts the boundary within a grid step of the circle.
    @test errors[3] < errors[1] / 2
    @test errors[3] < 0.05 * exact
end

@testset "an insulated masked disk keeps a uniform state" begin
    ode = discretise(Problem(disk(NEUMANN)); spacing=0.1)
    @test all(==(0), rate(ode))
    @test sum(field(ode)) == length(ode.y0)
    @test field(ode)[1, 1] == 0
end

@testset "a mask may use a species that never changes" begin
    species = [
        ("u", "0", "1", both(DIRICHLET)),
        ("w", "0", "H(x - 0.5)", both(condition("dirichlet", "w"))),
    ]
    spec = masked(model(species, [["1", "0"], ["0", "0"]]), "w < 0.4")
    ode = discretise(Problem(spec); spacing=0.1)
    @test field(ode, "u") ≈ [0, 1, 1, 1, 1, 0, 0, 0, 0, 0, 0]
    @test field(ode, "w") ≈ [0, 0, 0, 0, 0, 0.5, 1, 1, 1, 1, 1]
end

@testset "a growing mask starts new nodes from the values outside" begin
    # The boundary passes a node every 0.1. u = 2 outside, and grows at rate 1 inside.
    sides = both(condition("dirichlet", "2"))
    spec = masked(model([("u", "1", "0", sides)], [["0"]]; t_end=1), "x < 0.35 + t")
    ode = discretise(Problem(spec); spacing=0.1)
    solution = solve(ode; dt=0.01, output_times=[0, 0.2])
    @test Dict(solution.options)["method"] == "forwardEuler"
    @test solution.fields["u"][:, 1] ≈ [2, 0, 0, 0, 2, 2, 2, 2, 2, 2, 2]
    u = solution.fields["u"][:, 2]
    @test u[2:4] ≈ fill(0.2, 3)
    @test 2.1 < u[5] < 2.2 && 2 < u[6] < 2.1
    @test u[7:end] ≈ fill(2, 5)
    @test_throws "fixed-step" solve(ode; method="BDF")
    @test_throws "change in time" ODEProblem(ode)
end

@testset "unsupported masks are refused: $message" for (sides, indicator, message) in (
    (both(NEUMANN), "u_x < 2", "not u_x"),
    (both(PERIODIC), "x < 0.5", "periodic"),
    ([DIRICHLET, NEUMANN], "x", "every side"),
    (both(NEUMANN), "-1", "no grid nodes"),
)
    spec = masked(model([("u", "-u", "1", sides)], [["1"]]), indicator)
    @test_throws message discretise(Problem(spec); spacing=0.1)
end

"""The number of entries of the Jacobian that are non-zero outside its sparsity pattern."""
function outside_pattern(spec, spacing)
    ode = discretise(Problem(spec); spacing)
    pattern = jacobian_sparsity(ode)
    at_rest = rate(ode)
    return sum(eachindex(ode.y0)) do j
        moved = copy(ode.y0)
        moved[j] += 1e-3
        count((abs.(rate(ode, moved) .- at_rest) .> 1e-9) .& .!Vector(pattern[:, j]))
    end
end

@testset "the Jacobian's sparsity covers algebraic species and mixed periodicity" begin
    wrapped(side) = [side, side, PERIODIC, PERIODIC]
    species = [
        ("u", "w_y*v + x", "x*y + sin(3*x)", fill(PERIODIC, 4)),
        ("v", "u*w", "1 + x*y^2", wrapped(condition("robin", "u - v"))),
        ("w", "u_x*v", "0", wrapped(condition("neumann", "u"))),
    ]
    diffusion = [["1", "0", "u"], ["0.1*w", "1", "0"], ["1", "v", "0"]]
    spec = with_algebraic(model(species, diffusion; bounds=[[0, 1], [0, 1.2]]), "w")
    @test outside_pattern(spec, 0.2) == 0
end

@testset "the Jacobian's sparsity covers a masked domain" begin
    side = condition("robin", "-u^2")
    spec = disk(side; reaction="u*u_x", initial="1 + x*y", diffusion="1 + u_y^2")
    @test outside_pattern(spec, 0.2) == 0
end

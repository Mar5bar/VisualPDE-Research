# Spectral space and the exponential integrator (docs/decisions/0013).

using VisualPDEResearch: Series, Transform, differentiate!, from_modes!, to_modes!

function solved(spec, spacing, method; space="spectral", tol=1e-10)
    ode = discretise(Problem(spec); spacing, space)
    return solve(ode; method, output_times=[0, spec["time"]["end"]], rtol=tol, atol=tol)
end

final(solution, name) = collect(selectdim(solution.fields[name], ndims(solution.fields[name]), 2))
close_to(a, b; atol) = maximum(abs, a .- b) < atol

@testset "derivatives of modes are exact with $steps steps" for steps in (8, 9)
    x = range(0, 2 * pi, steps + 1)
    cases = (
        (:periodic, 2, x -> sin(2x), x -> 2 * cos(2x)),
        (:even, 1.5, x -> cos(1.5x), x -> -1.5 * sin(1.5x)),
        (:odd, 1.5, x -> sin(1.5x), x -> 1.5 * cos(1.5x)),
    )
    for (symmetry, k, f, df) in cases
        along_x = [f(a) * b for a in x, b in 1:3]
        for (u, axis, slope) in
            ((along_x, 1, df.(x) .* (1:3)'), (permutedims(along_x), 2, (1:3) .* df.(x)'))
            series = Series(size(u), axis, step(x), symmetry == :periodic)
            @test close_to(differentiate!(similar(u), u, series, symmetry, 1), slope; atol=1e-12)
            second = differentiate!(similar(u), u, series, symmetry, 2)
            @test close_to(second, -k^2 .* u; atol=1e-11)
        end
    end
end

@testset "transforms invert" begin
    u = [sin(3.0 * i^2 + j^3) for i in 1:6, j in 1:7]
    for symmetries in ((:periodic, :even), (:odd, :periodic), (:even, :odd))
        transform = Transform(size(u), symmetries)
        modes = to_modes!(zeros(sizeof(transform.modes) ÷ 8), transform, u)
        @test close_to(from_modes!(similar(u), transform, modes), u; atol=1e-14)
    end
end

@testset "the heat equation is exact on a coarse grid with $method" for method in ("RK45", "ETDRK4")
    cases = (
        (PERIODIC, DIRICHLET, "cos", "sin"),
        (NEUMANN, PERIODIC, "cos", "sin"),
        (DIRICHLET, NEUMANN, "sin", "cos"),
    )
    for (along_x, along_y, f, g) in cases
        sides = [along_x, along_x, along_y, along_y]
        species = [("u", "0", "$f(2*pi*x)*$g(2*pi*y)", sides)]
        spec = model(species, [[["0.1", "0.05"]]]; bounds=[[0, 1], [0, 2]], t_end=0.5)
        solution = solved(spec, 0.125, method)
        decay = exp(-4 * pi^2 * 0.15 * 0.5)
        @test close_to(final(solution, "u"), decay .* solution.fields["u"][:, :, 1]; atol=1e-9)
    end
end

@testset "smooth periodic problems are solved to the tolerance" begin
    cases = (
        # Diffusion and advection that vary in space, and a derivative in a coefficient.
        ("exp(-t)*(sin(x) + sin(2*x))", "2 + cos(x)", (t, x) -> exp(-t) * sin(x)),
        ("-u_x + 0.1*u + 0.1*u_xx", "0", (t, x) -> sin(x - t)),
    )
    for (reaction, diffusion, exact) in cases
        species = [("u", reaction, "sin(x)", [PERIODIC, PERIODIC])]
        spec = model(species, [[diffusion]]; bounds=[[0, "2*pi"]], t_end=0.5)
        solution = solved(spec, 0.4, "RK45")
        @test close_to(final(solution, "u"), exact.(0.5, solution.grid.axes[1]); atol=1e-8)
    end
end

@testset "spectral solutions converge faster than any fixed order" begin
    species = [("u", "u - u^3", "0.3*cos(pi*x) + 0.2", [NEUMANN, NEUMANN])]
    problem = Problem(model(species, [["0.01"]]; t_end=2))
    options = (; space="spectral", method="ETDRK4", rtol=1e-11, atol=1e-11)
    @test only(convergence_test(problem; spacings=[1 / 4, 1 / 8, 1 / 16], options...).orders["u"]) >
          6
    # Interpolating linearly between grids that don't nest would hide the accuracy.
    species = [("u", "0", "cos(3*pi*x)*cos(3*pi*y/1.05)", fill(NEUMANN, 4))]
    problem = Problem(model(species, [["0.01"]]; bounds=[[0, 1], [0, 1.05]]))
    options = (; space="spectral", method="ETDRK4")
    result = convergence_test(problem; spacings=[0.1, 0.05, 0.025], options...)
    @test maximum(result.differences["u"]) < 1e-7
    sides = [DIRICHLET, DIRICHLET, PERIODIC, PERIODIC]
    species = [("u", "0", "sin(3*pi*x/1.05)*sin(4*pi*y/1.05)", sides)]
    problem = Problem(model(species, [["0.01"]]; bounds=[[0, 1.05], [0, 1.05]]))
    result = convergence_test(problem; spacings=[0.1, 0.05, 0.025], options...)
    @test maximum(result.differences["u"]) < 1e-7
end

@testset "ETDRK4 agrees with RK45 on finite differences" begin
    ends = (
        PERIODIC,
        NEUMANN,
        DIRICHLET,
        condition("neumann", "0.5"),
        condition("dirichlet", "1 + 0.1*t"),
    )
    for sides in ends
        species = [
            ("u", "0.1 - u + u^2*v", "1 + 0.1*cos(2*pi*x)", [sides, sides]),
            ("v", "0.9 - u^2*v", "0.9", [NEUMANN, NEUMANN]),
        ]
        spec = model(species, [["0.05", "0"], ["0", "0.5"]]; t_end=0.5)
        ours = solved(spec, 0.05, "ETDRK4"; space="finiteDifference", tol=1e-8)
        theirs = solved(spec, 0.05, "RK45"; space="finiteDifference")
        @test all(u -> close_to(ours.fields[u], theirs.fields[u]; atol=1e-6), ("u", "v"))
    end
end

@testset "ETDRK4 treats cross-diffusion exactly in $space space" for space in (
    "finiteDifference",
    "spectral",
)
    # The second matrix's eigenvalues are complex.
    for matrix in ([["1", "0.5"], ["0.2", "0.4"]], [["1", "-2"], ["2", "1"]])
        sides = [NEUMANN, NEUMANN]
        species = [("u", "-u*v", "1 + cos(pi*x)", sides), ("v", "u - v", "cos(2*pi*x)", sides)]
        ours, theirs = map(("ETDRK4", "RK45")) do method
            solved(model(species, matrix), 0.05, method; space, tol=1e-9)
        end
        @test close_to(ours.fields["v"], theirs.fields["v"]; atol=1e-7)
    end
end

@testset "ETDRK4 couples only the species that cross-diffuse" begin
    species = [
        ("u", "0", "cos(pi*x)", [NEUMANN, NEUMANN]),
        ("v", "0", "1 + cos(pi*x)", [NEUMANN, NEUMANN]),
        ("w", "0", "sin(2*pi*x)", [PERIODIC, PERIODIC]),
        ("s", "-s", "1", [NEUMANN, NEUMANN]),
    ]
    diffusion = [["1", "0.5", "0", "0"], ["0.2", "1", "0", "0"], ["0", "0", "1", "0"], fill("0", 4)]
    spec = model(species, diffusion)
    spec["species"][4]["timescale"] = "1 + x" # which doesn't matter without diffusion
    ours, theirs = (solved(spec, 1 / 8, method; tol=1e-9) for method in ("ETDRK4", "RK45"))
    @test all(u -> close_to(ours.fields[u], theirs.fields[u]; atol=1e-7), keys(ours.fields))
end

@testset "ETDRK4 takes far fewer steps when diffusion is stiff" begin
    spec = model([("u", "u - u^3", "0.1*cos(pi*x)", [NEUMANN, NEUMANN])], [["1"]]; t_end=2)
    ode = discretise(Problem(spec); spacing=0.02)
    ours, theirs = map(("ETDRK4", "RK45")) do method
        calls = Ref(0)
        solve(ode; method, output_times=[2], progress=_ -> calls[] += 1)
        calls[]
    end
    @test ours < theirs / 50
end

@testset "ETDRK4 meets uneven output times, and reports a blow-up" begin
    growth(reaction) = model([("u", reaction, "1", [PERIODIC, PERIODIC])], [["1"]]; t_end=3)
    times = [0, 0.1, 0.35, 2.9, 3]
    ode = discretise(Problem(growth("u")); spacing=0.25, space="spectral")
    solution = solve(ode; method="ETDRK4", output_times=times, rtol=1e-9, atol=1e-9)
    @test solution.fields["u"][1, :] ≈ exp.(times) rtol = 1e-6
    options = Dict(solution.options)
    @test options["space"] == "spectral" && options["rtol"] == 1e-9
    @test_throws "tolerance" solve(ode; method="ETDRK4", rtol=0, atol=0)
    ode = discretise(Problem(growth("u^2")); spacing=0.25)
    @test_throws "ETDRK4 failed at t = " solve(ode; method="ETDRK4", t_end=2)
end

@testset "ETDRK4 can start from a steady state" begin
    for space in ("finiteDifference", "spectral"),
        (reaction, initial, last_value) in (("0", "1", 1), ("t", "0", 0.125))

        species = [("u", reaction, initial, [NEUMANN, NEUMANN])]
        solution = solved(model(species, [["1"]]; t_end=0.5), 0.25, "ETDRK4"; space)
        @test final(solution, "u") ≈ fill(last_value, 5) rtol = 1e-9
    end
end

@testset "ETDRK4 keeps exact zeros" begin
    # Rounding would switch the reaction on where v is 0, and make the root of -1e-17.
    species = [
        ("u", "ind(v > 0) - u", "0", [NEUMANN, NEUMANN]),
        ("v", "-v^1.5", "H(x - 0.5)", [NEUMANN, NEUMANN]),
    ]
    spec = model(species, [["0.01", "0"], ["0", "0"]]; t_end=0.5)
    ours, theirs = map(("ETDRK4", "RK45")) do method
        solved(spec, 1 / 16, method; space="finiteDifference", tol=1e-8)
    end
    @test close_to(ours.fields["u"], theirs.fields["u"]; atol=1e-6)
    @test all(==(0), final(ours, "v")[1:8])
end

@testset "total mass is conserved when the reactions cancel" begin
    species = [
        ("u", "-u^2*v + 0.1*v", "1 + 0.5*cos(pi*x)", [NEUMANN, NEUMANN]),
        ("v", "u^2*v - 0.1*v", "1 + 0.3*cos(2*pi*x)", [NEUMANN, NEUMANN]),
    ]
    problem = Problem(model(species, [["0.01", "0"], ["0", "1"]]; t_end=5))
    quantities = Dict("mass" => Dict("expression" => "u + v", "reduce" => "integral"))
    for space in ("finiteDifference", "spectral")
        ode = discretise(problem; spacing=0.05, space)
        mass = solve(ode; method="ETDRK4", quantities).quantities["mass"]
        @test all(m -> isapprox(m, 2; rtol=1e-13), mass)
    end
end

@testset "varying diffusion damps the finest mode" begin
    for sides in (NEUMANN, PERIODIC)
        species = [("u", "0", "cos(16*pi*x)", [sides, sides])]
        spec = model(species, [["0.1*(1 + 0.5*cos(2*pi*x))"]]; t_end=0.5)
        @test maximum(abs, final(solved(spec, 1 / 16, "RK45"), "u")) < 1e-3
    end
end

@testset "problems that don't suit are refused with the reason" begin
    single(sides; reaction="0", diffusion="1") = model([("u", reaction, "1", sides)], [[diffusion]])
    pair(u_sides, v_sides; u_diffusion="1", kwargs...) = model(
        [("u", "0", "1", u_sides), ("v", "0", "1", v_sides)],
        [[u_diffusion, "1"], ["0", "1"]];
        kwargs...,
    )
    periodic = [PERIODIC, PERIODIC]
    mixed = single([DIRICHLET, NEUMANN])
    robin = single(fill(condition("robin", "u"), 2))
    square = [[0, 1], [0, 1]]
    algebraic = with_algebraic(pair(periodic, periodic; u_diffusion="0"), "u")
    cases = [
        ("spectral", mixed, "left and right"),
        ("spectral", single(fill(condition("dirichlet", "1"), 2)), "both zero"),
        ("spectral", robin, "no-flux"),
        ("spectral", single(periodic; reaction="u_xb"), "one-sided"),
        ("spectral", single(periodic; reaction="(u^2)_x"), "those of expressions"),
        ("spectral", single(periodic; reaction="u[0, 0]"), "elsewhere"),
        ("spectral", masked(single(periodic), "x - 0.5"), "masked"),
        ("finiteDifference", masked(single(periodic), "x - 0.5"), "masked"),
        ("finiteDifference", mixed, "same type"),
        ("finiteDifference", robin, "same type"),
        ("finiteDifference", single(periodic; diffusion="u"), "that of u"),
        ("finiteDifference", algebraic, "algebraic species u"),
        (
            "finiteDifference",
            pair(fill(PERIODIC, 4), fill(NEUMANN, 4); bounds=square),
            "cross-diffusion",
        ),
        ("finiteDifference", pair(periodic, periodic), "diagonalisable"),
    ]
    for (space, spec, reason) in cases
        refused = try
            solve(discretise(Problem(spec); spacing=0.1, space); method="ETDRK4")
        catch error
            error
        end
        @test refused isa UnsupportedError && occursin(reason, sprint(showerror, refused))
    end
    plain = Problem(single(periodic))
    @test_throws "vertex-centred" discretise(plain; grid_type="web", space="spectral")
    @test_throws "The space must be" discretise(plain; space="chebyshev")
    @test_throws "too slow" solve(discretise(plain; space="spectral"); method="BDF")
end

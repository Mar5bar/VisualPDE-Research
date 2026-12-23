# The extensions that a spec may list in `features` (docs/decisions/0011).

using Base64: base64encode

function single(reaction, initial; side=NEUMANN, diffusion="0", kwargs...)
    n = 2 * length(get(kwargs, :bounds, [1]))
    return model([("u", reaction, initial, fill(side, n))], [[diffusion]]; kwargs...)
end
in_2d(initial) = single("0", initial; bounds=[[0, 2], [0, 1]])
ode_of(spec, spacing; kwargs...) = discretise(Problem(spec); spacing, kwargs...)
initial(spec, spacing, name="u") = field(ode_of(spec, spacing), name)

@testset "random fields are the seeded Mersenne Twister with x fastest" begin
    spec = in_2d("RAND")
    spec["discretisation"] = Dict("spacing" => 0.5)
    spec["random"] = Dict("seed" => 7)
    # numpy.random.RandomState(7).random_sample(15), and MATLAB's RandStream("mt19937ar", Seed=7).
    expected = [0.07630828937395717, 0.7799187922401146, 0.4384092314408935, 0.7234651778309412]
    values = initial(spec, 0.5)
    @test size(values) == (5, 3)
    @test values[1:4] == expected
    @test values[1, 2] == 0.5384958704104337
end

@testset "refining the grid keeps the random initial condition" begin
    spec = single("0", "RANDN")
    spec["discretisation"] = Dict("spacing" => 0.1)
    coarse, fine = initial(spec, 0.1), initial(spec, 0.05)
    @test fine[1:2:end] ≈ coarse
    @test fine[2:2:end] ≈ (coarse[2:end] .+ coarse[1:(end-1)]) ./ 2
end

@testset "random names mean one field each, and the numbered ones are independent" begin
    sides = [NEUMANN, NEUMANN]
    species = [("u", "0", "RANDN - RANDN_1", sides), ("v", "0", "RANDN_2", sides)]
    spec = model(species, no_diffusion(2))
    @test all(==(0), initial(spec, 0.001))
    v, w = initial(spec, 0.001, "v"), initial(single("0", "RANDN"), 0.001)
    mean(a) = sum(a) / length(a)
    @test abs(mean(v)) < 0.15
    @test abs(mean(v .^ 2) - 1) < 0.2
    @test abs(mean(v[1:10:end] .* w[1:10:end])) < 0.35
end

@testset "random fields outside initial conditions are refused" begin
    @test_throws "WhiteNoise" ode_of(single("RAND", "0"), 0.1)
end

function png(pixels; kwargs...)
    out = IOBuffer()
    PNGFiles.save(out, [PNGFiles.RGBA{PNGFiles.N0f8}((p ./ 255)...) for p in pixels]; kwargs...)
    return "data:image/png;base64," * base64encode(take!(out))
end

@testset "images are sampled at the nearest pixel with the first row at the top" begin
    red, green = (255, 0, 0, 255), (0, 255, 0, 255)
    blue, grey = (0, 0, 255, 0), (51, 51, 51, 255)
    spec = in_2d("I_S")
    # A file's gamma doesn't change its values.
    for gamma in (nothing, 0.3)
        spec["images"] = Dict("I_S" => png([red green; blue grey]; file_gamma=gamma))
        spec["species"][1]["initialCondition"] = "I_S"
        mean = initial(spec, 0.5)
        @test mean[[1, end], 1] ≈ [1 / 3, 0.2]
        @test mean[[1, end], end] ≈ [1 / 3, 1 / 3]
        spec["species"][1]["initialCondition"] = "I_SR + 2*I_SG + 4*I_SB + 8*I_SA"
        @test initial(spec, 0.5)[[1, end], end] ≈ [9, 10]
        @test initial(spec, 0.5)[[1, end], 1] ≈ [4, 0.2 * 7 + 8]
        # Points off the image take its edge.
        spec["species"][1]["initialCondition"] = "I_SR(x - 10, y + 10)"
        @test all(==(1), initial(spec, 0.5))
    end
end

@testset "missing images and malformed points are refused" begin
    @test_throws "I_T" ode_of(single("I_T", "0"), 0.1)
    @test_throws "2 coordinates" ode_of(in_2d("I_S(x)"), 0.5)
    for text in ("u[x]", "u[x, y, x]", "u[u[x, y], y]")
        @test_throws ArgumentError ode_of(single(text, "0"), 0.1)
    end
end

@testset "the integral of a quadratic is the trapezium rule" begin
    # On the web grid it is the midpoint rule. A periodic axis counts its end node once.
    @test rate(ode_of(single("Int(u^2)", "x"), 0.1)) ≈ fill((1 + 0.01 / 2) / 3, 11)
    web = ode_of(single("Int(u^2)", "x"), 0.1; grid_type="web")
    @test rate(web) ≈ fill((1 - 0.01 / 4) / 3, 10)
    periodic = ode_of(single("Int(u)", "2"; side=PERIODIC), 0.1; grid_type="web")
    @test rate(periodic) ≈ fill(2, 10)
end

@testset "nonlocal logistic growth matches its exact solution with $method" for method in
                                                                                ("RK45", "BDF")
    spec = single("u*(1 - Int(u)/L_x)", "0.1"; diffusion="1", t_end=2)
    solution = solve(ode_of(spec, 0.05); method, rtol=1e-8, atol=1e-10)
    @test solution.fields["u"][:, end] ≈ fill(1 / (1 + 9exp(-2)), 21) rtol = 1e-6
end

@testset "integrals cover only the inside of a mask" begin
    for integrand in ("1", "exterior + interior")
        # Four unknowns, as x = 0 is a Dirichlet node with half a cell.
        spec = masked(single("Int($integrand)", "1"; side=DIRICHLET), "x < 0.45")
        @test rate(ode_of(spec, 0.1)) ≈ fill(0.45, 4)
    end
end

@testset "integrals in initial conditions are refused" begin
    @test_throws "initial condition" ode_of(single("0", "Int(x)"), 0.1)
end

@testset "values elsewhere wrap on periodic axes and stop at other ends" begin
    for (grid_type, offset, edge) in (("vertex", 0, 1), ("web", 0.025, 0.95))
        wave = single("u[x + 2*dx, y] - u[x - 0.25, y]", "sin(2*pi*x)"; side=PERIODIC)
        x = (0:19) .* 0.05 .+ offset
        expected = sinpi.(2 .* (x .+ 0.1)) .- sinpi.(2 .* (x .- 0.25))
        @test rate(ode_of(wave, 0.05; grid_type)) ≈ expected atol = 1e-12
        @test all(rate(ode_of(single("u[x + 5, y]", "x"), 0.1; grid_type)) .≈ edge)
    end
end

@testset "values elsewhere are interpolated" begin
    @test rate(ode_of(single("u[x/2, y]", "3*x"), 0.1)) ≈ 1.5 .* (0:0.1:1)
    spec = single("u[x/2, y/4]", "3*x*y"; bounds=[[0, 2], [0, 1]])
    @test rate(ode_of(spec, 0.5)) ≈ vec([3 * x * y / 8 for x in 0:0.5:2, y in 0:0.5:1])
end

@testset "undefined points and coordinates give undefined values" begin
    for side in (NEUMANN, PERIODIC)
        @test all(isnan, rate(ode_of(single("u[sqrt(u - 2), y]", "0"; side), 0.1)))
    end
    spec = in_2d("I_S(sqrt(x - 0.4), y)")
    spec["images"] = Dict("I_S" => png(fill((255, 255, 255, 255), 1, 1)))
    values = initial(spec, 0.5)
    @test all(isnan, values[1, :])
    @test all(==(1), values[2:end, :])
end

@testset "white noise has the variance of an Ornstein-Uhlenbeck process" begin
    # The mean over the domain obeys dm = -m dt + dW, as the noise has unit intensity.
    ode = ode_of(single("-u + WhiteNoise", "0"; side=PERIODIC, t_end=2000), 0.25)
    solution = solve(ode; dt=0.02, output_times=10:2:1998)
    @test Dict(solution.options)["method"] == "forwardEuler"
    means = vec(sum(solution.fields["u"][1:(end-1), :]; dims=1)) ./ 4
    centre = sum(means) / length(means)
    @test sum(abs2, means .- centre) / length(means) ≈ 0.5 rtol = 0.2
    again = solve(ode; dt=0.02, output_times=[0, 10])
    @test again.fields["u"][:, end] == solution.fields["u"][:, 1]
end

@testset "white noise needs forward Euler" begin
    ode = ode_of(single("WhiteNoise", "0"), 0.1)
    @test_throws "forwardEuler" solve(ode; method="RK45")
    @test_throws "White noise" ODEProblem(ode)
    spec = with_algebraic(
        model([(n, "WhiteNoise", "0", [NEUMANN, NEUMANN]) for n in ("u", "a")], no_diffusion(2)),
        "a",
    )
    @test_throws "Algebraic species" ode_of(spec, 0.1)
end

saved_state(points; values...) = Dict(
    "points" => points,
    "values" =>
        Dict(string(name) => base64encode(htol.(Float32.(vec(v)))) for (name, v) in values),
)

@testset "a saved state is interpolated between the centres of its cells" begin
    spec = in_2d("7")
    f(x, y) = x + 10 * y
    centres = f.(0.125:0.25:1.875, (0.125:0.25:0.875)')
    spec["initialState"] = saved_state([8, 4]; u=centres)
    spec["features"] = ["initialStateFile"]
    @test field(ode_of(spec, 0.25; grid_type="web"), "u") ≈ centres
    @test initial(spec, 0.5) ≈ f.([0.125, 0.5, 1, 1.5, 1.875], [0.125 0.5 0.875])
    delete!(spec, "initialState")
    @test_throws "doesn't include the initial state" initial(spec, 0.5)
end

@testset "species left out of a saved state keep their initial conditions" begin
    spec = model([(u, "0", "8", [NEUMANN, NEUMANN]) for u in ("u", "v")], no_diffusion(2))
    spec["initialState"] = saved_state([2]; u=[1, 3])
    ode = ode_of(spec, 0.25)
    @test fields(ode, 0, ode.y0) == Dict("u" => [1, 1, 2, 3, 3], "v" => fill(8, 5))
    spec["initialState"]["points"] = [3]
    @test_throws "initial state of u" ode_of(spec, 0.25)
end

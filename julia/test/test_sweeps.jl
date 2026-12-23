# Quantities and parameter sweeps (docs/decisions/0012).

const PEAK = Dict("peak" => Dict("expression" => "T", "reduce" => "max"))

function measured(spec, expression, reduce; spacing=0.1, kwargs...)
    ode = discretise(Problem(spec); spacing, kwargs...)
    return quantity(ode, expression, reduce)(ode.t0, ode.y0)
end

"""The heat equation with diffusivity k and m half waves, which decay like exp(-k (m pi)^2 t)."""
waves() = model(
    [("T", "0", "cos(m*pi*x)", [NEUMANN, NEUMANN])],
    [["k"]];
    parameters=Dict("k" => "1", "m" => "1"),
)

quietly(f, args...; kwargs...) = redirect_stdout(() -> f(args...; kwargs...), devnull)

function swept(spec, samples, options=Dict(); quantities=PEAK, workers=1)
    directory = mktempdir()
    write_sweep(directory, spec, samples, quantities, options)
    quietly(run_sweep, directory; workers)
    return directory
end

@testset "quantities reduce an expression over the domain" begin
    spec = model([("u", "0", "x", [NEUMANN, NEUMANN])], [["1"]]; bounds=[[0, 2]])
    @test measured(spec, "3*u", "integral") ≈ 6
    @test measured(spec, "3*u", "mean") ≈ 3
    @test measured(spec, "u*(2 - u)", "max") ≈ 1
    @test measured(spec, "u_x", "min") ≈ 0 atol = 1e-12 # at the insulated ends
    @test measured(spec, "u/Int(u)", "integral") ≈ 1
    @test measured(spec, "2", "mean") ≈ 2
    # A derivative of an expression, and a value elsewhere, which follows the state.
    @test measured(spec, "(u)_xx", "max") ≈ 2 / 0.1 # from the corner at the insulated end
    ode = ode_of(spec, 0.1)
    halfway = quantity(ode, "u[x/2, y]", "max")
    @test halfway(0, ode.y0) ≈ 1
    @test halfway(0, 3 .* ode.y0) ≈ 3
end

@testset "quantities count a periodic end once, and only the inside of a mask" begin
    spec = model([("u", "0", "1 + sin(2*pi*x)", [PERIODIC, PERIODIC])], [["1"]])
    for grid_type in ("vertex", "web")
        @test measured(spec, "u", "mean"; grid_type) ≈ 1
        @test measured(spec, "u", "std"; grid_type) ≈ sqrt(0.5)
    end
    fixed = condition("dirichlet", "9")
    spec = model([("u", "0", "x", [fixed, fixed])], [["1"]])
    @test measured(masked(spec, "x < 0.45"), "x", "max") ≈ 0.4
    ode = ode_of(masked(spec, "0.5 - t"), 0.1)
    for reduce in ("max", "mean", "std", "integral")
        @test isnan(quantity(ode, "u", reduce)(1.0, ode.y0))
    end
end

@testset "mistakes in quantities are reported" begin
    spec = model([("u", "0", "RAND", [NEUMANN, NEUMANN])], [["1"]])
    for (expression, reduce) in
        (("mystery", "mean"), ("u", "median"), ("WhiteNoise", "mean"), ("RAND", "mean"))
        @test_throws Exception measured(spec, expression, reduce)
    end
    step = Dict("step" => Dict("expression" => "dt", "reduce" => "max"))
    ode = ode_of(spec, 0.5)
    @test_throws "fixed-step" solve(ode; quantities=step)
    @test all(
        ==(0.05),
        solve(ode; method="forwardEuler", dt=0.05, quantities=step).quantities["step"],
    )
end

@testset "a run measures quantities at every output time" begin
    options = Dict("spacing" => 0.05, "quantities" => PEAK, "fields" => "final")
    path = joinpath(solve_directory(heat(), options), "result.h5")
    t, quantities = read_quantities(path)
    direct = solve(ode_of(heat(), 0.05))
    @test t == direct.t && read_result(path)[1].t == [t[end]]
    @test quantities["peak"] ≈ vec(maximum(direct.fields["T"]; dims=1))
end

@testset "a sweep solves every combination with $workers workers" for workers in (1, 3)
    samples = grid_samples("k" => [0.5, 1], "m" => 1:3)
    directory = swept(waves(), samples, Dict("spacing" => 0.02); workers)
    sweep = read_sweep(directory)
    @test sweep.parameters == ["k", "m"] && sweep.design["shape"] == [2, 3]
    @test sweep.samples == [0.5 1; 0.5 2; 0.5 3; 1 1; 1 2; 1 3]
    k, m = sweep.samples[:, 1], sweep.samples[:, 2]
    @test sweep.quantities["peak"] ≈ (@. exp(-k * (m * pi)^2 * sweep.t)) atol = 2e-2
    @test isempty(sweep.errors)
    @test VisualPDEResearch.read_status(directory) == Dict("state" => "done", "failed" => 0)
    last_line = last(readlines(joinpath(directory, "progress.jsonl")))
    @test occursin("\"done\":6", last_line) && occursin("\"fraction\":1.0", last_line)
    @test occursin("Solved from", read(joinpath(directory, "runs", "0006", "log.txt"), String))
end

@testset "a failed run leaves a gap, and running again solves only what is missing" begin
    spec = waves()
    spec["species"][1]["reaction"] = "ind(k < 0)*sqrt(k)" # NaN for negative k
    options = Dict("spacing" => 0.1, "method" => "forwardEuler", "dt" => 1e-3)
    directory = swept(spec, grid_samples("k" => [-1, 1]), options)
    sweep = read_sweep(directory)
    @test occursin("blew up", only(sweep.errors)[2]) && haskey(sweep.errors, 1)
    @test all(isnan, sweep.quantities["peak"][1, :]) &&
          all(isfinite, sweep.quantities["peak"][2, :])

    kept = joinpath(directory, "runs", "0002", "result.h5")
    before = stat(kept).inode
    write_sweep(directory, spec, grid_samples("k" => [0.5, 1]), PEAK, options)
    quietly(run_sweep, directory)
    @test isempty(read_sweep(directory).errors)
    @test stat(kept).inode == before
end

@testset "a sweep fails if every run does" begin
    directory = mktempdir()
    write_sweep(directory, heat(), grid_samples("random.seed" => 1:2), PEAK, Dict("method" => "?"))
    @test_throws "Every run failed" quietly(run_sweep, directory)
    @test VisualPDEResearch.read_status(directory)["state"] == "failed"
end

@testset "random seeds can be swept, and other values kept" begin
    spec = waves()
    spec["species"][1]["initialCondition"] = "RAND"
    options = Dict("spacing" => 0.1, "parameters" => Dict("k" => 0))
    peaks = read_sweep(swept(spec, grid_samples("random.seed" => [1, 2, 1]), options))
    first_time = measure(peaks, "peak", 1)
    @test first_time[1] == first_time[3] != first_time[2]
    @test measure(peaks, "peak") == first_time # as k is 0
end

@testset "invalid sweeps are refused before anything is written" begin
    for (samples, quantities) in (
        (grid_samples("mystery" => [1]), PEAK),
        (grid_samples("k" => [NaN]), PEAK),
        (grid_samples("k" => []), PEAK),
        (grid_samples(), PEAK),
        (grid_samples("random.seed" => [1.5]), PEAK),
        (grid_samples("k" => [1]), Dict()),
        (grid_samples("k" => [1]), Dict("t" => PEAK["peak"])),
        (grid_samples("k" => [1]), Dict("peak" => Dict("expression" => "T"))),
    )
        directory = joinpath(mktempdir(), "sweep")
        @test_throws ArgumentError write_sweep(directory, waves(), samples, quantities)
        @test !ispath(directory)
    end
end

@testset "measures reduce a quantity over time" begin
    t, q = [0.0 1 3; 0 1 3], [0.0 2 1; NaN NaN NaN]
    sweep = Sweep(["a"], zeros(2, 1), Dict("type" => "list"), t, Dict("q" => q), Dict(2 => "?"))
    for (when, value) in (("end", 1), ("mean", 4 / 3), ("max", 2), ("min", 0), (2, 2))
        @test measure(sweep, "q", when)[1] ≈ value
        @test isnan(measure(sweep, "q", when)[2])
    end
    @test_throws "up to 3" measure(sweep, "q", 4)
    @test_throws "when must be" measure(sweep, "q", "median")
end

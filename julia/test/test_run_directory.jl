using VisualPDEResearch: read_options, write_json

function solve_directory(spec, options)
    directory = mktempdir()
    write_json(joinpath(directory, "spec.json"), spec)
    write_json(joinpath(directory, "run.json"), options)
    redirect_stdout(() -> VisualPDEResearch.run(directory), devnull)
    return directory
end

@testset "a run writes the solution, status and progress" begin
    options = Dict("spacing" => 0.1, "tEnd" => 0.05, "outputTimes" => [], "rtol" => nothing)
    directory = solve_directory(heat(), options)
    @test read(joinpath(directory, "status.json"), String) == "{\"state\":\"done\"}"
    @test occursin("\"fraction\":1.0", last(readlines(joinpath(directory, "progress.jsonl"))))
    solution, attributes = read_result(joinpath(directory, "result.h5"))
    direct = solve(discretise(Problem(heat()); spacing=0.1); t_end=0.05)
    @test solution.fields["T"] ≈ direct.fields["T"]
    @test solution.t == direct.t && Dict(solution.options)["method"] == "RK45"
    @test attributes["backend"] == "julia" && attributes["specVersion"] == "0.1.3"
end

@testset "options change parameters and can keep only the final state" begin
    spec = model([("u", "a", "0", [NEUMANN, NEUMANN])], [["0"]]; parameters=Dict("a" => "1"))
    directory = solve_directory(spec, Dict("parameters" => Dict("a" => 3), "fields" => "final"))
    solution, _ = read_result(joinpath(directory, "result.h5"))
    @test solution.t == [0.1] && all(≈(0.3), solution.fields["u"])
end

@testset "a failed run records the error" begin
    directory = mktempdir()
    write_json(joinpath(directory, "spec.json"), heat(; t_end=nothing))
    @test_throws ArgumentError redirect_stdout(() -> VisualPDEResearch.run(directory), devnull)
    status = read(joinpath(directory, "status.json"), String)
    @test occursin("failed", status) && occursin("t_end", status)
    @test !isfile(joinpath(directory, "result.h5"))
end

@testset "unknown options are refused" begin
    path = joinpath(mktempdir(), "run.json")
    write_json(path, Dict("mystery" => 1))
    @test_throws "mystery" read_options(path)
end

@testset "options choose the space and method" begin
    options = Dict("spacing" => 0.1, "space" => "spectral", "method" => "ETDRK4")
    solution, _ = read_result(joinpath(solve_directory(heat(), options), "result.h5"))
    @test Dict(solution.options)["space"] == "spectral"
    exact = exp(-0.4 * pi^2) .* cos.(2 * pi * solution.grid.axes[1])
    @test solution.fields["T"][:, end] ≈ exact rtol = 1e-6
end

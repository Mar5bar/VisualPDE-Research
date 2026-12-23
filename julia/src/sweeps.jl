# Solving a problem for many parameter values (docs/decisions/0012-parameter-sweeps.md).

const SEED = "random.seed" # swept like a parameter
const SWEEP_KEYS = ("design", "parameters", "quantities", "samples")

"""
The results of a parameter sweep, from [`read_sweep`](@ref).

# Fields
- `parameters`: the names of the parameters that were varied. `"random.seed"` is the random seed.
- `samples`: their values, `[run, parameter]`.
- `design`: how the samples were chosen.
- `t`: the output times, `[run, time]`.
- `quantities`: each quantity by name, `[run, time]`. NaN for runs that failed.
- `errors`: what went wrong in each run that failed, by its row in `samples`.
"""
struct Sweep
    parameters::Vector{String}
    samples::Matrix{Float64}
    design::Dict{String,Any}
    t::Matrix{Float64}
    quantities::Dict{String,Matrix{Float64}}
    errors::Dict{Int,String}
end

"""
    measure(sweep, quantity, when="end")

Reduce a quantity to one number per run: its value at the `"end"`, its `"mean"`, `"max"` or `"min"`
over time, or its value at the output time with the index `when`. NaN for runs that failed.
"""
function measure(sweep::Sweep, quantity, when="end")
    values, t = sweep.quantities[quantity], sweep.t
    last_time = size(values, 2)
    if when == "mean"
        last_time == 1 && return values[:, 1]
        areas = diff(t; dims=2) .* (values[:, 1:(end-1)] .+ values[:, 2:end]) ./ 2
        return vec(sum(areas; dims=2)) ./ (t[:, end] .- t[:, 1])
    end
    when == "max" && return vec(maximum(values; dims=2))
    when == "min" && return vec(minimum(values; dims=2))
    index = when == "end" ? last_time : when
    if !(index isa Integer && 1 <= index <= last_time)
        allowed = "\"end\", \"mean\", \"max\", \"min\" or an index up to $last_time"
        throw(ArgumentError("when must be $allowed, not $(repr(when))"))
    end
    return values[:, index]
end

"""
    grid_samples("a" => [0.1, 0.2], "b" => 1:3)

Choose every combination of some parameters' values, for [`write_sweep`](@ref). The last parameter
varies fastest.
"""
function grid_samples(values::Pair...)
    columns = [Float64.(collect(column)) for (_, column) in values]
    # The first of a product varies fastest.
    rows = [collect(reverse(row)) for row in vec(collect(Iterators.product(reverse(columns)...)))]
    return Dict{String,Any}(
        "parameters" => [String(name) for (name, _) in values],
        "samples" => rows,
        "design" => Dict{String,Any}("type" => "grid", "shape" => length.(columns)),
    )
end

"""
    write_sweep(directory, spec, samples, quantities, options=Dict())

Write the files that define a sweep, for [`run_sweep`](@ref) or another backend to solve.

# Arguments
- `directory`: the sweep's directory, which is made if need be.
- `samples`: the output of [`grid_samples`](@ref), or a `Dict` with the same keys.
- `quantities`: what to compute from each solution, as
  `Dict(name => Dict("expression" => ..., "reduce" => ...))`, where `reduce` is one that
  [`quantity`](@ref) accepts.
- `options`: the numerical choices for every run, as in `run.json`
  (docs/decisions/0005-run-directory.md).

Throws an `ArgumentError` if the samples or quantities don't suit the problem.
"""
function write_sweep(directory, spec, samples, quantities, options=Dict{String,Any}())
    check_spec(spec)
    definition = merge(samples, Dict("quantities" => quantities))
    check_sweep(definition, spec)
    mkpath(directory)
    write_json(joinpath(directory, "sweep.json"), definition)
    write_json(joinpath(directory, "run.json"), options)
    write_json(joinpath(directory, "spec.json"), spec)
    return nothing
end

"""
    run_sweep(directory; workers=Threads.nthreads())

Solve every run of a sweep, skipping those already done, and collect their quantities.

Reads `spec.json`, `run.json` and `sweep.json`, and writes a run directory per sample in `runs`,
`status.json`, `progress.jsonl` and `quantities.h5`, as docs/decisions/0012-parameter-sweeps.md
describes. A run that fails doesn't stop the others, but it is an error if every run does.

`workers` runs are solved at once, each on a thread of its own, so start Julia with `--threads`.
"""
function run_sweep(directory; workers=Threads.nthreads())
    for stale in ("progress.jsonl", "quantities.h5")
        rm(joinpath(directory, stale); force=true)
    end
    failed = with_status(() -> solve_all(directory, workers), directory)
    write_json(joinpath(directory, "status.json"), Dict("state" => "done", "failed" => failed))
    return nothing
end

"""
    read_sweep(directory)

Read the results of a sweep solved by any backend, as a [`Sweep`](@ref).
"""
function read_sweep(directory)
    definition = read_json(joinpath(directory, "sweep.json"))
    # Column-major readers see [time, run].
    t, quantities = h5open(joinpath(directory, "quantities.h5")) do f
        table(data) = permutedims(read(data))
        table(f["t"]), Dict(name => table(f["quantities"][name]) for name in keys(f["quantities"]))
    end
    errors = Dict{Int,String}()
    for i in eachindex(definition["samples"])
        status = read_status(run_folder(directory, i))
        if get(status, "state", nothing) != "done"
            errors[i] = get(status, "error", "The run didn't finish")
        end
    end
    samples = permutedims(reduce(hcat, [Float64.(row) for row in definition["samples"]]))
    return Sweep(definition["parameters"], samples, definition["design"], t, quantities, errors)
end

run_folder(directory, i) = joinpath(directory, "runs", lpad(i, 4, '0'))

function read_status(folder)
    path = joinpath(folder, "status.json")
    return isfile(path) ? read_json(path) : Dict{String,Any}()
end

is_done(folder) = get(read_status(folder), "state", nothing) == "done"

function check_sweep(definition, spec)
    fail(message) = throw(ArgumentError(message))
    if !issetequal(keys(definition), SWEEP_KEYS)
        given = join(sort!(collect(keys(definition))), ", ")
        fail("A sweep has $(join(SWEEP_KEYS, ", ")), not $given")
    end
    parameters, samples = definition["parameters"], definition["samples"]
    listed = join(parameters, ", ")
    known = [collect(keys(get(spec, "parameters", Dict()))); SEED]
    if !issubset(parameters, known)
        fail("The model has no parameters $(join(setdiff(parameters, known), ", "))")
    elseif isempty(parameters) || !allunique(parameters)
        fail("A sweep needs one or more different parameters, not $listed")
    elseif isempty(samples) || any(row -> length(row) != length(parameters), samples)
        fail("Each sample needs a value for each of $listed")
    elseif !all(row -> all(v -> v isa Real && isfinite(v), row), samples)
        fail("Every sample must be a finite number")
    end
    j = findfirst(==(SEED), parameters)
    if !isnothing(j) && any(row -> !isinteger(row[j]) || row[j] < 1, samples)
        fail("Random seeds must be positive whole numbers")
    elseif isempty(definition["quantities"])
        fail("A sweep needs a quantity to compute from each solution")
    end
    check_quantities(definition["quantities"])
end

"""Solve the runs that aren't done, and return how many failed."""
function solve_all(directory, workers)
    start = time()
    spec = load_spec(joinpath(directory, "spec.json"))
    Problem(spec)
    definition = read_json(joinpath(directory, "sweep.json"))
    check_sweep(definition, spec)
    waiting = prepare(directory, definition)
    total = length(definition["samples"])
    done = total - length(waiting)
    println("Solving $(get(spec, "title", "the untitled model")) for $total samples.")
    done > 0 && println("$done of them were already done.")
    flush(stdout)

    report() = append_json(
        joinpath(directory, "progress.jsonl"),
        Dict(
            "done" => done,
            "total" => total,
            "fraction" => done / total,
            "wallTime" => time() - start,
        ),
    )
    report()
    queue = Channel{String}(Inf)
    foreach(folder -> put!(queue, folder), waiting)
    close(queue)
    reporting = ReentrantLock()
    # The workers report, as they may leave no thread free for another task.
    @sync for _ in 1:clamp(workers, 1, max(1, length(waiting)))
        Threads.@spawn begin
            task_local_storage(:one_thread, true)
            for folder in queue
                problem = solve_one(folder)
                lock(reporting) do
                    done += 1
                    report()
                    isnothing(problem) || println("Run $(basename(folder)) failed: $problem")
                    flush(stdout)
                end
            end
        end
    end
    failed = collect_quantities(directory, definition)
    taken = @sprintf("%.1f", time() - start)
    println("Solved $(total - failed) of $total samples in $taken s.")
    return failed
end

"""Write each sample's run directory, and return those that aren't already done."""
function prepare(directory, definition)
    # The spec is copied as it is, and the values given as options, because MATLAB can't rewrite a
    # spec without changing its shape.
    spec = read(joinpath(directory, "spec.json"))
    path = joinpath(directory, "run.json")
    options = isfile(path) ? read_json(path) : Dict{String,Any}()
    options["quantities"], options["fields"] = definition["quantities"], "final"
    waiting = String[]
    for (i, row) in enumerate(definition["samples"])
        folder = run_folder(directory, i)
        values = Dict{String,Any}(zip(definition["parameters"], row))
        seed = pop!(values, SEED, nothing)
        chosen = copy(options)
        chosen["parameters"] = merge(something(get(options, "parameters", nothing), Dict()), values)
        isnothing(seed) || (chosen["seed"] = Int(seed))
        if is_done(folder) &&
           read(joinpath(folder, "spec.json")) == spec &&
           read_json(joinpath(folder, "run.json")) == chosen
            continue
        end
        mkpath(folder)
        rm(joinpath(folder, "status.json"); force=true)
        write(joinpath(folder, "spec.json"), spec)
        write_json(joinpath(folder, "run.json"), chosen)
        push!(waiting, folder)
    end
    return waiting
end

"""Solve one run directory, and return what went wrong, if anything."""
function solve_one(folder)
    open(joinpath(folder, "log.txt"), "w") do log
        try
            run(folder; log)
            nothing
        catch err
            err isa InterruptException && rethrow()
            # Any failure is this sample's alone, and run has recorded it.
            sprint(showerror, err)
        end
    end
end

"""Gather every run's quantities into quantities.h5, and return how many failed."""
function collect_quantities(directory, definition)
    total = length(definition["samples"])
    folders = [run_folder(directory, i) for i in 1:total]
    solved = findall(is_done, folders)
    if isempty(solved)
        error("Every run failed. The first said: $(get(read_status(folders[1]), "error", ""))")
    end
    found = Dict(i => read_quantities(joinpath(folders[i], "result.h5")) for i in solved)
    times = maximum(length(t) for (t, _) in Base.values(found))
    path = joinpath(directory, "quantities.h5")
    h5open(path * ".part", "w") do f
        for name in ["t"; collect(keys(definition["quantities"]))]
            # Row-major readers see [run, time].
            table = fill(NaN, times, total)
            for (i, (t, quantities)) in found
                table[:, i] = name == "t" ? t : quantities[name]
            end
            f[name == "t" ? "t" : "quantities/$name"] = table
        end
    end
    mv(path * ".part", path; force=true)
    return total - length(solved)
end

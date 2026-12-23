# Solving the problem in a run directory (docs/decisions/0005-run-directory.md).

using HDF5: attributes, h5open, read_attribute

const RUN_OPTIONS = (
    "backend",
    "spacing",
    "gridType",
    "space",
    "method",
    "tEnd",
    "outputTimes",
    "rtol",
    "atol",
    "dt",
    "parameters",
    "seed",
    "quantities",
    "fields",
)
const NUMERICAL_ATTRIBUTES = ("method", "gridType", "space", "spacing", "rtol", "atol", "dt")
const REPORT_INTERVAL = 0.25 # seconds between progress lines

"""
    run(directory; log=stdout)

Solve the problem in a run directory and write the results there.

Reads `spec.json` and `run.json` (optional), and writes `status.json`, `progress.jsonl` and, on
success, `result.h5`, as docs/decisions/0005-run-directory.md describes. If the run fails, the
error is recorded in `status.json` and then rethrown. `log` gets a summary of the run.
"""
function run(directory::AbstractString; log::IO=stdout)
    for stale in ("progress.jsonl", "result.h5")
        rm(joinpath(directory, stale); force=true)
    end
    with_status(() -> solve_in(directory, log), directory)
    write_json(joinpath(directory, "status.json"), Dict("state" => "done"))
    return nothing
end

"""Return `work()`, with `status.json` saying that it is running and then what goes wrong."""
function with_status(work, directory)
    status = joinpath(directory, "status.json")
    write_json(status, Dict("state" => "running"))
    try
        return work()
    catch err
        write_json(status, Dict("state" => "failed", "error" => sprint(showerror, err)))
        rethrow()
    end
end

"""
    read_result(path)

Read a `result.h5` written by any backend. Return the [`Solution`](@ref), and a `Dict` of the
other attributes: `specVersion`, `backend`, `backendVersion` and `wallTime`.
"""
function read_result(path::AbstractString)
    return h5open(path) do f
        grid = Grid([read(f, axis) for axis in AXIS_NAMES if haskey(f, axis)])
        species = f["species"]
        found = Dict{String,Array{Float64}}(name => read(species, name) for name in keys(species))
        all_attributes = Dict(k => plain(read_attribute(f, k)) for k in keys(attributes(f)))
        options = Pair{String,Any}[
            k => pop!(all_attributes, k) for k in NUMERICAL_ATTRIBUTES if haskey(all_attributes, k)
        ]
        Solution(vec(read(f, "t")), grid, found, options, Dict()), all_attributes
    end
end

"""
    read_quantities(path)

Read the quantities in a `result.h5` written by any backend. Return the times, and a `Dict` of the
values of each quantity at those times.
"""
function read_quantities(path::AbstractString)
    return h5open(path) do f
        group = f["quantities"]
        found = Dict{String,Vector{Float64}}(name => vec(read(group, name)) for name in keys(group))
        pop!(found, "t"), found
    end
end

# MATLAB writes scalars as arrays of one element.
plain(value) = value isa AbstractArray && length(value) == 1 ? only(value) : value

function solve_in(directory, log)
    start = time()
    options = read_options(joinpath(directory, "run.json"))
    spec = with_values(load_spec(joinpath(directory, "spec.json")), options)
    option(name) = get(options, name, nothing)
    if something(option("space"), "finiteDifference") != "finiteDifference"
        throw(UnsupportedError("The Julia backend has no $(option("space")) space yet"))
    end
    ode = discretise(
        Problem(spec);
        spacing=option("spacing"),
        grid_type=something(option("gridType"), "vertex"),
    )
    # The log (log.txt in the hub) says what is being solved, and then how it went.
    title = get(spec, "title", "the untitled model")
    nodes = join(size(ode.grid), " x ")
    println(
        log,
        "Solving $title on a grid of $nodes nodes, with the Julia backend $(backend_version()).",
    )
    flush(log)
    t_end = something(option("tEnd"), ode.t_end, Some(nothing))
    progress = Progress(joinpath(directory, "progress.jsonl"), ode.t0, t_end, start)
    sol = solve(
        ode;
        method=option("method"),
        t_end=option("tEnd"),
        output_times=option("outputTimes"),
        rtol=option("rtol"),
        atol=option("atol"),
        dt=option("dt"),
        quantities=something(option("quantities"), Dict()),
        progress=t -> report(progress, t),
    )
    report(progress, sol.t[end]; force=true)
    wall_time = time() - start
    used = join(("$k $(shown(v))" for (k, v) in sol.options), ", ")
    span = "t = $(shown(sol.t[1])) to $(shown(sol.t[end]))"
    println(log, "Solved from $span in $(@sprintf("%.1f", wall_time)) s, with $used.")
    final_only = option("fields") == "final"
    write_result(joinpath(directory, "result.h5"), sol, spec["specVersion"], wall_time, final_only)
end

shown(value::AbstractString) = value
shown(value) = join((@sprintf("%g", v) for v in value), " x ")

"""Return the spec with other values for some parameters and the random seed."""
function with_values(spec, options)
    changes = get(options, "parameters", Dict())
    isempty(changes) && !haskey(options, "seed") && return spec
    spec = deepcopy(spec)
    known = get(spec, "parameters", Dict())
    unknown = setdiff(keys(changes), keys(known))
    if !isempty(unknown)
        throw(ArgumentError("The spec has no parameters $(join(sort!(collect(unknown)), ", "))"))
    end
    for (name, value) in changes
        known[name]["value"] = repr(Float64(value))
    end
    haskey(options, "seed") && (spec["random"] = Dict{String,Any}("seed" => options["seed"]))
    return spec
end

function read_options(path)
    isfile(path) || return Dict{String,Any}()
    options = read_json(path)
    # null, or an empty list, means absent: MATLAB's jsondecode cannot tell them apart.
    filter!(((_, v),) -> !isnothing(v) && v != [], options)
    unknown = sort!(collect(setdiff(keys(options), RUN_OPTIONS)))
    if !isempty(unknown)
        expected = join(RUN_OPTIONS, ", ")
        throw(ArgumentError("Unknown run.json options $(join(unknown, ", ")); expected $expected"))
    end
    if !(get(options, "fields", "all") in ("all", "final"))
        throw(ArgumentError("fields must be \"all\" or \"final\", not $(options["fields"])"))
    end
    check_quantities(get(options, "quantities", Dict()))
    return options
end

"""Refuse quantities whose names can't be stored, or that lack a part."""
function check_quantities(quantities)
    for (name, quantity) in quantities
        if !occursin(r"^[A-Za-z]\w*$", name) || name == "t"
            throw(
                ArgumentError(
                    "A quantity's name must be letters, digits and underscores, starting with a " *
                    "letter, and not t: $name",
                ),
            )
        end
        is_text(v) = v isa AbstractString && !isempty(strip(v))
        if !(quantity isa AbstractDict) ||
           !issetequal(keys(quantity), ("expression", "reduce")) ||
           !all(is_text, values(quantity))
            throw(ArgumentError("The quantity $name needs an expression and a reduce, only"))
        end
    end
end

"""Appends the furthest time reached to progress.jsonl, at most every `REPORT_INTERVAL`."""
mutable struct Progress
    const path::String
    const t0::Float64
    const t_end::Union{Float64,Nothing}
    const start::Float64
    furthest::Float64
    last::Float64
end
Progress(path, t0, t_end, start) = Progress(path, t0, t_end, start, t0, -Inf)

function report(p::Progress, t; force=false)
    p.furthest = max(p.furthest, t)
    now = time()
    !force && now - p.last < REPORT_INTERVAL && return nothing
    p.last = now
    fraction = nothing
    if !isnothing(p.t_end) && p.t_end > p.t0
        fraction = min(1.0, (p.furthest - p.t0) / (p.t_end - p.t0))
    end
    line = Dict("t" => p.furthest, "fraction" => fraction, "wallTime" => now - p.start)
    append_json(p.path, line)
    return nothing
end

function write_result(path, sol::Solution, spec_version, wall_time, final_only)
    kept = final_only ? (length(sol.t):length(sol.t)) : eachindex(sol.t)
    # Write beside the target and rename, so that readers never see a partial file.
    partial = path * ".part"
    h5open(partial, "w") do f
        f["t"] = sol.t[kept]
        for (name, axis) in zip(AXIS_NAMES, sol.grid.axes)
            f[name] = axis
        end
        # HDF5.jl reverses the dimensions, so row-major readers see [time, y, x].
        for (name, field) in sol.fields
            f["species/$name"] = collect(selectdim(field, ndims(field), kept))
        end
        isempty(sol.quantities) || (f["quantities/t"] = sol.t)
        for (name, values) in sol.quantities
            f["quantities/$name"] = values
        end
        attribute = attributes(f)
        attribute["specVersion"] = spec_version
        attribute["backend"] = "julia"
        attribute["backendVersion"] = backend_version()
        attribute["wallTime"] = wall_time
        for (key, value) in sol.options
            attribute[key] = value
        end
    end
    mv(partial, path; force=true)
end

backend_version() = "$(pkgversion(@__MODULE__)) (Julia $VERSION)"

read_json(path) = JSON.parsefile(path; dicttype=Dict{String,Any})

append_json(path, line) = open(io -> println(io, JSON.json(line)), path, "a")

function write_json(path, content)
    partial = path * ".part"
    write(partial, JSON.json(content))
    mv(partial, path; force=true)
end

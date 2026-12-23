# The command line: solve the problem in a run directory (docs/decisions/0005-run-directory.md), or
# a parameter sweep (docs/decisions/0012-parameter-sweeps.md), with a run on each thread.
#
#     julia --project=<repo>/julia/app <repo>/julia/app/main.jl run <dir>
#     julia --project=<repo>/julia/app --threads=8 <repo>/julia/app/main.jl sweep <dir>

if length(ARGS) != 2 || !(ARGS[1] in ("run", "sweep"))
    println(stderr, "usage: julia --project=<repo>/julia/app main.jl run|sweep <directory>")
    exit(2)
end

# Written once the packages are installed. It holds Julia's version, as each needs its own.
const STAMP = joinpath(@__DIR__, "installed.txt")

function is_installed()
    # The files that list the packages may have changed since.
    lists = (joinpath(@__DIR__, "Project.toml"), joinpath(@__DIR__, "..", "Project.toml"))
    # The packages themselves are elsewhere, and may have been removed.
    return isfile(STAMP) &&
           !isnothing(Base.find_package("PNGFiles")) &&
           read(STAMP, String) == string(VERSION) &&
           all(list -> mtime(list) <= mtime(STAMP), lists)
end

if !is_installed()
    println("Setting up the Julia backend. This happens once, and can take several minutes.")
    flush(stdout)
    using FileWatching: Pidfile
    using Pkg: Pkg
    # Another run may be setting it up at the same time. One that was killed leaves its lock,
    # which is ignored once this many seconds have passed.
    Pidfile.mkpidlock(joinpath(@__DIR__, "setup.lock"); stale_age=60) do
        if !is_installed()
            # Resolved afresh, as a manifest from another version of Julia may not work.
            rm(joinpath(@__DIR__, "Manifest.toml"); force=true)
            # Julia 1.10 doesn't read [sources].
            VERSION < v"1.11" && Pkg.develop(; path=joinpath(@__DIR__, ".."))
            Pkg.instantiate()
            write(STAMP, string(VERSION))
        end
    end
end

using VisualPDEResearch: VisualPDEResearch

# These packages are slow to load, so only a run that may need them does.
inputs = filter(isfile, joinpath.(ARGS[2], ["run.json", "spec.json"]))
mentions(text) = any(file -> occursin(text, read(file, String)), inputs)
if mentions("\"BDF\"")
    using OrdinaryDiffEqBDF: OrdinaryDiffEqBDF
end
if mentions("data:image/png")
    using PNGFiles: PNGFiles
end

if ARGS[1] == "run"
    VisualPDEResearch.run(ARGS[2])
else
    VisualPDEResearch.run_sweep(ARGS[2])
end

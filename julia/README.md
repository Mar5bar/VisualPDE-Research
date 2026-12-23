# VisualPDEResearch.jl

Solve models built on [VisualPDE](https://visualpde.com) with research-grade numerics, in Julia. Use it by itself, as below, or through [the hub](../docs/getting-started.md), a page in your browser that runs models on Python, MATLAB or Julia.

**It is in early development,** and isn't in Julia's registry yet. It solves 1D and 2D models on rectangular and masked domains, with finite differences or spectral methods. [`docs/known-gaps.md`](../docs/known-gaps.md) lists what is missing.

## Install

You need Julia 1.10 or later. The first installation takes several minutes.

```julia
using Pkg
Pkg.add(url="https://github.com/Mar5bar/VisualPDE-Research", subdir="julia")
```

From a checkout of the repository, use `Pkg.develop(path="julia")` instead.

## Solve a model

A model is a JSON file in the format of [`spec/`](../spec/README.md), such as [`examples/gray-scott-2d.json`](examples/gray-scott-2d.json).

```julia
using VisualPDEResearch

problem = Problem(load_spec("gray-scott-2d.json"))
ode = discretise(problem; spacing=0.5)
sol = solve(ode; t_end=2000)

x, y = sol.grid.axes
v = sol.fields["v"][:, :, end] # indexed [x, y, time]
```

With Plots.jl, `heatmap(x, y, v')` draws it. [`examples/gray_scott.jl`](examples/gray_scott.jl) checks whether three grids are fine enough.

- **Methods:** `solve(ode; method="BDF")` suits stiff models, after `using OrdinaryDiffEqBDF`. `"ETDRK4"` is fast when constant diffusion is what makes them stiff, and `"symplectic"` conserves the energy of waves over long runs. The default is `"RK45"`, and the browser's `"forwardEuler"`, `"adamsBashforth2"`, `"midpoint"` and `"rungeKutta4"` take a time step `dt`.
- **Smooth solutions on simple boxes:** `discretise(problem; space="spectral")` needs far fewer nodes ([ADR 0013](../docs/decisions/0013-spectral-and-exponential.md)).
- **Is the grid fine enough?** `convergence_test(problem; spacings=[1, 0.5, 0.25])` compares the solutions on successive grids.
- **Numbers instead of fields:** `solve(ode; quantities=Dict("peak" => Dict("expression" => "v", "reduce" => "max")))` records them at every output time.
- **Models with images** need `using PNGFiles`.
- **The browser's grid:** `discretise(problem; grid_type="web")`.
- **Any other solver from DifferentialEquations.jl:** `ODEProblem(ode)` gives a standard problem, and `fields(ode, t, y)` turns its solution into fields.

`?solve` and `?discretise` describe every option.

## Sweep over parameters

Start Julia with `--threads=auto` to solve a run on each thread.

```julia
samples = grid_samples("a" => 0.03:0.002:0.04, "b" => [0.055, 0.06])
quantities = Dict("peak" => Dict("expression" => "v", "reduce" => "max"))
write_sweep("my-sweep", problem.spec, samples, quantities, Dict("spacing" => 1))
run_sweep("my-sweep")

sweep = read_sweep("my-sweep")
[sweep.samples measure(sweep, "peak")] # a row per run
```

Running a sweep again solves only what is missing, whichever backend began it. [ADR 0012](../docs/decisions/0012-parameter-sweeps.md) describes the files.

## Solve a run directory

`VisualPDEResearch.run("<dir>")` solves the problem in a folder and saves the results there as HDF5, in the [layout](../docs/decisions/0005-run-directory.md) that every backend shares. `read_result("<dir>/result.h5")` reads them back, whichever backend wrote them.

From a shell, `app/main.jl` does the same, or solves a sweep, and installs the packages it needs the first time:

```bash
julia --project=julia/app julia/app/main.jl run <dir>
```

## Test

```bash
julia --project=julia -e 'using Pkg; Pkg.test(; julia_args=["--check-bounds=auto"])'
```

`--check-bounds=auto` saves recompiling every dependency with bounds checks. Python's tests compare the two backends on every model that both support (`uv run pytest -m julia`).

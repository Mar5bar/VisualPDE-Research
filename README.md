# VisualPDE Research

Research-ready numerical solution of PDEs, starting from [VisualPDE](https://visualpde.com).

You build and explore a model in the browser, then export it to run with robust solvers in Python, MATLAB or Julia. The exported code supports convergence tests, parameter sweeps, sensitivity analysis and richer geometries. It also helps you learn the numerical analysis needed to trust the results. See [`docs/proposal.md`](docs/proposal.md) for the project's aims and work packages.

## Install or update

**macOS or Linux:** open a terminal, paste this and press Enter:

```bash
curl -LsSf https://raw.githubusercontent.com/Mar5bar/VisualPDE-Research/main/scripts/install.sh | sh
```

**Windows:** do the same in PowerShell:

```powershell
powershell -ExecutionPolicy Bypass -c "irm https://raw.githubusercontent.com/Mar5bar/VisualPDE-Research/main/scripts/install.ps1 | iex"
```

You don't need Python. The installer tells you how to open VisualPDE Research when it finishes. To update, run the same command again; your runs and settings are kept.

**New here?** [Getting started](docs/getting-started.md) explains what this is for, and how to make a first run.

**Status:** early development. The problem spec is a v0 draft. Both backends solve reaction–cross-diffusion systems, with algebraic species, on 1D and 2D boxes and masked domains by finite differences; see [`docs/known-gaps.md`](docs/known-gaps.md) for what isn't supported yet.

## How the pieces fit

```
VisualPDE (website repo)                    this repo
  options ──research_export.js──▶ spec JSON ──▶ python/   (visualpde_research)
                                      │     └─▶ matlab/   (+visualpdeResearch)
                                      │     └─▶ julia/    (VisualPDEResearch)
                                      ▼
                       spec/visualpde-research.schema.json  (source of truth)
```

| Path | Contents |
| --- | --- |
| [`spec/`](spec/) | The problem spec: the JSON Schema, a field-by-field description, the expression language and examples. |
| [`fixtures/`](fixtures/) | Every VisualPDE preset as a spec (generated), with [`coverage.md`](fixtures/coverage.md). |
| [`python/`](python/) | The Python package. |
| [`matlab/`](matlab/) | The MATLAB package. |
| [`julia/`](julia/) | The Julia package. |
| [`docs/getting-started.md`](docs/getting-started.md) | How to install it and make a first run. |
| [`docs/decisions/`](docs/decisions/) | Architecture decision records. |
| [`docs/style.md`](docs/style.md) | Code style for all backends. |
| [`scripts/`](scripts/) | The installers, the launch scripts and maintenance scripts. |

## Commands for developers

```bash
# Python
cd python && uv sync && uv run pytest

# MATLAB (from the repo root)
matlab -batch "addpath('matlab'); runtests('matlab/tests')"

# Julia (from the repo root)
julia --project=julia -e 'using Pkg; Pkg.test(; julia_args=["--check-bounds=auto"])'

# Solve a run directory (docs/decisions/0005-run-directory.md) with any backend
uv run --directory python visualpde-research run <absolute path to dir>
matlab -batch "addpath('matlab'); visualpdeResearch.run('<dir>')"
julia --project=julia/app julia/app/main.jl run <dir>

# Solve a parameter sweep, or a sensitivity analysis (docs/decisions/0012-parameter-sweeps.md)
uv run --directory python visualpde-research sweep <absolute path to dir>
matlab -batch "addpath('matlab'); visualpdeResearch.sweep('<dir>')"
julia --project=julia/app --threads=auto julia/app/main.jl sweep <dir>   # a run on each thread

# Open the hub, a web interface for every backend (docs/decisions/0006-hub.md); its help pages
# are in python/src/visualpde_research/hub/static/help
scripts/launch.sh                                  # or scripts\launch.ps1 on Windows; from a clone; installs uv if asked
uv run --directory python visualpde-research hub   # the same, given uv

# Regenerate fixtures from a VisualPDE checkout
scripts/sync_fixtures.sh ../VisualPDE
```

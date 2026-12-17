# VisualPDE Research: notes for Claude

## What this is
VisualPDE Research turns models built on VisualPDE.com into research-grade simulations in MATLAB, Python and, later, Julia. See `docs/proposal.md` for the aims and work packages, `docs/decisions/` for the ADRs, and `docs/known-gaps.md` for deferred work and known issues (check it before starting a task, and keep it current). The grant PDF (`application.pdf`) is local only and must never be committed (it is in `.gitignore` and `.git/info/exclude`).

## Repositories
- **This repo** (`Mar5bar/VisualPDE-Research`) is a monorepo: `spec/`, `fixtures/`, `python/`, `matlab/` and `julia/`.
- **The VisualPDE website repo** holds the converter `sim/scripts/RD/research_export.js` (web options → spec), its tests in `sim/scripts/tests/research_export.test.mjs` (run with `bash sim/scripts/tests/run.sh`), and the fixture dump script `sim/scripts/tests/dump_research_fixtures.mjs`. Research work there happens on the `visualpde-research` branch. Locally this repo is symlinked into it as `VisualPDEResearch` (excluded from its git), and the website checkout is `../VisualPDECanary`.

## Rules
- **The spec is the source of truth.** Change `spec/visualpde-research.schema.json`, `spec/README.md`, the converter's `SPEC_VERSION` and every backend's version constant together (`python/src/visualpde_research/spec.py`, `matlab/+visualpdeResearch/specVersion.m`). Then run `scripts/sync_fixtures.sh` and commit the fixture diff.
- Never hand-edit `fixtures/`. Regenerate it instead.
- The backends mirror each other. A feature added to one gets at least a stub and a test in the other.
- Spec keys are camelCase. Python code is snake_case. MATLAB code is camelCase in the `+visualpdeResearch` package.
- Use British spelling in docs, comments and user-facing text (discretisation, normalised, colour).
- Expressions use the web syntax (`^` for powers, `ind(...)`, `H(...)`). See `spec/README.md`. User names (species, parameters) shadow built-in constants such as `e`.
- Don't commit or push without asking.

## Commands
```bash
cd python && uv run pytest && uv run ruff check                              # Python
matlab -batch "addpath('matlab'); runtests('matlab/tests')"                  # MATLAB (repo root)
scripts/sync_fixtures.sh ../VisualPDECanary                                  # regenerate fixtures
```
Bash's sandbox cannot write to this directory from the VisualPDE session, so these commands need to run unsandboxed (MATLAB is also killed silently inside the sandbox).

## iCloud Drive
`~/Documents` is iCloud-synced. That has caused "name 2.json" conflict copies of regenerated files, and macOS flagging the venv's `.pth` files `hidden` (Python 3.13 then skips them, so `import visualpde_research` fails outside pytest). pytest sets `pythonpath = ["src"]` to be immune. For interactive use, run `chflags -R nohidden python/.venv` or set `PYTHONPATH=src`. Always run tests with a timeout; a hang usually means iCloud is downloading offloaded files.

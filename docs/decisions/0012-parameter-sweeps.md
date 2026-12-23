# 0012: Parameter sweeps and sensitivity analysis

**Status:** accepted (23 December 2026)

## Context

WP2 asks for a simple interface for parameter sweeps and for sensitivity analysis with Sobol and eFAST indices, in both backends. Both solve one model many times with different parameter values, and reduce each solution to a few numbers. They differ only in how the values are chosen and what is done with the numbers.

A sweep is too large to treat as many separate hub runs. MATLAB takes several seconds to start, and a 200 × 200 run with two species and 101 output times takes about 65 MB, so a sweep of 100 would take 6.5 GB.

## Decision

**A sweep is a directory of run directories.** The caller writes `spec.json`, `run.json` and `sweep.json`. The backend creates `runs/0001`, `runs/0002`, …, each an ordinary run directory (ADR 0005). Its `spec.json` is a copy of the sweep's, and its `run.json` adds that sample's values as `parameters` and `seed`, with the `quantities` to compute and `"fields": "final"`. Any run can be opened or repeated by itself.

```json
{
  "parameters": ["D", "a"],
  "samples": [[0.1, 1], [0.1, 2], [0.2, 1], [0.2, 2]],
  "design": {"type": "grid", "shape": [2, 2]},
  "quantities": {"biomass": {"expression": "u + v", "reduce": "integral"}}
}
```

- **`samples` lists every combination explicitly,** one row per run, so a backend needs to know nothing about designs. `design` records how they were chosen (`grid`, `list`, `sobol` or `efast`, with its settings) for whoever plots or analyses them.
- **`quantities`** are expressions in the spec's language, with a `reduce` over space: `mean`, `integral`, `max`, `min` or `std` (the standard deviation). They are evaluated at every output time.
- **Each run keeps only its final state,** in its `result.h5`. There is no option to keep more: a run of interest can be solved again by itself.
- **`random.seed` can be swept** like a parameter. Otherwise every run has the same seed, so that differences come from the parameters alone.

**The backend writes `quantities.h5`:** `/t` and `/quantities/<name>`, each of shape `[number of runs, nt]`. A run that fails leaves NaN there and its error in its own `status.json`, and the sweep carries on. `status.json` and `progress.jsonl` at the top level count finished runs.

**One process runs the whole sweep:** `python -m visualpde_research sweep <dir>` and `visualpdeResearch.sweep(dir)`, or `main.jl sweep <dir>` in Julia. Python spreads the runs over worker processes, and Julia over threads. MATLAB uses `parfor`, which runs one at a time without the Parallel Computing Toolbox. A sweep is `done` unless every run failed, and `status.json` then counts the failures as `failed`. Running a sweep again skips the runs already done, so an interrupted one resumes.

**Sensitivity analysis is a design and a calculation on top.** `sensitivity_samples` chooses the samples, either backend runs them, and `sensitivity_indices` reads `quantities.h5` and gives first-order and total indices, with confidence intervals for Sobol's method. SALib's intervals for eFAST are unreliable, by its own warning, so they are left out. Both functions use SALib, an optional dependency of the Python package (`visualpde-research[sensitivity]`).

**The user chooses the measure by which runs are compared.** A measure is a quantity taken at one time, at the end, or as its average, largest or smallest value over time. The hub always records the mean, largest and smallest values and standard deviation of every species, so that users can switch between these measures without solving again, and lets them add their own expressions before starting. In Python, `sensitivity_indices` also accepts any number per run, for measures that expressions can't describe.

**In the hub, a sweep starts from a finished run,** and uses its model and options. The run's time gives an estimate for the sweep before it starts, and its convergence can be checked first.

## Rationale

- Explicit samples let grids, lists and sensitivity designs share one implementation in each language.
- Quantities are computed as each run is solved, so the full solutions needn't be kept.
- Values go in `run.json`, not `spec.json`, because MATLAB can't decode and encode a spec without changing its shape: `jsondecode` flattens nested lists and drops the difference between a list of one and a scalar.
- Python starts its own worker processes rather than using `multiprocessing`, which would run the caller's script again in each one unless it has a `__main__` guard.
- SALib is established and tested, so we need not write the estimators ourselves.

## Consequences

- Sobol indices for $d$ parameters need $N(d + 2)$ runs, with $N$ typically 500 or more: 2500 runs for three parameters. The hub must estimate the time before starting, as it does for convergence checks.
- Every quantity has an error from the grid. A sweep doesn't measure it, so the hub should suggest checking convergence at a few samples first, including the extremes.
- White noise makes each quantity random, and a fixed seed hides that. The seed should then be swept too.
- MATLAB users need Python to choose the samples and calculate the indices, but MATLAB can solve the runs.
- A measure thought of after a sweep needs another sweep, unless it can be read from the final states.

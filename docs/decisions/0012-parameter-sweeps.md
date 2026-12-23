# 0012: Parameter sweeps and sensitivity analysis

**Status:** proposed (23 December 2026)

## Context

WP2 asks for a simple interface for parameter sweeps and for sensitivity analysis with Sobol and eFAST indices, in both backends. Both solve one model many times with different parameter values, and reduce each solution to a few numbers. They differ only in how the values are chosen and what is done with the numbers.

A sweep is too large to treat as many separate hub runs. MATLAB takes several seconds to start, and a 200 × 200 run with two species and 101 output times takes about 65 MB, so a sweep of 100 would take 6.5 GB.

## Decision

**A sweep is a directory of run directories.** The caller writes `spec.json`, `run.json` and `sweep.json`. The backend creates `runs/0001`, `runs/0002`, …, each an ordinary run directory (ADR 0005) whose `spec.json` has that sample's parameter values written in. Any run can be opened, repeated or checked for convergence by itself.

```json
{
  "parameters": ["D", "a"],
  "samples": [[0.1, 1], [0.1, 2], [0.2, 1], [0.2, 2]],
  "design": {"type": "grid", "shape": [2, 2]},
  "quantities": {"biomass": {"expression": "u + v", "reduce": "integral"}},
  "keep": "final"
}
```

- **`samples` lists every combination explicitly,** one row per run, so a backend needs to know nothing about designs. `design` records how they were chosen (`grid`, `list`, `sobol` or `efast`, with its settings) for whoever plots or analyses them. By default a parameter takes 5 equally spaced values over its `range` in the spec.
- **`quantities`** are expressions in the spec's language, with a `reduce` over space: `mean`, `integral`, `max` or `min`. They are evaluated at every output time.
- **`keep`** says which fields each `result.h5` holds: `final` (the default), `all` or `none`.
- **`random.seed` can be swept** like a parameter. Otherwise every run has the same seed, so that differences come from the parameters alone.

**The backend writes `quantities.h5`:** `/t`, and `/quantities/<name>` of shape `[number of runs, nt]`. A run that fails leaves NaN there and its error in its own `status.json`, and the sweep carries on. `status.json` and `progress.jsonl` at the top level count finished runs.

**One process runs the whole sweep:** `python -m visualpde_research sweep <dir>` and `visualpdeResearch.sweep(dir)`. Python spreads the runs over worker processes. MATLAB uses `parfor`, which runs one at a time without the Parallel Computing Toolbox. Running a sweep again skips the runs already done, so an interrupted one resumes.

**Sensitivity analysis is a design and a calculation on top.** `sensitivity_samples` chooses the samples, either backend runs them, and `sensitivity_indices` reads `quantities.h5` and gives first-order and total indices with confidence intervals. Both functions use SALib, an optional dependency of the Python package.

## Rationale

- Explicit samples let grids, lists and sensitivity designs share one implementation in each language.
- Quantities are computed during the solve, so the full solutions needn't be kept.
- SALib is established and tested, so we need not write the estimators ourselves.

## Consequences

- Sobol indices for $d$ parameters need $N(d + 2)$ runs, with $N$ typically 500 or more: 2500 runs for three parameters. The hub must estimate the time before starting, as it does for convergence checks.
- Every quantity has an error from the grid. A sweep doesn't measure it, so the hub should suggest checking convergence at a few samples first, including the extremes.
- White noise makes each quantity random, and a fixed seed hides that. The seed should then be swept too.
- MATLAB users need Python for sensitivity analysis.

## Order of work

1. `quantities` in both backends, tested against exact integrals and maxima.
2. `sweep` in both, compared with each other through the run directory, including failed runs and resuming.
3. Sensitivity analysis, tested on a model whose indices are known exactly.
4. The hub: choosing parameters and ranges, progress, and plots of a quantity against one or two parameters.

## Open questions

- Is it acceptable that sensitivity analysis needs Python, or should MATLAB have its own estimators?
- Is `final` the right default for `keep`? It saves space, but such runs can't be played as animations.

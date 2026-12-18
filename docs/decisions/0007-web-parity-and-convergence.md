# 0007: Reproducing the browser, and checking convergence

**Status:** accepted (18 December 2026)

## Context

A user who brings a model from VisualPDE first wants to see the same behaviour as in the browser, then to know whether it is converged. The backends so far use a vertex-centred grid and integrators (BDF, RK45) that the web doesn't have, so a difference from the browser could be the model or the numerics, and nothing helps the user tell which.

## Decision

**The web's schemes.** Every backend offers the browser's four fixed-step schemes, under the names the converter writes to `provenance.web.timesteppingScheme`: `forwardEuler`, `adamsBashforth2`, `midpoint` and `rungeKutta4`. They mean the same in every backend (ADR 0005). Each takes `dt`, defaulting to the spec's `solver.dt`, then `provenance.web.dt`. Like the browser, AB2's first step takes the missing previous slope as $f(t_0 - \Delta t, u_0)$. A step is shortened to land on an output time, and AB2 then uses the variable-step formula, so a run matches the browser step for step only when the output times are multiples of $\Delta t$. Dirichlet values are evaluated at each stage's time, which the browser does too.

**The web's grid.** `discretise` takes `grid_type` (`gridType` in MATLAB): `"vertex"` (the default) or `"web"`. The web grid copies the browser's: exactly `spacing` apart, $n = \lfloor L/h \rfloor$ nodes per side at $x_\mathrm{min} + (i + \tfrac12)h$, and side lengths `L_x` etc. of $nh$, which can be a little shorter than the spec's. The bounds are evaluated with these lengths, so a domain such as $[-L_x/2, L_x/2]$ stays centred. Boundary conditions act on the outermost nodes, as in the browser and the vertex grid. A periodic axis has $n$ distinct nodes, plus the duplicate node that the backends keep for periodic axes. `run.json` takes `gridType`, and `result.h5` records it.

Together these let a run match the browser step for step, up to the browser's single-precision arithmetic and the operators' handling of variable coefficients.

**Convergence checks.** `convergence_test` (`convergenceTest` in MATLAB) re-solves a `Problem` at a sequence of spacings, by default the spacing of the grid it would otherwise use, then half and a quarter of it. On the vertex grid that is the grid's largest spacing, so that halving it halves every step; on the web grid it is the requested spacing, because measuring it from the nodes can round it up and lose a cell when it is refined. Each solution at the final time is interpolated linearly onto the coarsest grid, so the grids needn't nest. For each species it reports the largest difference between successive solutions there, and the observed order $\log(d_k/d_{k+1}) / \log(h_k/h_{k+1})$, which assumes the spacings shrink by a constant ratio. A fixed-step scheme's `dt` is scaled by $(h_k/h_0)^2$, which keeps it stable and keeps forward Euler's error in time the same size as the error in space. Adaptive methods keep their tolerances, which then limit the smallest difference that can be seen. This answers ADR 0001's open question: it takes a `Problem`, not a family of semi-discretisations.

The hub offers **Check convergence** on a finished run. It starts two ordinary runs at half and a quarter of the run's spacing, with its other options and `dt` scaled as above, and records them in `convergence.json` in the first run's directory, a file only the hub reads. When they finish, it compares the three results in the same way, whichever backend produced them, and keeps the comparison in the same file. A check whose runs stopped can be retried, which restarts only those runs. ADR 0009 replaces the fixed pair of refined runs with levels the user chooses.

## Rationale

- Matching the browser first isolates the model from the numerics. Comparing a run on the web grid and scheme with one on the default grid and method then shows the user what the numerics change.
- The vertex grid stays the default because it puts Dirichlet data exactly on the boundary, and its domain doesn't change with the spacing.
- Building the hub's check from ordinary runs keeps the run directory (ADR 0005) unchanged and works for every backend.

## Consequences

- Explicit schemes are only conditionally stable. The hub should say so when a run with one blows up.
- On the web grid the domain changes with the spacing, by up to a cell, so a convergence check there shows first order. That is a property of the browser's grid, which the check makes visible.
- Linear interpolation is second order, so it doesn't hide the second-order convergence of the solvers.

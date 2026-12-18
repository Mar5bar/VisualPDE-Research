# 0007: Reproducing the browser, and checking convergence

**Status:** accepted (18 December 2026)

## Context

A user who brings a model from VisualPDE first wants to see the same behaviour as in the browser, then to know whether it is converged. The backends so far use a vertex-centred grid and integrators (BDF, RK45) that the web doesn't have, so a difference from the browser could be the model or the numerics, and nothing helps the user tell which.

## Decision

**The web's schemes.** Every backend offers the browser's four fixed-step schemes, under the names the converter writes to `provenance.web.timesteppingScheme`: `forwardEuler`, `adamsBashforth2`, `midpoint` and `rungeKutta4`. They mean the same in every backend (ADR 0005). Each takes `dt`, defaulting to the spec's `solver.dt`, then `provenance.web.dt`. Like the browser, AB2's first step takes the missing previous slope as $f(t_0 - \Delta t, u_0)$. A step is shortened to land on an output time, and AB2 then uses the variable-step formula, so a run matches the browser step for step only when the output times are multiples of $\Delta t$. Dirichlet values are evaluated at each stage's time, which the browser does too.

**The web's grid.** `discretise` takes `grid_type` (`gridType` in MATLAB): `"vertex"` (the default) or `"web"`. The web grid copies the browser's: exactly `spacing` apart, $n = \lfloor L/h \rfloor$ nodes per side at $x_\mathrm{min} + (i + \tfrac12)h$, and side lengths `L_x` etc. of $nh$, which can be a little shorter than the spec's. The bounds are evaluated with these lengths, so a domain such as $[-L_x/2, L_x/2]$ stays centred. Boundary conditions act on the outermost nodes, as in the browser and the vertex grid. A periodic axis has $n$ distinct nodes, plus the duplicate node that the backends keep for periodic axes. `run.json` takes `gridType`, and `result.h5` records it.

Together these let a run match the browser step for step, up to the browser's single-precision arithmetic and the operators' handling of variable coefficients.

**Convergence checks** (a later slice): `convergence_test` in each backend re-solves a `Problem` at a sequence of spacings and reports the differences between successive solutions and the observed order. This answers ADR 0001's open question: it takes a `Problem`, not a family of semi-discretisations.

## Rationale

- Matching the browser first isolates the model from the numerics. Comparing a run on the web grid and scheme with one on the default grid and BDF then shows the user what the numerics change.
- The vertex grid stays the default because it puts Dirichlet data exactly on the boundary and nests under halving, which convergence checks need.

## Consequences

- Explicit schemes are only conditionally stable. The hub should say so when a run with one blows up.
- The web grid doesn't nest under halving, so convergence checks use the vertex grid.

# 0013: Spectral methods and exponential integrators

**Status:** proposed (23 December 2026)

## Context

WP3 asks for spectral methods on rectangles and for exponential integrators for stiff reaction–diffusion systems. They answer two weaknesses of the current solvers. Second-order finite differences need a fine grid for a small error, and RK45's stable step shrinks like $h^2/D$, so a fine grid or a fast-diffusing species makes it crawl (ADR 0008).

A prototype gave these results.

| No-flux Allen–Cahn equation in 1D, largest error | 8 steps | 16 steps | 32 steps |
| --- | --- | --- | --- |
| Finite differences | 4e-2 | 8e-3 | 2e-3 |
| Spectral | 6e-5 | 4e-9 | 1e-16 |

| Schnakenberg system in 2D, $D_v / D_u = 20$, 129 × 129 points | Time |
| --- | --- |
| RK45, finite differences | 14 s |
| Exponential, 4th order, error 1e-6 | 0.2 s |

These are smooth problems, which suit both methods best.

## Decision

**Space and time are separate choices.** `run.json` gains `"space": "finiteDifference"` (the default) or `"spectral"`, and `method` gains `"ETDRK4"`. Any `method` works with either `space`, within the limits below. The spec doesn't change, as these are numerical choices.

**Spectral space uses the grid we have.** On the vertex grid, periodic sides use the Fourier transform, no-flux sides the cosine transform, and zero Dirichlet sides the sine transform. Fields, results, quantities, sweeps and the viewer are therefore unchanged. Reactions are evaluated at the nodes, and derivatives in expressions (`u_x`) are computed spectrally.

**`ETDRK4` treats constant diffusion exactly** and the rest with a fourth-order scheme (Cox and Matthews, with the coefficients of Kassam and Trefethen), so diffusion no longer limits the step. The same transforms diagonalise the finite-difference Laplacian, so it also works with `finiteDifference`. It takes `rtol` and `atol` like the other adaptive methods, estimating its error by comparing one step with two half steps, and changing the step only by factors of 2 so that its coefficients can be reused.

**What they can solve:**

| | Spectral space | `ETDRK4` |
| --- | --- | --- |
| Domain | Boxes | Boxes |
| Boundaries, for each species and axis | Periodic, no-flux, or zero Dirichlet, the same at both ends | The same |
| Diffusion | Any | Constant. Linear cross-diffusion is included, through a small matrix exponential for each mode, if the species share boundary conditions |
| Not supported | Masks, the web grid, one-sided derivatives | The same, and white noise |

Of the 232 presets, 98 meet the strictest form of these conditions: a box, constant diffusion, no algebraic species, and boundaries that are all periodic or all no-flux. Mixed zero conditions, algebraic species and varying diffusion (in spectral space) add more. Other models are refused with the reason, and the hub offers only the choices that suit the model.

**The hub teaches when to trust them.** Spectral methods fail quietly when a solution is under-resolved or has sharp edges. After a spectral run, the hub shows how fast the solution's spectrum decays, and warns if the highest modes aren't small. A convergence check no longer expects second order: it reports that the changes fall faster than any fixed order, or that they don't.

**Finite differences and RK45 stay the defaults.** The hub suggests `ETDRK4` when it suits the model and diffusion limits the step.

## Rationale

- One grid for both avoids new cases in results, quantities, sweeps and comparisons.
- Cosine and sine transforms cover the boundaries most models have. Chebyshev methods would allow any boundary values, but need clustered grids and stiffer operators, so they wait until someone needs them.
- MATLAB's `dct` needs a toolbox, so both backends' transforms are checked against each other, with MATLAB's built from `fft`.

## Consequences

- Products of fields alias when the grid is too coarse. We don't filter by default, as reactions aren't always polynomials, and the spectrum check shows the problem.
- With $D$ varying in space, or depending on a species, spectral space still works with RK45 but is stiffer than finite differences.
- Implicit BDF has a dense Jacobian in spectral space, so that pair is refused.
- Symplectic integrators, also in WP3, need a design of their own.

## Order of work

1. Transforms and spectral space with RK45, in both backends, tested on exact solutions with every boundary type.
2. `ETDRK4` with constant diagonal diffusion, tested for fourth order and against RK45, then cross-diffusion.
3. The hub: the choices, the spectrum check, the convergence verdict and the help.

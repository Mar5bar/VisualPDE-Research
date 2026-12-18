# 0009: The hub's convergence checks use chosen levels of a halving sequence

**Status:** accepted (18 December 2026)

## Context

The hub's first convergence check (ADR 0007) always solved again at half and a quarter of a run's spacing. In 2D with RK45 that costs about 16 and 256 times the run (ADR 0008), so checking the Gray–Scott example took over ten minutes, while three spacings give a single observed order with nothing to compare it with. The results were a bare table of largest differences, which says nothing of how they were measured, what the order assumes or whether to trust it.

## Decision

A check covers a range of **levels** $k$, with spacing $h / 2^k$, where $h$ is the run's spacing and the run itself is level 0. Fixed-step methods take time step $\Delta t / 4^k$ on finer levels, for stability, and keep $\Delta t$ on coarser ones, where a larger step could break a stability limit set by the reactions. The user chooses up to two coarser levels ($k < 0$) and up to three finer ones, at least three levels in all; the hub defaults to one of each. Coarser levels are offered on the vertex grid only while every side's number of steps halves exactly, so the grids nest, with at least four steps left; on the web grid, while at least four cells remain. The steps are counted from the run's grid, as the spec's bounds may be expressions. A check can be extended, which keeps the runs already made.

`convergence.json` records `{"levels": {"<k>": "<run>"}, "range": [lo, hi]}`; the first form, `{"runs": [...]}`, is read as levels 0, 1 and 2. When every level is done, the comparison is cached there, with the largest and root-mean-square differences (`compare_solutions` computes both in each backend), their observed orders and each species' largest magnitude. The run list marks each check run with `checkOf` and `level`, and the page lists them under the run they check.

The page shows the changes against $h$ on log–log axes beside lines of slope 1 and 2; a table of spacings, nodes, changes and orders; a verdict per species; the definitions and the assumptions behind them; and every level's solution at the shown time on the run's colour scale, optionally with its pointwise difference from the finest level laid over it in red, on one scale for every level. Its numbers and symbols are typeset with MathJax. `convergence.json` is written whole, through a temporary file, and a comparison is saved only if the check didn't change while it was computed.

## Rationale

- **Ratio 2.** On the vertex grid, when the spacing divides every side, halving keeps every coarse node in the finer grids, so differences are measured at shared points without interpolation; otherwise the finer solutions are interpolated, as on the web grid. Either way the order is a base-2 logarithm. A ratio such as $\sqrt{2}$ gives a finer sequence of spacings, but the grids no longer nest, interpolation error enters each difference, and rounding the number of cells to an integer perturbs the ratio, which makes successive orders noisy. It would also offer little: the extra levels a user wants are best bought cheaply, and coarser levels are the cheap direction.
- **Coarser levels** cost at most a quarter of the run each in 2D, as they keep its time step, while each finer level costs about 16 times the one before with RK45. The default check (one coarser, one finer) adds about 16 times the run's time, against 272 times for the half and quarter spacings, and still gives three spacings. Two coarser and two finer levels give five spacings, and three orders whose agreement shows whether the grids are in the asymptotic regime.
- **Both norms.** In pattern-forming models a feature displaced by a node makes the largest difference of order one while the root mean square stays small; showing both lets a user see which they face.
- **The verdict** states the checks a numerical analyst would make by hand: that the changes shrink, that successive orders agree (to within 0.25), and that the finest change sits well above the adaptive methods' tolerance floor of about $\mathrm{rtol} \max \lvert u \rvert + \mathrm{atol}$. Changes that stall near that floor are put down to the time stepping. The Richardson estimate of the run's error, $d_h / (1 - 2^{-p})$, is given only when the changes shrink and the finest is well above the floor, and it is called rough unless successive orders agree.

## Consequences

- A coarser level of a run whose number of steps is odd isn't offered; such a run can be checked only with finer levels.
- The level limits bound a check's cost: in 2D with RK45, three finer levels cost about $16 + 16^2 + 16^3 \approx 4400$ times the run. The page estimates the time before it starts.
- A check's runs all start at once, and compete for the CPU.

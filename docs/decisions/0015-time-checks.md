# 0015: One finer solve measures a run's error in time

**Status:** accepted (23 December 2026)

## Context

The hub's convergence checks (ADR 0009) refine the grid, and assume that the error in time is negligible. Nothing showed whether it was: the tolerances limit the error of a single step, not the error that has built up by the end, and the browser's methods don't control theirs at all.

## Decision

A finished run has a second, separate check. It solves the same problem on the same grid once more, and compares the two solutions at the end time, by their largest and root-mean-square differences for each species.

- **Adaptive methods** solve again with both tolerances 100 times smaller. The second error is then so much smaller that the difference is the first run's error. A run whose relative tolerance is below $10^{-11}$ is refused, as rounding would limit the second solve.
- **Fixed-step methods** solve again with half the longest step the run took. That can be shorter than its `dt`, as steps are shortened to land on the output times. The error of a method of order $p$ is taken as proportional to $E = \sum h^{p+1}$ over its steps $h$, so the difference is multiplied by $1 / (1 - E_\text{fine} / E_\text{coarse})$. That is $2^p / (2^p - 1)$ when every step is halved.

`time-check.json` in the run's directory records `{"run": "<run>"}`. The run list shows that run under the one it checks, and deleting a run deletes its check. The comparison needs only two frames, so it is made afresh each time.

## Rationale

- **One solve, not a sequence.** The orders of the methods are known, and checking them would cost several more solves. The grid check needs a sequence because the order there depends on the solution's smoothness and on the grids.
- **Separate from the grid check.** Its grids and its time steps change together with fixed-step methods, so it can't tell the two errors apart. This check costs a few times the run at most, whatever the dimension.

## Consequences

- The estimate assumes that errors shrink as the tolerances or the method's order say. They may not where the right-hand side jumps, or when the model amplifies small differences, and the page says so when the error is large.
- When both solves take the same steps, as closely spaced output times can make an adaptive method do, they agree exactly and the check can't measure the error. The page says so.
- White noise is drawn afresh at every step, so a model that uses it can't be checked.
- Scripts need nothing new: solve twice, and pass both solutions to `compare_solutions` or `compareSolutions`.

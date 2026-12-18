# 0008: RK45 is the default time-stepping method

**Status:** accepted (18 December 2026)

## Context

The backends defaulted to BDF (`solve_ivp`'s `BDF` with a sparse Jacobian pattern in Python, `ode15s` in MATLAB). BDF copes with stiffness, but each step factorises a sparse matrix, and in Python that is SciPy's serial SuperLU, whose cost grows faster than the number of nodes in 2D. Profiling the hub's Gray–Scott example at spacing 0.5 put 79% of the time in that factorisation and under 4% in the right-hand side.

Most models brought from VisualPDE are only mildly stiff at the resolutions users start with, since the browser itself steps them explicitly. Solved to $t = 2000$, the example took 0.8 s with RK45 and 29.5 s with BDF at spacing 1, and 5.3 s with RK45 and several minutes with BDF at spacing 0.5, with the same result.

## Decision

Without a method from the caller or the spec's `solver.method` hint, every backend uses **RK45** (`solve_ivp`'s `RK45`, `ode45`), with the same tolerances as before (relative $10^{-6}$, absolute $10^{-9}$). BDF stays available under its name. The hub offers RK45 as the default and BDF beside it, and its help explains when to choose which.

## Rationale

- Speed first: a user's first run should finish quickly, and a slow default discourages convergence checks.
- RK45 is adaptive, so on a stiff problem it stays stable and accurate; it only becomes slow, which the user sees in the progress and can fix by choosing BDF. A wrong default costs time, not correctness.
- Both backends' RK45 is the Dormand–Prince pair, so the default still means the same in every backend (ADR 0005).

## Consequences

- Stiff problems, such as fast diffusion on a fine grid, are slow by default. RK45's stable step shrinks like $h^2/D$, so each halving of the spacing costs about four times as many steps, and a convergence check's finest run about 256 times the original's work in 2D. The help says to switch to BDF when progress crawls.
- Scripts that relied on the default getting BDF must now ask for it.

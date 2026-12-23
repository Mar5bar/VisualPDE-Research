# 0019: Optimisation

**Status:** accepted (23 December 2026)

## Context

Each backend's code was written to be simple, and none had been profiled. We timed nine presets' right-hand sides and the Gray–Scott example with each method, in Python and Julia. MATLAB couldn't be run at the time.

## Decision

**In Python:**

- The Jacobian's sparsity pattern is found when an implicit method first asks for it. It took most of the time that `discretise` did.
- Fluxes are added to the rate in place, and a constant diffusion coefficient isn't averaged between nodes.
- On a mask, only the nodes on its edges are treated specially.
- Parts of the equations that never change, such as a drawn geometry, are computed once. Those that are repeated are computed once per evaluation.
- Whole powers are multiplied out, as NumPy takes a logarithm for all but the square.
- `BDF` orders the unknowns by minimum degree on $A + A^T$, which leaves half the non-zeros of SciPy's default.
- `ETDRK4` uses real transforms.

**In Julia:**

- The Jacobian's pattern holds only what each equation reads, species by species. The solver factorises every entry of the pattern, zero or not, whereas SciPy drops the zeros. So Python keeps its simpler, wider pattern.
- Parts of the equations that never change are computed once. They are named rather than written into the code as numbers, so that a sweep doesn't compile each run again.
- Loops over nodes skip bounds checks, and a constant diffusion coefficient isn't averaged.

**In MATLAB,** only what is simple and helped the others: the pattern is found on demand (`ode.jacSparsity()`), and a constant diffusion coefficient skips the flux form, to which it is equal at every node.

In every backend, the coefficients of `ETDRK4` use half of the circle they are averaged over, as the rest gives the conjugates.

**Tried and rejected:**

- *Threads within Julia's right-hand side.* Each loop is too short: four threads gained at most 15%, and eight were often slower than one. Sweeps still use a thread for each run.
- *FFTW's measured plans.* They take up to 0.4 s to make and are rarely faster.
- *An iterative linear solver for `BDF` in Julia.* GMRES was 12 times faster on Gray–Scott, but without a preconditioner it can fail on stiffer problems, which are what `BDF` is for.
- *Sharing repeated terms within one expression in Python.* It gained nothing.

## Consequences

Times on a 10-core M1 Max, before and after:

| | Python | Julia |
| --- | --- | --- |
| Setting up `GrayScott` | 124 → 13 ms | 2 → 2 ms |
| Setting up `wavesAddedGeometry`, a mask with $10^6$ nodes | 1559 → 49 ms | 51 → 63 ms |
| One rate of `GrayScott` | 2.4 → 1.2 ms | 0.52 → 0.41 ms |
| One rate of `CatGasNozzle` | 21.4 → 9.2 ms | 5.4 → 3.8 ms |
| One rate of `wavesAddedGeometry` | 26.1 → 10.2 ms | 15.1 → 11.3 ms |
| Gray–Scott example, `RK45`, spacing 0.5, $t = 1000$ | 3.3 → 1.9 s | 0.77 → 0.64 s |
| The same, `ETDRK4`, spacing 1, $t = 2000$ | 4.0 → 2.3 s | 1.7 → 1.3 s |
| The same, `BDF`, spacing 1, $t = 300$ | 11.4 → 5.4 s | 5.7 → 2.4 s |

- The rates of every preset are unchanged but for rounding, on both kinds of grid.
- Parts that are repeated or never change take a field of memory each.

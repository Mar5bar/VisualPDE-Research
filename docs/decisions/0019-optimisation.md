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

- Models that suit it have one loop for the whole right-hand side (`kernel.jl`), which finds every species' rate at a node straight from the unknowns. The general method makes a pass over whole fields for each term, and spends most of its time moving memory. The nodes near the ends take their neighbours from the general method's ghosts, so the two give the same rates. The loop suits 152 of the 226 presets that can be solved: those on a box whose species are all dynamic, without white noise, integrals or values elsewhere, and in finite differences. Species that disagree on which axes are periodic also need the general method.
- With several threads, large grids share out that loop and the arithmetic of `rungeKutta4`. The runs of a sweep don't, as they have a thread each already.
- `ETDRK4` uses real FFTs where every axis is periodic, and finds its coefficients once for each distinct rate.

**In MATLAB,** only what is simple and helped the others: the pattern is found on demand (`ode.jacSparsity()`), and a constant diffusion coefficient skips the flux form, to which it is equal at every node.

In every backend, the coefficients of `ETDRK4` use half of the circle they are averaged over, as the rest gives the conjugates.

**Tried and rejected:**

- *Threads for each loop of Julia's general method.* The loops are too short: four threads gained at most 15%, and eight were often slower than one.
- *FFTW's measured plans.* They take up to 0.4 s to make and are rarely faster.
- *An iterative linear solver for `BDF` in Julia.* GMRES was 12 times faster on Gray–Scott, but without a preconditioner it can fail on stiffer problems, which are what `BDF` is for.
- *Sharing repeated terms within one expression in Python.* It gained nothing.

## Consequences

Times on a 10-core M1 Max, before and after:

| | Python | Julia |
| --- | --- | --- |
| Setting up `GrayScott` | 124 → 13 ms | 2 → 6 ms |
| Setting up `wavesAddedGeometry`, a mask with $10^6$ nodes | 1559 → 49 ms | 51 → 64 ms |
| One rate of `GrayScott` | 2.4 → 1.2 ms | 0.52 → 0.13 ms |
| One rate of `CatGasNozzle` | 21.4 → 9.2 ms | 5.4 → 1.9 ms |
| One rate of `wavesAddedGeometry` | 26.1 → 10.2 ms | 15.1 → 10.0 ms |
| Gray–Scott example, `RK45`, spacing 0.5, $t = 1000$ | 3.3 → 1.9 s | 0.77 → 0.40 s |
| The same, `ETDRK4`, spacing 1, $t = 2000$ | 4.0 → 2.3 s | 1.7 → 0.9 s |
| The same, `BDF`, spacing 1, $t = 300$ | 11.4 → 5.4 s | 5.7 → 2.4 s |

The single loop and what came with it account for these changes to one step of `rungeKutta4` in Julia, on one thread:

| Model | Before | After |
| --- | --- | --- |
| Gray–Scott example, spacing 1 | 0.25 ms | 0.11 ms |
| The same, spacing 0.5 | 0.86 ms | 0.35 ms |
| The same, spacing 0.25 | 3.6 ms | 1.6 ms |
| `GrayScott` | 2.4 ms | 0.87 ms |
| `CatGasNozzle` | 16.2 ms | 8.6 ms |

Four threads took `CatGasNozzle` to 6.0 ms and the finest Gray–Scott grid to 1.1 ms. More didn't help.

- Compiling the single loop makes a run start 0.06 s later for Gray–Scott, and about 0.4 s for `CatGasNozzle`.
- The rates of every preset are unchanged but for rounding, on both kinds of grid.
- Parts that are repeated or never change take a field of memory each.

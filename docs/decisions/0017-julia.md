# 0017: The Julia backend

**Status:** accepted (23 December 2026)

## Context

WP3 asks for a port of the core to Julia. The spec (ADR 0002), the fixtures (ADR 0004) and the run directory (ADR 0005) already say what a backend must do. This records what differs in Julia, and why.

## Decision

**It is a package in its own right,** to be published in Julia's General registry from `julia/`. So it has a documented Julia API, examples, and tests that need nothing outside that folder, and `ODEProblem(ode)` gives a semi-discretised model to any solver in DifferentialEquations.jl. The hub is one of its users: it calls `app/main.jl`, which only wraps the package.

**It has the same structure, names and meaning as Python's package,** except where Julia needs otherwise:

- **The right-hand side works in place.** `SemiDiscrete` is a struct that holds the arrays it needs, not a set of closures, so evaluating it allocates almost nothing and the integrators are compiled once for all models. An object can't be shared between threads.
- **Expressions are compiled to loops over the nodes,** with RuntimeGeneratedFunctions. A small parser of our own reads them, as Julia's differs from the web's syntax: it refuses `2.*x`, reads `2u` as a product, and can't use names such as `end`.
- **Undefined values are NaN,** as in the other backends. Julia's own `sqrt(-1.0)` and `(-1.0)^0.5` throw errors.
- **Fields are indexed `[x, y, time]`,** the order in which Julia stores arrays.

**Methods.** `RK45` is `DP5`, the Dormand–Prince pair that the other backends use, and `BDF` is `FBDF` with the Jacobian's sparsity pattern and finite differences.

**Packages that are slow to load are optional.** Loading `BDF`'s takes over a second, and the one that reads images nearly half a second, so each belongs to a package extension. A script asks for one with `using OrdinaryDiffEqBDF` or `using PNGFiles`. `app/main.jl` loads those that a run may need.

**A sweep solves a run on each thread** (ADR 0012) of one process, so the packages load once. Each run has its own `SemiDiscrete`.

**The hub's first Julia run installs the packages,** in an environment of their own in `julia/app/`. `main.jl` does so under a lock file, and says so in the log. It then leaves a stamp, `installed.txt`, and repeats the installation only if Julia's version or the lists of packages change.

**It is built in stages,** and refuses what it can't solve yet: boxes with finite differences first, then algebraic species, masks and extensions, then sweeps, then spectral space, `ETDRK4` and `symplectic`.

## Consequences

These times are for whole runs on an 8-core Apple laptop, and include starting up. The solve itself is in brackets.

| Run | Julia | Python |
| --- | --- | --- |
| Heat example | 1.7 s (0.2 s) | 1.2 s (0.5 s) |
| Gray–Scott example, spacing 1, $t = 2000$ | 2.3 s (0.8 s) | 1.6 s (0.9 s) |
| Gray–Scott example, spacing 0.5, $t = 2000$ | 3.6 s (2.1 s) | 7.1 s (6.4 s) |

- A run takes about 1.5 s to start, or 4 s with `BDF`, nearly all of it loading packages. So Julia pays off for runs that take Python more than a few seconds.
- White noise and random fields need our own Mersenne Twister, as Julia's gives different numbers from NumPy's and MATLAB's for the same seed.
- An image's gamma is ignored, as in the other backends. PNGFiles would otherwise correct for it.

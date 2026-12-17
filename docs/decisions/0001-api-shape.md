# 0001: User-facing API shape

**Status:** proposed (from the 2024 scope discussion; revisit in the planning meeting)

## Context

All backends (MATLAB, Python, later Julia) should share one architecture. Documentation can then be shared, and users can move between languages without relearning concepts.

## Proposal

The pipeline separates the mathematics from the numerics:

```
spec = load_spec("problem.json")          # dict/struct matching spec/ (ADR 0002)
prob = Problem(spec)                      # maths only: parsed expressions, no numerics
ode  = discretise(prob, spacing=0.5)      # method-of-lines semi-discretisation (+ BCs, ICs)
sol  = solve(ode, method="BDF", t_end=100)

plot(sol)                                 # final state
animate(sol)
res = convergence_test(prob, spacings=[1, 0.5, 0.25], method="BDF")
plot(res)
```

| Object | Holds | Doesn't hold |
| --- | --- | --- |
| `spec` | The JSON content, one-to-one | Anything not in the file |
| `Problem` | The PDE system: species, parsed expressions, domain, BCs and ICs | Any numerical choice |
| `ode` (semi-discrete) | Grid, operators, RHS function, Jacobian sparsity, initial vector | Time integration choices |
| `solver` options | Integrator, step size and tolerances | The model |
| `sol` | Solution at the output times, grid and metadata (including what was used) | — |

Numerical choices can come from the spec's optional `discretisation` and `solver` hints, or be overridden in code. Overrides always win.

## Resolved from the 2024 discussion

- `t_end` lives in the spec (`time.end`) and can be overridden when calling `solve`.

## Resolved since

- Names follow each language's conventions: snake_case in Python, camelCase in MATLAB's `+visualpdeResearch` package. Spec keys stay camelCase.
- Solutions will be stored in HDF5, in the layout of ADR 0005.

## Open questions

- Should `convergence_test` take a `Problem` (re-discretising internally) or a family of `ode`s?

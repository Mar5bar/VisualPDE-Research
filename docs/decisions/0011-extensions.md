# 0011: Random fields, images, integrals and the rest of the web's language

**Status:** accepted (23 December 2026)

## Context

107 of the 233 presets use something the spec didn't define, listed in `features`, and both backends refused them. ADR 0010 also left out masks that change in time.

## Decision

**The spec defines these extensions** (version 0.1.2), and `spec/README.md` says what each means. `features` still lists the ones a problem uses, and a code refuses only those it doesn't support. The names haven't changed, so specs already exported run as they are. Two optional fields are new: `random.seed`, and `images`, which embeds each image as a PNG data URI so that a spec needs no other files.

**Random initial conditions don't depend on the grid.** `RAND` and `RANDN` are drawn on the grid of the spec's own spacing and interpolated linearly onto any other. A convergence check then compares solutions of one problem. Both backends draw from the Mersenne Twister with the same seed, `x` varying fastest, and take `RANDN` from the inverse of the normal distribution, so they start from the same field. It isn't the browser's field, whose generator runs on the GPU.

**White noise is Euler–Maruyama only.** `WhiteNoise` is a normal field redrawn every step with variance $1/(\Delta t\,V)$, where $V$ is the volume of a node's cell. Other schemes would need a different scaling, so they are refused. Each grid sees different noise, so convergence checks are refused too.

**Integrals use the grid's own quadrature:** the trapezium rule on the vertex grid, and cells of equal volume on the web grid, as in the browser. On a masked domain they cover the nodes inside.

**Values elsewhere,** `u[X, Y]`, are interpolated linearly, wrapping on periodic axes and holding the end value on others.

**A mask that changes in time is evaluated at every right-hand side.** All the box's nodes stay unknowns. After each step, those outside are set to their value there (ADR 0010), so a node that joins the domain starts from it, as in the browser. This makes the right-hand side discontinuous in time, so only the fixed-step schemes are allowed.

Problems with white noise or a moving mask default to `forwardEuler`.

## Consequences

- With their images attached, 229 of the 233 presets take steps in Python. `docs/known-gaps.md` lists the other four.
- The fixtures don't include images, so presets that use them are skipped in the tests.
- `Int(u)` and `u[X, Y]` couple distant nodes, which would fill the Jacobian. The sparsity pattern leaves them out, so BDF's Newton iteration is only approximate for them: it converges to the same solution, perhaps in smaller steps.
- The solution near a moving boundary is first order in space and time at best.
- Python needs Pillow to read images.

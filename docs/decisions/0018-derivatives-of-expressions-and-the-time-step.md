# 0018: Derivatives of expressions, and equations that use the time step

**Status:** accepted (23 December 2026)

## Context

The website differentiates whole expressions, such as `(D*u_x)_x`, has second-order one-sided derivatives (`u_xf2`), and lets equations use its time step `dt`. Its 42 flow presets use the last two, with `clamp` and `smoothstep`: they hold the fluid still inside walls by relaxing it to rest over one time step, `-chi*u/dt`.

## Decision

**`dt` is the length of the step being taken, so only methods with fixed steps can use it:** the browser's four and `symplectic`. Adaptive methods are refused, as `dt` would then depend on their error control. A step shortened to land on an output time has its own, shorter `dt`. Stages of one step share it. Outputs see the run's nominal `dt`. Initial conditions, boundary values and masks can't use it.

- These models default to `rungeKutta4`. The flow presets have waves of pressure, for which forward Euler is unstable at any step.
- `symplectic` can't choose the step of equations that depend on it, so it must be given one.
- The equations change with the step. A finer step solves a slightly different problem, and the checks of the error in time and space measure that change too.

`dt` has its own name in `features`, `timeStep`, so that a code that knows only `dx` refuses it.

**A derivative of an expression is a difference of the expression, evaluated half a step either side,** as on the website: $(E)_x = (E|_{x + h/2} - E|_{x - h/2})/h$. The coordinates move, and a species between two nodes is the mean of its values at them. So `(u)_x` is `u_x`, `(u)_xx` is `u_xx`, and `(D*u_x)_x` is the conservative flux form. `f`, `b`, `f2` and `b2` take one-sided differences over whole steps. Suffixes compose: `(E)_xy` is `((E)_x)_y`. `dx`, `t` and `Int(...)` don't move.

**Nodes beyond a boundary extend the ghosts of ADR 0010 further out:**

- *Periodic:* the node one period away.
- *Neumann and Robin:* $m$ steps out, the mirror image plus $2mhg$.
- *Dirichlet:* quadratic extrapolation. (The website reflects through the boundary value instead.)
- *Ghost:* the value given, however far out.
- *Corners:* the ghosts across $y$ are found first, then those across $x$ from them, with the sides' data extrapolated quadratically past their ends.
- *Masks:* the same from node to node, never reading a value outside for a Neumann or Robin species. The website reads such values where only a diagonal neighbour is outside.

**Refused:** derivatives of random fields and white noise, derivatives of species in boundary values, and, in spectral space, everything but `u_x`, `u_xx` and their like.

`clamp`, `smoothstep` and `atan(y, x)` join the functions that every code must have. They mean the same as in GLSL.

## Consequences

- All 42 flow presets run in Python.
- A diffusion coefficient written as `(D*u_x)_x` is read between the nodes, whereas the `diffusion` matrix averages it from the nodes. Both are second order. At a Neumann or Robin end, the matrix's scheme uses a half cell and the derivative a mirror image, so they differ there too.
- `u_xf2` near a side that isn't periodic reads the ghosts above. The website does the same for Neumann and Robin conditions, but reflects through a Dirichlet value, so results differ slightly next to such a side.
- Wide stencils widen the Jacobian's pattern, which makes `BDF` dearer. Its pattern covers them.
- On a mask, a mixed derivative at the boundary uses the normal derivative at the node itself, so it is less accurate there where that varies.

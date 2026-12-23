# The VisualPDE Research problem specification

**Status: draft v0.1.4.** Expect breaking changes before 1.0. The schema is
[`visualpde-research.schema.json`](visualpde-research.schema.json), and every code in this repository
reads this format.

The spec describes *the mathematical problem*, not *how to solve it*. Numerical choices (method,
step sizes, tolerances) are hints at most (`discretisation`, `solver`), and codes are free to
override them. That is the point: users explore how results depend on these choices.

## The PDE system

With $N$ species $u_1, \dots, u_N$, each species satisfies one of

$$
\tau_i \frac{\partial u_i}{\partial t} = \sum_{j=1}^N \nabla\cdot\left(D_{ij} \nabla u_j\right) + f_i
\qquad \text{(dynamic)},
$$

$$
\tau_i u_i = \sum_{j=1}^N \nabla\cdot\left(D_{ij} \nabla u_j\right) + f_i
\qquad \text{(algebraic)},
$$

where the timescales $\tau_i$, diffusion coefficients $D_{ij}$ and reaction terms $f_i$ are expressions
that may depend on space, time, the species and the parameters. Algebraic species have $D_{ii} = 0$.

## Fields

| Field | Meaning |
| --- | --- |
| `specVersion` | Semantic version of this spec. Codes must reject major/minor versions they don't know. |
| `title` | Human-readable name. |
| `domain.dimension` | 1, 2 or 3. |
| `domain.bounds` | `[min, max]` per dimension, in the order x, y, z. Numbers or constant expressions. |
| `domain.shape` | `box`, or `mask`: the part of the box where `domain.mask.indicator > 0`. |
| `discretisation` | `method` (currently only `finiteDifference`) and the grid `spacing`, which is a hint. `webPoints` is informational: the web simulates on `webPoints × spacing`, which is slightly smaller than `bounds` when the domain is not a whole number of grid steps (the converter warns about this). |
| `parameters` | `name → {value, range?}`. `value` is a constant expression, which may refer to other parameters. `range` (`min`, `max`, optional `step`) suggests a range for exploration and sweeps. |
| `substitutions` | `name → expression` macros, expanded textually. Unlike parameters, these may depend on `x`, `t` and the species. |
| `species[]` | `name`, `kind` (`dynamic`/`algebraic`), `timescale` (default `"1"`), `reaction`, `initialCondition`, `boundaryConditions`. |
| `species[].boundaryConditions` | One per side of the domain, keyed by side: `left`/`right` (x), `bottom`/`top` (y), `front`/`back` (z). Each is `{type, value}` with `type` one of `periodic`, `dirichlet` ($u = g$), `neumann` ($\partial u/\partial n = g$), `robin` ($\partial u/\partial n = g(u)$) or `ghost` (an [extension](#extensions)). |
| `diffusion` | An $N\times N$ matrix of expressions. In 2D or 3D, an entry can also be a list of one expression per dimension (diagonal anisotropy). |
| `time` | `start`, `end` (or `null` for open-ended) and optional `outputTimes`. |
| `solver` | Optional hints: `method`, `dt`, `rtol`, `atol`. |
| `outputs` | How to show the solution by default, as the web's active view does: `plot`, the expression to visualise; `colourmap`, one of the web's colour map names (`turbo`, `viridis`, `diverging`, …; codes fall back to their own default for a name they don't know); `flipColourmap`; and `colourRange`, either `[min, max]` (numbers or constant expressions, such as `[-U, U]`) for the plotted expression, or `"auto"` to fit the range to each frame as it is shown. All optional. |
| `random` | Optional `seed` for the random fields and white noise, a positive integer (default 1). |
| `images` | The images `I_S` and `I_T`, as PNG data URIs. |
| `initialState` | A saved state that species start from, in place of their `initialCondition`: `points`, the number of equal cells along each dimension, and `values`, which gives by name each species' values at the cells' centres, as little-endian 32-bit floats in base64 with `x` varying fastest. They are interpolated linearly. A species that it leaves out starts from its `initialCondition`. |
| `features` | The [extensions](#extensions) the problem uses. Codes must refuse one they don't support. |
| `provenance` | Where the problem came from. `web.timesteppingScheme` and `web.dt` allow like-for-like comparison with the browser. |
| `_*` | Keys that start with an underscore are informational (e.g. `_warnings`, `_exactSolution`) and codes ignore them. |

## Expression language

Expressions use the VisualPDE web syntax, so that they can be copied straight from the website.

- **Arithmetic:** `+ - * /`, `^` for powers, and parentheses. Write `(cos(x))^2`, not `cos(x)^2`.
- **Constants and coordinates:** `pi`, `e`, `x`, `y`, `z`, `t`.
- **Domain size:** `L_x`, `L_y`, `L_z` (side lengths), `L` (the longest side), `L_min` (the shortest side).
- **Names:** the parameters, the substitutions and the species.
- **Functions:**
  - `sin cos tan asin acos atan exp log sqrt sinh cosh tanh`, `abs`, `sign`, `floor` and `ceil`;
  - `fract(s)`, the fractional part `s - floor(s)`, and `pow(a,b)`, the same as `a^b`;
  - `atan(y,x)`, the angle of the point $(x, y)$;
  - `min(a,b)`, `max(a,b)`, `mod(a,b)`, and `clamp(s,a,b)`, the value in $[a, b]$ nearest to `s`;
  - `smoothstep(a,b,s)`, which rises from 0 at `s = a` to 1 at `s = b` as $3r^2 - 2r^3$, where $r = (s-a)/(b-a)$;
  - `step(a,s)`, which is 1 where `s >= a` and 0 elsewhere, and `mix(a,b,s)`, which is `a*(1-s) + b*s`;
  - `round` (halves go away from zero), `trunc`, `exp2`, `log2`, `inversesqrt`, `asinh`, `acosh` and `atanh`;
  - `H(s)` and `H(s, a)`, a Heaviside step at 0 or at `a`, smoothed (smoothstep) over a distance of 0.01 either side of it;
  - `ind(condition)`, which is 1 if the condition holds and 0 otherwise;
  - `Bump(X,Y,r)` and `Gauss(X,Y,s[,s_y[,rho]])`.
- **Derivatives of species:** first derivatives `u_x`, `u_y` (centred by default) and second derivatives `u_xx`, `u_yy`. Species names therefore shouldn't end in `_` and then only `x` and `y`, such as `_x` or `_xy`.

### Extensions

Every code must support the language above. These extensions are optional, and a problem lists those it uses in `features`:

| In `features` | Syntax | Meaning |
| --- | --- | --- |
| `randomInInitialCondition` | `RAND`, `RANDN` | Fields of independent random values at each node: uniform on $(0, 1)$, or standard normal. The same name always means the same field. `RAND_1` is `RAND`, and `RAND_2` to `RAND_4` are independent of it; likewise `RANDN`. Initial conditions only. `random.seed` selects the values, and should give the same ones on every grid. |
| `whiteNoise` | `WhiteNoise` | Space-time white noise of unit intensity, for the equations of dynamic species: a normal field redrawn at every step with variance $1/(\Delta t\,V)$, where $V$ is the cell's volume. `WhiteNoise_2` to `WhiteNoise_4` are independent of it. |
| `images`, `imagesInInitialCondition` | `I_S`, `I_T(x/2, y)` | The images in `images`, stretched over the domain's bounds, here or at a given point. A value is the mean of red, green and blue, from 0 to 1, at the nearest pixel. `I_SR`, `I_SG`, `I_SB` and `I_SA` are the channels. Points beyond an edge take the value there. |
| `integral` | `Int(f)` | The integral of $f$ over the domain. Not in initial or boundary conditions. |
| `nonLocal` | `u[X, Y]` | The value of `u` at the point $(X, Y)$, interpolated linearly. It wraps on periodic axes and otherwise holds the value at the end. In 1D, `Y` is ignored. Not in initial or boundary conditions. |
| `oneSidedDerivative` | `u_xf`, `u_xb` | First-order forward and backward differences. |
| `secondOrderOneSidedDerivative` | `u_xf2`, `u_xb2` | Second-order forward and backward differences, from three nodes. |
| `expressionDerivative` | `(D*u_x)_x`, `u_xy` | Derivatives of an expression in brackets, or of a function (`sin(u)_x`), and mixed or higher derivatives of a species. The suffix is a sequence of `x` and `y`, each optionally followed by `f`, `b`, `f2` or `b2` for a one-sided difference. A code may discretise the centred ones as it likes, to second order or better. Random fields have no derivatives. |
| `timeStep` | `dt` | The length of the time step being taken, in the equations of a problem to be solved with fixed steps. A code must refuse to solve it with a method that adapts its steps. Not in initial or boundary conditions. |
| `gridSpacing`, `gridSpacingInInitialCondition` | `dx`, `dy` | The grid spacing. |
| `initialStateFile` | | The problem starts from the state in `initialState`. |
| `ghostBCs` | `{"type": "ghost"}` | A boundary condition whose `value` is that of the node one grid step beyond the side. |

`interior` and `exterior` are 1 on the grid's inner and outermost nodes respectively, and 0 elsewhere. They aren't listed in `features`.

A code must refuse a feature it doesn't support. The converter also lists what the web allows but this spec doesn't define, so that codes refuse it by name:

- `webFunctions`: any other function that the web's shaders have, such as `dot` and `length`.

## Masked domains

With `domain.shape` set to `mask`, the domain is the part of the box where `domain.mask.indicator` is positive. The indicator may use the coordinates, the constants, `t` and dynamic species.

- A Dirichlet value holds everywhere outside, so it must be the same on every side.
- A Neumann or Robin condition applies on the mask's boundary, with the condition of the side it faces.
- Periodic and ghost conditions aren't allowed.
- When a mask changes in time, points that join the domain start from the value outside: the Dirichlet value, or zero.

ADRs [0010](../docs/decisions/0010-algebraic-species-masks-and-periodicity.md), [0011](../docs/decisions/0011-extensions.md) and [0018](../docs/decisions/0018-derivatives-of-expressions-and-the-time-step.md) say how the codes here discretise all this.

## Versioning

- The converter in the VisualPDE repo (`sim/scripts/RD/research_export.js`, constant `SPEC_VERSION`)
  and this schema change **together**.
- A **patch** version adds clarifications or optional fields. A **minor** version (while below 1.0) may break things.
- After any change, regenerate the fixtures with `scripts/sync_fixtures.sh`.

# The VisualPDE Research problem specification

**Status: draft v0.1.1.** Expect breaking changes before 1.0. The schema is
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
| `parameters` | `name → {value, range?}`. `value` is a constant expression, which may refer to earlier parameters. `range` (`min`, `max`, optional `step`) suggests a range for exploration and sweeps. |
| `substitutions` | `name → expression` macros, expanded textually. Unlike parameters, these may depend on `x`, `t` and the species. |
| `species[]` | `name`, `kind` (`dynamic`/`algebraic`), `timescale` (default `"1"`), `reaction`, `initialCondition`, `boundaryConditions`. |
| `species[].boundaryConditions` | One per side of the domain, keyed by side: `left`/`right` (x), `bottom`/`top` (y), `front`/`back` (z). Each is `{type, value}` with `type` one of `periodic`, `dirichlet` ($u = g$), `neumann` ($\partial u/\partial n = g$), `robin` ($\partial u/\partial n = g(u)$) or `ghost` (web-only, not portable). |
| `diffusion` | An $N\times N$ matrix of expressions. In 2D or 3D, an entry can also be a list of one expression per dimension (diagonal anisotropy). |
| `time` | `start`, `end` (or `null` for open-ended) and optional `outputTimes`. |
| `solver` | Optional hints: `method`, `dt`, `rtol`, `atol`. |
| `outputs` | How to show the solution by default, as the web's active view does: `plot`, the expression to visualise; `colourmap`, one of the web's colour map names (`turbo`, `viridis`, `diverging`, …; codes fall back to their own default for a name they don't know); `flipColourmap`; and `colourRange`, either `[min, max]` (numbers or constant expressions, such as `[-U, U]`) for the plotted expression, or `"auto"` to fit the range to each frame as it is shown. All optional. |
| `features` | Web-only features the problem uses that this spec doesn't define yet. Codes should refuse or warn. |
| `provenance` | Where the problem came from. `web.timesteppingScheme` and `web.dt` allow like-for-like comparison with the browser. |
| `_*` | Keys that start with an underscore are informational (e.g. `_warnings`, `_exactSolution`) and codes ignore them. |

## Expression language

Expressions use the VisualPDE web syntax, so that they can be copied straight from the website.

- **Arithmetic:** `+ - * /`, `^` for powers, and parentheses. Write `(cos(x))^2`, not `cos(x)^2`.
- **Constants and coordinates:** `pi`, `e`, `x`, `y`, `z`, `t`.
- **Domain size:** `L_x`, `L_y`, `L_z` (side lengths), `L` (the longest side), `L_min` (the shortest side).
- **Names:** the parameters, the substitutions and the species.
- **Functions:**
  - `sin cos tan exp log sqrt sinh cosh tanh` and `abs`;
  - `min(a,b)`, `max(a,b)`, `mod(a,b)`;
  - `H(s)` and `H(s, a)`, a Heaviside step at 0 or at `a`, smoothed (smoothstep) over a distance of 0.01 either side of it;
  - `ind(condition)`, which is 1 if the condition holds and 0 otherwise;
  - `Bump(X,Y,r)` and `Gauss(X,Y,s[,s_y[,rho]])`.
- **Derivatives of species:** first derivatives `u_x`, `u_y` (centred by default) and second derivatives `u_xx`, `u_yy`. Species names therefore shouldn't end in `_x`, `_y`, `_xx` or `_yy`.

The following web features are **not yet defined** by the spec. They appear in `features` when used:
- `Int(...)`, a domain integral;
- `RAND`, `RANDN` and `WhiteNoise`, random fields;
- `I_S` and `I_T`, images;
- `u[x,y]`, non-local evaluation;
- one-sided derivatives (`u_xf` and so on);
- explicit `dx`, `dy` and `dt`;
- ghost boundary conditions;
- initial states loaded from a file.

When a feature appears only in the initial conditions, it is reported with an `InInitialCondition` suffix. Such features are usually easier to support.

## Versioning

- The converter in the VisualPDE repo (`sim/scripts/RD/research_export.js`, constant `SPEC_VERSION`)
  and this schema change **together**.
- A **patch** version adds clarifications or optional fields. A **minor** version (while below 1.0) may break things.
- After any change, regenerate the fixtures with `scripts/sync_fixtures.sh`.

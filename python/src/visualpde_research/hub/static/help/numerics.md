# Numerical choices

The website solves each model fast enough to watch, so it uses a fixed grid and simple time steps. The research backends let you choose, and record each choice in the results.

## Grid spacing

The editor's **Domain** panel shows the size of the domain, and how many points the grid has at the spacing you choose.

Space is divided into a grid of points this far apart, and derivatives are replaced by second-order finite differences. Halving the spacing makes the error about four times smaller, but it doubles the number of points along each side (four times as many in 2D), and the solve takes longer still.

**To check a result,** use **Check convergence** below it. The hub solves the model again on coarser and finer grids, doubling or halving the spacing each time, with the same settings otherwise, and compares the solutions at the end time. Choose how many of each:

- **Finer grids** test the run directly, but they are expensive. In 2D, each halving gives four times the nodes, and an explicit method such as RK45 also needs about four times the steps, so each finer grid takes about 16 times as long as the one before. The panel estimates the time before you start.
- **Coarser grids** are cheap, at most a quarter of the time each in 2D (half in 1D), and still show how the changes shrink. They keep the run's time step, as a larger one could break a stability limit set by the reactions. On the default grid they are offered only while every side's number of steps can be halved exactly, so that the grids nest, and on either grid only while at least four steps remain.

At least three spacings are needed in all, to estimate an order. A check can be extended later, and keeps the runs it has.

### What the numbers mean

Write $u_h$ for the solution with spacing $h$ at the end time, and $\mathcal{G}$ for the nodes of the coarsest grid in the check. The **change** between successive spacings is

$$d_h = \max_{x \in \mathcal{G}} \lvert u_h(x) - u_{h/2}(x) \rvert \quad\text{or}\quad d_h = \Big( \frac{1}{\lvert \mathcal{G} \rvert} \sum_{x \in \mathcal{G}} \lvert u_h(x) - u_{h/2}(x) \rvert^2 \Big)^{1/2},$$

the largest or the root-mean-square difference: the discrete norms $\lVert u_h - u_{h/2} \rVert_\infty$ and $\lVert u_h - u_{h/2} \rVert_2 / \sqrt{N}$ on $\mathcal{G}$, with $N = \lvert \mathcal{G} \rvert$ nodes. The second approximates $\lVert u_h - u_{h/2} \rVert_{L^2} / \lvert \Omega \rvert^{1/2}$ on the domain $\Omega$. On the default grid, when the spacing divides every side, the finer grids contain every node of the coarser ones, so values are compared at the same points. Otherwise, and on the browser's grids, which never nest, the finer solutions are interpolated onto $\mathcal{G}$: linearly, or from their Fourier series with spectral derivatives.

If the error behaves like $u_h - u \approx C h^p$ as $h \to 0$, with $C$ independent of $h$, then $d_h \approx (1 - 2^{-p}) \lVert C \rVert h^p$, so each halving divides the change by $2^p$. From three successive spacings, the **observed order** is

$$p = \log_2 \frac{d_h}{d_{h/2}}.$$

The finite differences here are second order, so expect $p \approx 2$. Spectral derivatives have no fixed order: the changes should fall ever faster until they reach the time-stepping tolerance. On the browser's grid the domain changes slightly with the spacing, so expect an order nearer 1. On the panel's log–log plot, the changes then lie along a line of slope $p$, beside dashed lines of slope 1 and 2.

The **error of the run** then follows by Richardson extrapolation: $\lVert u_h - u \rVert \approx d_h / (1 - 2^{-p})$ from the change to the next finer run, or $d_{2h} / (2^p - 1)$ from the next coarser one if there is no finer run.

### When to trust them

All of this holds only in the **asymptotic regime**, where the $C h^p$ term dominates the error. The panel checks the signs, and says what it finds:

- The changes must shrink as $h$ does. If they don't, the grids are too coarse to resolve the solution, and no order or error can be estimated.
- Successive orders should agree; the panel asks for agreement to within 0.25. With only three spacings there is a single order and nothing to compare it with, so add a level to be sure.
- The error in time must be negligible. RK45 and BDF control it only to their tolerances, so changes below about $\mathrm{rtol} \max \lvert u \rvert + \mathrm{atol}$ show the time stepping rather than the grid. The panel says when the finest change is within ten times this, and then gives no error. With one of the browser's methods, the time step is divided by four at each halving, which keeps the method stable and its error in time about the size of its error in space with finite differences. With spectral derivatives the error in time soon dominates, so check those with RK45 or ETDRK4.

The panel gives this run's error only when the changes shrink and the finest is well above the tolerance. When successive orders agree it states the error; with a single order, or orders that disagree, it calls the estimate rough.

Models that form patterns can amplify small differences over time. A spot that moves by a node makes the largest difference big while the root mean square stays small, so compare both measures. The snapshots under the plot show every grid's solution at the time on the slider, on the same colour scale, which makes such differences easy to see. **Show where each grid differs from the finest** greys each solution and lays red over it in proportion to $\lvert u_h - u_{\text{finest}} \rvert$, with the finest solution interpolated linearly onto that grid's nodes, on one scale for every grid. A ring marks each grid's largest difference, and the caption gives its size.

If a run in the check fails or is cancelled (for example by closing the hub), the check stops, and **Restart the check** starts again just the runs that didn't finish. Deleting one of a check's runs leaves a gap that restarting fills; deleting the run that was checked deletes its check's runs too.

## Grid

- **Vertex-centred** (the default) puts points at both ends of every side, so boundary values sit exactly on the boundary. Each side is divided into a whole number of steps, so the spacing may change slightly to fit.
- **As in the browser** copies the website's grid: points exactly the spacing apart, at the centres of as many whole cells as fit. The domain can be a little smaller than the one you asked for, as it is on the website, and boundary conditions apply at the outermost points, half a step inside its edge.

To reproduce what you saw on VisualPDE, choose this grid and the website's time-stepping method and time step. A step is shortened where needed to land on each saved snapshot, so the match is exact only when the snapshots fall on whole numbers of steps.

## Derivatives in space

- **[Finite differences](https://en.wikipedia.org/wiki/Finite_difference_method)** (the default) find derivatives from neighbouring points. They suit every model, and halving the spacing makes the error about four times smaller.
- **[Spectral methods](https://en.wikipedia.org/wiki/Spectral_method)** write the solution as a sum of waves, whose derivatives are known exactly. While the solution is smooth, the error falls faster than any power of the spacing, so a coarse grid can be enough. They need a box, with each species periodic, no-flux at both ends or zero at both ends along each axis.

Spectral methods are worth trying for smooth patterns and waves. Avoid them when the solution has sharp edges or fronts that the grid can't resolve, as they then add false ripples. They lose some of their advantage when a coefficient varies near a no-flux boundary, or a reaction isn't zero at a boundary where the solution is.

After a spectral run, the hub compares the finest waves that the grid can hold with the largest. If they aren't small, the grid is too coarse. A convergence check shows the same thing: the changes should shrink much faster than the four times of finite differences.

## Time-stepping methods

The editor describes the method you choose. In more detail:

- **[RK45](https://en.wikipedia.org/wiki/Dormand–Prince_method)** (the default) is explicit and chooses its own time steps to keep the error below a tolerance (a relative tolerance of $10^{-6}$ and an absolute tolerance of $10^{-9}$). Each step is cheap, so it is the quickest choice for most models from VisualPDE.
- **[BDF](https://en.wikipedia.org/wiki/Backward_differentiation_formula)** is implicit and also chooses its own steps, with the same tolerances. Each step solves a large linear system, which can be slow on big grids, but its steps aren't limited by stability. That makes it the better choice for *[stiff](https://en.wikipedia.org/wiki/Stiff_equation)* problems, where fast diffusion on a fine grid, or very fast reactions, would force RK45 to take tiny steps.
- **[ETDRK4](https://en.wikipedia.org/wiki/Exponential_integrator)** is an exponential method. It solves the diffusion exactly and steps forward only the rest, choosing its own steps with the same tolerances. Fast diffusion and fine grids no longer force tiny steps, so it is often much the fastest choice for reaction–diffusion models. It needs constant diffusion, a box, and the same type of boundary condition at both ends of each axis. Fast reactions still limit its steps, and where diffusion isn't what limits RK45, ETDRK4 can be slower. For example, it solves the Schnakenberg preset ($D_v = 100$) about 28 times faster than RK45, but takes 1.6 times as long on the Gray–Scott example.
- **[Symplectic](https://en.wikipedia.org/wiki/Symplectic_integrator)** is for models that conserve a quantity, such as a wave's energy or the total probability in Schrödinger's equation. With the other methods the error in that quantity builds up over a long run, but with this one it stays within a small, fixed range. It needs species that split into two groups, each driven only by the other, as in $u_t = v$, $v_t = D \nabla^2 u$. Damping, or a species that diffuses by itself, breaks this, and many models from the website include a little of either to keep the website's own time stepping stable: set its coefficient to zero to use this method. The method is fourth order, and takes fixed steps. Unless you give one, it chooses a time step in which the fastest oscillation turns by one radian. For short runs, RK45 does as well.
- **The browser's methods** take fixed steps of the size you give, as the website does: **forward Euler** (first order), **Adams–Bashforth 2** and the **midpoint** method (second order), and **Runge–Kutta 4** (fourth order). The time step defaults to the one the website used. Each is only stable for small enough steps. With diffusion coefficient $D$, grid spacing $h$ and $d$ dimensions, forward Euler and the midpoint method need $\Delta t \le h^2 / (2 d D)$, Adams–Bashforth 2 half that, and Runge–Kutta 4 about 1.4 times it. Beyond that, the solution blows up.

### Tolerances

RK45, BDF and ETDRK4 choose each step to keep the error it makes below about $\mathrm{rtol} \, \lvert u \rvert + \mathrm{atol}$ at each point. The **relative tolerance** (rtol) limits the error as a fraction of the solution, so $10^{-6}$ asks for about six correct digits. The **absolute tolerance** (atol) takes over where the solution is close to zero, so set it well below the smallest value that matters to you.

These limits apply to a single step, and errors build up over many, so the error at the end can be larger. To see whether it matters, use **Check the error in time** below the result. Smaller tolerances take more steps, but on most grids the error in space is much the larger, so they rarely improve the solution. The browser's methods use the time step instead.

### Checking the error in time

**Check the error in time**, below a result, solves the model once more on the same grid and compares the two solutions at the end time. If they agree, the first run was accurate enough in time; if not, their difference shows how far out it was. With RK45, BDF or ETDRK4 the second solve uses tolerances 100 times smaller, so nearly all of the difference is the first run's error. With the symplectic method, or one of the browser's, its steps are at most half as long as the run's: when every step is halved, the error of a method of order $p$ shrinks by $2^p$, so the run's error is $2^p / (2^p - 1)$ times the difference. (Steps are shortened to land on the output times, so not every step may halve exactly. The estimate allows for that.)

This is the error in time alone. **Check convergence** measures the error from the grid. There is little to gain from making one much smaller than the other, so spend your computing time on the larger.

### Choosing a method

There is no best method for every model. Start with RK45, or with ETDRK4 if it is offered and the diffusion is fast. To stay stable, RK45 has to keep its steps below about $h^2 / (2 d D)$, so it needs at least about $2 d D T / h^2$ steps to reach end time $T$, where $D$ is the largest diffusion coefficient. If that runs into the millions, or the run's progress crawls, cancel it and try ETDRK4, or BDF if that isn't offered. For example, the Gray–Scott example ($D = 0.04$, $h = 0.5$, $d = 2$, $T = 1000$) needs only about 640 steps, and RK45 solves it in about a second, where BDF takes ten or more.

Choose the browser's grid and method only to reproduce what you saw on VisualPDE. They don't control their error, so check convergence before trusting the result.

### Models that need a particular method

- **White noise** (`WhiteNoise` in an equation) works only with forward Euler, which then becomes the Euler–Maruyama method. The noise is drawn afresh on every grid and at every step, so solutions on different grids can't be compared, and the hub doesn't offer a convergence check.
- **A domain that changes in time** (one whose expression uses `t` or a species) works only with the browser's methods, as the adaptive ones can't step across a sudden change in the domain.
- **The time step in an equation** (`dt`, which the website's flow models use to hold fluid still inside walls) works only with methods that take fixed steps: the browser's, with Runge–Kutta 4 as the default, or Symplectic if you give it a time step. The equations then depend on the step you choose, so a smaller step solves a slightly different problem.

The hub offers only the methods that suit the model.

## Random seed

Random initial conditions (`RAND`, `RANDN`) and white noise come from a random number generator that starts from this whole number. The same seed always gives the same values, in Python and in MATLAB, so a run can be repeated exactly. Press **New seed** to see another realisation. They aren't the values that the website drew.

Random initial conditions don't change with the grid: they are drawn at the spacing saved with the model, and interpolated onto any other. A convergence check therefore solves the same problem on every grid.

## End time

The run solves up to this time, and saves 101 equally spaced snapshots.

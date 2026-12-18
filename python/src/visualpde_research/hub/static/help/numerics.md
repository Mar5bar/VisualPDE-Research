# Numerical choices

The website solves each model fast enough to watch, so it uses a fixed grid and simple time steps. The research backends let you choose, and record each choice in the results.

## Grid spacing

Space is divided into a grid of points this far apart, and derivatives are replaced by second-order finite differences. Halving the spacing makes the error about four times smaller, but it doubles the number of points along each side (four times as many in 2D), and the solve takes longer still.

**To check a result,** press **Check convergence** below it. The hub solves the model again at half and a quarter of the spacing, with the same settings, and compares the three solutions at the end time:

- **Change** is the largest difference between a solution and the coarser one before it. If the finest change is smaller than the accuracy you need, the original run is good enough. If not, refine further.
- **Order** is how fast the changes shrink: 2 means that halving the spacing makes them four times smaller, as it should with these finite differences. An order well below 2 means the grid is still too coarse to resolve the solution, or the problem has a feature (such as a sharp front or a discontinuity) that limits the accuracy. On the browser's grid the domain changes slightly with the spacing, so expect an order nearer 1.

With one of the browser's methods, the time step is divided by four at each halving, which keeps the method stable and its error in time the same size as its error in space. That makes the finest run take about 64 times as long as the original in 1D, and 256 times in 2D. BDF and RK45 keep their tolerances, so they cost less, but once the changes reach about the tolerance they stop shrinking.

If a run in the check fails or is cancelled (for example by closing the hub), the check stops, and **Retry the convergence check** restarts just the runs that didn't finish.

## Grid

- **Vertex-centred** (the default) puts points at both ends of every side, so boundary values sit exactly on the boundary. Each side is divided into a whole number of steps, so the spacing may change slightly to fit.
- **As in the browser** copies the website's grid: points exactly the spacing apart, at the centres of as many whole cells as fit. The domain can be a little smaller than the one you asked for, as it is on the website, and boundary conditions apply at the outermost points, half a step inside its edge.

To reproduce what you saw on VisualPDE, choose this grid and the website's time-stepping method and time step. A step is shortened where needed to land on each saved snapshot, so the match is exact only when the snapshots fall on whole numbers of steps.

## Time-stepping methods

- **BDF** (the default) is implicit and chooses its own time steps to keep the error below a tolerance (a relative tolerance of $10^{-6}$ and an absolute tolerance of $10^{-9}$). It copes with *stiff* problems, where fast diffusion on a fine grid would force other methods to take tiny steps. It is the safe choice for most models.
- **RK45** is explicit and also chooses its own steps. It can be quicker for problems that aren't stiff, but on a fine grid with diffusion it may slow to a crawl.
- **The browser's methods** take fixed steps of the size you give, as the website does: **forward Euler** (first order), **Adams–Bashforth 2** and the **midpoint** method (second order), and **Runge–Kutta 4** (fourth order). The time step defaults to the one the website used. Each is only stable for small enough steps. With diffusion coefficient $D$, grid spacing $h$ and $d$ dimensions, forward Euler and the midpoint method need $\Delta t \le h^2 / (2 d D)$, Adams–Bashforth 2 half that, and Runge–Kutta 4 about 1.4 times it. Beyond that, the solution blows up.

## End time

The run solves up to this time, and saves 101 equally spaced snapshots.

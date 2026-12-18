# Numerical choices

The website solves each model fast enough to watch, so it uses a fixed grid and simple time steps. The research backends let you choose, and record each choice in the results.

## Grid spacing

Space is divided into a grid of points this far apart, and derivatives are replaced by second-order finite differences. Halving the spacing makes the error about four times smaller, but it doubles the number of points along each side (four times as many in 2D), and the solve takes longer still.

**To check a result,** run it again with half the spacing. If the two solutions agree to the accuracy you need, the coarser one is good enough. If not, keep refining.

## Time-stepping methods

- **BDF** (the default) is implicit and chooses its own time steps to keep the error below a tolerance (a relative tolerance of $10^{-6}$ and an absolute tolerance of $10^{-9}$). It copes with *stiff* problems, where fast diffusion on a fine grid would force other methods to take tiny steps. It is the safe choice for most models.
- **RK45** is explicit and also chooses its own steps. It can be quicker for problems that aren't stiff, but on a fine grid with diffusion it may slow to a crawl.
- **Forward Euler** takes fixed steps of the size you give, as the website does. Use it to reproduce what you saw on VisualPDE. With diffusion coefficient $D$, grid spacing $h$ and $d$ dimensions, it is only stable if the time step $\Delta t \le h^2 / (2 d D)$; beyond that, the solution blows up.

## End time

The run solves up to this time, and saves 101 equally spaced snapshots.

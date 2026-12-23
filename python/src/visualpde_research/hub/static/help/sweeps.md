# Sweeps and sensitivity

A **sweep** solves a model for many parameter values. A **sensitivity analysis** chooses the values so that it can say how much each parameter matters. Both start from **Parameter sweep and sensitivity**, below a finished run's solution, and use that run's model and numerical settings.

Check that run's convergence first. Every run in a sweep has an error from the grid, which the sweep can't show. It is worth checking at the ends of the ranges too, with **Edit and rerun**.

## Sweeping parameters

Tick the parameters to vary, and give each a range and a number of equally spaced values. The hub solves every combination, so two parameters with 10 values each need 100 runs. It estimates the time before you start, from the time the run took.

The results show your measure against one parameter as a line, or against two as a map, whose colour is stronger where the measure is larger. With more than two parameters, choose a value for each of the others. Choose a point or cell to see that run's solution at the end time.

If a model has random initial conditions or white noise, you can also vary its random seed, to see how much of a change is chance. Otherwise every run uses the same seed.

## Choosing a measure

A measure turns a solution into one number, by which the runs are compared. It has two parts:

- **What is measured over the domain.** The mean, largest value, smallest value and standard deviation of every species are always recorded. The standard deviation is a simple measure of patterning: it is zero for a uniform solution. **Add a measure** records anything else you can write as an expression, such as the integral of `u*v`, or the mean of `u_x^2 + u_y^2`.
- **When it is taken:** at the end, averaged over time, the largest or smallest over time, or at any one saved time.

You can switch between the measures at any time without solving again, and the sensitivity indices follow. The conclusions can change with the measure: a parameter may control how large a solution grows, but not how patterned it is. To add a new expression, start another sweep.

In Python, `sensitivity_indices` also accepts a number of your own for each run, calculated in any way you like.

## Sensitivity indices

Treat each parameter as random, uniform on its range and independent of the others, so that the measure $Y$ is random too. The indices divide the variance of $Y$ between the parameters:

- The **first-order index** $S_i = \operatorname{Var}(\mathbb{E}[Y \mid X_i]) / \operatorname{Var}(Y)$ is the share due to parameter $X_i$ alone.
- The **total index** $T_i$ is the share that involves $X_i$ at all, including through its interactions with others. If $T_i$ is close to 0, the parameter hardly matters over these ranges. If $T_i$ is much larger than $S_i$, its effect depends on the others.

The hub plots both for each parameter, with a sentence saying what they show. For example, a first-order index of 0.6 means that on average, 60% of the variance would go if you could fix that parameter alone. Being estimates, the indices and their intervals can fall a little below 0 or above 1.

The indices describe the ranges you chose, so a wider range makes a parameter matter more.

Sensitivity analysis uses the Python package SALib. The launch script installs it; if the hub says that it is missing, stop the hub and start it with that script.

There are two ways to estimate the indices. **Sobol's method** needs $N(d + 2)$ runs for $d$ parameters and $N$ base samples, and gives 95% confidence intervals. **eFAST** needs $N d$ runs, and gives no reliable intervals. The estimates improve slowly with $N$, so start small to see the time it takes, then increase it until the intervals are narrow enough to separate the parameters you care about.

Every run must succeed for the indices to be calculated. If some fail, choose them under **Every run** to see their errors, and narrow the ranges to avoid them.

## Stopping and resuming

A sweep can be cancelled, and **Resume** then solves only the runs that are missing. Each keeps only its final state, so that large sweeps don't fill your disk.

A sweep is a folder like any other run. `quantities.h5` holds the measures at every saved time, and `runs/0001`, `runs/0002` and so on hold the runs. Read it with `visualpde_research.read_sweep` in Python, `visualpdeResearch.readSweep` in MATLAB or `VisualPDEResearch.read_sweep` in Julia. To run one without the hub, for example on a cluster, use `visualpde-research sweep <folder>`, `visualpdeResearch.sweep(folder)` or `VisualPDEResearch.run_sweep(folder)`.

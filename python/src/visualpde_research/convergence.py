"""Convergence checks: re-solving a problem at a sequence of spacings (docs/decisions/0007)."""

from __future__ import annotations

import itertools
from dataclasses import dataclass
from typing import Any

import numpy as np
from scipy.interpolate import make_interp_spline

from . import spectral
from .discretisation import SIDES, discretise
from .grid import Grid
from .integration import Solution, solve
from .problem import Problem, Species


@dataclass(frozen=True)
class Convergence:
    """The differences between solutions of one problem at a sequence of spacings.

    Attributes
    ----------
    spacings : numpy.ndarray
        The spacing of each solution's grid (the largest, if its sides differ), coarsest
        first.
    solutions : list of Solution
        The solution at each spacing.
    differences : dict
        For each species, the largest difference between successive solutions at the final
        time, on the coarsest grid's nodes: one fewer than the spacings.
    orders : dict
        For each species, the observed order of convergence from successive differences,
        ``log(d[k] / d[k+1]) / log(h[k] / h[k+1])``: two fewer than the spacings. It assumes
        the spacings shrink by a constant ratio.
    rms_differences, rms_orders : dict
        As ``differences`` and ``orders``, with the root mean square of the differences over
        the coarsest grid's nodes in place of the largest.
    """

    spacings: np.ndarray
    solutions: list[Solution]
    differences: dict[str, np.ndarray]
    orders: dict[str, np.ndarray]
    rms_differences: dict[str, np.ndarray]
    rms_orders: dict[str, np.ndarray]


def convergence_test(
    problem: Problem,
    spacings: list[float] | np.ndarray | None = None,
    grid_type: str = "vertex",
    method: str | None = None,
    t_end: float | None = None,
    rtol: float | None = None,
    atol: float | None = None,
    dt: float | None = None,
    space: str = "finiteDifference",
) -> Convergence:
    """Solve a problem at a sequence of spacings and compare the solutions.

    Parameters
    ----------
    problem : Problem
        The problem.
    spacings : array_like, optional
        Decreasing spacings, at least two. Defaults to the spacing of the grid `discretise`
        would use (see `base_spacing`), then half and a quarter of it.
    grid_type : {"vertex", "web"}, default "vertex"
        As for `discretise`.
    method, t_end, rtol, atol, dt
        As for `solve`. A fixed-step scheme's ``dt`` applies at the first spacing and is
        scaled by the square of the spacing after that, which keeps it stable.
    space : {"finiteDifference", "spectral"}, default "finiteDifference"
        As for `discretise`. Spectral solutions converge faster than any fixed order while
        they are smooth, so their observed orders keep growing.

    Returns
    -------
    Convergence
        The solutions, and the differences between them.

    Raises
    ------
    ValueError
        If the spacings aren't positive and decreasing, the problem has white noise, or as
        for `discretise` and `solve`.
    """
    if spacings is None:
        grid = discretise(problem, grid_type=grid_type).grid
        h = base_spacing(problem.spec, grid, grid_type)
        spacings = [h, h / 2, h / 4]
    h = np.asarray(spacings, dtype=float).ravel()
    if h.size < 2 or np.any(h <= 0) or np.any(np.diff(h) >= 0):
        raise ValueError(f"Spacings must be positive and decreasing, at least two: {h.tolist()}")
    solutions: list[Solution] = []
    for spacing in h:
        step = dt
        if solutions and "dt" in solutions[0].options:
            step = solutions[0].options["dt"] * (spacing / h[0]) ** 2
        ode = discretise(problem, spacing=float(spacing), grid_type=grid_type, space=space)
        if ode.noise is not None:
            raise ValueError("White noise differs on every grid, so its solutions don't converge")
        solutions.append(solve(ode, method=method, t_end=t_end, rtol=rtol, atol=atol, dt=step))
    return compare_solutions(problem, solutions)


def base_spacing(
    spec: dict[str, Any], grid: Grid, grid_type: str, requested: float | None = None
) -> float:
    """Give the spacing to refine from, for a grid built from ``spec`` at ``requested``.

    On the vertex grid it is the grid's largest spacing, so that halving it halves every
    step. The web grid keeps the requested spacing exactly, but measuring it from the nodes
    can round it up, and then ``floor(L/h)`` loses a cell when it is refined.
    """
    if grid_type == "web":
        requested = requested or spec.get("discretisation", {}).get("spacing")
        if requested is not None:
            return float(requested)
    return max(grid.spacing)


def compare_solutions(problem: Problem, solutions: list[Solution]) -> Convergence:
    """Compare solutions of one problem at different spacings, as `convergence_test` does.

    Each solution at the final time is interpolated onto the first solution's grid, so the grids
    needn't nest: linearly, or by evaluating its Fourier series if it was solved with spectral
    methods, as interpolating linearly would hide their accuracy.

    Parameters
    ----------
    problem : Problem
        The problem they solve.
    solutions : list of Solution
        Its solutions, coarsest first.

    Returns
    -------
    Convergence
        The solutions, and the differences between them.

    Raises
    ------
    ValueError
        If the solutions end at different times.
    """
    ends = [float(s.t[-1]) for s in solutions]
    if not np.allclose(ends, ends[0], rtol=1e-12, atol=0):
        raise ValueError(f"The solutions end at different times: {ends}")
    h = np.array([max(s.grid.spacing) for s in solutions])
    coarse = solutions[0].grid
    finals = [
        {
            species.name: _interpolate(s, s.fields[species.name][-1], species, coarse)
            for species in problem.species
        }
        for s in solutions
    ]
    changes = {
        name: [a[name] - b[name] for a, b in itertools.pairwise(finals)] for name in finals[0]
    }
    differences = {n: np.array([np.abs(c).max() for c in cs]) for n, cs in changes.items()}
    rms = {n: np.array([np.sqrt(np.mean(c**2)) for c in cs]) for n, cs in changes.items()}

    def orders(d: dict[str, np.ndarray]) -> dict[str, np.ndarray]:
        # A difference of zero (an exact solution) gives an infinite or undefined order.
        with np.errstate(divide="ignore", invalid="ignore"):
            return {n: np.log(v[:-1] / v[1:]) / np.log(h[:-2] / h[1:-1]) for n, v in d.items()}

    return Convergence(h, solutions, differences, orders(differences), rms, orders(rms))


def _interpolate(
    solution: Solution, values: np.ndarray, species: Species, target: Grid
) -> np.ndarray:
    """Interpolate a species' field from ``solution`` onto ``target``, an axis at a time."""
    grid = solution.grid
    for d, (nodes, wanted) in enumerate(zip(grid.axes, target.axes, strict=True)):
        axis = grid.array_axis(d)
        if solution.options.get("space") == "spectral":
            symmetry = spectral.SYMMETRIES[species.boundary_conditions[SIDES[d][0]]["type"]]
            values = spectral.interpolate(
                values, axis, symmetry, grid.spacing[d], wanted - nodes[0]
            )
        else:
            values = make_interp_spline(nodes, values, 1, axis=axis)(wanted)
    return values

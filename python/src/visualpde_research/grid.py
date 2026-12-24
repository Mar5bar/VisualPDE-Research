"""Grids of nodes on box domains.

The vertex-centred grid has nodes at both ends of every side, so Dirichlet data sit exactly on
boundary nodes. The web grid copies the browser's (docs/decisions/0007). On either, boundary
conditions act on the outermost nodes, and a periodic species treats the last node along that
axis as a copy of the first.

Fields are arrays of shape ``grid.shape``, which lists the axes in reverse (``[ny, nx]`` in
2D), matching the layout of results files (docs/decisions/0005-run-directory.md).
"""

from __future__ import annotations

import itertools
import math
from dataclasses import dataclass

import numpy as np

AXIS_NAMES = ("x", "y", "z")


@dataclass(frozen=True)
class Grid:
    """Node coordinates of a grid.

    Parameters
    ----------
    axes : tuple of numpy.ndarray
        Node coordinates along x, then y, equally spaced along each.
    """

    axes: tuple[np.ndarray, ...]

    @classmethod
    def from_bounds(cls, bounds: list[tuple[float, float]], spacing: float) -> Grid:
        """Build the grid whose step along each side is as close to ``spacing`` as divides it.

        Parameters
        ----------
        bounds : list of (float, float)
            ``(min, max)`` along x, then y.
        spacing : float
            The target spacing. Each side gets at least two steps.

        Returns
        -------
        Grid
            The grid.

        Raises
        ------
        ValueError
            If ``spacing`` isn't positive.
        """
        if spacing <= 0:
            raise ValueError(f"The grid spacing must be positive, not {spacing}")
        axes = []
        for lo, hi in bounds:
            # Round halves up, as MATLAB does (Python's round() goes to even).
            steps = max(2, math.floor((hi - lo) / spacing + 0.5))
            axes.append(np.linspace(lo, hi, steps + 1))
        return cls(tuple(axes))

    @classmethod
    def from_web(
        cls, bounds: list[tuple[float, float]], spacing: float, periodic: list[bool]
    ) -> Grid:
        """Build the browser's grid: nodes at the centres of ``floor(L / spacing)`` cells.

        Parameters
        ----------
        bounds : list of (float, float)
            ``(min, max)`` along x, then y.
        spacing : float
            The spacing, used exactly.
        periodic : list of bool
            Whether each axis is periodic, which adds the duplicate node one period on.

        Returns
        -------
        Grid
            The grid. Its sides, ``spacing`` times the number of cells, can be a little
            shorter than ``bounds``.

        Raises
        ------
        ValueError
            If ``spacing`` isn't positive, or leaves a side fewer than three cells.
        """
        if spacing <= 0:
            raise ValueError(f"The grid spacing must be positive, not {spacing}")
        axes = []
        for (lo, hi), p in zip(bounds, periodic, strict=True):
            cells = math.floor((hi - lo) / spacing)
            if cells < 3:
                raise ValueError(f"A spacing of {spacing} leaves [{lo}, {hi}] {cells} cell(s)")
            axes.append(lo + (np.arange(cells + p) + 0.5) * spacing)
        return cls(tuple(axes))

    @property
    def dimension(self) -> int:
        return len(self.axes)

    @property
    def spacing(self) -> tuple[float, ...]:
        # Over the whole axis, which rounds less than one step.
        return tuple(float((a[-1] - a[0]) / (len(a) - 1)) for a in self.axes)

    @property
    def shape(self) -> tuple[int, ...]:
        return tuple(len(a) for a in reversed(self.axes))

    def array_axis(self, dim: int) -> int:
        """Return the array axis of spatial dimension ``dim`` (0 for x)."""
        return self.dimension - 1 - dim

    def coordinates(self) -> dict[str, np.ndarray]:
        """Each coordinate (``x``, ``y``) as a field."""
        mesh = np.meshgrid(*self.axes, indexing="xy") if self.dimension > 1 else [self.axes[0]]
        return {AXIS_NAMES[d]: mesh[d] for d in range(self.dimension)}

    def interpolate(
        self, field: np.ndarray, points: list[np.ndarray], periods: list[int | None]
    ) -> np.ndarray:
        """Interpolate a field linearly at any points.

        Parameters
        ----------
        field : numpy.ndarray
            Values at the nodes.
        points : list of numpy.ndarray
            The coordinates of the points along x, then y, of any shape that broadcasts.
        periods : list of int or None
            For each axis, the number of nodes in a period, or None to use the end nodes'
            values beyond the ends.

        Returns
        -------
        numpy.ndarray
            The values at the points.
        """
        return interpolated(field, self.interpolation(points, periods))

    def interpolation(
        self, points: list[np.ndarray], periods: list[int | None]
    ) -> list[tuple[np.ndarray, np.ndarray]]:
        """Return the nodes, as places in a flat field, and weights that `interpolate` sums."""
        corners = []
        for axis, h, p, period in zip(self.axes, self.spacing, points, periods, strict=True):
            position = (np.asarray(p, dtype=float) - axis[0]) / h
            # A point meant to be a node should give that node's value exactly.
            nearest = np.round(position)
            position = np.where(np.abs(position - nearest) < 1e-6, nearest, position)
            # An undefined point has an undefined value: its weights are NaN, and its nodes any.
            undefined = ~np.isfinite(position)
            position = np.where(undefined, 0, position)
            if period is None:
                position = np.clip(position, 0, len(axis) - 1)
            low = np.floor(position)
            weight = np.where(undefined, np.nan, position - low)
            k = low.astype(int)
            above = np.minimum(k + 1, len(axis) - 1) if period is None else (k + 1) % period
            corners.append(((k if period is None else k % period, 1 - weight), (above, weight)))
        terms = []
        for corner in itertools.product(*corners):
            weight = np.asarray(math.prod(w for _, w in corner))
            # Points that are all nodes need only one corner.
            if weight.any():
                index = np.broadcast_arrays(*(k for k, _ in reversed(corner)))
                terms.append((np.ravel_multi_index(index, self.shape), weight))
        return terms


def interpolated(field: np.ndarray, terms: list[tuple[np.ndarray, np.ndarray]]) -> np.ndarray:
    """Sum a field's values at some nodes times their weights (see `Grid.interpolation`)."""
    return np.asarray(sum(field.take(nodes) * weight for nodes, weight in terms))

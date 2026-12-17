"""Vertex-centred grids on box domains.

Nodes include both ends of every side, so Dirichlet data sit exactly on boundary nodes. A
periodic species treats the last node along that axis as a copy of the first.

Fields are arrays of shape ``grid.shape``, which lists the axes in reverse (``[ny, nx]`` in
2D), matching the layout of results files (docs/decisions/0005-run-directory.md).
"""

from __future__ import annotations

import math
from dataclasses import dataclass

import numpy as np

AXIS_NAMES = ("x", "y", "z")


@dataclass(frozen=True)
class Grid:
    """Node coordinates of a vertex-centred grid.

    Parameters
    ----------
    axes : tuple of numpy.ndarray
        Node coordinates along x, then y, each including both ends.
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

    @property
    def dimension(self) -> int:
        return len(self.axes)

    @property
    def spacing(self) -> tuple[float, ...]:
        return tuple(float(a[1] - a[0]) for a in self.axes)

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

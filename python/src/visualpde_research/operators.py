"""Second-order finite differences along one axis of a vertex-centred grid.

Boundary conditions enter through one ghost node beyond each end:

- periodic: the node one period away (the last node duplicates the first);
- Neumann and Robin, ``du/dn = g``: the mirror image ``u_ghost = u_inner + 2 h g``;
- Dirichlet: quadratic extrapolation, so that the centred first derivative at the boundary
  is the second-order one-sided difference.

Divergence terms use the conservative flux form, with half control volumes at non-periodic
boundaries (the standard vertex-centred finite-volume scheme).
"""

from __future__ import annotations

import numpy as np


def ghosts(
    u: np.ndarray,
    axis: int,
    kind: tuple[str, str],
    g: tuple[np.ndarray | float, np.ndarray | float],
    h: float,
) -> tuple[np.ndarray, np.ndarray]:
    """Return the ghost values beyond the low and high ends of ``axis``.

    ``kind`` holds the boundary-condition types at the two ends, and ``g`` the normal
    derivatives at them for Neumann and Robin ends (ignored otherwise).
    """
    v = np.moveaxis(u, axis, 0)
    if kind[0] == "periodic":
        return v[-2], v[1]
    inner = (v[1], v[-2])
    edge = (v[0], v[-1])
    next_inner = (v[2], v[-3])
    out = []
    for end in (0, 1):
        if kind[end] == "dirichlet":
            out.append(3 * edge[end] - 3 * inner[end] + next_inner[end])
        else:
            out.append(inner[end] + 2 * h * g[end])
    return out[0], out[1]


def pad(u: np.ndarray, axis: int, lo: np.ndarray, hi: np.ndarray) -> np.ndarray:
    """``u`` with the ghost slices ``lo`` and ``hi`` attached along ``axis``."""
    return np.concatenate([np.expand_dims(lo, axis), u, np.expand_dims(hi, axis)], axis=axis)


def first_derivative(padded: np.ndarray, axis: int, h: float) -> np.ndarray:
    v = np.moveaxis(padded, axis, 0)
    return np.moveaxis((v[2:] - v[:-2]) / (2 * h), 0, axis)


def second_derivative(padded: np.ndarray, axis: int, h: float) -> np.ndarray:
    v = np.moveaxis(padded, axis, 0)
    return np.moveaxis((v[2:] - 2 * v[1:-1] + v[:-2]) / h**2, 0, axis)


def flux_divergence(
    padded: np.ndarray, coeff: np.ndarray, axis: int, h: float, periodic: bool
) -> np.ndarray:
    """Return ``d/dx (D du/dx)`` along ``axis``, with ``D`` (``coeff``) given at the nodes."""
    v = np.moveaxis(padded, axis, 0)
    u = v[1:-1]
    shape = list(padded.shape)
    shape[axis] -= 2
    c = np.moveaxis(np.broadcast_to(coeff, shape), axis, 0)
    flux = 0.5 * (c[1:] + c[:-1]) * np.diff(u, axis=0) / h
    div = np.empty_like(u)
    div[1:-1] = (flux[1:] - flux[:-1]) / h
    if periodic:
        div[0] = (flux[0] - flux[-1]) / h
        div[-1] = div[0]
    else:
        ux_lo = (u[1] - v[0]) / (2 * h)
        ux_hi = (v[-1] - u[-2]) / (2 * h)
        div[0] = 2 * (flux[0] - c[0] * ux_lo) / h
        div[-1] = 2 * (c[-1] * ux_hi - flux[-1]) / h
    return np.moveaxis(div, 0, axis)

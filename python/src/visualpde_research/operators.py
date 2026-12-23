"""Second-order finite differences along one axis of a grid.

Each operator takes the field ``u`` and its neighbours ``lo`` and ``hi``, the values one node
down and up the axis. Boundary conditions enter through the neighbours beyond the domain:

- periodic: the node one period away (`ends` says whether the last node repeats the first);
- Neumann and Robin, ``du/dn = g``: the mirror image ``u_ghost = u_inner + 2 h g``;
- Dirichlet: quadratic extrapolation, so that the centred first derivative at the boundary
  is the second-order one-sided difference;
- ghost: the value given.

Divergence terms use the conservative flux form, with half control volumes at non-periodic
boundaries (the standard vertex-centred finite-volume scheme). The ``masked`` functions do the
same where the boundary is a staircase of nodes inside the box.
"""

from __future__ import annotations

import numpy as np


def neighbours(
    u: np.ndarray,
    axis: int,
    kind: tuple[str, str],
    g: tuple[np.ndarray | float, np.ndarray | float],
    h: float,
    repeated: bool,
) -> tuple[np.ndarray, np.ndarray]:
    """Return the neighbours ``lo`` and ``hi`` of every node along ``axis``.

    ``kind`` holds the boundary-condition types at the two ends, and ``g`` the normal
    derivatives at them for Neumann and Robin ends, or the values beyond ghost ends.
    ``repeated`` says whether the last node of a periodic axis repeats the first.
    """
    v = np.moveaxis(u, axis, 0)
    if kind[0] == "periodic":
        ghosts = [v[-2], v[1]] if repeated else [v[-1], v[0]]
    else:
        inner = (v[1], v[-2])
        edge = (v[0], v[-1])
        next_inner = (v[2], v[-3])
        ghosts = []
        for end in (0, 1):
            if kind[end] == "dirichlet":
                ghosts.append(3 * edge[end] - 3 * inner[end] + next_inner[end])
            elif kind[end] == "ghost":
                ghosts.append(np.broadcast_to(g[end], edge[end].shape))
            else:
                ghosts.append(inner[end] + 2 * h * g[end])
    padded = np.concatenate([ghosts[0][None], v, ghosts[1][None]])
    return np.moveaxis(padded[:-2], 0, axis), np.moveaxis(padded[2:], 0, axis)


def masked_neighbours(
    u: np.ndarray,
    axis: int,
    g: tuple[np.ndarray, np.ndarray],
    h: float,
    outside: tuple[np.ndarray, np.ndarray],
) -> tuple[np.ndarray, np.ndarray]:
    """Return the neighbours of every node when those ``outside`` are Neumann or Robin ghosts.

    ``outside`` marks the nodes whose low and high neighbours are outside the domain, and
    ``g`` holds the normal derivatives there. A node with both outside has nothing to mirror,
    so its ghosts are extrapolated from the node itself.
    """
    lo, hi = _shifted(u, axis)
    both = outside[0] & outside[1]
    ghost_lo = np.where(both, u + h * g[0], hi + 2 * h * g[0])
    ghost_hi = np.where(both, u + h * g[1], lo + 2 * h * g[1])
    return np.where(outside[0], ghost_lo, lo), np.where(outside[1], ghost_hi, hi)


def first_derivative(lo: np.ndarray, hi: np.ndarray, h: float) -> np.ndarray:
    return (hi - lo) / (2 * h)


def second_derivative(lo: np.ndarray, u: np.ndarray, hi: np.ndarray, h: float) -> np.ndarray:
    return (hi - 2 * u + lo) / h**2


def flux_divergence(
    lo: np.ndarray,
    u: np.ndarray,
    hi: np.ndarray,
    coeff: np.ndarray,
    axis: int,
    h: float,
    periodic: bool,
    repeated: bool,
) -> np.ndarray:
    """Return ``d/dx (D du/dx)`` along ``axis``, with ``D`` (``coeff``) given at the nodes."""
    v = np.moveaxis(u, axis, 0)
    c = np.moveaxis(np.broadcast_to(coeff, u.shape), axis, 0)
    flux = 0.5 * (c[1:] + c[:-1]) * np.diff(v, axis=0) / h
    div = np.empty_like(v)
    div[1:-1] = (flux[1:] - flux[:-1]) / h
    if periodic and repeated:
        div[0] = (flux[0] - flux[-1]) / h
        div[-1] = div[0]
    elif periodic:
        seam = 0.5 * (c[0] + c[-1]) * (v[0] - v[-1]) / h
        div[0] = (flux[0] - seam) / h
        div[-1] = (seam - flux[-1]) / h
    else:
        ux_lo = (v[1] - np.moveaxis(lo, axis, 0)[0]) / (2 * h)
        ux_hi = (np.moveaxis(hi, axis, 0)[-1] - v[-2]) / (2 * h)
        div[0] = 2 * (flux[0] - c[0] * ux_lo) / h
        div[-1] = 2 * (c[-1] * ux_hi - flux[-1]) / h
    return np.moveaxis(div, 0, axis)


def masked_flux_divergence(
    lo: np.ndarray,
    u: np.ndarray,
    hi: np.ndarray,
    coeff: np.ndarray,
    axis: int,
    h: float,
    outside: tuple[np.ndarray, np.ndarray],
    mirrored: bool,
) -> np.ndarray:
    """Return ``d/dx (D du/dx)`` along ``axis`` at the nodes inside a mask.

    ``mirrored`` says whether the values outside are Neumann or Robin ghosts, which put the
    boundary on the node itself, rather than Dirichlet values. ``D`` isn't read outside, where
    the species it depends on may have no meaning.
    """
    c = np.broadcast_to(coeff, u.shape)
    c_lo, c_hi = _shifted(c, axis)
    slope_lo, slope_hi = (u - lo) / h, (hi - u) / h
    width: np.ndarray | float = h
    if mirrored:
        one_end = outside[0] ^ outside[1]
        centred = first_derivative(lo, hi, h)
        slope_lo = np.where(one_end & outside[0], centred, slope_lo)
        slope_hi = np.where(one_end & outside[1], centred, slope_hi)
        width = np.where(one_end, h / 2, h)
    flux_lo = np.where(outside[0], c, 0.5 * (c + c_lo)) * slope_lo
    flux_hi = np.where(outside[1], c, 0.5 * (c + c_hi)) * slope_hi
    return (flux_hi - flux_lo) / width


def _shifted(u: np.ndarray, axis: int) -> tuple[np.ndarray, np.ndarray]:
    """Return the values one node down and up ``axis``, repeating the end nodes."""
    v = np.moveaxis(u, axis, 0)
    padded = np.concatenate([v[:1], v, v[-1:]])
    return np.moveaxis(padded[:-2], 0, axis), np.moveaxis(padded[2:], 0, axis)

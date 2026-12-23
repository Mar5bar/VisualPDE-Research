"""Second-order finite differences along one axis of a grid.

Each operator takes the field ``u`` and its neighbours ``lo`` and ``hi``, the values one node
down and up the axis. Boundary conditions enter through the neighbours beyond the domain:

- periodic: the node one period away (`ends` says whether the last node repeats the first);
- Neumann and Robin, ``du/dn = g``: the mirror image ``u_ghost = u_inner + 2 m h g`` of the node
  ``m`` steps inside, for the ghost ``m`` steps outside;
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
        ghosts = [_ghost(v, 1, kind[0], g[0], h), _ghost(v[::-1], 1, kind[1], g[1], h)]
    padded = np.concatenate([ghosts[0][None], v, ghosts[1][None]])
    return np.moveaxis(padded[:-2], 0, axis), np.moveaxis(padded[2:], 0, axis)


def _ghost(v: np.ndarray, m: int, kind: str, g: np.ndarray | float, h: float) -> np.ndarray:
    """Return the values ``m`` nodes before the first node of ``v``, a boundary."""
    if kind == "dirichlet":
        return (m + 1) * (m + 2) / 2 * v[0] - m * (m + 2) * v[1] + m * (m + 1) / 2 * v[2]
    if kind == "ghost":
        return np.broadcast_to(g, v[0].shape)
    # The grids that only check expressions can be too small to have the mirror image.
    return v[min(m, len(v) - 1)] + 2 * m * h * g


def along(
    u: np.ndarray,
    axis: int,
    offset: int,
    kind: tuple[str, str],
    g: tuple[np.ndarray | float, np.ndarray | float],
    h: float,
    repeated: bool,
) -> np.ndarray:
    """Return the values ``offset`` nodes along ``axis`` from every node.

    The other arguments are those of `neighbours`.
    """
    v = np.moveaxis(u, axis, 0)
    n = len(v)
    index = np.arange(n) + offset
    if kind[0] == "periodic":
        return np.moveaxis(v[index % (n - repeated)], 0, axis)
    out = v[np.clip(index, 0, n - 1)]
    end, step = (1, -1) if offset > 0 else (0, 1)
    size = abs(offset)
    for k in range(min(size, n)):  # nodes from the end
        out[::step][k] = _ghost(v[::step], size - k, kind[end], g[end], h)
    return np.moveaxis(out, 0, axis)


def masked_along(
    u: np.ndarray,
    axis: int,
    offset: int,
    g: tuple[np.ndarray, np.ndarray],
    h: float,
    inside: np.ndarray,
) -> np.ndarray:
    """Return the values ``offset`` nodes along ``axis``, with Neumann or Robin ghosts.

    The boundary passes through the last node before the first one that isn't ``inside``. Where
    the domain is too thin to mirror, the ghost is extrapolated from that node.
    """
    size, step = abs(offset), 1 if offset > 0 else -1
    flux = h * g[int(offset > 0)]
    out = _moved(u, axis, offset)
    reached = inside.copy()  # the nodes with only the domain between them and their target
    for k in range(1, size + 1):
        m = size - k + 1
        within = _moved(inside, axis, step * k)
        mirror = step * (k - 1 - m)
        ghost = np.where(
            _moved(inside, axis, mirror),
            _moved(u, axis, mirror) + 2 * m * flux,
            _moved(u, axis, step * (k - 1)) + m * flux,
        )
        out = np.where(reached & ~within, ghost, out)
        reached &= within
    return out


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


def _moved(u: np.ndarray, axis: int, offset: int) -> np.ndarray:
    """Return the values ``offset`` nodes along ``axis``, or zero beyond the ends."""
    v = np.moveaxis(u, axis, 0)
    out = np.zeros_like(v)
    n = len(v)
    if abs(offset) < n:
        out[max(0, -offset) : n - max(0, offset)] = v[max(0, offset) : n + min(0, offset)]
    return np.moveaxis(out, 0, axis)


def _shifted(u: np.ndarray, axis: int) -> tuple[np.ndarray, np.ndarray]:
    """Return the values one node down and up ``axis``, repeating the end nodes."""
    v = np.moveaxis(u, axis, 0)
    padded = np.concatenate([v[:1], v, v[-1:]])
    return np.moveaxis(padded[:-2], 0, axis), np.moveaxis(padded[2:], 0, axis)

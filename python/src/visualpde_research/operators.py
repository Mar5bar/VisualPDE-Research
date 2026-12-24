"""Second-order finite differences along one axis of a grid.

Boundary conditions enter through ghosts, the values one node beyond each end of the axis:

- periodic: the node one period away (``repeated`` says whether the last node repeats the first);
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

from dataclasses import dataclass

import numpy as np


def ghosts(
    u: np.ndarray,
    axis: int,
    kind: tuple[str, str],
    g: tuple[np.ndarray | float, np.ndarray | float],
    h: float,
    repeated: bool,
) -> tuple[np.ndarray, np.ndarray]:
    """Return the values one node beyond the low and high ends of ``axis``.

    ``kind`` holds the boundary-condition types at the two ends, and ``g`` the normal
    derivatives at them for Neumann and Robin ends, or the values beyond ghost ends.
    ``repeated`` says whether the last node of a periodic axis repeats the first.
    """
    v = u.swapaxes(0, axis)
    if kind[0] == "periodic":
        return (v[-2], v[1]) if repeated else (v[-1], v[0])
    return _ghost(v, 1, kind[0], g[0], h), _ghost(v[::-1], 1, kind[1], g[1], h)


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

    The other arguments are those of `ghosts`.
    """
    v = u.swapaxes(0, axis)
    n = len(v)
    size = abs(offset)
    if size >= n:
        index = np.arange(n) + offset
        periodic = kind[0] == "periodic"
        out = v[index % (n - repeated) if periodic else np.clip(index, 0, n - 1)]
    else:
        out = np.empty_like(v)
        # The nodes whose target is on the grid, and then those past an end of a periodic axis.
        out[max(0, -offset) : n - max(0, offset)] = v[max(0, offset) : n - max(0, -offset)]
        if kind[0] == "periodic" and offset > 0:
            out[n - size :] = v[repeated : repeated + size]
        elif kind[0] == "periodic":
            out[:size] = v[n - repeated - size : n - repeated]
    if kind[0] != "periodic":
        end, step = (1, -1) if offset > 0 else (0, 1)
        for k in range(min(size, n)):  # nodes from the end
            out[::step][k] = _ghost(v[::step], size - k, kind[end], g[end], h)
    return out.swapaxes(0, axis)


def set_ghosts(
    padded: np.ndarray,
    axis: int,
    width: int,
    kind: tuple[str, str],
    g: tuple[np.ndarray | float, np.ndarray | float],
    h: float,
    repeated: bool,
) -> None:
    """Set the ``width`` values beyond each end of ``axis`` in a field with room for them.

    The other arguments are those of `ghosts`.
    """
    v = padded.swapaxes(0, axis)
    inner = v[width:-width]
    n = len(inner)
    for m in range(1, width + 1):
        if kind[0] == "periodic":
            low, high = inner[n - repeated - m], inner[repeated + m - 1]
        else:
            low = _ghost(inner, m, kind[0], g[0], h)
            high = _ghost(inner[::-1], m, kind[1], g[1], h)
        v[width - m], v[width + n - 1 + m] = low, high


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


@dataclass(frozen=True)
class Edges:
    """The nodes inside a mask with a neighbour outside along one axis.

    ``nodes`` is their index into a field, and ``outside`` says whether the low and high
    neighbours of each are outside.
    """

    nodes: tuple[np.ndarray, ...]
    outside: tuple[np.ndarray, np.ndarray]


@dataclass(frozen=True)
class MaskedNeighbours:
    """The neighbours of every node on a masked domain, ``lo`` and ``hi``.

    Those of the nodes on its edges, where they may be ghosts, are ``edge_lo`` and ``edge_hi``.
    """

    lo: np.ndarray
    hi: np.ndarray
    edges: Edges
    edge_lo: np.ndarray
    edge_hi: np.ndarray


def dirichlet_neighbours(
    u: np.ndarray, axis: int, beyond: tuple[np.ndarray, np.ndarray], edges: Edges
) -> MaskedNeighbours:
    """Return the neighbours of every node when the field holds the values outside."""
    lo, hi = _shifted(u, axis, beyond)
    return MaskedNeighbours(lo, hi, edges, lo[edges.nodes], hi[edges.nodes])


def mirrored_neighbours(
    u: np.ndarray, axis: int, g: tuple[np.ndarray, np.ndarray], h: float, edges: Edges
) -> MaskedNeighbours:
    """Return the neighbours of every node when those outside are Neumann or Robin ghosts.

    ``g`` holds the normal derivatives as fields. A node with both neighbours outside has nothing
    to mirror, so its ghosts are extrapolated from the node itself.
    """
    nodes, (low, high) = edges.nodes, edges.outside
    lo, hi = _shifted(u, axis)
    at, edge_lo, edge_hi = u[nodes], lo[nodes], hi[nodes]
    slope_lo, slope_hi = (h * v[nodes] for v in g)
    both = low & high
    ghost_lo = np.where(both, at + slope_lo, edge_hi + 2 * slope_lo)
    ghost_hi = np.where(both, at + slope_hi, edge_lo + 2 * slope_hi)
    edge_lo, edge_hi = np.where(low, ghost_lo, edge_lo), np.where(high, ghost_hi, edge_hi)
    return MaskedNeighbours(lo, hi, edges, edge_lo, edge_hi)


def masked_derivative(u: np.ndarray, near: MaskedNeighbours, h: float, which: str) -> np.ndarray:
    """Return a derivative (see `difference`) at the nodes inside a mask."""
    out = difference(near.lo, u, near.hi, h, which)
    nodes = near.edges.nodes
    out[nodes] = difference(near.edge_lo, u[nodes], near.edge_hi, h, which)
    return out


def first_derivative(lo: np.ndarray, hi: np.ndarray, h: float) -> np.ndarray:
    return (hi - lo) / (2 * h)


def difference(lo: np.ndarray, u: np.ndarray, hi: np.ndarray, h: float, which: str) -> np.ndarray:
    """Return a derivative from each node's value and its neighbours'.

    It is the first (``""``), backward (``"b"``), forward (``"f"``) or second (``"2"``).
    """
    if which == "b":
        return (u - lo) / h
    if which == "f":
        return (hi - u) / h
    return (hi - 2 * u + lo) / h**2 if which == "2" else first_derivative(lo, hi, h)


def derivative(
    u: np.ndarray, axis: int, beyond: tuple[np.ndarray, np.ndarray], h: float, which: str
) -> np.ndarray:
    """Return a derivative along ``axis`` (see `difference`), given the values `ghosts` finds."""
    v = u.swapaxes(0, axis)
    out = np.empty_like(v)
    out[1:-1] = difference(v[:-2], v[1:-1], v[2:], h, which)
    out[0] = difference(beyond[0], v[0], v[1], h, which)
    out[-1] = difference(v[-2], v[-1], beyond[1], h, which)
    return out.swapaxes(0, axis)


def add_flux_divergence(
    total: np.ndarray,
    u: np.ndarray,
    axis: int,
    beyond: tuple[np.ndarray, np.ndarray],
    coeff: np.ndarray,
    h: float,
    periodic: bool,
    repeated: bool,
) -> None:
    """Add ``d/dx (D du/dx)`` along ``axis`` to ``total``.

    ``D`` (``coeff``) is a number, or is given at the nodes. ``beyond`` holds the values that
    `ghosts` finds.
    """
    v, out = u.swapaxes(0, axis), total.swapaxes(0, axis)
    # The fluxes between nodes, times h (and over D, if it is a number).
    flux = v[1:] - v[:-1]
    if coeff.ndim:
        c = coeff.swapaxes(0, axis)
        mean = c[1:] + c[:-1]
        mean *= 0.5
        flux *= mean
        scale, first, last = 1 / h**2, c[0], c[-1]
    else:
        scale, first, last = coeff / h**2, 1.0, 1.0
    inner = flux[1:] - flux[:-1]
    inner *= scale
    out[1:-1] += inner
    if periodic and repeated:
        ends = flux[0] - flux[-1]
        out[0] += scale * ends
        out[-1] += scale * ends
    elif periodic:
        seam = 0.5 * (first + last) * (v[0] - v[-1])
        out[0] += scale * (flux[0] - seam)
        out[-1] += scale * (seam - flux[-1])
    else:
        # Over half a cell, whose outer face is the boundary.
        out[0] += scale * (2 * flux[0] - first * (v[1] - beyond[0]))
        out[-1] += scale * (last * (beyond[1] - v[-2]) - 2 * flux[-1])


def masked_flux_divergence(
    u: np.ndarray,
    near: MaskedNeighbours,
    coeff: np.ndarray,
    axis: int,
    h: float,
    mirrored: bool,
) -> np.ndarray:
    """Return ``d/dx (D du/dx)`` along ``axis`` at the nodes inside a mask.

    ``mirrored`` says whether the values outside are Neumann or Robin ghosts, which put the
    boundary on the node itself, rather than Dirichlet values. ``D`` isn't read outside, where
    the species it depends on may have no meaning.
    """
    nodes, (low, high) = near.edges.nodes, near.edges.outside
    if coeff.ndim:
        c_lo, c_hi = _shifted(coeff, axis)
        out = (coeff + c_hi) * (near.hi - u)
        out -= (coeff + c_lo) * (u - near.lo)
        out *= 0.5 / h**2
        c, c_lo, c_hi = coeff[nodes], c_lo[nodes], c_hi[nodes]
    else:
        out = near.lo + near.hi
        out -= 2 * u
        out *= coeff / h**2
        c = c_lo = c_hi = coeff

    at = u[nodes]
    slope_lo, slope_hi = (at - near.edge_lo) / h, (near.edge_hi - at) / h
    width: np.ndarray | float = h
    if mirrored:
        one_end = low ^ high
        centred = first_derivative(near.edge_lo, near.edge_hi, h)
        slope_lo = np.where(one_end & low, centred, slope_lo)
        slope_hi = np.where(one_end & high, centred, slope_hi)
        width = np.where(one_end, h / 2, h)
    flux_lo = np.where(low, c, 0.5 * (c + c_lo)) * slope_lo
    flux_hi = np.where(high, c, 0.5 * (c + c_hi)) * slope_hi
    out[nodes] = (flux_hi - flux_lo) / width
    return out


def _moved(u: np.ndarray, axis: int, offset: int) -> np.ndarray:
    """Return the values ``offset`` nodes along ``axis``, or zero beyond the ends."""
    v = u.swapaxes(0, axis)
    out = np.zeros_like(v)
    n = len(v)
    if abs(offset) < n:
        out[max(0, -offset) : n - max(0, offset)] = v[max(0, offset) : n + min(0, offset)]
    return out.swapaxes(0, axis)


def _shifted(
    u: np.ndarray, axis: int, beyond: tuple[np.ndarray, np.ndarray] | None = None
) -> tuple[np.ndarray, np.ndarray]:
    """Return the values one node down and up ``axis``, repeating the end nodes by default."""
    v = u.swapaxes(0, axis)
    first, last = (v[0], v[-1]) if beyond is None else beyond
    padded = np.concatenate([first[None], v, last[None]])
    return padded[:-2].swapaxes(0, axis), padded[2:].swapaxes(0, axis)

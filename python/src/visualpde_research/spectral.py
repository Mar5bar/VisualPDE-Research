"""Spectral differentiation and transforms on the vertex-centred grid (docs/decisions/0013).

A field with no-flux ends continues evenly beyond them, and one that is zero at its ends
continues oddly, so each is part of a periodic field and has a Fourier series. ``symmetry``
says which: ``"periodic"``, ``"even"`` or ``"odd"``.
"""

from __future__ import annotations

import functools
from collections.abc import Callable
from typing import Any

import numpy as np
import scipy.fft

SYMMETRIES = {"periodic": "periodic", "neumann": "even", "dirichlet": "odd"}
_OPPOSITE = {"periodic": "periodic", "even": "odd", "odd": "even"}
_FORWARD: dict[str, Callable[..., Any]] = {
    "periodic": scipy.fft.fft,
    "even": functools.partial(scipy.fft.dct, type=1),
    "odd": functools.partial(scipy.fft.dst, type=1),
}
_INVERSE: dict[str, Callable[..., Any]] = {
    "periodic": scipy.fft.ifft,
    "even": functools.partial(scipy.fft.idct, type=1),
    "odd": functools.partial(scipy.fft.idst, type=1),
}


def derivative(u: np.ndarray, axis: int, symmetry: str, h: float, order: int) -> np.ndarray:
    """Differentiate a field along an axis, by differentiating its Fourier series."""
    v = np.moveaxis(u, axis, 0)
    steps = len(v) - 1
    whole = _whole_period(v, symmetry)
    count = len(whole)
    factor = (2j * np.pi / (count * h) * np.arange(count // 2 + 1)) ** order
    if order % 2 and count % 2 == 0:
        factor[-1] = 0  # the sawtooth's slope is zero at every node
    modes = np.fft.rfft(whole, axis=0) * factor.reshape(-1, *[1] * (v.ndim - 1))
    result = np.fft.irfft(modes, count, axis=0)
    return np.moveaxis(result[np.arange(steps + 1) % count], 0, axis)


def interpolate(u: np.ndarray, axis: int, symmetry: str, h: float, x: np.ndarray) -> np.ndarray:
    """Evaluate a field's Fourier series at the distances ``x`` along an axis from its start."""
    whole = _whole_period(np.moveaxis(u, axis, 0), symmetry)
    count = len(whole)
    k = np.arange(count // 2 + 1)
    waves = np.exp(2j * np.pi / (count * h) * np.outer(x, k)) / count
    # Every mode but the mean and the sawtooth stands for its conjugate too.
    waves[:, (k > 0) & (2 * k < count)] *= 2
    values = np.tensordot(waves, np.fft.rfft(whole, axis=0), axes=1).real
    return np.moveaxis(values, 0, axis)


def _whole_period(v: np.ndarray, symmetry: str) -> np.ndarray:
    """Continue a field on all the nodes of its first axis to one whole period."""
    if symmetry == "periodic":
        return v[:-1]
    mirrored = v[-2:0:-1]
    return np.concatenate([v, mirrored if symmetry == "even" else -mirrored])


def flux_divergence(
    u: np.ndarray, coeff: np.ndarray, axis: int, symmetry: str, h: float
) -> np.ndarray:
    """Return ``d/dx (D du/dx)`` along ``axis``, with ``D`` (``coeff``) given at the nodes."""
    if coeff.ndim == 0:
        return coeff * derivative(u, axis, symmetry, h, 2)
    flux = coeff * derivative(u, axis, symmetry, h, 1)
    divergence = derivative(flux, axis, _OPPOSITE[symmetry], h, 1)
    steps = u.shape[axis] - 1
    if symmetry == "odd" or (symmetry == "periodic" and steps % 2):
        return divergence
    # First derivatives can't see the sawtooth, the grid's finest mode, so without this it would
    # never decay. It diffuses at the mean rate.
    along = [-1 if a == axis else 1 for a in range(u.ndim)]
    sawtooth = ((-1.0) ** np.arange(steps + 1)).reshape(along)
    weights = np.full(steps + 1, 1 / steps)
    weights[[0, -1]] /= 2

    def mean(f: np.ndarray) -> np.ndarray:
        return np.sum(f * weights.reshape(along), axis=axis, keepdims=True)

    return divergence - (np.pi / h) ** 2 * mean(coeff) * mean(u * sawtooth) * sawtooth


def to_modes(u: np.ndarray, symmetries: list[str]) -> np.ndarray:
    """Transform a species' unknowns into the amplitudes of the modes of the Laplacian.

    ``symmetries`` has one entry per array axis. The unknowns are all of an even axis's nodes,
    the inner ones of an odd axis and one period of a periodic one.
    """
    for axis, symmetry in enumerate(symmetries):
        u = _FORWARD[symmetry](u, axis=axis, norm="forward")
    return u


def from_modes(modes: np.ndarray, symmetries: list[str]) -> np.ndarray:
    """Invert `to_modes`."""
    for axis, symmetry in enumerate(symmetries):
        modes = _INVERSE[symmetry](modes, axis=axis, norm="forward")
    return np.real(modes)


def wavenumbers(count: int, symmetry: str, h: float) -> np.ndarray:
    """Return the wavenumber of each of the modes along an axis with ``count`` unknowns."""
    if symmetry == "periodic":
        return 2 * np.pi * np.abs(scipy.fft.fftfreq(count, h))
    if symmetry == "even":
        return np.pi * np.arange(count) / ((count - 1) * h)
    return np.pi * np.arange(1, count + 1) / ((count + 1) * h)


def tail(u: np.ndarray, symmetries: list[str]) -> float:
    """Return the size of a field's finest modes relative to its largest, leaving out its mean.

    These are the modes in the top third of the wavenumbers along any axis. They are small when
    the grid resolves the field. A large mean would hide those that aren't. ``u`` is the full
    field, with one symmetry per array axis.
    """
    inner = {"periodic": slice(None, -1), "even": slice(None), "odd": slice(1, -1)}
    amplitudes = np.abs(to_modes(u[tuple(inner[s] for s in symmetries)], symmetries))
    finest = np.zeros(amplitudes.shape, dtype=bool)
    for axis, symmetry in enumerate(symmetries):
        k = wavenumbers(amplitudes.shape[axis], symmetry, 1.0)
        np.moveaxis(finest, axis, 0)[k > 2 / 3 * np.pi] = True
    rounding = 1e-12 * amplitudes.max()
    if "odd" not in symmetries:
        amplitudes.flat[0] = 0
    largest = amplitudes.max()
    return float(amplitudes[finest].max() / largest) if largest > rounding else 0.0

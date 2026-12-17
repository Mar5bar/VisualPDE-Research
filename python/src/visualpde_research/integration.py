"""Integrating a semi-discretised problem in time."""

from __future__ import annotations

from dataclasses import dataclass
from typing import Any

import numpy as np
from scipy.integrate import solve_ivp

from .discretisation import SemiDiscrete
from .grid import Grid

# solve_ivp's implicit methods, which take a Jacobian sparsity pattern.
_IMPLICIT = {"BDF", "Radau"}


@dataclass(frozen=True)
class Solution:
    """The solution of a problem at the output times.

    Attributes
    ----------
    t : numpy.ndarray
        The output times.
    grid : Grid
        The grid.
    fields : dict
        Each species' field by name, of shape ``(len(t), *grid.shape)``.
    options : dict
        The numerical choices that were used: ``method``, ``spacing`` and ``rtol``/``atol``
        or ``dt``.
    """

    t: np.ndarray
    grid: Grid
    fields: dict[str, np.ndarray]
    options: dict[str, Any]


def solve(
    ode: SemiDiscrete,
    method: str | None = None,
    t_end: float | None = None,
    output_times: list[float] | np.ndarray | None = None,
    rtol: float | None = None,
    atol: float | None = None,
    dt: float | None = None,
) -> Solution:
    """Integrate a semi-discretised problem in time.

    Each option defaults to the spec's hint (``solver``, ``time``), then to the default below.

    Parameters
    ----------
    ode : SemiDiscrete
        The output of `discretise`.
    method : str, optional
        ``"BDF"`` (the default), ``"RK45"`` or ``"forwardEuler"`` (as on the web), which mean
        the same in every backend (docs/decisions/0005-run-directory.md), or any other
        method of `scipy.integrate.solve_ivp`.
    t_end : float, optional
        The end time. Required if the spec's ``time.end`` is null.
    output_times : array_like, optional
        The times at which to record the solution, increasing and within the time span.
        Defaults to the spec's ``outputTimes``, or 101 equally spaced times if there are
        none or ``t_end`` is given.
    rtol, atol : float, optional
        Tolerances for adaptive methods. Default 1e-6 and 1e-9.
    dt : float, optional
        The time step for forward Euler. Defaults to the spec's ``solver.dt``, then the
        step the web used (``provenance.web.dt``).

    Returns
    -------
    Solution
        The solution at the output times.

    Raises
    ------
    ValueError
        If there is no end time, the output times are invalid, or forward Euler has no time
        step.
    RuntimeError
        If the integrator fails.
    """
    spec = ode.problem.spec
    hints = spec.get("solver", {})
    chosen: str = _first(method, hints.get("method"), "BDF")
    spec_times = spec.get("time", {}).get("outputTimes")
    if output_times is None and t_end is None and spec_times:
        output_times = spec_times
    t_end = _first(t_end, ode.t_end)
    if t_end is None:
        raise ValueError("The spec's time.end is null (open-ended), so pass t_end")
    if output_times is None:
        output_times = np.linspace(ode.t0, t_end, 101)
    times = np.asarray(output_times, dtype=float)
    if times.size == 0 or np.any(np.diff(times) < 0) or times[0] < ode.t0 or times[-1] > t_end:
        raise ValueError(
            f"Output times must increase within [{ode.t0}, {t_end}], not {times.tolist()}"
        )

    options: dict[str, Any] = {"method": chosen, "spacing": ode.grid.spacing}
    if chosen == "forwardEuler":
        dt = _first(dt, hints.get("dt"), spec.get("provenance", {}).get("web", {}).get("dt"))
        if dt is None:
            raise ValueError("forwardEuler needs a time step: pass dt")
        options["dt"] = dt
        ys = _forward_euler(ode, times, dt)
    else:
        rtol = _first(rtol, hints.get("rtol"), 1e-6)
        atol = _first(atol, hints.get("atol"), 1e-9)
        options |= {"rtol": rtol, "atol": atol}
        extra: dict[str, Any] = {"jac_sparsity": ode.jac_sparsity} if chosen in _IMPLICIT else {}
        result = solve_ivp(
            ode.rhs,
            (ode.t0, t_end),
            ode.y0,
            method=chosen,
            t_eval=times,
            rtol=rtol,
            atol=atol,
            **extra,
        )
        if not result.success:
            raise RuntimeError(f"{chosen} failed at t = {result.t[-1]}: {result.message}")
        ys = result.y.T
    frames = [ode.fields(t, y) for t, y in zip(times, ys, strict=True)]
    fields = {name: np.stack([f[name] for f in frames]) for name in ode.problem.species_names}
    return Solution(times, ode.grid, fields, options)


def _forward_euler(ode: SemiDiscrete, times: np.ndarray, dt: float) -> list[np.ndarray]:
    t, y = ode.t0, ode.y0.copy()
    out = []
    for target in times:
        # Shorten the last step before each output time to land on it exactly.
        while target - t > 1e-12 * max(1.0, abs(target)):
            step = min(dt, target - t)
            y = y + step * ode.rhs(t, y)
            t += step
        out.append(y.copy())
    return out


def _first(*values: Any) -> Any:
    """Return the first value that isn't None (so that 0 is kept)."""
    return next((v for v in values if v is not None), None)

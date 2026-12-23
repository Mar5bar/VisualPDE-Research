"""Integrating a semi-discretised problem in time."""

from __future__ import annotations

from dataclasses import dataclass, field
from typing import Any

import numpy as np
from scipy.integrate import solve_ivp

from .discretisation import SemiDiscrete
from .grid import Grid

# solve_ivp's implicit methods, which take a Jacobian sparsity pattern.
_IMPLICIT = {"BDF", "Radau"}
# The browser's schemes, which take a fixed step dt (docs/decisions/0007).
FIXED_STEP = ("forwardEuler", "adamsBashforth2", "midpoint", "rungeKutta4")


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
        The numerical choices that were used: ``method``, ``gridType``, ``spacing`` and
        ``rtol``/``atol`` or ``dt``.
    quantities : dict
        The value of each quantity asked of `solve` at every output time, by name.
    """

    t: np.ndarray
    grid: Grid
    fields: dict[str, np.ndarray]
    options: dict[str, Any]
    quantities: dict[str, np.ndarray] = field(default_factory=dict)


def solve(
    ode: SemiDiscrete,
    method: str | None = None,
    t_end: float | None = None,
    output_times: list[float] | np.ndarray | None = None,
    rtol: float | None = None,
    atol: float | None = None,
    dt: float | None = None,
    quantities: dict[str, dict[str, str]] | None = None,
) -> Solution:
    """Integrate a semi-discretised problem in time.

    Each option defaults to the spec's hint (``solver``, ``time``), then to the default below.

    Parameters
    ----------
    ode : SemiDiscrete
        The output of `discretise`.
    method : str, optional
        ``"RK45"`` (the default; docs/decisions/0008), ``"BDF"``, or one of the browser's
        fixed-step schemes ``"forwardEuler"``, ``"adamsBashforth2"``, ``"midpoint"`` and
        ``"rungeKutta4"``, which mean the same in every backend
        (docs/decisions/0005-run-directory.md and 0007), or any other method of
        `scipy.integrate.solve_ivp`. A problem with a mask that changes in time needs a
        fixed-step scheme, and one with white noise needs ``"forwardEuler"``; they default
        to it (docs/decisions/0011).
    t_end : float, optional
        The end time. Required if the spec's ``time.end`` is null.
    output_times : array_like, optional
        The times at which to record the solution, increasing and within the time span.
        Defaults to the spec's ``outputTimes``, or 101 equally spaced times if there are
        none or ``t_end`` is given.
    rtol, atol : float, optional
        Tolerances for adaptive methods. Default 1e-6 and 1e-9.
    dt : float, optional
        The time step for the fixed-step schemes. Defaults to the spec's ``solver.dt``, then
        the step the web used (``provenance.web.dt``). A step is shortened to land on each
        output time.
    quantities : dict, optional
        Numbers to compute at every output time: ``{name: {"expression": ..., "reduce": ...}}``,
        where ``reduce`` is ``"mean"``, ``"integral"``, ``"max"``, ``"min"`` or ``"std"`` (the
        standard deviation) over the domain.

    Returns
    -------
    Solution
        The solution at the output times.

    Raises
    ------
    ValueError
        If there is no end time, the output times are invalid, a fixed-step scheme has no
        time step, or the problem needs a different kind of method.
    RuntimeError
        If the integrator fails, or a fixed-step scheme's solution stops being finite.
    """
    spec = ode.problem.spec
    hints = spec.get("solver", {})
    needs_steps = ode.noise is not None or ode.settle is not None
    chosen: str = _first(method, hints.get("method"), "forwardEuler" if needs_steps else "RK45")
    if ode.noise is not None and chosen != "forwardEuler":
        raise ValueError(f"White noise needs the method forwardEuler, not {chosen}")
    if ode.settle is not None and chosen not in FIXED_STEP:
        raise ValueError(
            f"A mask that changes in time needs a fixed-step method {FIXED_STEP}, not {chosen}"
        )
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

    # Compiled first, so that a mistake in one is found before the solve.
    measures = {
        name: ode.quantity(q["expression"], q["reduce"]) for name, q in (quantities or {}).items()
    }
    options: dict[str, Any] = {
        "method": chosen,
        "gridType": ode.grid_type,
        "spacing": ode.grid.spacing,
    }
    if chosen in FIXED_STEP:
        dt = _first(dt, hints.get("dt"), spec.get("provenance", {}).get("web", {}).get("dt"))
        if dt is None:
            raise ValueError(f"{chosen} needs a time step: pass dt")
        options["dt"] = dt
        ys = _fixed_step(ode, times, dt, chosen)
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
    measured = {
        name: np.array([measure(t, y) for t, y in zip(times, ys, strict=True)])
        for name, measure in measures.items()
    }
    return Solution(times, ode.grid, fields, options, measured)


def _fixed_step(ode: SemiDiscrete, times: np.ndarray, dt: float, scheme: str) -> list[np.ndarray]:
    draw = None if ode.noise is None else ode.noise()
    f = ode.rhs
    t, y = ode.t0, ode.y0.copy()
    previous: tuple[np.ndarray, float] | None = None  # AB2's slope and step from the last step
    out = []
    for target in times:
        # Shorten the last step before each output time to land on it exactly.
        while target - t > 1e-12 * max(1.0, abs(target)):
            h = min(dt, target - t)
            k1 = f(t, y) if draw is None else f(t, y, draw(h))
            match scheme:
                case "forwardEuler":
                    y = y + h * k1
                case "adamsBashforth2":
                    # Variable-step AB2. For the first step, the browser takes the missing slope
                    # at t - h from the initial state.
                    k0, h0 = previous or (f(t - h, y), h)
                    r = h / (2 * h0)
                    y = y + h * ((1 + r) * k1 - r * k0)
                    previous = (k1, h)
                case "midpoint":
                    y = y + h * f(t + h / 2, y + h / 2 * k1)
                case "rungeKutta4":
                    k2 = f(t + h / 2, y + h / 2 * k1)
                    k3 = f(t + h / 2, y + h / 2 * k2)
                    k4 = f(t + h, y + h * k3)
                    y = y + h / 6 * (k1 + 2 * k2 + 2 * k3 + k4)
            t += h
            if ode.settle is not None:
                y = ode.settle(t, y)
            if not np.isfinite(y).all():
                raise RuntimeError(
                    f"{scheme} blew up at t = {t:g}: dt = {dt:g} may be too large to be stable"
                )
        t = target  # so that rounding doesn't build up over many steps
        out.append(y.copy())
    return out


def _first(*values: Any) -> Any:
    """Return the first value that isn't None (so that 0 is kept)."""
    return next((v for v in values if v is not None), None)

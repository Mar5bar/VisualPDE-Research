"""Integrating a semi-discretised problem in time."""

from __future__ import annotations

import contextlib
import functools
from dataclasses import dataclass, field
from typing import Any

import numpy as np
import scipy.sparse
import scipy.sparse.linalg
from scipy.integrate import BDF, solve_ivp
from scipy.sparse.linalg import LinearOperator, SuperLU, gmres, splu

from .discretisation import Group, LinearPart, SemiDiscrete
from .grid import Grid

# solve_ivp's implicit methods, which take a Jacobian sparsity pattern.
_IMPLICIT = {"BDF", "Radau"}
# The browser's schemes, which take a fixed step dt (docs/decisions/0007).
FIXED_STEP = ("forwardEuler", "adamsBashforth2", "midpoint", "rungeKutta4")
# The methods that can solve equations that use dt (docs/decisions/0018).
USE_DT = ("rungeKutta4", "midpoint", "adamsBashforth2", "forwardEuler", "symplectic")
# BDF solves iteratively from this many unknowns, below which factorising is as fast.
_ITERATIVE_FROM = 5000
# The method S6 of Blanes and Moan (2002, J. Comput. Appl. Math. 142, 313-330), as steps of
# the first group of species (_DRIFT) between those of the second (_KICK).
_DRIFT = (0.0792036964311957, 0.353172906049774, -0.0420650803577195)
_DRIFT = (*_DRIFT, 1 - 2 * sum(_DRIFT), *_DRIFT[::-1])
_KICK = (0.209515106613362, -0.143851773179818)
_KICK = (*_KICK, 0.5 - sum(_KICK), 0.5 - sum(_KICK), *_KICK[::-1])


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
        The numerical choices that were used: ``method``, ``gridType``, ``space``,
        ``spacing`` and ``rtol``/``atol`` or ``dt``.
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
        ``"rungeKutta4"``, or the exponential integrator ``"ETDRK4"``, for constant diffusion
        on boxes (docs/decisions/0013), or ``"symplectic"``, which takes fixed steps, for models
        that conserve an energy (docs/decisions/0016). These mean the same in every backend
        (docs/decisions/0005-run-directory.md and 0007), or any other method of
        `scipy.integrate.solve_ivp`. A problem with a mask that changes in time needs a
        fixed-step scheme, and one with white noise needs ``"forwardEuler"``; they default
        to it (docs/decisions/0011). One whose equations use the time step ``dt`` needs a
        fixed-step scheme or ``"symplectic"``, and defaults to ``"rungeKutta4"``
        (docs/decisions/0018).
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
        output time. The symplectic method instead divides the time between outputs into equal
        steps of at most ``dt``, and by default chooses it from the model's fastest oscillation.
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
    default = "forwardEuler" if needs_steps else "rungeKutta4" if ode.uses_dt else "RK45"
    chosen: str = _first(method, hints.get("method"), default)
    if ode.noise is not None and chosen != "forwardEuler":
        raise ValueError(f"White noise needs the method forwardEuler, not {chosen}")
    if ode.settle is not None and chosen not in FIXED_STEP:
        raise ValueError(
            f"A mask that changes in time needs a fixed-step method {FIXED_STEP}, not {chosen}"
        )
    if ode.uses_dt and chosen not in USE_DT:
        raise ValueError(
            f"The equations use the time step dt, so they need a method with fixed steps {USE_DT}, "
            f"not {chosen}"
        )
    if ode.space == "spectral" and chosen in _IMPLICIT:
        raise ValueError(f"{chosen} is too slow in spectral space: use ETDRK4 or RK45")
    spec_times = spec.get("time", {}).get("outputTimes")
    if output_times is None and t_end is None and spec_times:
        output_times = spec_times
    t_end = _first(t_end, ode.t_end)
    if t_end is None:
        raise ValueError("The spec's time.end is null (open-ended), so pass t_end")
    if output_times is None:
        output_times = np.linspace(ode.t0, t_end, 101)
    times = np.asarray(output_times, dtype=float)
    if times.size == 0 or np.any(np.diff(times) <= 0) or times[0] < ode.t0 or times[-1] > t_end:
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
        "space": ode.space,
        "spacing": ode.grid.spacing,
    }
    if chosen in FIXED_STEP:
        dt = _first(dt, hints.get("dt"), spec.get("provenance", {}).get("web", {}).get("dt"))
        if dt is None:
            raise ValueError(f"{chosen} needs a time step: pass dt")
        _check_step(dt)
        options["dt"] = dt
        ys = _fixed_step(ode, times, dt, chosen)
    elif chosen == "symplectic":
        groups = ode.separate()
        dt = _first(dt, hints.get("dt"))
        if dt is None and ode.uses_dt:
            raise ValueError(
                "symplectic can't choose the time step of equations that use it: pass dt"
            )
        if dt is not None:
            _check_step(dt)
        else:
            dt = _resolving_step(ode, groups, times[-1] - ode.t0)
        options["dt"] = dt
        ys = _symplectic(ode, groups, times, dt)
    else:
        tolerances: tuple[float, float] = (
            _first(rtol, hints.get("rtol"), 1e-6),
            _first(atol, hints.get("atol"), 1e-9),
        )
        # Only ETDRK4 can do without an absolute tolerance, if it has a relative one. SciPy would
        # never finish where the solution is zero.
        relative_only = chosen == "ETDRK4" and tolerances[1] == 0 and tolerances[0] > 0
        if tolerances[1] <= 0 and not relative_only:
            raise ValueError(f"{chosen} needs an absolute tolerance above zero")
        options |= dict(zip(("rtol", "atol"), tolerances, strict=True))
        if chosen == "ETDRK4":
            ys = _exponential(ode, times, *tolerances)
        else:
            ys = _solve_ivp(ode, chosen, times, t_end, *tolerances)
    frames = [ode.fields(t, y, options.get("dt")) for t, y in zip(times, ys, strict=True)]
    fields = {name: np.stack([f[name] for f in frames]) for name in ode.problem.species_names}
    measured = {
        name: np.array([measure(t, y, options.get("dt")) for t, y in zip(times, ys, strict=True)])
        for name, measure in measures.items()
    }
    return Solution(times, ode.grid, fields, options, measured)


class _SparseBDF(BDF):
    """SciPy's BDF, factorising less often and with the unknowns in an order that suits a grid.

    Newton's method solves with ``I - c J``, where ``c`` grows with the step. As in CVODE
    (Hindmarsh et al., 2005), the factors for one ``c`` serve for others within 30% of it.

    Given the problem's constant ``diffusion``, it solves with GMRES instead, preconditioned by
    ``I - c`` times the diffusion, which is what makes the matrix ill-conditioned on a fine grid.
    If that fails to converge, it factorises until the Jacobian next changes.
    """

    def __init__(self, *args: Any, diffusion: LinearPart | None = None, **options: Any) -> None:
        super().__init__(*args, **options)
        self._diffusion = diffusion
        self._jacobian = self.J
        self._kept: tuple[SuperLU, float] | None = None  # the factors, and the size of their c J
        self._find_jacobian = self.jac
        self.jac = self._refresh_jacobian
        self.lu = self._prepare

    def _refresh_jacobian(self, t: float, y: np.ndarray) -> scipy.sparse.csc_matrix:
        self._kept = None
        self._jacobian = self._find_jacobian(t, y)
        return self._jacobian

    def _prepare(
        self, matrix: scipy.sparse.csc_matrix
    ) -> SuperLU | _ScaledFactors | _Preconditioned:
        if self._diffusion is None or self._kept is not None:
            return self.factorise(matrix)
        of_jacobian = float(scipy.sparse.linalg.norm(self._jacobian))
        size = float(scipy.sparse.linalg.norm(matrix - self.I))
        c = size / of_jacobian if of_jacobian > 0 else 0.0
        return _Preconditioned(self, matrix, self._diffusion, c)

    def factorise(self, matrix: scipy.sparse.csc_matrix) -> SuperLU | _ScaledFactors:
        size = float(scipy.sparse.linalg.norm(matrix - self.I))
        if self._kept is not None:
            factors, kept_size = self._kept
            if abs(size - kept_size) <= 0.3 * kept_size:
                scale = 2 * kept_size / (kept_size + size) if size > 0 else 1.0
                return _ScaledFactors(factors, scale)
        self.nlu += 1
        # A stencil's matrix has a symmetric pattern, for which this order leaves about half the
        # non-zeros of SciPy's default.
        factors = splu(matrix, permc_spec="MMD_AT_PLUS_A")
        self._kept = factors, size
        return factors


class _Preconditioned:
    """Solves with ``I - c J`` by GMRES, preconditioned by the exact solution for the diffusion."""

    def __init__(
        self, solver: _SparseBDF, matrix: scipy.sparse.csc_matrix, diffusion: LinearPart, c: float
    ) -> None:
        self._solver = solver
        self._matrix = matrix
        self._factors: SuperLU | _ScaledFactors | None = None
        damping = 1 / (1 - c * diffusion.rates)

        def precondition(v: np.ndarray) -> np.ndarray:
            return diffusion.from_modes(damping * diffusion.to_modes(np.ravel(v)))

        # SciPy's type information describes a subclass's constructor.
        self._preconditioner = LinearOperator(matrix.shape, matvec=precondition)  # pyright: ignore[reportCallIssue]

    def solve(self, b: np.ndarray) -> np.ndarray:
        if self._factors is None:
            # Newton's method repeats the solve, so each need only reduce the error well.
            x, failed = gmres(
                self._matrix, b, M=self._preconditioner, rtol=1e-4, restart=40, maxiter=1
            )
            if not failed:
                return x
            self._factors = self._solver.factorise(self._matrix)
        return self._factors.solve(b)


@dataclass(frozen=True)
class _ScaledFactors:
    """The factors of a matrix near the one to solve with, and a scale that makes up for it."""

    factors: SuperLU
    scale: float

    def solve(self, b: np.ndarray) -> np.ndarray:
        return self.scale * self.factors.solve(b)


def _solve_ivp(
    ode: SemiDiscrete, method: str, times: np.ndarray, t_end: float, rtol: float, atol: float
) -> np.ndarray:
    if t_end == ode.t0:
        return ode.y0[np.newaxis]
    if not np.isfinite(ode.rhs(ode.t0, ode.y0)).all():  # SciPy would never finish
        raise RuntimeError(f"{method} failed after t = {ode.t0}: the rates of change aren't finite")
    solver: Any = _SparseBDF if method == "BDF" else method
    extra: dict[str, Any] = {"jac_sparsity": ode.jac_sparsity} if method in _IMPLICIT else {}
    if method == "BDF" and ode.grid.dimension > 1 and ode.y0.size >= _ITERATIVE_FROM:
        # Diffusion that ETDRK4 can't treat has no exact solution to precondition with.
        with contextlib.suppress(NotImplementedError):
            extra["diffusion"] = ode.linear()
    result = solve_ivp(
        ode.rhs,
        (ode.t0, t_end),
        ode.y0,
        method=solver,
        t_eval=times,
        rtol=rtol,
        atol=atol,
        **extra,
    )
    if not result.success:
        reached = result.t[-1] if len(result.t) else ode.t0
        raise RuntimeError(f"{method} failed after t = {reached}: {result.message}")
    return result.y.T


def _exponential(
    ode: SemiDiscrete, times: np.ndarray, rtol: float, atol: float
) -> list[np.ndarray]:
    """Integrate with ETDRK4 (Cox and Matthews, 2002), in the modes of the diffusion.

    Each step is compared with two of half the length. Steps are the time between outputs
    divided by a power of two, so that they land on the outputs and few lengths need
    coefficients.
    """
    linear = ode.linear()

    def rest(t: float, v: np.ndarray) -> np.ndarray:
        """Evaluate everything but the linear part."""
        return linear.to_modes(ode.rhs(t, linear.from_modes(v))) - linear.rates * v

    coefficients = functools.lru_cache(maxsize=4)(lambda h: _etdrk4_coefficients(h * linear.rates))

    def step(t: float, v: np.ndarray, h: float, n1: np.ndarray) -> np.ndarray:
        # Outputs that are equally spaced but for rounding share their coefficients.
        e, e2, q, f1, f2, f3 = coefficients(float(f"{h:.11e}"))
        a = e2 * v + h * q * n1
        n2 = rest(t + h / 2, a)
        n3 = rest(t + h / 2, e2 * v + h * q * n2)
        n4 = rest(t + h, e2 * a + h * q * (2 * n3 - n1))
        return e * v + h * (f1 * n1 + 2 * f2 * (n2 + n3) + f3 * n4)

    def size(y: np.ndarray, scale: np.ndarray) -> float:
        # With atol = 0, a value that stays zero has no scale, and no error either.
        with np.errstate(divide="ignore", invalid="ignore"):
            return float(np.sqrt(np.mean(np.where(y == 0, 0, y / scale) ** 2)))

    t, y = ode.t0, ode.y0
    v = linear.to_modes(y)
    scale = atol + rtol * np.abs(y)
    slope = size(ode.rhs(t, y), scale)
    # The usual first step: one that changes the solution by a hundredth.
    span = times[-1] - t
    h = max(0.01 * size(y, scale) / slope, 1e-6 * span) if slope > 0 else span
    out = []
    for target in times:
        start, gap = t, target - t
        if gap <= 1e-12 * max(1.0, abs(target)):
            out.append(y.copy())
            continue
        level = max(0, int(np.ceil(np.log2(gap / h))))
        done = 0  # steps of length gap / 2^level taken since the last output
        while done < 2**level:
            h = gap / 2**level
            t = start + done * h
            # Steps that are far too long may overflow, and are then refused.
            with np.errstate(over="ignore", invalid="ignore"):
                n1 = rest(t, v)
                whole = step(t, v, h, n1)
                half = step(t, v, h / 2, n1)
                half = step(t + h / 2, half, h / 2, rest(t + h / 2, half))
                proposed = linear.from_modes(half)
                scale = atol + rtol * np.maximum(np.abs(y), np.abs(proposed))
                error = size(proposed - linear.from_modes(whole), scale) / 15
            if not error <= 1:  # or it isn't finite
                level += 1
                done *= 2
                if gap / 2**level < 1e-14 * max(abs(t), gap):
                    raise RuntimeError(f"ETDRK4 failed at t = {t:g}: its steps became too small")
                continue
            v, y = half, proposed
            done += 1
            # Twice the step makes about 32 times the error.
            if error < 1 / 64 and (level == 0 or done % 2 == 0):
                h *= 2
                if level > 0:
                    level -= 1
                    done //= 2
        t = target
        out.append(y.copy())
    return out


def _etdrk4_coefficients(z: np.ndarray) -> tuple[np.ndarray, ...]:
    """Return ETDRK4's coefficients for each ``z``, the step length times a mode's rate.

    The formulae lose their accuracy to rounding near zero, so they are averaged over a circle
    around ``z`` instead (Kassam and Trefethen, 2005).
    """
    points = 32
    circle = np.exp(2j * np.pi * (np.arange(points) + 0.5) / points)
    if np.isrealobj(z):  # the lower half of the circle gives the conjugates
        points //= 2
        circle = circle[:points]
    q, f1, f2, f3 = (np.zeros(z.shape, dtype=complex) for _ in range(4))
    for r in circle:
        w = z + r
        root = np.exp(w / 2)
        e, square = root * root, w * w
        cube = square * w
        q += (root - 1) / w
        f1 += (-4 - w + e * (4 - 3 * w + square)) / cube
        f2 += (2 + w + e * (w - 2)) / cube
        f3 += (-4 - 3 * w - square + e * (4 - w)) / cube
    means = [c / points if np.iscomplexobj(z) else np.real(c) / points for c in (q, f1, f2, f3)]
    return np.exp(z), np.exp(z / 2), *means


def _fixed_step(ode: SemiDiscrete, times: np.ndarray, dt: float, scheme: str) -> list[np.ndarray]:
    draw = None if ode.noise is None else ode.noise()
    t, y = ode.t0, ode.y0.copy()
    previous: tuple[np.ndarray, float] | None = None  # AB2's slope and step from the last step
    out = []
    for target in times:
        # Shorten the last step before each output time to land on it exactly.
        while target - t > 1e-12 * max(1.0, abs(target)):
            h = min(dt, target - t)
            f = functools.partial(ode.rhs, dt=h)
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


def _resolving_step(ode: SemiDiscrete, groups: tuple[Group, Group], span: float) -> float:
    """Return the time in which the model's fastest oscillation turns by one radian.

    Near the initial state, u' = Av and v' = Bu for the two groups, so the fastest frequency is
    the root of the largest eigenvalue of BA, found by the power method.
    """
    first, second = groups
    t, y = ode.t0, ode.y0

    def change(to: Group, of: Group, direction: np.ndarray) -> np.ndarray:
        """Differentiate the rates of one group along a change in the other."""
        size = np.abs(direction).max()
        if size == 0:
            return np.zeros(to.nodes.size)
        step = 1e-6 * max(1.0, float(np.abs(y).max())) / size
        moved = y.copy()
        moved[of.nodes] += step * direction
        rates = [ode.rhs(t, at, None, to.species) for at in (moved, y)]
        return (rates[0] - rates[1]) / step

    v = np.sin(np.arange(1.0, second.nodes.size + 1) ** 2)
    growth = 0.0
    for _ in range(50):
        v = change(second, first, change(first, second, v / np.abs(v).max()))
        growth = float(np.abs(v).max())
        if not np.isfinite(growth):
            raise ValueError("The symplectic method can't choose a time step here: pass dt")
        if growth == 0:
            break
    return min(span, 1 / np.sqrt(growth)) if growth > 0 else span


def _symplectic(
    ode: SemiDiscrete, groups: tuple[Group, Group], times: np.ndarray, dt: float
) -> list[np.ndarray]:
    """Integrate with a fourth-order symplectic method (docs/decisions/0016)."""
    first, second = groups
    t, y = ode.t0, ode.y0.copy()
    out = []
    for target in times:
        gap = target - t
        steps = max(1, int(np.ceil(gap / dt - 1e-9))) if gap > 1e-12 * max(1.0, abs(target)) else 0
        h = gap / max(steps, 1)
        # Each group's rates depend on time as if it moved with the other group.
        rate = ode.rhs(t, y, None, first.species, h)
        for k in range(steps):
            start = t + k * h
            drifted = kicked = 0.0
            for drift, kick in zip(_DRIFT, _KICK, strict=False):
                y[first.nodes] += drift * h * rate
                drifted += drift
                at = start + drifted * h
                y[second.nodes] += kick * h * ode.rhs(at, y, None, second.species, h)
                kicked += kick
                rate = ode.rhs(start + kicked * h, y, None, first.species, h)
            # The next step starts with these rates, as the second group has stopped changing.
            y[first.nodes] += _DRIFT[-1] * h * rate
            if not np.isfinite(y).all():
                raise RuntimeError(
                    f"symplectic blew up at t = {start + h:g}: dt = {dt:g} may be too large to be "
                    "stable"
                )
        t = target
        out.append(y.copy())
    return out


def _check_step(dt: float) -> None:
    if not dt > 0:
        raise ValueError(f"The time step dt must be positive, not {dt}")


def _first(*values: Any) -> Any:
    """Return the first value that isn't None (so that 0 is kept)."""
    return next((v for v in values if v is not None), None)

"""Method-of-lines semi-discretisation of a problem by finite differences.

Each species is a field on a grid of nodes (see `grid`). Its unknowns are the nodes
it doesn't determine from boundary data: Dirichlet nodes take their boundary values, and on a
periodic axis the last node copies the first. The right-hand side rebuilds the full fields,
applies the operators in `operators`, and returns the time derivatives of the unknowns.
"""

from __future__ import annotations

import itertools
from collections.abc import Callable
from dataclasses import dataclass
from typing import Any

import numpy as np
import scipy.sparse
import sympy as sp

from .expressions import expand_spatial_functions, numpy_function, parse_expression
from .grid import AXIS_NAMES, Grid
from .operators import first_derivative, flux_divergence, ghosts, pad, second_derivative
from .problem import Problem

SIDES = (("left", "right"), ("bottom", "top"), ("front", "back"))


@dataclass(frozen=True)
class _Compiled:
    """An expression compiled for NumPy, evaluated from a dict of named fields."""

    fn: Callable[..., np.ndarray]
    args: tuple[str, ...]

    def __call__(self, env: dict[str, Any]) -> np.ndarray:
        return np.asarray(self.fn(*(env[a] for a in self.args)), dtype=float)


@dataclass(frozen=True)
class _Boundary:
    """One species' boundary conditions along one axis: the types and values at each end."""

    kind: tuple[str, str]
    value: tuple[_Compiled | None, _Compiled | None]

    @property
    def periodic(self) -> bool:
        return self.kind[0] == "periodic"


@dataclass(frozen=True)
class SemiDiscrete:
    """A problem semi-discretised in space: the ODE system ``dy/dt = rhs(t, y)``.

    Attributes
    ----------
    problem : Problem
        The problem that was discretised.
    grid : Grid
        The grid.
    grid_type : str
        ``"vertex"`` or ``"web"`` (see `discretise`).
    constants : dict
        The values of the parameters and the domain lengths (``L_x``, ``L``, ...).
    t0 : float
        The start time.
    t_end : float or None
        The end time from the spec, or None if it is open-ended.
    y0 : numpy.ndarray
        The initial values of the unknowns.
    rhs : callable
        ``rhs(t, y)``, the time derivatives of the unknowns.
    fields : callable
        ``fields(t, y)``, the full field of every species (including boundary nodes), by name.
    jac_sparsity : scipy.sparse.csr_array
        Where the Jacobian of ``rhs`` may be non-zero.
    """

    problem: Problem
    grid: Grid
    grid_type: str
    constants: dict[str, float]
    t0: float
    t_end: float | None
    y0: np.ndarray
    rhs: Callable[[float, np.ndarray], np.ndarray]
    fields: Callable[[float, np.ndarray], dict[str, np.ndarray]]
    jac_sparsity: scipy.sparse.csr_array


def discretise(
    problem: Problem, spacing: float | None = None, grid_type: str = "vertex"
) -> SemiDiscrete:
    """Semi-discretise a problem in space by second-order finite differences.

    Parameters
    ----------
    problem : Problem
        The problem.
    spacing : float, optional
        The target grid spacing. Defaults to the spec's ``discretisation.spacing``, or a
        hundredth of the shortest side.
    grid_type : {"vertex", "web"}, default "vertex"
        ``"vertex"`` divides each side into a whole number of steps, so the actual spacing
        (``grid.spacing``) may differ slightly. ``"web"`` copies the browser's grid, which
        keeps the spacing and shortens the sides instead, and so the side lengths ``L_x``
        etc. (docs/decisions/0007).

    Returns
    -------
    SemiDiscrete
        The semi-discrete system.

    Raises
    ------
    NotImplementedError
        For 3D or masked domains, algebraic species, a species that is periodic at only one
        end of an axis, or species that disagree on whether an axis is periodic.
    ValueError
        If an expression uses a name that isn't defined, the domain is invalid, or
        ``grid_type`` is unknown.
    """
    spec = problem.spec
    _check_supported(problem)
    parse = _parser(problem, spec["domain"]["dimension"])
    constants, bounds = _constants(problem, parse)
    if spacing is None:
        spacing = spec.get("discretisation", {}).get("spacing")
    if spacing is None:
        spacing = min(hi - lo for lo, hi in bounds) / 100
    if grid_type == "vertex":
        grid = Grid.from_bounds(bounds, spacing)
    elif grid_type == "web":
        periodic = [
            problem.species[0].boundary_conditions[SIDES[d][0]]["type"] == "periodic"
            for d in range(len(bounds))
        ]
        grid = Grid.from_web(bounds, spacing, periodic)
        cells = [len(a) - p for a, p in zip(grid.axes, periodic, strict=True)]
        constants = _with_parameters(problem, parse, _lengths([n * spacing for n in cells]))
        # The browser evaluates the bounds with the shortened sides, which moves a lower bound
        # such as -L_x/2.
        lows = [_evaluate(parse(str(lo)), constants, "bound") for lo, _ in spec["domain"]["bounds"]]
        shifted = [(a, a + hi - lo) for a, (lo, hi) in zip(lows, bounds, strict=True)]
        grid = Grid.from_web(shifted, spacing, periodic)
    else:
        raise ValueError(f'The grid type must be "vertex" or "web", not {grid_type!r}')
    dims = range(grid.dimension)
    coords = grid.coordinates()
    # NumPy scalars, so that a negative number to a fractional power is NaN, not complex.
    base: dict[str, Any] = {k: np.float64(v) for k, v in constants.items()} | coords
    names = problem.species_names
    derivatives = {
        f"{s}_{AXIS_NAMES[d] * k}": (s, d, k) for s in names for d in dims for k in (1, 2)
    }

    def compile_expr(expr: sp.Expr | str, allowed: set[str]) -> _Compiled:
        parsed = parse(expr)
        args = tuple(sorted(str(s) for s in parsed.free_symbols))
        unknown = set(args) - allowed
        if unknown:
            raise ValueError(f"Undefined name(s) {sorted(unknown)} in {expr}")
        return _Compiled(numpy_function(parsed, list(args)), args)

    everything = {*base, "t", *names, *derivatives}

    reactions = [compile_expr(s.reaction, everything) for s in problem.species]
    timescales = [compile_expr(s.timescale, everything) for s in problem.species]
    diffusion = [
        [_diffusion_entry(entry, grid.dimension, compile_expr, everything) for entry in row]
        for row in problem.diffusion
    ]
    no_derivatives = {*base, "t", *names}
    boundaries = [
        [_boundary(s.boundary_conditions, d, compile_expr, no_derivatives) for d in dims]
        for s in problem.species
    ]
    masks = [_unknowns(grid, b) for b in boundaries]
    offsets = np.cumsum([0] + [int(m.sum()) for m in masks])
    in_diffusion = {a for row in diffusion for entry in row for c in entry if c for a in c.args}
    used = in_diffusion | {a for c in [*reactions, *timescales] for a in c.args}
    needed = {name: derivatives[name] for name in used & derivatives.keys()}

    def fields(t: float, y: np.ndarray) -> dict[str, np.ndarray]:
        out = {}
        for i, s in enumerate(names):
            u = np.zeros(grid.shape)
            u[masks[i]] = y[offsets[i] : offsets[i + 1]]
            for d in dims:
                if boundaries[i][d].periodic:
                    v = np.moveaxis(u, grid.array_axis(d), 0)
                    v[-1] = v[0]
            out[s] = u
        env = {**base, "t": t, **out}
        for i, s in enumerate(names):
            for d, b in enumerate(boundaries[i]):
                for end, (kind, value) in enumerate(zip(b.kind, b.value, strict=True)):
                    if kind == "dirichlet" and value is not None:
                        axis = grid.array_axis(d)
                        np.moveaxis(out[s], axis, 0)[-end] = value(_slice(env, axis, -end))
        return out

    def rhs(t: float, y: np.ndarray) -> np.ndarray:
        u = fields(t, y)
        env: dict[str, Any] = {**base, "t": t, **u}
        padded = {}
        for i, s in enumerate(names):
            for d in dims:
                axis, b = grid.array_axis(d), boundaries[i][d]
                lo_g, hi_g = (
                    v(_slice(env, axis, -end)) if v is not None and k != "dirichlet" else 0.0
                    for end, (k, v) in enumerate(zip(b.kind, b.value, strict=True))
                )
                lo, hi = ghosts(u[s], axis, b.kind, (lo_g, hi_g), grid.spacing[d])
                padded[s, d] = pad(u[s], axis, lo, hi)
        for name, (s, d, k) in needed.items():
            derivative = first_derivative if k == 1 else second_derivative
            env[name] = derivative(padded[s, d], grid.array_axis(d), grid.spacing[d])
        out = []
        for i in range(len(names)):
            total = np.broadcast_to(reactions[i](env), grid.shape).copy()
            for j, s in enumerate(names):
                for d in dims:
                    coeff = diffusion[i][j][d]
                    if coeff is not None:
                        total += flux_divergence(
                            padded[s, d],
                            coeff(env),
                            grid.array_axis(d),
                            grid.spacing[d],
                            boundaries[j][d].periodic,
                        )
            out.append((total / timescales[i](env))[masks[i]])
        return np.concatenate(out)

    t0 = float(spec.get("time", {}).get("start", 0))
    env0 = {**base, "t": t0}
    initial = [compile_expr(s.initial_condition, {*base, "t"}) for s in problem.species]
    y0 = np.concatenate(
        [np.broadcast_to(ic(env0), grid.shape)[m] for ic, m in zip(initial, masks, strict=True)]
    )
    end = spec.get("time", {}).get("end")
    if end is None or isinstance(end, int | float):
        t_end = end
    else:
        t_end = _evaluate(parse(end), constants, "end time")
    return SemiDiscrete(
        problem=problem,
        grid=grid,
        grid_type=grid_type,
        constants=constants,
        t0=t0,
        t_end=t_end,
        y0=y0,
        rhs=rhs,
        fields=fields,
        jac_sparsity=_jacobian_sparsity(
            grid, masks, boundaries, offsets, diagonal=bool(in_diffusion & derivatives.keys())
        ),
    )


def _check_supported(problem: Problem) -> None:
    domain = problem.spec["domain"]
    if domain["dimension"] == 3:
        raise NotImplementedError("3D domains are not supported yet")
    if domain.get("shape", "box") != "box":
        raise NotImplementedError("Masked domains are not supported yet")
    algebraic = [s.name for s in problem.species if s.kind != "dynamic"]
    if algebraic:
        raise NotImplementedError(f"Algebraic species are not supported yet: {algebraic}")
    for d in range(domain["dimension"]):
        periodic = {
            s.boundary_conditions[SIDES[d][0]]["type"] == "periodic" for s in problem.species
        }
        if len(periodic) > 1:
            raise NotImplementedError(
                f"Species that disagree on whether {AXIS_NAMES[d]} is periodic "
                "are not supported yet"
            )


def _parser(problem: Problem, dimension: int) -> Callable[[sp.Expr | str], sp.Basic]:
    """Return a function that parses an expression and expands substitutions, Bump and Gauss."""
    names = [
        *problem.species_names,
        *problem.parameters,
        *problem.spec.get("substitutions", {}),
    ]
    substitutions = {
        sp.Symbol(k): parse_expression(v, names)
        for k, v in problem.spec.get("substitutions", {}).items()
    }
    # Substitutions may use each other: expand until nothing changes.
    for _ in range(len(substitutions) + 1):
        expanded = {k: v.xreplace(substitutions) for k, v in substitutions.items()}
        if expanded == substitutions:
            break
        substitutions = expanded
    else:
        raise ValueError(f"The substitutions refer to each other in a cycle: {list(substitutions)}")
    if any(v.has(*substitutions) for v in substitutions.values()):
        raise ValueError(f"The substitutions refer to each other in a cycle: {list(substitutions)}")

    def parse(expr: sp.Expr | str) -> sp.Basic:
        parsed = parse_expression(expr, names) if isinstance(expr, str) else expr
        return expand_spatial_functions(parsed.xreplace(substitutions), dimension)

    return parse


def constant_value(problem: Problem, expr: str | float) -> float:
    """Evaluate a constant expression, which may use the parameters and the domain lengths."""
    parse = _parser(problem, problem.spec["domain"]["dimension"])
    values, _ = _constants(problem, parse)
    return _evaluate(parse(str(expr)), values, f"expression {expr}")


def _constants(
    problem: Problem, parse: Callable[[sp.Expr | str], sp.Basic]
) -> tuple[dict[str, float], list[tuple[float, float]]]:
    """Return the parameter values and domain lengths, and the numeric bounds of the domain.

    Bounds may refer to the side lengths themselves (the web writes ``[-L_x/2, -L_x/2 + 400]``),
    so each length is ``max - min`` evaluated with the lengths set to 1 and then 2: it must
    not change.
    """
    pairs = problem.spec["domain"]["bounds"]
    probes = []
    for trial in (1.0, 2.0):
        values = _with_parameters(problem, parse, _lengths([trial] * len(pairs)))
        probes.append(
            [
                _evaluate(parse(f"({hi}) - ({lo})"), values, f"length in {AXIS_NAMES[d]}")
                for d, (lo, hi) in enumerate(pairs)
            ]
        )
    lengths = probes[0]
    if not np.allclose(probes[0], probes[1], rtol=1e-12, atol=0):
        raise ValueError(f"The domain lengths depend on themselves: {pairs}")
    if min(lengths) <= 0:
        raise ValueError(f"Each domain bound must be [min, max] with min < max, not {pairs}")
    values = _with_parameters(problem, parse, _lengths(lengths))
    bounds = [
        (_evaluate(parse(str(lo)), values, "bound"), _evaluate(parse(str(hi)), values, "bound"))
        for lo, hi in pairs
    ]
    return values, bounds


def _lengths(lengths: list[float]) -> dict[str, float]:
    values = {f"L_{AXIS_NAMES[d]}": length for d, length in enumerate(lengths)}
    return values | {"L": max(lengths), "L_min": min(lengths)}


def _with_parameters(
    problem: Problem, parse: Callable[[sp.Expr | str], sp.Basic], values: dict[str, float]
) -> dict[str, float]:
    """Add the parameters to ``values``, in order, so each may use those before it."""
    values = dict(values)
    for name, expr in problem.parameters.items():
        values[name] = _evaluate(parse(expr), values, f"parameter {name}")
    return values


def _evaluate(expr: sp.Basic, values: dict[str, float], what: str) -> float:
    names = sorted(str(s) for s in expr.free_symbols)
    if not set(names) <= values.keys():
        raise ValueError(f"The {what} is not a constant: {expr}")
    return float(numpy_function(expr, names)(*(np.float64(values[n]) for n in names)))


def _diffusion_entry(
    entry: sp.Expr | tuple[sp.Expr, ...],
    dimension: int,
    compile_expr: Callable[[sp.Expr | str, set[str]], _Compiled],
    allowed: set[str],
) -> list[_Compiled | None]:
    """One diffusion coefficient per dimension, or None where it is zero."""
    per_dim = list(entry) if isinstance(entry, tuple) else [entry] * dimension
    if len(per_dim) != dimension:
        raise ValueError(f"Anisotropic diffusion needs {dimension} entries, not {len(per_dim)}")
    return [None if e.is_zero else compile_expr(e, allowed) for e in per_dim]


def _boundary(
    conditions: dict[str, dict[str, str]],
    dim: int,
    compile_expr: Callable[[sp.Expr | str, set[str]], _Compiled],
    allowed: set[str],
) -> _Boundary:
    lo, hi = SIDES[dim]
    kind = (conditions[lo]["type"], conditions[hi]["type"])
    if (kind[0] == "periodic") != (kind[1] == "periodic"):
        raise NotImplementedError(f"Periodic at only one end of {AXIS_NAMES[dim]}: {kind}")
    if kind[0] == "periodic":
        return _Boundary(kind, (None, None))
    value = (
        compile_expr(conditions[lo]["value"], allowed),
        compile_expr(conditions[hi]["value"], allowed),
    )
    return _Boundary(kind, value)


def _slice(env: dict[str, Any], axis: int, index: int) -> dict[str, Any]:
    """Restrict ``env`` to the boundary ``index`` (0 or -1) of ``axis``."""
    return {k: np.take(v, index, axis=axis) if np.ndim(v) else v for k, v in env.items()}


def _unknowns(grid: Grid, boundaries: list[_Boundary]) -> np.ndarray:
    mask = np.ones(grid.shape, dtype=bool)
    for d, b in enumerate(boundaries):
        v = np.moveaxis(mask, grid.array_axis(d), 0)
        if b.periodic:
            v[-1] = False
        for end, kind in enumerate(b.kind):
            if kind == "dirichlet":
                v[-end] = False
    return mask


def _jacobian_sparsity(
    grid: Grid,
    masks: list[np.ndarray],
    boundaries: list[list[_Boundary]],
    offsets: np.ndarray,
    diagonal: bool,
) -> scipy.sparse.csr_array:
    """Where the Jacobian may be non-zero.

    Every unknown depends at most on all species within two nodes of it along each axis, and,
    when a diffusion coefficient involves derivatives (``diagonal``), on its diagonal
    neighbours too. A neighbour beyond an end is a ghost, which depends on the reflected node,
    the one inside it (Dirichlet extrapolation) or the node one period away; all are
    included, which over-approximates slightly.
    """
    index = []
    for i, mask in enumerate(masks):
        idx = np.full(grid.shape, -1)
        idx[mask] = np.arange(offsets[i], offsets[i + 1])
        for d, b in enumerate(boundaries[i]):
            if b.periodic:
                v = np.moveaxis(idx, grid.array_axis(d), 0)
                v[-1] = v[0]
        index.append(idx.ravel())
    ndim = len(grid.shape)
    nodes = np.indices(grid.shape).reshape(ndim, -1)
    steps = {
        tuple(o if a == axis else 0 for a in range(ndim))
        for axis in range(ndim)
        for o in range(-2, 3)
    }
    if diagonal:
        steps |= set(itertools.product((-1, 0, 1), repeat=ndim))
    neighbours = []
    for step in steps:
        per_axis = [_neighbours(nodes[a], o, grid.shape[a] - 1) for a, o in enumerate(step)]
        for q in itertools.product(*per_axis):
            neighbours.append(np.ravel_multi_index(q, grid.shape))
    rows, cols = [], []
    for i, mask in enumerate(masks):
        own = mask.ravel()
        for q in neighbours:
            for j in range(len(masks)):
                r, c = index[i][own], index[j][q[own]]
                keep = c >= 0
                rows.append(r[keep])
                cols.append(c[keep])
    n = int(offsets[-1])
    r, c = np.concatenate(rows), np.concatenate(cols)
    return scipy.sparse.csr_array((np.ones(len(r)), (r, c)), shape=(n, n))


def _neighbours(k: np.ndarray, offset: int, last: int) -> list[np.ndarray]:
    """Return the nodes a neighbour ``offset`` from each ``k`` can depend on."""
    if offset == 0:
        return [k]
    m = k + offset
    reflected = np.where(m < 0, -m, np.where(m > last, 2 * last - m, m))
    inside = np.clip(np.where(m < 0, 1 - m, np.where(m > last, 2 * last - m - 1, m)), 0, last)
    return [reflected, inside, m % last]

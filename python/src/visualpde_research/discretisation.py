"""Method-of-lines semi-discretisation of a problem by finite differences or spectrally.

Each species is a field on a grid of nodes (see `grid`). A dynamic species' unknowns are the
nodes it doesn't determine from boundary data: Dirichlet nodes take their boundary values, on a
periodic axis the last node copies the first, and nodes outside a mask are fixed. An algebraic
species has no unknowns: its equation gives its field from the other species. The right-hand
side rebuilds the full fields, applies the operators in `operators`, and returns the time
derivatives of the unknowns. docs/decisions/0010 covers algebraic species, masks and species
that disagree on whether an axis is periodic.
"""

from __future__ import annotations

import base64
import functools
import graphlib
import itertools
import re
from collections import Counter
from collections.abc import Callable, Iterable, Set
from dataclasses import dataclass
from typing import Any

import numpy as np
import scipy.sparse
import scipy.special
import sympy as sp

from . import kernel, spectral
from .derivatives import Offset, expand_derivatives, node_weights
from .expressions import At, Int, expand_spatial_functions, numpy_function, parse_expression
from .grid import AXIS_NAMES, Grid, interpolated
from .images import decode_image, sample
from .operators import (
    Edges,
    MaskedNeighbours,
    add_flux_divergence,
    along,
    derivative,
    dirichlet_neighbours,
    ghosts,
    masked_along,
    masked_derivative,
    masked_flux_divergence,
    mirrored_neighbours,
    set_ghosts,
)
from .problem import Problem

IMAGE_NAME = re.compile(r"(I_[ST])([RGBA]?)")
RANDOM_NAME = re.compile(r"(RANDN?)(?:_([1-4]))?")
NOISE_NAMES = {"WhiteNoise": 0} | {f"WhiteNoise_{k}": k - 1 for k in range(1, 5)}
REDUCTIONS = ("mean", "integral", "max", "min", "std")
SIDES = (("left", "right"), ("bottom", "top"), ("front", "back"))


@dataclass(frozen=True)
class _Compiled:
    """An expression compiled for NumPy, evaluated from a dict of named fields."""

    fn: Callable[..., np.ndarray]
    args: tuple[str, ...]
    parsed: sp.Basic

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
class _Derived:
    """A field computed from others when an expression needs it, such as a derivative.

    ``reads`` names the fields it is computed from, and ``gradient_of`` the species it
    differentiates, if any. ``reach`` is how many nodes away along each axis it reads that
    species, if that isn't only the nearest. ``stencil`` or ``expression`` says how to compute it
    node by node, if it can be.
    """

    reads: set[str]
    evaluate: Callable[[dict[str, Any]], np.ndarray]
    gradient_of: str | None = None
    reach: Offset | None = None
    stencil: kernel.Stencil | None = None
    expression: sp.Basic | None = None


@dataclass(frozen=True)
class LinearPart:
    """The constant-coefficient diffusion of a semi-discretised problem, diagonalised.

    Attributes
    ----------
    rates : numpy.ndarray
        The growth rate of each mode, which is negative for one that decays.
    to_modes, from_modes : callable
        Turn the unknowns ``y`` into the modes' amplitudes, and back.
    """

    rates: np.ndarray
    to_modes: Callable[[np.ndarray], np.ndarray]
    from_modes: Callable[[np.ndarray], np.ndarray]


@dataclass(frozen=True)
class Group:
    """Some of the dynamic species, by index, and where their unknowns are in ``y``."""

    species: list[int]
    nodes: np.ndarray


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
    space : str
        ``"finiteDifference"`` or ``"spectral"`` (see `discretise`).
    constants : dict
        The values of the parameters and the domain lengths (``L_x``, ``L``, ...).
    t0 : float
        The start time.
    t_end : float or None
        The end time from the spec, or None if it is open-ended.
    y0 : numpy.ndarray
        The initial values of the unknowns.
    rhs : callable
        ``rhs(t, y)``, the time derivatives of the unknowns. ``rhs(t, y, noise)`` adds the
        white noise that ``noise`` drew. ``rhs(t, y, None, species)`` gives only the rates of
        the listed species. A model that uses its time step (``uses_dt``) needs ``dt`` too.
    fields : callable
        ``fields(t, y)``, the full field of every species (including boundary nodes), by name.
        It takes ``dt`` as ``rhs`` does.
    uses_dt : bool
        Whether the equations use the time step ``dt``, so that only a fixed-step method can
        solve them (docs/decisions/0018).
    jac_sparsity : scipy.sparse.csr_array or None
        Where the Jacobian of ``rhs`` may be non-zero, leaving out integrals and values
        elsewhere (``Int(u)`` and ``u[x, y]``), which would fill it. None for a spectral
        discretisation, whose Jacobian is full. ``sparsity()`` finds it.
    linear : callable
        ``linear()`` returns the `LinearPart` that exponential integrators need, or raises
        NotImplementedError if the problem's diffusion doesn't suit them.
    separate : callable
        ``separate()`` returns the two `Group` s of species that a symplectic method needs, each
        with rates that depend only on the other, or raises NotImplementedError if there are none.
    noise : callable or None
        For a problem with white noise, ``noise()`` starts its random stream and returns
        ``draw(dt)``, which gives the noise for a step of length ``dt``.
    settle : callable or None
        For a mask that changes in time, ``settle(t, y)`` sets the unknowns outside it to
        their fixed values. Call it after every step.
    expression : callable
        ``expression(text)`` returns a function of ``t`` and ``y`` that evaluates an expression
        in the spec's language at every node. It takes ``dt`` as ``rhs`` does.
    unknowns : callable
        ``unknowns(fields)``, the vector ``y`` of the unknowns in the species' full fields.
    quantity : callable
        ``quantity(expression, reduce)`` returns a function of ``t``, ``y`` and ``dt`` that
        reduces an expression in the spec's language to a number: its ``"mean"``, ``"integral"``,
        ``"max"``, ``"min"`` or ``"std"`` (standard deviation) over the domain.
    """

    problem: Problem
    grid: Grid
    grid_type: str
    space: str
    constants: dict[str, float]
    t0: float
    t_end: float | None
    y0: np.ndarray
    rhs: Callable[..., np.ndarray]
    fields: Callable[..., dict[str, np.ndarray]]
    uses_dt: bool
    sparsity: Callable[[], scipy.sparse.csr_array | None]
    linear: Callable[[], LinearPart]
    separate: Callable[[], tuple[Group, Group]]
    expression: Callable[[str], Callable[..., np.ndarray]]
    unknowns: Callable[[dict[str, np.ndarray]], np.ndarray]
    quantity: Callable[[str, str], Callable[..., float]]
    noise: Callable[[], Callable[[float], dict[str, np.ndarray]]] | None = None
    settle: Callable[[float, np.ndarray], np.ndarray] | None = None

    @functools.cached_property
    def jac_sparsity(self) -> scipy.sparse.csr_array | None:
        # Only implicit methods need it, and it takes longer than the rest of `discretise`.
        return self.sparsity()


def discretise(
    problem: Problem,
    spacing: float | None = None,
    grid_type: str = "vertex",
    space: str = "finiteDifference",
) -> SemiDiscrete:
    """Semi-discretise a problem in space.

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
    space : {"finiteDifference", "spectral"}, default "finiteDifference"
        ``"finiteDifference"`` uses second-order differences. ``"spectral"`` differentiates
        each species' Fourier series, which is far more accurate for smooth solutions. It
        needs a box, the vertex grid, and species that are periodic, no-flux at both ends or
        zero at both ends along each axis (docs/decisions/0013).

    Returns
    -------
    SemiDiscrete
        The semi-discrete system.

    Raises
    ------
    NotImplementedError
        For 3D domains; on a masked domain, periodic species, ghost conditions or Dirichlet
        conditions that differ between sides; a species that is periodic at only one end of
        an axis; a dynamic species' Dirichlet value that uses an algebraic species; an image
        the spec doesn't include; random fields outside the initial conditions; and
        anything that ``space="spectral"`` doesn't suit.
    ValueError
        If an expression uses a name that isn't defined, algebraic species depend on each
        other in a cycle, the domain is invalid, or ``grid_type`` or ``space`` is unknown.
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
        # A species that isn't periodic needs the last node to be its own.
        periodic = [
            all(s.boundary_conditions[SIDES[d][0]]["type"] == "periodic" for s in problem.species)
            for d in range(len(bounds))
        ]
        grid = Grid.from_web(bounds, spacing, periodic)
        cells = [len(a) - p for a, p in zip(grid.axes, periodic, strict=True)]
        constants = _with_parameters(problem, parse, _lengths([n * spacing for n in cells]))
        # The browser evaluates the bounds with the shortened sides, which moves a lower bound
        # such as -L_x/2.
        lows = [_evaluate(parse(str(lo)), constants, "bound") for lo, _ in spec["domain"]["bounds"]]
        bounds = [(a, a + hi - lo) for a, (lo, hi) in zip(lows, bounds, strict=True)]
        grid = Grid.from_web(bounds, spacing, periodic)
    else:
        raise ValueError(f'The grid type must be "vertex" or "web", not {grid_type!r}')
    if space not in ("finiteDifference", "spectral"):
        raise ValueError(f'The space must be "finiteDifference" or "spectral", not {space!r}')
    is_spectral = space == "spectral"
    if is_spectral:
        _check_spectral(problem, parse, grid_type)
    dims = range(grid.dimension)
    coords = grid.coordinates()
    names = problem.species_names
    kinds = [
        [tuple(s.boundary_conditions[side]["type"] for side in SIDES[d]) for d in dims]
        for s in problem.species
    ]
    periodic_species = [[k[d] == ("periodic", "periodic") for k in kinds] for d in dims]
    # Where every species is periodic, the last node is the first. Otherwise a periodic
    # species still repeats its first node on the vertex grid, whose ends are one period apart.
    shared = [all(p) for p in periodic_species]
    repeated = [shared[d] or grid_type == "vertex" for d in dims]
    # The two copies of that node then differ in the data that isn't periodic.
    split = [repeated[d] and any(periodic_species[d]) and not shared[d] for d in dims]

    exterior = np.zeros(grid.shape)
    for d in dims:
        np.moveaxis(exterior, grid.array_axis(d), 0)[[0, -1]] = 1.0
    # NumPy scalars, so that a negative number to a fractional power is NaN, not complex.
    # Fields that never change (images, random fields) join these as expressions need them.
    base: dict[str, Any] = (
        {
            f"{prefix}d{AXIS_NAMES[d]}": np.float64(grid.spacing[d])
            for d in dims
            for prefix in ("", "__")
        }
        | {"exterior": exterior, "interior": 1 - exterior}
        | {k: np.float64(v) for k, v in constants.items()}
        | coords
    )
    lows = [
        a[0] - (h / 2 if grid_type == "web" else 0)
        for a, h in zip(grid.axes, grid.spacing, strict=True)
    ]
    volumes = _cell_volumes(grid, halved=[grid_type == "vertex" and not s for s in shared])
    weights = volumes.copy()
    for d in dims:
        if shared[d]:
            np.moveaxis(weights, grid.array_axis(d), 0)[-1] = 0.0

    derived: dict[str, _Derived] = {}
    for i, s in enumerate(names):
        for d in dims:
            for suffix in ("", "b", "f", "2"):
                name = (
                    f"{s}_{AXIS_NAMES[d] * 2}" if suffix == "2" else f"{s}_{AXIS_NAMES[d]}{suffix}"
                )
                derived[name] = _Derived(
                    {s},
                    lambda env, i=i, d=d, suffix=suffix: species_derivative(env, i, d, suffix),
                    gradient_of=s,
                    stencil=kernel.Stencil(i, _simple_terms(suffix, d, grid)),
                )
    # The user's names shadow the built-in ones.
    noises = NOISE_NAMES.keys() - {*constants, *names}
    everything = {*base, "t", "dt", *names, *derived, *noises}
    no_derivatives = {*base, "t", *names}
    stencils: set[str] = set()
    integrals: set[str] = set()

    def name_fields(expr: sp.Expr | str, allowed: set[str], random: bool = False) -> sp.Basic:
        """Parse an expression, naming the parts of it that are computed fields."""

        def stencil(name: str, suffix: str, shift: Offset) -> sp.Symbol:
            return species_stencil(name, suffix, shift, allowed)

        def is_random(name: str) -> bool:
            is_built_in = name not in constants and name not in names
            return is_built_in and (name in NOISE_NAMES or RANDOM_NAME.fullmatch(name) is not None)

        parsed = expand_derivatives(
            parse(expr), names, grid.dimension, stencil, constants, allowed, is_random
        )
        found: dict[sp.Basic, sp.Symbol] = {}
        nodes = sp.preorder_traversal(parsed)
        for node in nodes:
            replacement = None
            if isinstance(node, At):
                replacement = value_elsewhere(str(node.args[0]), list(node.args[1:]), allowed)
            elif isinstance(node, Int):
                replacement = integral(node.args[0], allowed)
            elif isinstance(node, sp.Symbol) and str(node) not in allowed:
                if IMAGE_NAME.fullmatch(str(node)):
                    here = [sp.Symbol(AXIS_NAMES[d]) for d in dims]
                    replacement = value_elsewhere(str(node), here, allowed)
                elif random and RANDOM_NAME.fullmatch(str(node)):
                    base[str(node)] = _random_field(
                        str(node), spec, bounds, grid, shared, web=grid_type == "web"
                    )
                    replacement = str(node)
            if replacement is not None:
                found[node] = sp.Symbol(replacement)
                nodes.skip()
        parsed = parsed.xreplace(found)
        args = _names(parsed)
        unknown = set(args) - allowed - {str(s) for s in found.values()} - stencils
        if unsupported := [a for a in unknown if a == "dt" or RANDOM_NAME.fullmatch(a)]:
            raise NotImplementedError(
                f"{sorted(unsupported)} can't be used in {expr}: the time step dt can only be used "
                "in the equations, and random fields only in initial conditions (use WhiteNoise "
                "elsewhere)"
            )
        if unknown:
            raise ValueError(f"Undefined name(s) {sorted(unknown)} in {expr}")
        if is_spectral and (one_sided := [a for a in args if a in derived and a[-1] in "bf"]):
            raise NotImplementedError(f"Spectral methods have no one-sided derivatives {one_sided}")
        return parsed

    def compile_named(parsed: sp.Basic) -> _Compiled:
        args = _names(parsed)
        return _Compiled(numpy_function(parsed, list(args)), args, parsed)

    def compile_expr(expr: sp.Expr | str, allowed: set[str], random: bool = False) -> _Compiled:
        return compile_named(name_fields(expr, allowed, random))

    def add_derived(
        name: str,
        reads: set[str],
        evaluate: Callable[[dict[str, Any]], np.ndarray],
        expression: sp.Basic | None = None,
    ) -> str:
        """Name a computed field, evaluating it once and for all if it never changes."""
        if reads <= base.keys():
            base[name] = evaluate(base)
        else:
            derived[name] = _Derived(reads, evaluate, expression=expression)
        return name

    def species_stencil(name: str, suffix: str, shift: Offset, allowed: set[str]) -> sp.Symbol:
        """Name a species' derivative, or its value for an empty suffix, some half steps away."""
        if name not in allowed or f"{name}_x" not in allowed:
            raise ValueError(f"The derivatives of {name} can't be used here")
        if is_spectral:
            raise NotImplementedError(
                "Spectral methods can't use derivatives of expressions, or any of a species but "
                f"{name}_x and {name}_xx and their like"
            )
        i = names.index(name)
        weights, orders = node_weights(suffix, shift)
        scale = float(np.prod(np.power(grid.spacing, orders)))
        terms = [(at, w / scale) for at, w in weights.items()]
        # A valid identifier that no expression can contain.
        label = f"__{name}_{suffix}_{'_'.join(str(s) for s in shift)}".replace("-", "m")
        derived[label] = _Derived(
            {name},
            lambda env: weighted_sum((w, node(env, i, at)) for at, w in terms),
            gradient_of=name,
            reach=tuple(max((abs(at[d]) for at in weights), default=0) for d in dims),
            stencil=kernel.Stencil(i, terms),
        )
        stencils.add(label)
        return sp.Symbol(label)

    def value_elsewhere(field: str, at: list[Any], allowed: set[str]) -> str:
        """Name a species' or image's values at other points."""
        if len(at) < grid.dimension:
            raise ValueError(f"{field} needs a point with {grid.dimension} coordinates")
        points = [compile_expr(p, allowed) for p in at[: grid.dimension]]
        reads = {a for p in points for a in p.args}
        name = f"__at{len(base) + len(derived)}"
        image = IMAGE_NAME.fullmatch(field)
        if field in allowed and field in names:
            if is_spectral:
                raise NotImplementedError(
                    f"Spectral methods can't use values elsewhere, {field}[...], which are "
                    "interpolated linearly"
                )
            i = names.index(field)
            periods = [
                len(grid.axes[d]) - repeated[d] if periodic_species[d][i] else None for d in dims
            ]
            if reads <= base.keys():
                terms = grid.interpolation([p(base) for p in points], periods)
                return add_derived(name, {field}, lambda env: interpolated(env[field], terms))
            return add_derived(
                name,
                reads | {field},
                lambda env: grid.interpolate(env[field], [p(env) for p in points], periods),
            )
        if image is None:
            raise ValueError(f"{field}[...] needs a species before the bracket")
        source = spec.get("images", {}).get(image[1])
        if source is None:
            raise NotImplementedError(f"The spec doesn't include the image {image[1]} that it uses")
        pixels = decode_image(source)

        def read(env: dict[str, Any]) -> np.ndarray:
            fractions = [
                (p(env) - lows[d]) / constants[f"L_{AXIS_NAMES[d]}"] for d, p in enumerate(points)
            ]
            across, up = np.broadcast_arrays(*fractions, 0.0)[:2]
            return sample(pixels, image[2], across, up)

        return add_derived(name, reads, read)

    def integral(integrand: Any, allowed: set[str]) -> str:
        """Name an integral over the domain."""
        f = compile_expr(integrand, allowed)

        def evaluate(env: dict[str, Any]) -> np.ndarray:
            return np.sum(f(env) * weights * env.get("__inside", 1.0))

        # Even a constant's integral waits for the mask to be known.
        name = f"__int{len(base) + len(derived)}"
        derived[name] = _Derived(set(f.args), evaluate)
        integrals.add(name)
        return name

    def reached(used: set[str]) -> set[str]:
        """Return the given names and all those they are computed from."""
        found: set[str] = set()
        stack = list(used)
        while stack:
            name = stack.pop()
            if name not in found:
                found.add(name)
                stack += derived[name].reads if name in derived else ()
        return found

    def add_part(parsed: sp.Basic) -> sp.Symbol:
        """Name a part of the equations, as a field computed once however often it's used."""
        part = compile_named(parsed)
        name = f"__part{len(base) + len(derived)}"
        return sp.Symbol(add_derived(name, set(part.args), lambda env: part(env)[()], parsed))

    named_diffusion = [
        [_diffusion_entry(entry, grid.dimension, name_fields, everything) for entry in row]
        for row in problem.diffusion
    ]
    equations = [
        *(name_fields(s.reaction, everything) for s in problem.species),
        *(name_fields(s.timescale, everything) for s in problem.species),
        *(c for row in named_diffusion for entry in row for c in entry if c is not None),
    ]
    compiled = iter([compile_named(e) for e in _share_parts(equations, base.keys(), add_part)])
    reactions = [next(compiled) for _ in names]
    timescales = [next(compiled) for _ in names]
    diffusion = [
        [[None if c is None else next(compiled) for c in entry] for entry in row]
        for row in named_diffusion
    ]
    boundaries = [
        [_boundary(s.boundary_conditions, d, compile_expr, no_derivatives) for d in dims]
        for s in problem.species
    ]
    if any(a in derived for b in boundaries for axis in b for v in axis.value if v for a in v.args):
        raise NotImplementedError("Boundary values can't use Int(...) or values elsewhere, u[x, y]")

    dynamic = [i for i, s in enumerate(problem.species) if s.kind == "dynamic"]
    if not dynamic:
        raise ValueError("At least one species must be dynamic")
    in_diffusion = [{a for entry in row for c in entry if c for a in c.args} for row in diffusion]
    used = [
        in_diffusion[i] | set(reactions[i].args) | set(timescales[i].args)
        for i in range(len(names))
    ]
    closures = [reached(u) for u in used]
    uses_dt = "dt" not in base and "dt" in set().union(*closures)
    noisy = set().union(*closures) & noises
    if noisy & set().union(*(closures[i] for i in range(len(names)) if i not in dynamic)):
        raise NotImplementedError("Algebraic species can't use WhiteNoise")
    gradients = [{g for a in c if a in derived and (g := derived[a].gradient_of)} for c in closures]
    algebraic = _algebraic_order(names, dynamic, closures, gradients, diffusion, boundaries)

    t0 = float(spec.get("time", {}).get("start", 0))
    env0 = {**base, "t": t0}
    initial = {}
    for i in dynamic:
        saved = spec.get("initialState")
        if saved and names[i] in saved["values"]:
            initial[i] = _saved_field(saved, names[i], grid, lows, constants)
            continue
        text = problem.species[i].initial_condition
        ic = compile_expr(text, {*base, "t"}, random=True)
        if derived.keys() & set(ic.args):
            raise NotImplementedError(f"An initial condition can't use Int(...): {text}")
        initial[i] = np.broadcast_to(ic(env0 | base), grid.shape)
    frozen = {
        names[i]: initial[i]
        for i in dynamic
        if parse(problem.species[i].reaction).is_zero
        and all(c is None for entry in diffusion[i] for c in entry)
    }
    inside = None
    moving = None
    if spec["domain"].get("shape", "box") == "mask":
        indicator = compile_expr(spec["domain"]["mask"]["indicator"], everything)
        changing = set(indicator.args) - base.keys() - frozen.keys()
        if changing - {"t", *(names[i] for i in dynamic)}:
            raise NotImplementedError(
                "A mask can use only the coordinates, t and dynamic species, not "
                f"{sorted(changing)}"
            )

        def mask_fields(env: dict[str, Any]) -> dict[str, Any]:
            """Find the nodes inside, and those on its edges along each axis."""
            inside = np.broadcast_to(indicator(env) > 0, grid.shape).copy()
            if grid_type == "web":
                # The browser leaves the outermost nodes out of a masked domain.
                inside[exterior > 0] = False
            return {
                "__inside": inside,
                "__edges": [_edges(inside, grid.array_axis(d)) for d in dims],
            }

        if changing:
            moving = mask_fields
        else:
            static = mask_fields({**base, **frozen})
            inside = static["__inside"]
            if not inside.any():
                raise ValueError("The mask leaves no grid nodes inside the domain")
            base |= static
    none = np.zeros(grid.shape, dtype=bool)
    masks = [
        _unknowns(grid, b, repeated, inside) if i in dynamic else none
        for i, b in enumerate(boundaries)
    ]
    offsets = np.cumsum([0] + [int(m.sum()) for m in masks])
    # Where each species' unknowns are: slices of its field if they fill a box, which are faster.
    places = [_box(m) if m.any() and m[_box(m)].all() else m for m in masks]
    sizes = [np.ones(grid.shape, dtype=bool)[p].shape for p in places]
    unscaled = [s.timescale == 1 for s in problem.species]
    offsets_read = [
        abs(step)
        for name in set().union(*closures) & derived.keys()
        if (stencil := derived[name].stencil)
        for at, _ in stencil.terms
        for step in at
    ]
    width = max(1, *offsets_read) if offsets_read else 1
    is_compiled = (
        inside is None
        and moving is None
        and not is_spectral
        and offsets[-1] >= kernel.LEAST_UNKNOWNS
        and min(grid.shape) > 2 * width
        and kernel.is_available()
    )

    def ghost_values(env: dict[str, Any], i: int, d: int) -> tuple[np.ndarray, np.ndarray]:
        """Return a species' values beyond the ends of an axis, computed once per evaluation."""
        key = f"{names[i]} ghosts {d}"
        if key not in env:
            u, b = env[names[i]], boundaries[i][d]
            g = boundary_data(env, i, d)
            env[key] = ghosts(u, grid.array_axis(d), b.kind, g, grid.spacing[d], repeated[d])
        return env[key]

    def masked_near(env: dict[str, Any], i: int, d: int) -> MaskedNeighbours:
        """Return a species' neighbours along an axis of a masked domain, once per evaluation."""
        key = f"{names[i]} neighbours {d}"
        if key not in env:
            u, axis, edges = env[names[i]], grid.array_axis(d), env["__edges"][d]
            if boundaries[i][d].kind[0] == "dirichlet":
                env[key] = dirichlet_neighbours(u, axis, ghost_values(env, i, d), edges)
            else:
                g = boundary_data(env, i, d)
                env[key] = mirrored_neighbours(u, axis, g, grid.spacing[d], edges)
        return env[key]

    def boundary_data(env: dict[str, Any], i: int, d: int) -> tuple[np.ndarray, np.ndarray]:
        """Return a species' normal derivatives, or ghost values, at the two ends of an axis.

        On a mask they are fields, as its boundary can be at any node.
        """
        axis, b = grid.array_axis(d), boundaries[i][d]
        if "__inside" in env and b.kind[0] != "dirichlet":
            lo, hi = (np.broadcast_to(v(env), grid.shape) for v in b.value if v is not None)
        else:
            lo, hi = (
                v(_slice(env, v.args, axis, -end))
                if v is not None and k != "dirichlet"
                else np.zeros(())
                for end, (k, v) in enumerate(zip(b.kind, b.value, strict=True))
            )
        return lo, hi

    def node(env: dict[str, Any], i: int, at: Offset) -> np.ndarray:
        """Return a species' values some nodes away along each axis, once per evaluation.

        Beyond a corner, the ghosts across y are found first, and those across x from them.
        """
        key = f"{names[i]} at {at}"
        if key not in env:
            u = env[names[i]]
            for d in reversed(dims):
                if at[d] == 0:
                    continue
                axis, b, h = grid.array_axis(d), boundaries[i][d], grid.spacing[d]
                g = boundary_data(env, i, d)
                if "__inside" in env and b.kind[0] != "dirichlet":
                    u = masked_along(u, axis, at[d], g, h, env["__inside"])
                    continue
                for other in range(d + 1, grid.dimension):
                    wraps = boundaries[i][other].periodic
                    lo, hi = (_continued(v, at[other], wraps, repeated[other]) for v in g)
                    g = lo, hi
                u = along(u, axis, at[d], b.kind, g, h, repeated[d])
            env[key] = u
        return env[key]

    def species_derivative(env: dict[str, Any], i: int, d: int, suffix: str) -> np.ndarray:
        if is_spectral:
            symmetry = spectral.SYMMETRIES[kinds[i][d][0]]
            order = 2 if suffix == "2" else 1
            return spectral.derivative(
                env[names[i]], grid.array_axis(d), symmetry, grid.spacing[d], order
            )
        u, h = env[names[i]], grid.spacing[d]
        if "__inside" in env:
            return masked_derivative(u, masked_near(env, i, d), h, suffix)
        return derivative(u, grid.array_axis(d), ghost_values(env, i, d), h, suffix)

    def resolve(env: dict[str, Any], used: set[str]) -> None:
        """Evaluate the computed fields among the names in use, and those they need."""
        for name in used & derived.keys() - env.keys():
            resolve(env, derived[name].reads)
            env[name] = derived[name].evaluate(env)

    def equation(env: dict[str, Any], i: int) -> np.ndarray:
        """Evaluate the right-hand side of a species' equation, over its timescale."""
        resolve(env, used[i])
        total = reactions[i](env)
        # The reaction "u" is the field u itself, which mustn't change.
        if total.shape != grid.shape or any(total is env[a] for a in reactions[i].args):
            total = np.broadcast_to(total, grid.shape).copy()
        for j, s in enumerate(names):
            for d in dims:
                coeff = diffusion[i][j][d]
                if coeff is None:
                    continue
                if is_spectral:
                    symmetry = spectral.SYMMETRIES[kinds[j][d][0]]
                    total += spectral.flux_divergence(
                        env[s], coeff(env), grid.array_axis(d), symmetry, grid.spacing[d]
                    )
                    continue
                axis, b, h = grid.array_axis(d), boundaries[j][d], grid.spacing[d]
                if "__inside" not in env:
                    beyond = ghost_values(env, j, d)
                    add_flux_divergence(
                        total, env[s], axis, beyond, coeff(env), h, b.periodic, repeated[d]
                    )
                else:
                    mirrored = b.kind[0] != "dirichlet"
                    total += masked_flux_divergence(
                        env[s], masked_near(env, j, d), coeff(env), axis, h, mirrored
                    )
        if not unscaled[i]:
            total /= timescales[i](env)
        return total

    @functools.cache
    def compiled_rates(species: tuple[int, ...]) -> kernel.Kernel:
        """Compile the equations of some species into one loop, on first use."""
        found = {name: field for name, field in derived.items() if name not in base}
        model = kernel.Model(
            names,
            {name: field.expression for name, field in found.items() if field.expression},
            {name: field.stencil for name, field in found.items() if field.stencil},
            {"t", "dt", *integrals, *(name for name, value in base.items() if np.ndim(value) == 0)},
            grid.shape,
            grid.spacing,
            [tuple(b.periodic for b in boundaries[i]) for i in range(len(names))],
            repeated,
            width,
        )
        equations = [
            kernel.Equation(
                reactions[i].parsed,
                timescales[i].parsed,
                [
                    (j, d, coeff.parsed)
                    for j, entry in enumerate(diffusion[i])
                    for d, coeff in enumerate(entry)
                    if coeff is not None
                ],
            )
            for i in species
        ]
        return kernel.Kernel(model, equations)

    def padded(env: dict[str, Any], i: int) -> np.ndarray:
        """Return a species' field with ghosts beyond every end, found once per evaluation.

        Those beyond a corner are found as `node` does.
        """
        key = f"{names[i]} padded"
        if key not in env:
            inner = slice(width, -width)
            env[key] = np.empty([n + 2 * width for n in grid.shape])
            env[key][(inner,) * grid.dimension] = env[names[i]]
            for d in reversed(dims):
                lo, hi = boundary_data(env, i, d)
                for other in range(d + 1, grid.dimension):
                    wraps = boundaries[i][other].periodic
                    lo, hi = (_extended(v, width, wraps, repeated[other]) for v in (lo, hi))
                # The axes before this one don't have their ghosts yet.
                region = env[key][(..., *(inner,) * d)]
                axis, kind, h = grid.array_axis(d), boundaries[i][d].kind, grid.spacing[d]
                set_ghosts(region, axis, width, kind, (lo, hi), h, repeated[d])
        return env[key]

    def rates(env: dict[str, Any], species: list[int]) -> list[np.ndarray]:
        """Evaluate the right-hand sides of some species' equations, over their timescales."""
        if not is_compiled:
            return [equation(env, i) for i in species]
        loop = compiled_rates(tuple(species))
        resolve(env, loop.needs)
        return loop(env, functools.partial(padded, env))

    def set_fixed_values(env: dict[str, Any], i: int) -> None:
        """Set a species' Dirichlet nodes at the ends of the box."""
        u = env[names[i]]
        for d, b in enumerate(boundaries[i]):
            for end, (kind, value) in enumerate(zip(b.kind, b.value, strict=True)):
                if kind == "dirichlet" and value is not None:
                    axis = grid.array_axis(d)
                    np.moveaxis(u, axis, 0)[-end] = value(_slice(env, value.args, axis, -end))

    def set_outside(env: dict[str, Any], i: int) -> None:
        """Set a species' nodes outside the mask, if there is one."""
        if "__inside" in env:
            b = boundaries[i][0]
            value = b.value[0] if b.kind[0] == "dirichlet" else None
            if value is None and i in dynamic and moving is None and names[i] not in frozen:
                return  # it has no unknowns there, so it is already zero
            outside = ~env["__inside"]
            env[names[i]][outside] = (
                0.0 if value is None else np.broadcast_to(value(env), grid.shape)[outside]
            )

    def dynamic_state(t: float, y: np.ndarray) -> dict[str, Any]:
        """Evaluate the full field of every dynamic species."""
        env: dict[str, Any] = {**base, "t": t}
        for i in dynamic:
            # A frozen species may take its own value as its Dirichlet value, as drawn masks do.
            u = frozen[names[i]].copy() if names[i] in frozen else np.zeros(grid.shape)
            u[places[i]] = y[offsets[i] : offsets[i + 1]].reshape(sizes[i])
            for d in dims:
                if boundaries[i][d].periodic and repeated[d]:
                    v = np.moveaxis(u, grid.array_axis(d), 0)
                    v[-1] = v[0]
            env[names[i]] = u
        for i in dynamic:
            set_fixed_values(env, i)
        if moving is not None:
            env |= moving(env)
        for i in dynamic:
            set_outside(env, i)
        return env

    def state(t: float, y: np.ndarray, dt: float | None) -> dict[str, Any]:
        """Evaluate every species' full field."""
        env = dynamic_state(t, y)
        if dt is not None:
            env.setdefault("dt", np.float64(dt))
        elif uses_dt:
            raise ValueError("The equations use the time step dt, so pass its value")
        for i in algebraic:
            (u,) = rates(env, [i])
            for d in dims:
                if shared[d]:
                    v = np.moveaxis(u, grid.array_axis(d), 0)
                    v[-1] = v[0]
            env[names[i]] = u
            set_fixed_values(env, i)
            set_outside(env, i)
        return env

    def fields(t: float, y: np.ndarray, dt: float | None = None) -> dict[str, np.ndarray]:
        env = state(t, y, dt)
        return {s: env[s] for s in names}

    def rhs(
        t: float,
        y: np.ndarray,
        noise: dict[str, np.ndarray] | None = None,
        species: list[int] | None = None,
        dt: float | None = None,
    ) -> np.ndarray:
        env = state(t, y, dt)
        env |= noise or dict.fromkeys(noisy, 0.0)
        out = []
        chosen = dynamic if species is None else species
        for i, rate in zip(chosen, rates(env, chosen), strict=True):
            for d in dims:
                if boundaries[i][d].periodic and split[d]:
                    v = np.moveaxis(rate, grid.array_axis(d), 0)
                    v[0] = (v[0] + v[-1]) / 2
            if moving is not None:
                rate[~env["__inside"]] = 0.0
            out.append(rate[places[i]].ravel())
        return np.concatenate(out)

    def settle(t: float, y: np.ndarray) -> np.ndarray:
        env = dynamic_state(t, y)
        return np.concatenate([env[names[i]][masks[i]] for i in dynamic])

    def noise() -> Callable[[float], dict[str, np.ndarray]]:
        # One seed on from the initial conditions', so that the two are independent.
        stream = np.random.RandomState(_seed(spec) + 1)
        order = sorted(noisy)

        def draw(dt: float) -> dict[str, np.ndarray]:
            count = 1 + max(NOISE_NAMES[name] for name in order)
            normal = scipy.special.ndtri(stream.random_sample((count, *grid.shape)))
            return {name: normal[NOISE_NAMES[name]] / np.sqrt(dt * volumes) for name in order}

        return draw

    def unknowns(fields: dict[str, np.ndarray]) -> np.ndarray:
        return np.concatenate([fields[names[i]][masks[i]] for i in dynamic])

    def evaluator(text: str) -> Callable[..., tuple[np.ndarray, dict[str, Any]]]:
        f = compile_expr(text, everything - noises)

        def evaluate(
            t: float, y: np.ndarray, dt: float | None
        ) -> tuple[np.ndarray, dict[str, Any]]:
            env = state(t, y, dt)
            if "dt" in reached(set(f.args)) - env.keys():
                raise ValueError(f"{text} uses the time step dt, so it needs a fixed-step method")
            resolve(env, set(f.args))
            return np.broadcast_to(f(env), grid.shape), env

        return evaluate

    def expression(text: str) -> Callable[..., np.ndarray]:
        evaluated = evaluator(text)

        def evaluate(t: float, y: np.ndarray, dt: float | None = None) -> np.ndarray:
            values, env = evaluated(t, y, dt)
            return np.where(env["__inside"], values, np.nan) if "__inside" in env else values

        return evaluate

    def quantity(expression: str, reduce: str) -> Callable[..., float]:
        if reduce not in REDUCTIONS:
            raise ValueError(f"A quantity's reduce must be one of {REDUCTIONS}, not {reduce!r}")
        evaluated = evaluator(expression)

        def evaluate(t: float, y: np.ndarray, dt: float | None = None) -> float:
            values, env = evaluated(t, y, dt)
            within = env.get("__inside", np.ones(grid.shape, dtype=bool))
            if not within.any():  # a moving mask can leave nothing inside
                return float("nan")
            if reduce in ("max", "min"):
                return float(getattr(np, reduce)(values[within]))
            area = weights * within
            if reduce == "integral":
                return float(np.sum(values * area))
            mean = np.average(values, weights=area)
            if reduce == "std":
                return float(np.sqrt(np.average((values - mean) ** 2, weights=area)))
            return float(mean)

        return evaluate

    def linear() -> LinearPart:
        """Diagonalise the diffusion, in the modes of the Laplacian and then of the species."""

        def constant(c: _Compiled | None, what: str) -> float:
            if c is None:
                return 0.0
            if any(a not in base or np.ndim(base[a]) for a in c.args):
                raise NotImplementedError(f"ETDRK4 needs constant diffusion, unlike {what}")
            return float(c(base))

        if spec["domain"].get("shape", "box") == "mask":
            raise NotImplementedError("ETDRK4 can't solve on a masked domain")
        for i, s in enumerate(names):
            if any(a != b or a not in spectral.SYMMETRIES for a, b in kinds[i]):
                raise NotImplementedError(
                    "ETDRK4 needs the same type of condition at both ends of each axis: periodic, "
                    f"neumann or dirichlet, unlike those of {s}"
                )
            if i in algebraic and any(c for entry in diffusion[i] for c in entry):
                raise NotImplementedError(
                    f"ETDRK4 can't treat the diffusion in the algebraic species {s} exactly"
                )
        matrices = np.array(
            [
                [
                    [constant(diffusion[i][j][d], f"that of {names[i]}") for j in dynamic]
                    for i in dynamic
                ]
                for d in dims
            ]
        )
        for m, i in enumerate(dynamic):
            if matrices[:, m].any():
                matrices[:, m] /= constant(timescales[i], f"the timescale of {names[i]}")
        shapes = [
            tuple(int(masks[i].any(axis=tuple(b for b in dims if b != a)).sum()) for a in dims)
            for i in dynamic
        ]
        symmetries = [
            [spectral.SYMMETRIES[kinds[i][grid.dimension - 1 - a][0]] for a in dims]
            for i in dynamic
        ]
        diagonal = np.array([np.diag(m) for m in matrices])
        cross = np.array([m != np.diag(np.diag(m)) for m in matrices]).any(axis=0)
        coupled = np.flatnonzero(cross.any(axis=0) | cross.any(axis=1))
        mixing = unmixing = np.eye(len(coupled))
        if coupled.size:
            blocks = matrices[:, coupled[:, None], coupled]
            if (blocks != blocks[0]).any() or any(
                symmetries[m] != symmetries[coupled[0]] for m in coupled
            ):
                raise NotImplementedError(
                    "With cross-diffusion, ETDRK4 needs isotropic diffusion, and the same types of "
                    "boundary condition for the species it couples"
                )
            values, mixing = np.linalg.eig(blocks[0])
            if np.linalg.cond(mixing) > 1e6:
                raise NotImplementedError("ETDRK4 needs a diffusion matrix that is diagonalisable")
            unmixing = np.linalg.inv(mixing)
            diagonal = diagonal.astype(values.dtype)
            diagonal[:, coupled] = values
        # A species that doesn't diffuse isn't transformed, which would round its values.
        still = [m not in coupled and not diagonal[:, m].any() for m in range(len(dynamic))]

        rates, rate_shapes = [], []
        for m, (shape, symmetry) in enumerate(zip(shapes, symmetries, strict=True)):
            steps = list(reversed(grid.spacing))
            waves = spectral.wavenumbers(shape, symmetry, steps)
            size = shape if still[m] else [len(k) for k in waves]
            rate = np.zeros(size, dtype=diagonal.dtype)
            for d in () if still[m] else dims:
                a, h = grid.array_axis(d), grid.spacing[d]
                k = waves[a]
                if not is_spectral:
                    k = 2 / h * np.sin(k * h / 2)  # the modes are those of the differences too
                rate = rate - diagonal[d][m] * (k**2).reshape([-1 if b == a else 1 for b in dims])
            rates.append(rate.ravel())
            rate_shapes.append(rate.shape)
        ends = np.cumsum([r.size for r in rates])[:-1]
        starts = np.cumsum([int(np.prod(shape)) for shape in shapes])[:-1]

        def mix(parts: list[np.ndarray], matrix: np.ndarray) -> list[np.ndarray]:
            if coupled.size:
                mixed = matrix @ np.array([parts[m] for m in coupled])
                for m, part in zip(coupled, mixed, strict=True):
                    parts[m] = part
            return parts

        def to_modes(y: np.ndarray) -> np.ndarray:
            parts = [
                u if still[m] else spectral.to_modes(u.reshape(shapes[m]), symmetries[m]).ravel()
                for m, u in enumerate(np.split(y, starts))
            ]
            return np.concatenate(mix(parts, unmixing))

        def from_modes(v: np.ndarray) -> np.ndarray:
            parts = mix(np.split(v, ends), mixing)
            for m, part in enumerate(parts):
                if still[m]:
                    parts[m] = np.real(part)
                    continue
                modes = part.reshape(rate_shapes[m])
                u = spectral.from_modes(modes, symmetries[m], shapes[m]).ravel()
                # Rounding can turn a zero into a tiny negative number, whose root is undefined.
                u[np.abs(u) < 1e-14 * np.abs(u).max()] = 0
                parts[m] = u
            return np.concatenate(parts)

        return LinearPart(np.concatenate(rates), to_modes, from_modes)

    def separate() -> tuple[Group, Group]:
        """Split the species into two groups, by what changes each one's rate.

        The rates are compared at a few states and times, as a dependence in the equations may
        vanish: a coefficient may be zero, or two terms cancel.
        """
        blocks = {i: np.arange(offsets[i], offsets[i + 1]) for i in dynamic}
        drives: dict[int, set[int]] = {i: set() for i in dynamic}
        wave = np.sin(np.arange(1.0, y0.size + 1) ** 2)
        size = max(1.0, float(np.abs(y0).max(initial=0)))
        for k, scale in enumerate((0.1, 1, 10)):
            t = t0 + k * ((t_end or t0 + 1) - t0) / 2
            y = y0 + scale * size * wave
            with np.errstate(all="ignore"):
                before = rhs(t, y, dt=1.0)
                for j in dynamic:
                    changed = y.copy()
                    changed[blocks[j]] += scale * size * wave[::-1][blocks[j]]
                    after = rhs(t, changed, dt=1.0)
                    for i in dynamic:
                        same = np.array_equal(before[blocks[i]], after[blocks[i]], equal_nan=True)
                        if not same:
                            drives[i].add(j)
        for i in dynamic:
            if i in drives[i]:
                own = diffusion[i][i]
                entry = spec["diffusion"][i][i]
                own_text = " and ".join(dict.fromkeys(entry)) if isinstance(entry, list) else entry
                diffuses = any(
                    c and not (base.keys() >= set(c.args) and np.all(c(base) == 0)) for c in own
                )
                raise NotImplementedError(
                    "A symplectic method needs each species' rate of change to depend only on "
                    f"other species, unlike that of {names[i]}"
                    + (f", which diffuses with coefficient {own_text}" if diffuses else "")
                )
        # Species that drive each other, in either direction, must be in different groups.
        side: dict[int, int] = {}
        clash = False
        for start in dynamic:
            side.setdefault(start, 0)
            stack = [start]
            while stack:
                i = stack.pop()
                for j in dynamic:
                    if j in drives[i] or i in drives[j]:
                        if j not in side:
                            side[j] = 1 - side[i]
                            stack.append(j)
                        clash |= side[j] == side[i]
        if clash or len(set(side.values())) < 2:
            raise NotImplementedError(
                "A symplectic method needs two groups of species, each driven only by the other"
            )

        def group(which: int) -> Group:
            species = [i for i in dynamic if side[i] == which]
            return Group(species, np.concatenate([blocks[i] for i in species]))

        return group(0), group(1)

    # How far each equation's derivatives of expressions reach, and one more node each way within
    # a diffusion coefficient, as a flux reads the coefficient at the nodes on either side.
    reaches = {
        tuple(r + (name in within) for r in reversed(reach))
        for c, d in zip(closures, in_diffusion, strict=True)
        for within in [reached(d)]
        for name in c & derived.keys()
        if (reach := derived[name].reach)
    }

    y0 = np.concatenate([initial[i][masks[i]] for i in dynamic])
    if moving is not None:
        y0 = settle(t0, y0)
    end = spec.get("time", {}).get("end")
    t_end: float | None
    if end is None or isinstance(end, int | float):
        t_end = end
    else:
        t_end = _evaluate(parse(end), constants, "end time")
    return SemiDiscrete(
        problem=problem,
        grid=grid,
        grid_type=grid_type,
        space=space,
        constants=constants,
        t0=t0,
        t_end=t_end,
        y0=y0,
        rhs=rhs,
        fields=fields,
        uses_dt=uses_dt,
        linear=linear,
        separate=separate,
        sparsity=lambda: (
            None
            if is_spectral
            else _jacobian_sparsity(
                grid,
                masks,
                boundaries,
                offsets,
                repeated,
                split,
                algebraic,
                diagonal=any(
                    a in derived and derived[a].gradient_of
                    for d in in_diffusion
                    for a in reached(d)
                ),
                reaches=reaches,
            )
        ),
        expression=expression,
        unknowns=unknowns,
        quantity=quantity,
        noise=noise if noisy else None,
        settle=settle if moving is not None else None,
    )


def _check_supported(problem: Problem) -> None:
    domain = problem.spec["domain"]
    if (
        "initialStateFile" in problem.spec.get("features", [])
        and "initialState" not in problem.spec
    ):
        raise NotImplementedError("The spec doesn't include the initial state that it starts from")
    if domain["dimension"] == 3:
        raise NotImplementedError("3D domains are not supported yet")
    if domain.get("shape", "box") == "box":
        return
    for s in problem.species:
        conditions = [
            (c["type"], c.get("value")) if c["type"] == "dirichlet" else c["type"]
            for c in s.boundary_conditions.values()
        ]
        if clash := {"periodic", "ghost"} & set(conditions):
            raise NotImplementedError(
                f"{s.name} has {' and '.join(sorted(clash))} conditions, which a masked domain "
                "can't have"
            )
        if any(isinstance(c, tuple) for c in conditions) and len(set(conditions)) > 1:
            raise NotImplementedError(
                f"On a masked domain, a Dirichlet condition must be the same on every side, "
                f"unlike that of {s.name}"
            )


def _check_spectral(
    problem: Problem, parse: Callable[[sp.Expr | str], sp.Basic], grid_type: str
) -> None:
    if grid_type != "vertex":
        raise NotImplementedError("Spectral methods need the vertex-centred grid")
    if problem.spec["domain"].get("shape", "box") == "mask":
        raise NotImplementedError("Spectral methods can't solve on a masked domain")
    for s in problem.species:
        for sides in SIDES[: problem.dimension]:
            ends = [s.boundary_conditions[side] for side in sides]
            kinds = {c["type"] for c in ends}
            zero = all(c["type"] == "periodic" or parse(c["value"]).is_zero for c in ends)
            if len(kinds) > 1 or not kinds <= spectral.SYMMETRIES.keys() or not zero:
                raise NotImplementedError(
                    f"Spectral methods can't use {s.name}'s {' and '.join(sides)} conditions. Both "
                    "must be periodic, both no-flux (Neumann with value 0), or both zero "
                    "(Dirichlet with value 0)"
                )


def _algebraic_order(
    names: list[str],
    dynamic: list[int],
    used: list[set[str]],
    gradients: list[set[str]],
    diffusion: list[list[list[_Compiled | None]]],
    boundaries: list[list[_Boundary]],
) -> list[int]:
    """Order the algebraic species so that each uses only those before it."""
    algebraic = [i for i in range(len(names)) if i not in dynamic]

    def boundary_names(i: int, dirichlet: bool) -> set[str]:
        return {
            a
            for b in boundaries[i]
            for kind, value in zip(b.kind, b.value, strict=True)
            if value is not None and (kind == "dirichlet") == dirichlet
            for a in value.args
        }

    for i in dynamic:
        clash = boundary_names(i, dirichlet=True) & {names[a] for a in algebraic}
        if clash:
            raise NotImplementedError(
                f"The Dirichlet value of {names[i]} uses algebraic species: {sorted(clash)}"
            )
    needs = {}
    for i in algebraic:
        differentiated = gradients[i] | {
            names[j] for j, entry in enumerate(diffusion[i]) if any(entry)
        }
        direct = used[i] | differentiated
        for s in differentiated:
            # The neighbours of a differentiated species need its Neumann or Robin values.
            direct |= boundary_names(names.index(s), dirichlet=False)
        direct |= boundary_names(i, dirichlet=True) - {names[i]}
        needs[i] = {j for j in algebraic if names[j] in direct}
    order: list[int] = []
    while len(order) < len(algebraic):
        ready = [i for i in algebraic if i not in order and needs[i] <= set(order)]
        if not ready:
            cycle = [names[i] for i in algebraic if i not in order]
            raise ValueError(f"The algebraic species depend on each other in a cycle: {cycle}")
        order += ready
    return order


def _names(parsed: sp.Basic) -> tuple[str, ...]:
    return tuple(sorted(str(s) for s in parsed.free_symbols))


def _share_parts(
    expressions: list[sp.Basic], fixed: Set[str], add_part: Callable[[sp.Basic], sp.Symbol]
) -> list[sp.Basic]:
    """Name the parts of some expressions that never change, and those that are repeated.

    ``fixed`` are the names that never change, and ``add_part`` gives a part a name. Models with a
    drawn geometry or many substitutions repeat most of their work without this.
    """
    counts = Counter(node for e in expressions for node in sp.preorder_traversal(e))
    symbols = {name: sp.Symbol(name) for name in fixed}
    unchanging = set(symbols.values())
    parts: dict[sp.Basic, sp.Basic] = {}

    def is_operation(node: sp.Basic) -> bool:
        return isinstance(node, sp.Add | sp.Mul | sp.Pow | sp.Function) and bool(node.free_symbols)

    def share(node: sp.Basic, repeats: int) -> sp.Basic:
        """Rewrite a node of an expression that appears ``repeats`` times."""
        if not node.args or node in parts:
            return parts.get(node, node)
        func: Any = node.func
        shared = is_operation(node) and counts[node] > repeats
        if is_operation(node) and node.free_symbols <= unchanging:
            parts[node] = add_part(node)
            return parts[node]
        within = max(repeats, counts[node])
        args = [share(a, within) for a in node.args]
        if isinstance(node, sp.Add | sp.Mul):
            still = [a for a in node.args if a.free_symbols and a.free_symbols <= unchanging]
            if len(still) > 1:
                constant = func(*still)
                if constant not in parts:
                    parts[constant] = add_part(constant)
                args = [parts[constant], *(share(a, within) for a in node.args if a not in still)]
        rewritten = func(*args)
        if shared:
            parts[node] = rewritten = add_part(rewritten)
        return rewritten

    return [share(e, 1) for e in expressions]


def weighted_sum(terms: Iterable[tuple[float, np.ndarray]]) -> np.ndarray:
    """Add up fields, each times its weight, reusing one array."""
    total = None
    for weight, field in terms:
        if total is None:
            total = weight * field
        else:
            total += weight * field
    assert total is not None
    return total


def _box(mask: np.ndarray) -> tuple[slice, ...]:
    """Return the smallest box of nodes that holds all those in a mask."""
    along = [
        np.flatnonzero(mask.any(axis=tuple(b for b in range(mask.ndim) if b != a)))
        for a in range(mask.ndim)
    ]
    return tuple(slice(int(k[0]), int(k[-1]) + 1) for k in along)


def _cell_volumes(grid: Grid, halved: list[bool]) -> np.ndarray:
    """Return the volume of each node's cell, which is half as wide at the ends of an axis."""
    volumes = np.ones(grid.shape)
    for d, h in enumerate(grid.spacing):
        v = np.moveaxis(volumes, grid.array_axis(d), 0)
        v *= h
        if halved[d]:
            v[[0, -1]] /= 2
    return volumes


def _seed(spec: dict[str, Any]) -> int:
    return spec.get("random", {}).get("seed", 1)


def _random_field(
    name: str,
    spec: dict[str, Any],
    bounds: list[tuple[float, float]],
    grid: Grid,
    shared: list[bool],
    web: bool,
) -> np.ndarray:
    """Return ``RAND`` or ``RANDN`` at the nodes.

    The random values belong to the grid of the spec's own spacing, and are interpolated onto
    any other, so that refining the grid keeps the same initial condition.
    """
    match = RANDOM_NAME.fullmatch(name)
    assert match is not None
    spacing = spec.get("discretisation", {}).get("spacing")
    if spacing is None:
        spacing = min(hi - lo for lo, hi in bounds) / 100
    source = Grid.from_web(bounds, spacing, shared) if web else Grid.from_bounds(bounds, spacing)
    k = int(match[2] or 1)
    # The Mersenne Twister gives the same numbers in MATLAB.
    values = np.random.RandomState(_seed(spec)).random_sample((k, *source.shape))[-1]
    if match[1] == "RANDN":
        values = scipy.special.ndtri(values)
    for d in range(source.dimension):
        if shared[d]:
            v = np.moveaxis(values, source.array_axis(d), 0)
            v[-1] = v[0]
    coords = grid.coordinates()
    points = [coords[AXIS_NAMES[d]] for d in range(grid.dimension)]
    return source.interpolate(values, points, [None] * grid.dimension)


def _saved_field(
    saved: dict[str, Any], name: str, grid: Grid, lows: list[float], constants: dict[str, float]
) -> np.ndarray:
    """Return a species' values in a saved state, which has one in the middle of each cell."""
    counts = saved["points"]
    values = np.frombuffer(base64.b64decode(saved["values"][name]), dtype="<f4").astype(float)
    if len(counts) != grid.dimension or values.size != np.prod(counts):
        raise ValueError(f"The initial state of {name} has {values.size} values, not {counts}")
    widths = [constants[f"L_{AXIS_NAMES[d]}"] / n for d, n in enumerate(counts)]
    source = Grid(
        tuple(a + (np.arange(n) + 0.5) * h for a, n, h in zip(lows, counts, widths, strict=True))
    )
    coords = grid.coordinates()
    points = [coords[AXIS_NAMES[d]] for d in range(grid.dimension)]
    return source.interpolate(values.reshape(source.shape), points, [None] * grid.dimension)


def _parser(problem: Problem, dimension: int) -> Callable[[sp.Expr | str], sp.Basic]:
    """Return a function that parses an expression and expands substitutions, Bump and Gauss."""
    names = [
        *problem.species_names,
        *problem.parameters,
        *problem.spec.get("substitutions", {}),
    ]
    substitutions: dict[sp.Basic, sp.Basic] = {
        sp.Symbol(k): parse_expression(v, names)
        for k, v in problem.spec.get("substitutions", {}).items()
    }
    # Substitutions may use each other, so each is expanded after those it uses.
    uses = {k: v.free_symbols & substitutions.keys() for k, v in substitutions.items()}
    try:
        for k in graphlib.TopologicalSorter(uses).static_order():
            substitutions[k] = substitutions[k].xreplace(substitutions)
    except graphlib.CycleError:
        raise ValueError(
            f"The substitutions refer to each other in a cycle: {list(substitutions)}"
        ) from None

    def parse(expr: sp.Expr | str) -> sp.Basic:
        parsed = parse_expression(expr, names) if isinstance(expr, str) else expr
        return expand_spatial_functions(parsed.xreplace(substitutions), dimension)

    return parse


def constant_value(problem: Problem, expr: str | float) -> float:
    """Evaluate a constant expression, which may use the parameters and the domain lengths."""
    parse = _parser(problem, problem.spec["domain"]["dimension"])
    values, _ = _constants(problem, parse)
    return _evaluate(parse(str(expr)), values, f"expression {expr}")


def domain_bounds(problem: Problem) -> list[tuple[float, float]]:
    """Evaluate the lowest and highest coordinate along each side of the domain."""
    return _constants(problem, _parser(problem, problem.spec["domain"]["dimension"]))[1]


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
    """Add the parameters to ``values``, each after those it uses."""
    values = dict(values)
    pending = {name: parse(expr) for name, expr in problem.parameters.items()}
    while pending:
        ready = [
            name
            for name, expr in pending.items()
            if not {str(s) for s in expr.free_symbols} & pending.keys()
        ]
        if not ready:
            raise ValueError(f"The parameters refer to each other in a cycle: {list(pending)}")
        for name in ready:
            values[name] = _evaluate(pending.pop(name), values, f"parameter {name}")
    return values


def _evaluate(expr: sp.Basic, values: dict[str, float], what: str) -> float:
    names = sorted(str(s) for s in expr.free_symbols)
    if not set(names) <= values.keys():
        raise ValueError(f"The {what} uses something that isn't a parameter: {expr}")
    return float(numpy_function(expr, names)(*(np.float64(values[n]) for n in names)))


def _diffusion_entry(
    entry: sp.Expr | tuple[sp.Expr, ...],
    dimension: int,
    name_fields: Callable[[sp.Expr | str, set[str]], sp.Basic],
    allowed: set[str],
) -> list[sp.Basic | None]:
    """One diffusion coefficient per dimension, or None where it is zero."""
    per_dim = list(entry) if isinstance(entry, tuple) else [entry] * dimension
    if len(per_dim) != dimension:
        raise ValueError(f"Anisotropic diffusion needs {dimension} entries, not {len(per_dim)}")
    return [None if e.is_zero else name_fields(e, allowed) for e in per_dim]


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


def _slice(env: dict[str, Any], names: tuple[str, ...], axis: int, index: int) -> dict[str, Any]:
    """Restrict the named fields to the boundary ``index`` (0 or -1) of ``axis``."""
    return {k: np.take(env[k], index, axis=axis) if np.ndim(env[k]) else env[k] for k in names}


def _simple_terms(suffix: str, axis: int, grid: Grid) -> list[tuple[Offset, float]]:
    """Return the offsets and weights of the nodes in a derivative (see `difference`)."""
    h = grid.spacing[axis]
    weights = {
        "": {-1: -0.5 / h, 1: 0.5 / h},
        "b": {-1: -1 / h, 0: 1 / h},
        "f": {0: -1 / h, 1: 1 / h},
        "2": {-1: 1 / h**2, 0: -2 / h**2, 1: 1 / h**2},
    }[suffix]
    return [
        (tuple(step if d == axis else 0 for d in range(grid.dimension)), w)
        for step, w in weights.items()
    ]


def _extended(g: np.ndarray, width: int, periodic: bool, repeated: bool) -> np.ndarray:
    """Return the data along a side with ``width`` values more at each end (see `_continued`)."""
    if g.ndim == 0:
        return g
    before = _continued(g, -width, periodic, repeated)[:width]
    after = _continued(g, width, periodic, repeated)[-width:]
    return np.concatenate([before, g, after])


def _continued(g: np.ndarray, offset: int, periodic: bool, repeated: bool) -> np.ndarray:
    """Return the data along a side ``offset`` nodes further on, extrapolated past its ends."""
    if g.ndim == 0 or offset == 0:
        return g
    n = len(g)
    index = np.arange(n) + offset
    if periodic:
        return g[index % (n - repeated)]
    nearest = np.clip(index, 0, n - 1)
    m = np.abs(index - nearest)
    first, second, third = g[::-1][:3] if offset > 0 else g[:3]
    beyond = (m + 1) * (m + 2) / 2 * first - m * (m + 2) * second + m * (m + 1) / 2 * third
    return np.where(m > 0, beyond, g[nearest])


def _edges(inside: np.ndarray, axis: int) -> Edges:
    """Find the nodes inside with a neighbour outside, or beyond the box, along an axis."""
    v = inside.swapaxes(0, axis)
    lo, hi = np.ones_like(v), np.ones_like(v)
    lo[1:], hi[:-1] = ~v[:-1], ~v[1:]
    lo, hi = lo.swapaxes(0, axis), hi.swapaxes(0, axis)
    nodes = np.nonzero(inside & (lo | hi))
    return Edges(nodes, (lo[nodes], hi[nodes]))


def _unknowns(
    grid: Grid, boundaries: list[_Boundary], repeated: list[bool], inside: np.ndarray | None
) -> np.ndarray:
    mask = np.ones(grid.shape, dtype=bool) if inside is None else inside.copy()
    for d, b in enumerate(boundaries):
        v = np.moveaxis(mask, grid.array_axis(d), 0)
        if b.periodic and repeated[d]:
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
    repeated: list[bool],
    split: list[bool],
    algebraic: list[int],
    diagonal: bool,
    reaches: set[Offset],
) -> scipy.sparse.csr_array:
    """Where the Jacobian may be non-zero.

    Every equation depends at most on all species within two nodes of it along each axis, and,
    when a diffusion coefficient involves derivatives (``diagonal``), on its diagonal
    neighbours too. ``reaches`` holds how many nodes away along each array axis derivatives of
    expressions read, which includes every node between. A neighbour beyond an end is a ghost,
    which depends on the reflected node, the one inside it (Dirichlet extrapolation) or the node
    one period away; all are included, which over-approximates slightly. An algebraic species
    passes on the dependences of its own equation.
    """
    ndim = len(grid.shape)
    size = int(np.prod(grid.shape))
    nodes = np.indices(grid.shape).reshape(ndim, -1)
    steps = {
        tuple(o if a == axis else 0 for a in range(ndim))
        for axis in range(ndim)
        for o in range(-2, 3)
    }
    if diagonal:
        steps |= set(itertools.product((-1, 0, 1), repeat=ndim))
    for reach in reaches:
        steps |= set(itertools.product(*(range(-r, r + 1) for r in reach)))
    # In the order of the array axes.
    periods = [n - r for n, r in zip(grid.shape, reversed(repeated), strict=True)]
    splits = list(reversed(split))
    reached = []
    for step in steps:
        per_axis = [
            _neighbours(nodes[a], o, grid.shape[a] - 1, periods[a], splits[a])
            for a, o in enumerate(step)
        ]
        for q in itertools.product(*per_axis):
            reached.append(np.ravel_multi_index(q, grid.shape))
    stencil = _pattern(
        np.tile(np.arange(size), len(reached)), np.concatenate(reached), (size, size)
    )

    n = int(offsets[-1])
    unknowns = scipy.sparse.csr_array((size, n))
    for i, mask in enumerate(masks):
        idx = np.full(grid.shape, -1)
        idx[mask] = np.arange(offsets[i], offsets[i + 1])
        for d, b in enumerate(boundaries[i]):
            if b.periodic and repeated[d]:
                v = np.moveaxis(idx, grid.array_axis(d), 0)
                v[-1] = v[0]
        own = np.flatnonzero(idx.ravel() >= 0)
        unknowns = unknowns + _pattern(own, idx.ravel()[own], (size, n))
    seen = unknowns
    for _ in algebraic:
        seen = seen + stencil @ seen
    jac = scipy.sparse.csr_array(unknowns.T @ (stencil @ seen))
    jac.data[:] = 1
    return jac


def _pattern(rows: np.ndarray, cols: np.ndarray, shape: tuple[int, int]) -> scipy.sparse.csr_array:
    return scipy.sparse.csr_array((np.ones(len(rows)), (rows, cols)), shape=shape)


def _neighbours(
    k: np.ndarray, offset: int, last: int, period: int, split: bool
) -> list[np.ndarray]:
    """Return the nodes a neighbour ``offset`` from each ``k`` can depend on."""
    m = k + offset
    wrapped = m % period
    # Both copies of a periodic species' end node, which reads the other species at each.
    copies = [wrapped, np.where(wrapped == 0, last, wrapped)] if split else [wrapped]
    if offset == 0:
        return [k, *copies] if split else [k]
    reflected = np.clip(np.where(m < 0, -m, np.where(m > last, 2 * last - m, m)), 0, last)
    inside = np.clip(np.where(m < 0, 1 - m, np.where(m > last, 2 * last - m - 1, m)), 0, last)
    return [reflected, inside, *copies]

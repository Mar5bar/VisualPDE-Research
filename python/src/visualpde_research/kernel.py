"""One compiled loop for the rates of several species, for problems on boxes (docs/decisions/0019).

NumPy makes a pass over whole fields for each operation, and spends most of its time moving
memory. If Numba is installed, the equations are instead written out as a loop over the nodes. It
reads the species from fields padded with their ghosts, so every node is treated alike.
"""

from __future__ import annotations

import functools
import importlib.util
import inspect
from collections.abc import Callable
from dataclasses import dataclass, field
from typing import Any

import numpy as np
import sympy as sp
from sympy.printing.numpy import NumPyPrinter

from .derivatives import Offset
from .expressions import prepared
from .grid import AXIS_NAMES

# With fewer unknowns, a solve rarely takes long enough to make up for compiling the loop.
LEAST_UNKNOWNS = 10_000


@dataclass(frozen=True)
class Stencil:
    """A weighted sum of a species' values at nodes some offsets away."""

    species: int
    terms: list[tuple[Offset, float]]


@dataclass(frozen=True)
class Equation:
    """A species' equation. ``diffusion`` lists its terms, by species and axis."""

    reaction: sp.Basic
    timescale: sp.Basic
    diffusion: list[tuple[int, int, sp.Basic]]


@dataclass(frozen=True)
class Model:
    """What the names in a problem's equations mean, and its grid.

    ``parts`` and ``stencils`` are computed in the loop, and ``numbers`` are the same at every
    node. Any other name is a field. ``periodic`` is given by species and axis, and ``width`` is
    the number of ghosts beyond each end of a padded field.
    """

    names: list[str]
    parts: dict[str, sp.Basic]
    stencils: dict[str, Stencil]
    numbers: set[str]
    shape: tuple[int, ...]
    spacing: tuple[float, ...]
    periodic: list[tuple[bool, ...]]
    repeated: list[bool]
    width: int


def is_available() -> bool:
    return importlib.util.find_spec("numba") is not None


class _Printer(NumPyPrinter):
    """Writes expressions for `_compiled`, in which user names have a prefix."""

    def __init__(self) -> None:
        super().__init__({"fully_qualified_modules": False, "allow_unknown_functions": True})

    def _print_Symbol(self, expr: sp.Symbol) -> str:  # noqa: N802
        return f"value_{expr.name}"

    def _print_Function(self, expr: Any) -> str:  # noqa: N802
        name, args = expr.func.__name__, [self._print(a) for a in expr.args]
        if name == "whole_power":
            return f"(({args[0]})**{int(expr.args[1])})"
        if name in ("min", "max", "both", "either"):
            return functools.reduce(lambda a, b: f"{name}({a}, {b})", args)
        if name in _SCALAR:
            # Refuses the wrong number of arguments, which Numba reports obscurely.
            inspect.signature(_SCALAR[name]).bind(*args)
        return super()._print_Function(expr)


@dataclass
class _Loop:
    """The code of a loop that sets some outputs at each node, as it is written."""

    model: Model
    lines: list[str] = field(default_factory=list)
    defined: set[str] = field(default_factory=set)
    species: list[int] = field(default_factory=list)
    fields: list[str] = field(default_factory=list)
    # Names, and weights that would otherwise make the code differ between runs of a sweep.
    numbers: list[str | float] = field(default_factory=list)

    def expression(self, parsed: sp.Basic) -> str:
        """Write an expression, after what it needs."""
        for name in sorted(str(s) for s in parsed.free_symbols):
            self._define(name)
        return f"({_Printer().doprint(prepared(parsed))})"

    def number(self, value: str | float) -> str:
        self.numbers.append(value)
        return f"number_{len(self.numbers) - 1}"

    def value(self, species: int, offset: Offset) -> str:
        if species not in self.species:
            self.species.append(species)
        return f"species_{species}[{_index(offset, self.model.width)}]"

    def _define(self, name: str) -> None:
        if name in self.defined:
            return
        self.defined.add(name)
        model = self.model
        if name in model.names:
            code = self.value(model.names.index(name), (0,) * len(model.shape))
        elif name in model.numbers:
            code = self.number(name)
        elif name in model.stencils:
            stencil = model.stencils[name]
            code = " + ".join(
                f"{self.number(w)} * {self.value(stencil.species, at)}" for at, w in stencil.terms
            )
        elif name in model.parts:
            code = self.expression(model.parts[name])
        else:
            self.fields.append(name)
            code = f"field_{len(self.fields) - 1}[{_index((0,) * len(model.shape), 0)}]"
        self.lines.append(f"value_{name} = {code or '0.0'}")

    def compiled(self, outputs: list[str], margin: int, coefficients: int = 0) -> Callable:
        """Compile the loop, whose outputs have a ``margin`` of nodes that it leaves alone."""
        dimension = len(self.model.shape)
        code = ["def loop(out, shape, species, coefficients, fields, numbers):"]
        for kind, labels in {
            "species": self.species,
            "coefficient": range(coefficients),
            "field": range(len(self.fields)),
            "number": range(len(self.numbers)),
        }.items():
            source = kind if kind == "species" else f"{kind}s"
            code += [f" {kind}_{label} = {source}[{k}]" for k, label in enumerate(labels)]
        for depth, d in enumerate(reversed(range(dimension)), start=1):
            code.append(f"{' ' * depth}for i{AXIS_NAMES[d]} in range(shape[{depth - 1}]):")
        here = _index((0,) * dimension, margin)
        body = [*self.lines, *(f"out[{k}, {here}] = {rate}" for k, rate in enumerate(outputs))]
        return _compiled("\n".join(code + [" " * (dimension + 1) + line for line in body]))

    def arguments(
        self, env: dict[str, Any], padded: Callable[[int], np.ndarray]
    ) -> dict[str, tuple[np.ndarray, ...] | np.ndarray]:
        def as_field(value: Any) -> np.ndarray:
            return np.ascontiguousarray(np.broadcast_to(value, self.model.shape), dtype=float)

        return {
            "species": tuple(padded(j) for j in self.species),
            "fields": tuple(as_field(env[name]) for name in self.fields),
            "numbers": np.array(
                [float(env[n]) if isinstance(n, str) else n for n in self.numbers], dtype=float
            ),
        }


def _index(offset: Offset, margin: int) -> str:
    """Write the index of the node some ``offset`` along each axis from the current one."""
    return ", ".join(
        f"i{AXIS_NAMES[d]} + {offset[d] + margin}" for d in reversed(range(len(offset)))
    )


class Kernel:
    """The loop for some equations, and one before it for the diffusion coefficients that vary."""

    def __init__(self, model: Model, equations: list[Equation]) -> None:
        self.model = model
        self.rates = _Loop(model)
        self.coefficients = _Loop(model)
        # Those that vary, with the axes that are periodic for the species they apply to.
        self.varying: list[tuple[sp.Basic, tuple[bool, ...]]] = []
        outputs = [self._rate(equation) for equation in equations]
        self.count = len(outputs)
        self.set_rates = self.rates.compiled(outputs, 0, len(self.varying))
        if self.varying:
            written = [self.coefficients.expression(c) for c, _ in self.varying]
            self.set_coefficients = self.coefficients.compiled(written, 1)

    @property
    def needs(self) -> set[str]:
        """The names whose values the loops read, but for the species."""
        names = [*self.rates.fields, *self.rates.numbers]
        names += [*self.coefficients.fields, *self.coefficients.numbers]
        return {name for name in names if isinstance(name, str)}

    def _rate(self, equation: Equation) -> str:
        model, loop = self.model, self.rates
        terms = [loop.expression(equation.reaction)]
        here = (0,) * len(model.shape)
        for j, d, coefficient in equation.diffusion:
            up = tuple(int(axis == d) for axis in range(len(here)))
            down = tuple(-step for step in up)
            u, above, below = (loop.value(j, at) for at in (here, up, down))
            scale = loop.number(1 / model.spacing[d] ** 2)
            if {str(s) for s in coefficient.free_symbols} <= model.numbers:
                constant = loop.expression(coefficient)
                terms.append(f"{scale} * {constant} * ({above} - 2.0 * {u} + {below})")
                continue
            key = coefficient, model.periodic[j]
            if key not in self.varying:
                self.varying.append(key)
            m = self.varying.index(key)
            c, c_above, c_below = (f"coefficient_{m}[{_index(at, 1)}]" for at in (here, up, down))
            face_above, face_below = f"0.5 * ({c} + {c_above})", f"0.5 * ({c} + {c_below})"
            if not model.periodic[j][d]:
                # Over the half cell at an end, the fluxes of `add_flux_divergence` come to those
                # with the coefficient of the end on the outside and its neighbour's on the inside.
                i, last = f"i{AXIS_NAMES[d]}", f"shape[{len(here) - 1 - d}] - 1"
                face_above = f"({c_above} if {i} == 0 else {face_above})"
                face_below = f"({c_below} if {i} == {last} else {face_below})"
            terms.append(
                f"{scale} * ({face_above} * ({above} - {u}) - {face_below} * ({u} - {below}))"
            )
        total = " + ".join(terms)
        if equation.timescale == 1:
            return total
        return f"({total}) / {loop.expression(equation.timescale)}"

    def __call__(
        self, env: dict[str, Any], padded: Callable[[int], np.ndarray]
    ) -> list[np.ndarray]:
        """Return each equation's rate, given the values of `needs` and the padded species."""
        shape = self.model.shape
        coefficients: tuple[np.ndarray, ...] = ()
        if self.varying:
            found = np.empty((len(self.varying), *(n + 2 for n in shape)))
            arguments = self.coefficients.arguments(env, padded)
            self.set_coefficients(found, shape, coefficients=(), **arguments)
            for c, (_, periodic) in zip(found, self.varying, strict=True):
                self._pad_coefficient(c, periodic)
            coefficients = tuple(found)
        out = np.empty((self.count, *shape))
        self.set_rates(out, shape, coefficients=coefficients, **self.rates.arguments(env, padded))
        return list(out)

    def _pad_coefficient(self, c: np.ndarray, periodic: tuple[bool, ...]) -> None:
        for d, wraps in enumerate(periodic):
            v = c.swapaxes(0, len(periodic) - 1 - d)
            if not wraps:
                v[0], v[-1] = v[1], v[-2]
            elif self.model.repeated[d]:
                # The two copies of the end node may differ. Each takes the other's outer flux.
                v[0], v[-1] = v[-3] + v[-2] - v[1], v[2] + v[1] - v[-2]
            else:
                v[0], v[-1] = v[-2], v[1]


@functools.lru_cache(maxsize=64)
def _compiled(source: str) -> Callable:
    """Compile a loop once for all the problems in a sweep, whose code is the same."""
    import numba

    compile_scalar = numba.njit(error_model="numpy", inline="always")
    scalar = {name: compile_scalar(f) for name, f in _SCALAR.items()}
    namespace: dict[str, Any] = vars(np) | {"numpy": np} | scalar
    exec(source, namespace)
    return numba.njit(error_model="numpy")(namespace["loop"])


# The web's built-in functions of numbers, which match those of arrays in `expressions`. They can't
# call each other, as each is compiled alone. NaN fails every comparison.


def _smoothstep(low, high, s):
    r = (s - low) / (high - low)
    r = 0.0 if r < 0 else 1.0 if r > 1 else r
    return r * r * (3.0 - 2.0 * r)


def _H(s, edge=0.0):  # noqa: N802
    r = (s - edge + 0.01) / 0.02
    r = 0.0 if r < 0 else 1.0 if r > 1 else r
    return r * r * (3.0 - 2.0 * r)


def _ind(c):
    return 1.0 * c


def _min(a, b):
    return a if a < b or a != a else b


def _max(a, b):
    return a if a > b or a != a else b


def _clamp(s, low, high):
    raised = s if s > low or s != s else low
    return raised if raised < high or raised != raised else high


def _step(edge, s):
    return np.nan if edge != edge or s != s else 1.0 if s >= edge else 0.0


def _mix(a, b, s):
    return a * (1 - s) + b * s


def _round(s):
    return np.trunc(s + np.copysign(0.5, s))


def _inversesqrt(s):
    return 1 / np.sqrt(s)


def _fract(s):
    return s - np.floor(s)


def _both(a, b):
    return a != 0 and b != 0


def _either(a, b):
    return a != 0 or b != 0


def _BumpXY(x, y, mx, my, radius):  # noqa: N802
    rsq = ((x - mx) ** 2 + (y - my) ** 2) / radius**2
    return np.exp(1 - 1 / (1 - rsq)) if rsq < 1 else 0.0


def _GaussXY(x, y, mx, my, sx, sy, rho):  # noqa: N802
    dx, dy = (x - mx) / sx, (y - my) / sy
    q = (dx**2 / 2 + dy**2 / 2 - rho * dx * dy) / (1 - rho**2)
    return np.exp(-q) / (2 * np.pi * sx * sy * np.sqrt(1 - rho**2))


_FUNCTIONS = (
    *(_smoothstep, _H, _ind, _min, _max, _clamp, _step, _mix, _round, _inversesqrt, _fract),
    *(_both, _either, _BumpXY, _GaussXY),
)
_SCALAR = {f.__name__.removeprefix("_"): f for f in _FUNCTIONS}

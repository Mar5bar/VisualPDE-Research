"""Derivatives of whole expressions, such as ``(D*u_x)_x``, and of species, such as ``u_xy``.

They mean the same as on the web (docs/decisions/0018). A centred derivative is the difference
over half a step either side, ``(E)_x = (E|x+dx/2 - E|x-dx/2)/dx``, where a species between two
nodes is the mean of its values at them. So ``(u)_x`` is ``u_x``, and ``(D*u_x)_x`` is the
conservative flux form. Offsets are counted in half steps, so that they are whole numbers.
"""

from __future__ import annotations

import itertools
import re
from collections import defaultdict
from collections.abc import Callable, Iterable

import sympy as sp

from .expressions import At, Diff, Int
from .grid import AXIS_NAMES

Offset = tuple[int, ...]

# The suffixes that every code defines, and the one-sided ones that are as cheap.
SIMPLE = {f"{a}{kind}" for a in AXIS_NAMES for kind in ("", "f", "b")} | {a * 2 for a in AXIS_NAMES}
_SPECIES_SUFFIX = re.compile(r"[xyz]+|[xyz][fb]2?")
_DIFFERENCE = re.compile(r"([xyz])((?:[fb]2?)?)")
# Each kind of difference, as offsets in half steps and their weights over the spacing.
_WEIGHTS = {
    "": {-1: -1.0, 1: 1.0},
    "f": {0: -1.0, 2: 1.0},
    "b": {-2: -1.0, 0: 1.0},
    "f2": {0: -1.5, 2: 2.0, 4: -0.5},
    "b2": {-4: 0.5, -2: -2.0, 0: 1.5},
}


def species_derivative(word: str, species: Iterable[str]) -> tuple[str, str] | None:
    """Split a word such as ``u_xy`` into a species and the suffix of its derivative."""
    for name in species:
        if word.startswith(f"{name}_") and _SPECIES_SUFFIX.fullmatch(word, len(name) + 1):
            return name, word[len(name) + 1 :]
    return None


def difference(suffix: str, dimension: int) -> tuple[dict[Offset, float], list[int]]:
    """Return a suffix's weights by offset in half steps, and its order along each axis."""
    weights: dict[Offset, float] = {(0,) * dimension: 1.0}
    orders = [0] * dimension
    for axis, kind in _DIFFERENCE.findall(suffix):
        d = AXIS_NAMES.index(axis)
        if d >= dimension:
            raise ValueError(f"The domain is {dimension}D, so it has no {axis}")
        orders[d] += 1
        combined: defaultdict[Offset, float] = defaultdict(float)
        for (at, w), (step, v) in itertools.product(weights.items(), _WEIGHTS[kind].items()):
            combined[(*at[:d], at[d] + step, *at[d + 1 :])] += w * v
        weights = {at: w for at, w in combined.items() if abs(w) > 1e-12}
    return weights, orders


def node_weights(suffix: str, shift: Offset) -> tuple[dict[Offset, float], list[int]]:
    """Return the weights of a species' nodes, by offset in whole steps, and the orders.

    The derivative is taken ``shift`` half steps away. An empty suffix gives the species itself.
    """
    weights, orders = difference(suffix, len(shift))
    nodes: defaultdict[Offset, float] = defaultdict(float)
    for at, w in weights.items():
        # An odd offset lies between two nodes.
        sides = [sorted({(a + s) // 2, (a + s + 1) // 2}) for a, s in zip(at, shift, strict=True)]
        around = list(itertools.product(*sides))
        for node in around:
            nodes[node] += w / len(around)
    return {node: w for node, w in nodes.items() if abs(w) > 1e-12}, orders


def expand_derivatives(
    expr: sp.Basic,
    species: list[str],
    dimension: int,
    stencil: Callable[[str, str, Offset], sp.Basic],
    constants: Iterable[str],
    known: set[str],
    refused: Callable[[str], object],
) -> sp.Basic:
    """Write every derivative but the `SIMPLE` ones of species as differences.

    ``stencil(name, suffix, shift)`` gives the symbol of a species' derivative some half steps
    away. ``constants`` are names that aren't derivatives whatever they look like, ``known`` are
    all those the expression may use, and ``refused(name)`` says whether a name is a random field,
    which has no derivative. The grid's spacing is called ``__dx``, as a parameter may be ``dx``.
    """
    constants = set(constants)
    origin = (0,) * dimension

    def at(e: sp.Basic, shift: Offset) -> sp.Basic:
        if isinstance(e, Int):  # the same everywhere, and its integrand is compiled by itself
            return e
        if isinstance(e, At):
            # In 1D, the point's y is ignored.
            return At(e.args[0], *(at(a, shift) for a in e.args[1 : dimension + 1]))
        if isinstance(e, Diff):
            return differentiated(e.args[0], str(e.args[1]), shift)
        if isinstance(e, sp.Symbol):
            return symbol(e, shift)
        args = [at(a, shift) for a in e.args]
        return e if all(a is b for a, b in zip(args, e.args, strict=True)) else e.func(*args)

    def differentiated(operand: sp.Basic, suffix: str, shift: Offset) -> sp.Basic:
        if random := sorted(str(s) for s in operand.free_symbols if refused(str(s))):
            raise ValueError(f"Random fields have no derivatives: {random} in ({operand})_{suffix}")
        weights, orders = difference(suffix, dimension)
        if str(operand) in species:
            return stencil(str(operand), suffix, shift)
        terms = [
            sp.Float(w) * at(operand, tuple(a + s for a, s in zip(offset, shift, strict=True)))
            for offset, w in weights.items()
        ]
        spacing = [sp.Symbol(f"__d{AXIS_NAMES[d]}") ** n for d, n in enumerate(orders)]
        return sp.Add(*terms) / sp.Mul(*spacing)

    def symbol(e: sp.Symbol, shift: Offset) -> sp.Basic:
        name = str(e)
        if name in species:
            return e if shift == origin else stencil(name, "", shift)
        if name in AXIS_NAMES[:dimension]:
            steps = shift[AXIS_NAMES.index(name)]
            return e + sp.Rational(steps, 2) * sp.Symbol(f"__d{name}") if steps else e
        if name in constants:
            return e
        if found := species_derivative(name, species):
            return e if shift == origin and found[1] in SIMPLE else stencil(*found, shift)
        if shift != origin and re.fullmatch(r"I_[ST][RGBA]?", name):
            return At(e, *(symbol(sp.Symbol(a), shift) for a in AXIS_NAMES[:dimension]))
        if shift != origin and name not in known:
            # It would cancel out of the difference, and never be missed.
            raise ValueError(f"Undefined name {name} in a derivative")
        return e

    return at(expr, origin)

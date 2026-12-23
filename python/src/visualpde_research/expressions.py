"""Parsing the VisualPDE expression language into SymPy, and compiling it for NumPy.

See spec/README.md for the language. Integrals (`Int`) and values elsewhere (`At`) can't be
evaluated node by node, so `discretisation` replaces them before compiling.
"""

from __future__ import annotations

import functools
import keyword
import re
from collections.abc import Callable, Iterable
from typing import cast

import numpy as np
import sympy as sp
from sympy.parsing.sympy_parser import convert_xor, parse_expr, standard_transformations

# Smoothed Heaviside (GLSL smoothstep over [-0.01, 0.01]), indicator, and the web's helpers.
H = sp.Function("H")
ind = sp.Function("ind")
Bump = sp.Function("Bump")
Gauss = sp.Function("Gauss")
fract = sp.Function("fract")
# && and ||. SymPy's And and Or compile to reductions that don't broadcast.
both = sp.Function("both")
either = sp.Function("either")
# Int(f) is an integral over the domain, and At(u, x, y) is u[x, y], a value elsewhere.
Int = sp.Function("Int")
At = sp.Function("At")

FUNCTIONS = {
    "sin": sp.sin,
    "cos": sp.cos,
    "tan": sp.tan,
    "asin": sp.asin,
    "acos": sp.acos,
    "atan": sp.atan,
    "exp": sp.exp,
    "log": sp.log,
    "sqrt": sp.sqrt,
    "sinh": sp.sinh,
    "cosh": sp.cosh,
    "tanh": sp.tanh,
    "abs": sp.Abs,
    "sign": sp.sign,
    "floor": sp.floor,
    "ceil": sp.ceiling,
    "fract": fract,
    "pow": sp.Pow,
    "min": sp.Min,
    "max": sp.Max,
    "mod": sp.Mod,
    "H": H,
    "ind": ind,
    "Bump": Bump,
    "Gauss": Gauss,
    "Int": Int,
}
CONSTANTS = {"pi": sp.pi, "e": sp.E}

_TRANSFORMS = (*standard_transformations, convert_xor)
# A species or image evaluated elsewhere: u[x + dx, y] and I_S(x/2, y/2).
_LOOKUP = re.compile(r"\b([A-Za-z]\w*)\s*\[([^\[\],]*),([^\[\],]*)\]")
_IMAGE_CALL = re.compile(r"\b(I_[ST][RGBA]?)\s*\(")
_IDENT = re.compile(r"\b[A-Za-z]\w*\b")
# SymPy's parser evaluates Python, so anything outside the web syntax is refused before it
# runs: other characters, names starting with an underscore, and attribute access.
_OUTSIDE_SYNTAX = re.compile(r"[^\w\s.+\-*/^(),<>=!&|]|(?<!\w)_|\.\s*[A-Za-z_]")


def parse_expression(expr: str, names: Iterable[str] = ()) -> sp.Expr:
    """Parse a VisualPDE expression into SymPy.

    Every identifier that isn't a built-in function becomes a Symbol of the same name.

    Parameters
    ----------
    expr : str
        The expression, in the web syntax (see spec/README.md).
    names : iterable of str, optional
        User-defined names (species, parameters, substitutions). These shadow the built-in
        constants, so a species called ``e`` is not Euler's number.

    Returns
    -------
    sympy.Expr
        The unevaluated expression.

    Raises
    ------
    ValueError
        If the expression can't be parsed, or isn't in the web syntax.
    """
    outside = _OUTSIDE_SYNTAX.search(_LOOKUP.sub(r"\1(\2,\3)", expr))
    if outside:
        raise ValueError(f"Expression {expr!r} has {outside.group()!r}, outside the web syntax")
    if re.search(r"(?<![<>=!])=(?!=)", expr):
        raise ValueError(f"Expression {expr!r} has '=': write == to compare")
    user = set(names)
    text = _LOOKUP.sub(r"__at(\1,(\2),(\3))", expr.strip())
    text = _IMAGE_CALL.sub(lambda m: m[0] if m[1] in user else f"__at({m[1]},", text)
    local: dict[str, object] = dict(FUNCTIONS)
    local.update({k: v for k, v in CONSTANTS.items() if k not in user})

    # Rename identifiers that Python can't parse (keywords such as `lambda`), then make
    # every remaining unknown identifier a plain Symbol (SymPy otherwise treats names like
    # S, N, E, I, Q as its own objects).
    text = _rewrite_logic(text)
    local |= {"__both": both, "__either": either, "__at": At}
    for name in sorted(set(_IDENT.findall(text)), key=len, reverse=True):
        if name in local and name not in user:
            continue
        if keyword.iskeyword(name):
            alias = f"__kw_{name}"
            text = re.sub(rf"\b{name}\b", alias, text)
            local[alias] = sp.Symbol(name)
        else:
            local[name] = sp.Symbol(name)
    try:
        parsed = parse_expr(text, local_dict=local, transformations=_TRANSFORMS, evaluate=False)
    except Exception as exc:  # SymPy raises a zoo of exception types
        raise ValueError(f"Could not parse expression {expr!r}: {exc}") from exc
    if not isinstance(parsed, sp.Basic):  # "u, v" is a tuple
        raise ValueError(f"Expression {expr!r} must be a single expression")
    for call in parsed.atoms(Int):
        if len(call.args) != 1:
            raise ValueError(f"Int takes one argument, not {len(call.args)}, in {expr!r}")
    return cast(sp.Expr, parsed)


def _rewrite_logic(text: str) -> str:
    """Rewrite ``a && b`` and ``a || b`` as calls, as Python has no such operators."""
    if "&" not in text and "|" not in text:
        return text
    # Innermost parentheses first, holding each finished group as a placeholder.
    groups: list[str] = []

    def rewrite(part: str) -> str:
        for symbol, function in (("||", "__either"), ("&&", "__both")):
            if symbol in part:
                return f"{function}({','.join(rewrite(p) for p in part.split(symbol))})"
        return part

    def finish(match: re.Match[str]) -> str:
        groups.append(f"({','.join(rewrite(p) for p in match[1].split(','))})")
        return f"\0{len(groups) - 1}\0"

    while (reduced := re.sub(r"\(([^()]*)\)", finish, text)) != text:
        text = reduced
    text = rewrite(text)
    while "\0" in text:
        text = re.sub("\0(\\d+)\0", lambda m: groups[int(m[1])], text)
    return text


# Bump and Gauss with the coordinates made explicit, and n-ary min/max that broadcast.
_BumpXY = sp.Function("BumpXY")
_GaussXY = sp.Function("GaussXY")
_MinN = sp.Function("MinN")
_MaxN = sp.Function("MaxN")


def _heaviside(s: np.ndarray, edge: float = 0.0) -> np.ndarray:
    # GLSL smoothstep(-0.01, 0.01, s - edge), as on the web.
    r = np.clip((s - edge + 0.01) / 0.02, 0.0, 1.0)
    return r * r * (3.0 - 2.0 * r)


def _bump(x: np.ndarray, y: np.ndarray, mx: float, my: float, radius: float) -> np.ndarray:
    rsq = ((x - mx) ** 2 + (y - my) ** 2) / radius**2
    inside = rsq < 1
    return np.where(inside, np.exp(1 - 1 / np.where(inside, 1 - rsq, 1.0)), 0.0)


def _gauss(
    x: np.ndarray, y: np.ndarray, mx: float, my: float, sx: float, sy: float, rho: float
) -> np.ndarray:
    dx, dy = (x - mx) / sx, (y - my) / sy
    q = (dx**2 / 2 + dy**2 / 2 - rho * dx * dy) / (1 - rho**2)
    return np.exp(-q) / (2 * np.pi * sx * sy * np.sqrt(1 - rho**2))


_NUMPY = {
    "H": _heaviside,
    "ind": lambda c: np.asarray(c, dtype=float),
    "fract": lambda s: s - np.floor(s),
    "both": lambda *a: functools.reduce(np.logical_and, a),
    "either": lambda *a: functools.reduce(np.logical_or, a),
    "BumpXY": _bump,
    "GaussXY": _gauss,
    "MinN": lambda *a: functools.reduce(np.minimum, a),
    "MaxN": lambda *a: functools.reduce(np.maximum, a),
}


def expand_spatial_functions(expr: sp.Basic, dimension: int) -> sp.Basic:
    """Make the coordinates in ``Bump`` and ``Gauss`` explicit, filling defaults as the web does.

    Parameters
    ----------
    expr : sympy.Basic
        A parsed expression.
    dimension : int
        The dimension of the domain. The default centre in y is ``L_y/2``, and in 1D the
        y offset is zero.

    Returns
    -------
    sympy.Basic
        The expression, with every ``Bump`` and ``Gauss`` given the coordinates ``x`` (and
        ``y`` in 2D) and all of its arguments.

    Raises
    ------
    ValueError
        If ``Bump`` or ``Gauss`` has the wrong number of arguments.
    """
    x, y = sp.Symbol("x"), sp.Symbol("y")
    y_centre = sp.Symbol("L_y") / 2 if dimension > 1 else sp.Integer(0)

    def y_arg(centre: sp.Expr) -> sp.Expr:
        # Evaluating at the centre makes the y offset vanish in 1D.
        return y if dimension > 1 else centre

    def bump(*a: sp.Expr) -> sp.Expr:
        if len(a) == 2:
            return _BumpXY(x, y_arg(y_centre), a[0], y_centre, a[1])
        if len(a) == 3:
            return _BumpXY(x, y_arg(a[1]), *a)
        raise ValueError(f"Bump takes 2 or 3 arguments, not {len(a)}")

    def gauss(*a: sp.Expr) -> sp.Expr:
        if len(a) == 2:
            args = (a[0], y_centre, a[1], a[1], 0)
        elif len(a) == 3:
            args = (a[0], a[1], a[2], a[2], 0)
        elif len(a) == 4:
            args = (*a, 0)
        elif len(a) == 5:
            args = a
        else:
            raise ValueError(f"Gauss takes 2 to 5 arguments, not {len(a)}")
        return _GaussXY(x, y_arg(args[1]), *args)

    return expr.replace(Bump, bump).replace(Gauss, gauss)


_COMPARISONS = {
    sp.StrictLessThan: sp.Function("less"),
    sp.LessThan: sp.Function("less_equal"),
    sp.StrictGreaterThan: sp.Function("greater"),
    sp.GreaterThan: sp.Function("greater_equal"),
    sp.Eq: sp.Function("equal"),
    sp.Ne: sp.Function("not_equal"),
}


def _comparisons_as_functions(expr: sp.Basic) -> sp.Basic:
    """Replace ``a < b`` by a call, as SymPy refuses comparisons that it can't tell are real."""
    if not expr.has(sp.core.relational.Relational):
        return expr
    args = [_comparisons_as_functions(a) for a in expr.args]
    return _COMPARISONS.get(expr.func, expr.func)(*args)


def numpy_function(expr: sp.Basic, args: list[str]) -> Callable[..., np.ndarray]:
    """Compile an expression into a NumPy function, with the web's built-in functions.

    Parameters
    ----------
    expr : sympy.Basic
        A parsed expression. Call `expand_spatial_functions` first if it may use ``Bump`` or
        ``Gauss``.
    args : list of str
        The names of the function's arguments, in order.

    Returns
    -------
    callable
        A function of the named arguments that works elementwise on arrays.
    """
    flat = _comparisons_as_functions(expr).replace(sp.Min, _MinN).replace(sp.Max, _MaxN)
    # Python evaluates integer powers exactly, so 9^9^9 would never finish; floats overflow.
    flat = flat.xreplace({n: sp.Float(n) for n in flat.atoms(sp.Integer)})
    if flat.has(sp.zoo, sp.nan):
        raise ValueError(f"The expression {expr} divides by zero")
    return sp.lambdify([sp.Symbol(a) for a in args], flat, modules=[_NUMPY, "numpy"])


__all__ = [
    "CONSTANTS",
    "FUNCTIONS",
    "At",
    "Bump",
    "Gauss",
    "H",
    "Int",
    "expand_spatial_functions",
    "ind",
    "numpy_function",
    "parse_expression",
]

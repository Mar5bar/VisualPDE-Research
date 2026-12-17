"""Parsing the VisualPDE expression language into SymPy.

See spec/README.md for the language. Web-only features (Int, RAND, images, ...) are not
handled here; specs that use them list them in `features`.
"""

from __future__ import annotations

import keyword
import re
from collections.abc import Iterable

import sympy as sp
from sympy.parsing.sympy_parser import convert_xor, parse_expr, standard_transformations

# Smoothed Heaviside (GLSL smoothstep over [-1, 1]), indicator, and the web's helpers.
H = sp.Function("H")
ind = sp.Function("ind")
Bump = sp.Function("Bump")
Gauss = sp.Function("Gauss")
fract = sp.Function("fract")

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
}
CONSTANTS = {"pi": sp.pi, "e": sp.E}

_TRANSFORMS = (*standard_transformations, convert_xor)
_IDENT = re.compile(r"\b[A-Za-z]\w*\b")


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
        If the expression can't be parsed.
    """
    user = set(names)
    text = expr.strip()
    local: dict[str, object] = dict(FUNCTIONS)
    local.update({k: v for k, v in CONSTANTS.items() if k not in user})

    # Rename identifiers that Python can't parse (keywords such as `lambda`), then make
    # every remaining unknown identifier a plain Symbol (SymPy otherwise treats names like
    # S, N, E, I, Q as its own objects).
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
        return parse_expr(text, local_dict=local, transformations=_TRANSFORMS, evaluate=False)
    except Exception as exc:  # SymPy raises a zoo of exception types
        raise ValueError(f"Could not parse expression {expr!r}: {exc}") from exc


__all__ = ["CONSTANTS", "FUNCTIONS", "Bump", "Gauss", "H", "ind", "parse_expression"]

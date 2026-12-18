"""Checking a spec as it is edited in the hub, and typesetting its equations."""

from __future__ import annotations

from collections.abc import Iterator
from typing import Any

import sympy as sp

from ..discretisation import discretise
from ..expressions import parse_expression
from ..problem import Problem
from ..spec import SpecError, validate_spec

# A grid this coarse has the fewest nodes, so discretising only checks the expressions.
COARSE = 1e9


def check(spec: dict[str, Any]) -> dict[str, Any]:
    """Find what is wrong with a spec, and typeset its equations if they parse.

    Returns ``{"errors": [{"path", "message"}], "tex": str | None}``, where ``path`` names
    the field at fault (``species.0.reaction``) or is empty for the spec as a whole.
    """
    try:
        validate_spec(spec)
    except SpecError as exc:
        return _failed(exc.path, exc)
    if spec.get("features"):
        return _failed("", f"Spec uses features not yet supported: {spec['features']}")
    names = [
        *(s["name"] for s in spec["species"]),
        *spec.get("parameters", {}),
        *spec.get("substitutions", {}),
    ]
    errors = []
    for path, text in _expressions(spec):
        try:
            parse_expression(text, names)
        except ValueError as exc:
            errors.append({"path": path, "message": str(exc)})
    if errors:
        return {"errors": errors, "tex": None}
    try:
        problem = Problem(spec)
        tex = equations(problem)
    except (ValueError, NotImplementedError) as exc:
        return _failed(getattr(exc, "path", ""), exc)
    try:
        # Evaluating every expression once on a tiny grid finds what parsing can't.
        ode = discretise(problem, spacing=COARSE)
        ode.rhs(ode.t0, ode.y0)
    except (ValueError, NotImplementedError, ArithmeticError, TypeError) as exc:
        return {"errors": [{"path": getattr(exc, "path", ""), "message": str(exc)}], "tex": tex}
    return {"errors": [], "tex": tex}


def _failed(path: str, error: object) -> dict[str, Any]:
    return {"errors": [{"path": path, "message": str(error)}], "tex": None}


def equations(problem: Problem) -> str:
    r"""Typeset the system as aligned TeX, with VisualPDE's macros (``\pd``, ``\vnabla``)."""
    names = [sp.latex(sp.Symbol(name)) for name in problem.species_names]
    lines = []
    for species, row, name in zip(problem.species, problem.diffusion, names, strict=True):
        left = name if species.kind == "algebraic" else rf"\pd{{{name}}}{{t}}"
        if not (species.timescale - 1).is_zero:
            left = rf"{_factor(species.timescale)} {left}"
        terms = [_diffusion(entry, other) for entry, other in zip(row, names, strict=True)]
        terms = [term for term in terms if term]
        if species.reaction != 0:
            terms.append(_latex(species.reaction))
        right = terms[0] if terms else "0"
        for term in terms[1:]:
            right += f" {term}" if term.startswith("-") else f" + {term}"
        lines.append(f"{left} &= {right}")
    return r"\begin{aligned}" + r" \\ ".join(lines) + r"\end{aligned}"


def _diffusion(entry: sp.Expr | tuple[sp.Expr, ...], species: str) -> str:
    if isinstance(entry, tuple):
        coefficients = ", ".join(_latex(d) for d in entry)
        return (
            rf"\vnabla \cdot \left(\operatorname{{diag}}({coefficients}) \vnabla {species}\right)"
        )
    if entry.is_zero:
        return ""
    if (entry - 1).is_zero:
        return rf"\nabla^2 {species}"
    return rf"\vnabla \cdot \left({_factor(entry, sp.Add)} \vnabla {species}\right)"


def _factor(expr: sp.Expr, bracket: type = sp.Basic) -> str:
    """Typeset ``expr`` to multiply another term, in brackets if it is a ``bracket``."""
    text = _latex(expr)
    plain = isinstance(expr, sp.Symbol | sp.Number) or not isinstance(expr, bracket)
    return text if plain else rf"\left({text}\right)"


def _latex(expr: sp.Expr) -> str:
    return sp.latex(expr, order="none")  # keep the terms in the order the user wrote them


def _expressions(spec: dict[str, Any]) -> Iterator[tuple[str, Any]]:
    """Yield the path and text of every expression in the spec."""
    for name, parameter in spec.get("parameters", {}).items():
        yield f"parameters.{name}.value", parameter["value"]
    for name, text in spec.get("substitutions", {}).items():
        yield f"substitutions.{name}", text
    for i, species in enumerate(spec["species"]):
        yield f"species.{i}.timescale", species.get("timescale", "1")
        yield f"species.{i}.reaction", species["reaction"]
        yield f"species.{i}.initialCondition", species["initialCondition"]
        for side, condition in species["boundaryConditions"].items():
            if condition.get("value") is not None:
                yield f"species.{i}.boundaryConditions.{side}.value", condition["value"]
    for i, row in enumerate(spec["diffusion"]):
        for j, entry in enumerate(row):
            if isinstance(entry, list):
                for k, text in enumerate(entry):
                    yield f"diffusion.{i}.{j}.{k}", text
            else:
                yield f"diffusion.{i}.{j}", entry

"""Checking a spec as it is edited in the hub, and typesetting its equations."""

from __future__ import annotations

import re
from collections.abc import Callable, Iterator
from typing import Any

import numpy as np
import sympy as sp
from sympy.printing.latex import LatexPrinter

from ..derivatives import species_derivative
from ..discretisation import IMAGE_NAME, RANDOM_NAME, SemiDiscrete, discretise, domain_bounds
from ..expressions import At, parse_expression
from ..integration import FIXED_STEP, USE_DT
from ..problem import Problem
from ..spec import SUPPORTED_FEATURES, SpecError, validate_spec
from .editing import BUILT_IN, COORDINATES, derivative_axis

AXIS_OF = {f"{prefix}{a}": a for prefix in ("", "d", "L_") for a in COORDINATES}

# A grid this coarse has the fewest nodes, so discretising only checks the expressions.
COARSE = 1e9

_IMAGE = re.compile(r"\b(I_[ST])[RGBA]?\b")
# How each extension (spec/README.md) looks in an expression.
_FEATURES = {
    "random": re.compile(r"\bRANDN?(_[1-4])?\b"),
    "whiteNoise": re.compile(r"\bWhiteNoise(_[1-4])?\b"),
    "images": _IMAGE,
    "integral": re.compile(r"\bInt\s*\("),
    "nonLocal": re.compile(r"\w\s*\["),
    "gridSpacing": re.compile(r"\bd[xy]\b"),
    "timeStep": re.compile(r"\bdt\b"),
}
# What can make an expression of uniform species vary in space, or change in time.
_VARYING = re.compile(
    r"\b([xyzt]|RANDN?(_[1-4])?|WhiteNoise(_[1-4])?|I_[ST][RGBA]?|interior|exterior|Bump|Gauss)\b|\["
)


def check(spec: dict[str, Any]) -> dict[str, Any]:
    """Find what is wrong with a spec, and typeset its equations if they parse.

    Returns ``{"errors": [{"path", "message"}], "tex": str | None, "needs": dict | None}``,
    where ``path`` names the field at fault (``species.0.reaction``) or is empty for the spec as
    a whole. ``needs`` says what the editor should ask for: the ``features`` in use, the
    ``images``, whether there is a ``random`` seed, the only ``methods`` that can solve it (None
    for any), whether the equations use the time step (``usesStep``), why the choices in
    ``unsuitable`` can't, and whether the solution will stay ``uniform`` (`_uniform`). The last
    four are absent until the spec has no errors. A valid spec also has ``bounds``, the evaluated
    ends of each side, or None if they can't be evaluated.
    """
    try:
        validate_spec(spec)
    except SpecError as exc:
        return _failed(exc.path, exc) | {"needs": None}
    features = used_features(spec)
    needs = {
        "features": features,
        "images": sorted({m for _, text in _expressions(spec) for m in _IMAGE.findall(str(text))}),
        "random": bool({"randomInInitialCondition", "whiteNoise"} & set(features)),
    }
    return _check_model(spec | {"features": features}, needs) | {"bounds": evaluated_bounds(spec)}


def evaluated_bounds(spec: dict[str, Any]) -> list[tuple[float, float]] | None:
    """Evaluate the ends of each side of the domain, or give None if they have a mistake."""
    try:
        return domain_bounds(Problem(spec))
    except (ValueError, NotImplementedError):
        return None


def _check_model(spec: dict[str, Any], needs: dict[str, Any]) -> dict[str, Any]:
    names = [
        *(s["name"] for s in spec["species"]),
        *spec.get("parameters", {}),
        *spec.get("substitutions", {}),
    ]
    errors, undefined = [], []
    for path, text in _expressions(spec):
        try:
            parsed = parse_expression(text, names)
        except ValueError as exc:
            errors.append({"path": path, "message": str(exc)})
            continue
        if missing := _undefined(parsed, spec, names):
            undefined.append({"path": path, "message": missing})
    if errors:
        return {"errors": errors + undefined, "tex": None, "needs": needs}
    try:
        problem = Problem(spec)
        tex = equations(problem)
    except (ValueError, NotImplementedError) as exc:
        return _failed(getattr(exc, "path", ""), exc) | {"needs": needs}
    if undefined:
        return {"errors": undefined, "tex": tex, "needs": needs}
    if missing := [name for name in needs["images"] if name not in spec.get("images", {})]:
        errors = [{"path": f"images.{name}", "message": "Choose an image."} for name in missing]
        return {"errors": errors, "tex": tex, "needs": needs}
    try:
        # Evaluating every expression once on a tiny grid finds what parsing can't. A mask might
        # leave no nodes on one that coarse.
        masked = spec["domain"].get("shape", "box") == "mask"
        ode = discretise(problem, spacing=None if masked else COARSE)
        ode.rhs(ode.t0, ode.y0, dt=1.0)
    except (ValueError, NotImplementedError, ArithmeticError, TypeError) as exc:
        return _failed(getattr(exc, "path", ""), exc) | {"tex": tex, "needs": needs}
    if ode.noise is not None:
        needs["methods"] = ["forwardEuler"]
    elif ode.settle is not None:
        needs["methods"] = list(FIXED_STEP)
    else:
        needs["methods"] = list(USE_DT) if ode.uses_dt else None
    needs["usesStep"] = ode.uses_dt
    needs["unsuitable"] = _unsuitable(problem, ode)
    needs["uniform"] = _uniform(spec, ode)
    return {"errors": [], "tex": tex, "needs": needs}


def _unsuitable(problem: Problem, ode: SemiDiscrete) -> dict[str, str]:
    """Say why the choices that suit only some models don't suit this one (ADRs 0013 and 0016)."""
    choices: dict[str, Callable[[], Any]] = {
        "spectral": lambda: discretise(problem, spacing=COARSE, space="spectral"),
        "ETDRK4": ode.linear,
        "symplectic": ode.separate,
    }
    reasons = {}
    for name, attempt in choices.items():
        try:
            attempt()
        except NotImplementedError as exc:
            reasons[name] = f"{exc}."
    return reasons


def _uniform(spec: dict[str, Any], ode: SemiDiscrete) -> dict[str, Any] | None:
    """Say how a solution that will be the same everywhere can be disturbed, or give None.

    Many of the website's models start uniform, and wait for the user to click. ``changes`` is
    whether the solution changes in time, and ``value`` a different initial condition for the
    ``species``, by index.
    """
    if "initialState" in spec:
        return None
    if any(_VARYING.search(str(e)) for p, e in _expressions(spec) if not p.startswith("domain")):
        return None
    size = max(1.0, float(np.abs(ode.y0).max(initial=0)))
    changes = bool(np.abs(ode.rhs(ode.t0, ode.y0, dt=1.0)).max(initial=0) > 1e-12 * size)
    sealed = all(
        c["type"] == "periodic" or (c["type"] == "neumann" and str(c["value"]).strip() == "0")
        for s in spec["species"]
        for c in s["boundaryConditions"].values()
    )
    if changes and not sealed:
        return None  # the boundaries can make it uneven
    moving = [
        i
        for i, s in enumerate(spec["species"])
        if s["kind"] == "dynamic"
        and (
            s["reaction"].strip() != "0"
            or any(np.ravel(e).tolist() != ["0"] for e in spec["diffusion"][i])
        )
    ]
    if not moving:
        return None
    starts = {i: spec["species"][i]["initialCondition"].strip() for i in moving}
    # A species that starts at zero is usually the one to add.
    chosen = next((i for i in moving if re.fullmatch(r"0(\.0*)?", starts[i])), moving[0])
    middle = [
        f"L_{a}/2" if axis[0] == 0 else f"{(axis[0] + axis[-1]) / 2:g}"
        for a, axis in zip(COORDINATES, ode.grid.axes, strict=False)
    ]
    bump = f"Bump({', '.join(middle)}, L_min/10)"
    start = starts[chosen]
    value = bump if re.fullmatch(r"0(\.0*)?", start) else f"{start} + {bump}"
    return {"changes": changes, "species": chosen, "value": value}


def _undefined(parsed: sp.Basic, spec: dict[str, Any], names: list[str]) -> str | None:
    """Say which names in an expression mean nothing, if any."""
    dimension = spec["domain"]["dimension"]
    # The point in u[X, Y] may have more coordinates than the domain, which are ignored.
    parsed = parsed.replace(At, lambda field, *point: At(field, *point[:dimension]))
    species = [s["name"] for s in spec["species"]]
    unknown = []
    for word in sorted({str(s) for s in parsed.free_symbols} - set(names)):
        axis = AXIS_OF.get(word) or derivative_axis(word, species)
        if axis in COORDINATES[dimension:]:
            return f"The domain is {dimension}D, so it has no {axis}."
        known = word in BUILT_IN or IMAGE_NAME.fullmatch(word) or RANDOM_NAME.fullmatch(word)
        if not known and axis is None:
            unknown.append(word)
    return f"Nothing in the model is called {' or '.join(unknown)}." if unknown else None


def used_features(spec: dict[str, Any]) -> list[str]:
    """List the extensions a valid spec uses, keeping any listed that the hub doesn't know."""
    names = {s["name"] for s in spec["species"]}
    one_sided = rf"\b({'|'.join(map(re.escape, names))})_[xy][bf]"
    patterns = _FEATURES | {
        "oneSidedDerivative": re.compile(rf"{one_sided}\b"),
        "secondOrderOneSidedDerivative": re.compile(rf"{one_sided}2\b"),
    }
    initial, elsewhere = set(), set()
    for path, text in _expressions(spec):
        found = {name for name, pattern in patterns.items() if pattern.search(str(text))}
        (initial if path.endswith(".initialCondition") else elsewhere).update(found)
    features = elsewhere | {f"{name}InInitialCondition" for name in initial - elsewhere}
    if any(_differentiates(str(text), names) for _, text in _expressions(spec)):
        features.add("expressionDerivative")
    if any(c["type"] == "ghost" for s in spec["species"] for c in s["boundaryConditions"].values()):
        features.add("ghostBCs")
    if "initialState" in spec:
        features.add("initialStateFile")
    return sorted(features | (set(spec.get("features", [])) - SUPPORTED_FEATURES))


def _differentiates(text: str, species: set[str]) -> bool:
    """Say whether an expression has a derivative such as ``(u^2)_x``, ``u_xy`` or ``u_xxx``."""
    if re.search(r"\)_[xy]", text):
        return True
    found = (species_derivative(word, species) for word in re.findall(r"\b[A-Za-z]\w*", text))
    return any(f and re.fullmatch(r"(?!(.)\1?$)[xyz]+", f[1]) for f in found)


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


class _Printer(LatexPrinter):
    """Typesets the functions and names of the spec's own language."""

    def _print_Function(self, expr: Any, exp: str | None = None) -> str:  # noqa: N802
        own = {
            "Int": self._integral,
            "At": self._value_elsewhere,
            "Diff": self._derivative,
            "ind": self._indicator,
            "both": lambda e: self._joined(e, r" \wedge ", "either"),
            "either": lambda e: self._joined(e, r" \vee ", "both"),
        }.get(expr.func.__name__)
        if own is None:
            return super()._print_Function(expr, exp)
        return own(expr) if exp is None else rf"\left({own(expr)}\right)^{{{exp}}}"

    def _integral(self, expr: Any) -> str:
        body = self._print(expr.args[0])
        if expr.args[0].is_Add:
            body = rf"\left({body}\right)"
        return rf"\int_\Omega {body} \,\mathrm{{d}}\Omega"

    def _value_elsewhere(self, expr: Any) -> str:
        field, *point = (self._print(a) for a in expr.args)
        return rf"{field}\left({', '.join(point)}\right)"

    def _derivative(self, expr: Any) -> str:
        return rf"\left({self._print(expr.args[0])}\right)_{{{expr.args[1]}}}"

    def _indicator(self, expr: Any) -> str:
        return rf"\mathbb{{1}}\left[{self._print(expr.args[0])}\right]"

    def _joined(self, expr: Any, sign: str, bracketed: str) -> str:
        parts = []
        for a in expr.args:
            text = self._print(a)
            parts.append(rf"\left({text}\right)" if a.func.__name__ == bracketed else text)
        return sign.join(parts)

    def _print_Symbol(self, expr: Any, style: str = "plain") -> str:  # noqa: N802
        if expr.name in ("dx", "dy", "dt"):
            return rf"\Delta {expr.name[1]}"
        if expr.name.startswith("WhiteNoise"):
            number = expr.name.removeprefix("WhiteNoise").strip("_")
            return rf"\xi_{{{number}}}" if number else r"\xi"
        return super()._print_Symbol(expr, style)


def _latex(expr: sp.Expr) -> str:
    # Keep the terms in the order the user wrote them.
    return _Printer({"order": "none"}).doprint(expr)


def _expressions(spec: dict[str, Any]) -> Iterator[tuple[str, Any]]:
    """Yield the path and text of every expression in the spec."""
    for d, ends in enumerate(spec["domain"]["bounds"]):
        for k, end in enumerate(ends):
            yield f"domain.bounds.{d}.{k}", str(end)
    if "mask" in spec["domain"]:
        yield "domain.mask.indicator", spec["domain"]["mask"]["indicator"]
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

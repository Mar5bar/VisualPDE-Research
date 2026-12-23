"""Changing a model's structure in the hub's editor (docs/decisions/0014-structural-editing.md)."""

from __future__ import annotations

import copy
import itertools
import re
from collections.abc import Callable, Iterable, Iterator
from typing import Any

from ..discretisation import IMAGE_NAME, NOISE_NAMES, RANDOM_NAME, SIDES, domain_bounds
from ..expressions import CONSTANTS, FUNCTIONS
from ..problem import Problem
from ..spec import SPEC_VERSION

KINDS = ("parameters", "substitutions", "species")
NO_FLUX = {"type": "neumann", "value": "0"}
PERIODIC = {"type": "periodic"}
COORDINATES = ("x", "y", "z")
BUILT_IN = {
    *FUNCTIONS,
    *CONSTANTS,
    *NOISE_NAMES,
    *COORDINATES,
    *("t", "dx", "dy", "dz", "dt", "L", "L_x", "L_y", "L_z", "L_min", "interior", "exterior"),
    *("greater", "greater_equal"),  # what comparisons compile to
}
# MATLAB can't use its keywords, or longer names, for the fields of a struct.
MATLAB_KEYWORDS = frozenset(
    (
        *("break", "case", "catch", "classdef", "continue", "else", "elseif", "end", "for"),
        *("function", "global", "if", "otherwise", "parfor", "persistent", "return", "spmd"),
        *("switch", "try", "while"),
    )
)
MATLAB_LONGEST = 63
# The derivative that a species' name may carry: u_x, u_xy, u_xb.
_DERIVATIVE = re.compile(r"_(?:[xyz]+|[xyz][bf]2?)")
_LOOKS_DERIVED = re.compile(rf"{_DERIVATIVE.pattern}$")
_IDENTIFIER = re.compile(r"[A-Za-z]\w*")
_WORD = re.compile(rf"\b{_IDENTIFIER.pattern}\b")


def blank() -> dict[str, Any]:
    """Make a small model to build on: a species that diffuses from a bump."""
    return {
        "specVersion": SPEC_VERSION,
        "title": "Untitled model",
        "domain": {"dimension": 2, "shape": "box", "bounds": [[0, 100], [0, 100]]},
        "discretisation": {"method": "finiteDifference", "spacing": 1},
        "parameters": {"D": {"value": "1", "range": {"min": 0, "max": 5}}},
        "species": [_species("u", 2, NO_FLUX) | {"initialCondition": "Bump(L_x/2, 20)"}],
        "diffusion": [["D"]],
        "time": {"start": 0, "end": 100},
        "outputs": {"plot": "u"},
    }


def edit(spec: dict[str, Any], change: dict[str, Any]) -> dict[str, Any]:
    """Return a copy of a spec with one change to its structure.

    ``change`` holds an ``action`` and what it needs: ``add`` a ``kind`` (parameters,
    substitutions or species); ``rename`` a ``name`` ``to`` another; ``remove`` a ``name``;
    ``setKind`` of the species ``name`` to a ``kind`` (dynamic or algebraic); ``setDimension``
    to a ``dimension``; or ``setMask`` to whether the domain is ``masked``.
    """
    # These are large, and no change alters them in place.
    large = {k: spec[k] for k in ("images", "initialState") if k in spec}
    changed = copy.deepcopy({k: v for k, v in spec.items() if k not in large}) | large
    try:
        match change["action"]:
            case "add":
                _add(changed, change["kind"])
            case "rename":
                _rename(changed, change["name"], change["to"])
            case "remove":
                _remove(changed, change["name"])
            case "setKind":
                _set_kind(changed, change["name"], change["kind"])
            case "setDimension":
                _set_dimension(changed, change["dimension"])
            case "setMask":
                _set_mask(changed, change["masked"])
            case action:
                raise ValueError(f"The editor can't {action}")
    except (AttributeError, IndexError, KeyError, TypeError) as exc:
        raise ValueError(f"The change or the model is malformed: {exc!r}") from exc
    except NotImplementedError as exc:
        raise ValueError(str(exc)) from exc
    return changed


def derivative_axis(word: str, species: Iterable[str]) -> str | None:
    """Return the last axis along which a word such as ``u_xy`` differentiates a species."""
    for name in species:
        if word.startswith(name) and _DERIVATIVE.fullmatch(word, len(name)):
            return max(a for a in word[len(name) + 1 :] if a in COORDINATES)
    return None


def _add(spec: dict[str, Any], kind: str) -> None:
    if kind == "species":
        # A name that an expression already uses would give that expression another meaning.
        name = _free_name(spec, "uvwqrs")
        species, dimension = spec["species"], spec["domain"]["dimension"]
        conditions = [c for s in species for c in s["boundaryConditions"].values()]
        periodic = all(c["type"] == "periodic" for c in conditions)
        species.append(_species(name, dimension, PERIODIC if periodic else NO_FLUX))
        for row in spec["diffusion"]:
            row.append("0")
        spec["diffusion"].append(["0"] * (len(species) - 1) + ["1"])
    elif kind == "parameters":
        spec.setdefault(kind, {})[_free_name(spec, "abcdfghkmnp")] = {"value": "1"}
    elif kind == "substitutions":
        spec.setdefault(kind, {})[_free_name(spec, "FGPQRS")] = "1"
    else:
        raise ValueError(f"The editor can add {', '.join(KINDS)}, not {kind}")


def _species(name: str, dimension: int, condition: dict[str, str]) -> dict[str, Any]:
    sides = itertools.chain.from_iterable(SIDES[:dimension])
    return {
        "name": name,
        "kind": "dynamic",
        "timescale": "1",
        "reaction": "0",
        "initialCondition": "0",
        "boundaryConditions": {side: dict(condition) for side in sides},
    }


def _free_name(spec: dict[str, Any], letters: str) -> str:
    used = _names(spec) | _words(spec)
    numbered = (f"{letters[0]}{k}" for k in itertools.count(1))
    return next(n for n in itertools.chain(letters, numbered) if n not in used)


def _rename(spec: dict[str, Any], old: str, new: str) -> None:
    kind = _kind_of(spec, old)
    if new == old:
        return
    if not _IDENTIFIER.fullmatch(new):
        raise ValueError("A name must be letters, digits and underscores, starting with a letter.")
    if new in MATLAB_KEYWORDS or len(new) > MATLAB_LONGEST:
        raise ValueError("MATLAB can't use that name, so choose a shorter or different one.")
    others = _names(spec) - {old}
    if new in others:
        raise ValueError(f"The name {new} is taken.")
    # A name may shadow a constant, or a coordinate that the domain lacks, if nothing uses it.
    shadowable = {*CONSTANTS, *COORDINATES[spec["domain"]["dimension"] :]} - _words(spec)
    if new in BUILT_IN - shadowable or IMAGE_NAME.fullmatch(new) or RANDOM_NAME.fullmatch(new):
        raise ValueError(f"{new} already means something in expressions, so choose another name.")
    species = {s["name"] for s in spec["species"]}
    if (kind == "species" and _LOOKS_DERIVED.search(new)) or derivative_axis(new, species):
        raise ValueError(f"{new} would look like a derivative, so choose another name.")
    if kind == "species" and (clash := [n for n in others if derivative_axis(n, {new})]):
        raise ValueError(f"{clash[0]} would look like a derivative of {new}.")

    def renamed(match: re.Match[str]) -> str:
        word = match[0]
        if word == old:
            return new
        carries = kind == "species" and derivative_axis(word, {old}) and word not in others
        return new + word[len(old) :] if carries else word

    _rewrite(spec, lambda text: _WORD.sub(renamed, text))
    if kind == "species":
        next(s for s in spec["species"] if s["name"] == old)["name"] = new
        _set_saved(spec, {new if k == old else k: v for k, v in _saved(spec).items()})
    else:
        spec[kind] = {new if k == old else k: v for k, v in spec[kind].items()}


def _remove(spec: dict[str, Any], name: str) -> None:
    kind = _kind_of(spec, name)
    if kind != "species":
        del spec[kind][name]
        return
    names = [s["name"] for s in spec["species"]]
    if len(names) == 1:
        raise ValueError("A model needs at least one species.")
    _set_saved(spec, {k: v for k, v in _saved(spec).items() if k != name})
    i = names.index(name)
    del spec["species"][i], spec["diffusion"][i]
    for row in spec["diffusion"]:
        del row[i]
    outputs = spec.get("outputs", {})
    plotted = _WORD.findall(outputs.get("plot", ""))
    if any(word == name or derivative_axis(word, {name}) for word in plotted):
        outputs["plot"] = spec["species"][0]["name"]
        outputs.pop("colourRange", None)


def _set_kind(spec: dict[str, Any], name: str, kind: str) -> None:
    if kind not in ("dynamic", "algebraic"):
        raise ValueError(f"A species is dynamic or algebraic, not {kind}")
    i = [s["name"] for s in spec["species"]].index(name)
    spec["species"][i]["kind"] = kind
    if kind == "algebraic":  # it can't diffuse (spec/README.md)
        spec["diffusion"][i][i] = "0"


def _set_dimension(spec: dict[str, Any], dimension: int) -> None:
    if dimension not in (1, 2):
        raise ValueError(f"The editor can make models 1D or 2D, not {dimension}D")
    domain = spec["domain"]
    if clash := _names(spec) & {*COORDINATES[domain["dimension"] : dimension]}:
        name = clash.pop()
        raise ValueError(f"In {dimension}D, {name} is a coordinate, so rename your {name} first.")
    if dimension != domain["dimension"]:
        _set_saved(spec, {})
    if dimension > domain["dimension"]:
        along_y = [
            re.sub(r"\bL_x\b", "L_y", v) if isinstance(v, str) else v for v in domain["bounds"][0]
        ]
        domain["bounds"].append(along_y)
    domain["dimension"] = dimension
    domain["bounds"] = domain["bounds"][:dimension]
    kept = list(itertools.chain.from_iterable(SIDES[:dimension]))
    for species in spec["species"]:
        conditions = species["boundaryConditions"]
        # A mask's boundary conditions must agree, and a box's needn't.
        same = conditions["left"]["type"] == "periodic" or domain["shape"] == "mask"
        added = conditions["left"] if same else NO_FLUX
        species["boundaryConditions"] = {s: conditions.get(s, dict(added)) for s in kept}
    for row in spec["diffusion"]:
        for j, entry in enumerate(row):
            if isinstance(entry, list):
                row[j] = entry[:dimension] if dimension > 1 else entry[0]
    spec.get("discretisation", {}).pop("webPoints", None)


def _set_mask(spec: dict[str, Any], masked: bool) -> None:
    domain = spec["domain"]
    if not masked:
        domain["shape"] = "box"
        domain.pop("mask", None)
        return
    centres = [
        f"({ends[0]} + {ends[1]})/2"
        if _WORD.search(f"{ends[0]} {ends[1]}")
        else f"{(lo + hi) / 2:g}"
        for ends, (lo, hi) in zip(domain["bounds"], domain_bounds(Problem(spec)), strict=True)
    ]
    offsets = [f"({COORDINATES[d]} - {centre})^2" for d, centre in enumerate(centres)]
    # The largest disc that fits, or in 1D the whole interval.
    indicator = " - ".join(["(L_min/2)^2", *offsets])
    domain |= {"shape": "mask", "mask": {"indicator": indicator}}
    for species in spec["species"]:
        for side, condition in species["boundaryConditions"].items():
            if condition["type"] in ("periodic", "ghost"):  # not allowed on a mask
                species["boundaryConditions"][side] = dict(NO_FLUX)


def _saved(spec: dict[str, Any]) -> dict[str, str]:
    """Return the values of each species in the saved state that a spec starts from."""
    return spec.get("initialState", {}).get("values", {})


def _set_saved(spec: dict[str, Any], values: dict[str, str]) -> None:
    if values:
        spec["initialState"] = spec["initialState"] | {"values": values}
    else:
        spec.pop("initialState", None)


def _names(spec: dict[str, Any]) -> set[str]:
    species = [s["name"] for s in spec["species"]]
    return {*species, *spec.get("parameters", {}), *spec.get("substitutions", {})}


def _words(spec: dict[str, Any]) -> set[str]:
    return {word for _, _, text in _expressions(spec) for word in _WORD.findall(text)}


def _kind_of(spec: dict[str, Any], name: str) -> str:
    if name in [s["name"] for s in spec["species"]]:
        return "species"
    for kind in ("parameters", "substitutions"):
        if name in spec.get(kind, {}):
            return kind
    raise ValueError(f"The model has nothing called {name}")


def _rewrite(spec: dict[str, Any], change: Callable[[str], str]) -> None:
    for holder, key, text in list(_expressions(spec)):
        holder[key] = change(text)


def _expressions(spec: dict[str, Any]) -> Iterator[tuple[Any, Any, str]]:
    """Yield every expression in the spec, with the dict or list and the key that hold it."""

    def texts(holder: Any) -> Iterator[tuple[Any, Any, str]]:
        items = holder.items() if isinstance(holder, dict) else enumerate(holder)
        for key, value in items:
            if isinstance(value, str):
                yield holder, key, value
            elif isinstance(value, dict | list):
                yield from texts(value)

    yield from texts(spec["domain"]["bounds"])
    yield from texts(spec["domain"].get("mask", {}))
    for kind in ("parameters", "substitutions", "diffusion"):
        yield from texts(spec.get(kind, {}))
    for species in spec["species"]:
        for key in ("timescale", "reaction", "initialCondition"):
            if key in species:
                yield species, key, species[key]
        for condition in species["boundaryConditions"].values():
            if "value" in condition:
                yield condition, "value", condition["value"]
    for holder, key in (("time", "end"), ("discretisation", "spacing"), ("outputs", "plot")):
        value = spec.get(holder, {}).get(key)
        if isinstance(value, str):
            yield spec[holder], key, value
    colours = spec.get("outputs", {}).get("colourRange", "auto")
    if colours != "auto":
        yield from texts(colours)

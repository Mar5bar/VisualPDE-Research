"""Loading and validating VisualPDE Research problem specifications."""

from __future__ import annotations

import json
import os
from functools import cache
from pathlib import Path
from typing import Any

from jsonschema import exceptions, validators
from jsonschema.protocols import Validator

SPEC_VERSION = "0.1.4"

# The names in a spec's ``features`` list that this package handles.
SUPPORTED_FEATURES = {
    "expressionDerivative",
    "ghostBCs",
    "gridSpacing",
    "gridSpacingInInitialCondition",
    "images",
    "imagesInInitialCondition",
    "initialStateFile",
    "integral",
    "nonLocal",
    "oneSidedDerivative",
    "randomInInitialCondition",
    "secondOrderOneSidedDerivative",
    "timeStep",
    "whiteNoise",
}

SIDES = ("left", "right", "bottom", "top", "front", "back")


class SpecError(ValueError):
    """Raised when a spec is invalid or uses a version this code doesn't support.

    ``path`` names the part of the spec at fault (``species.0.reaction``), or is empty.
    """

    def __init__(self, message: str, path: str = "") -> None:
        super().__init__(message)
        self.path = path


def schema_path() -> Path:
    """Locate the JSON Schema for specs.

    Looks in turn at ``$VISUALPDE_RESEARCH_SCHEMA``, the repository's ``spec/`` directory
    (development checkouts), and a ``schema.json`` next to this module (installed packages).

    Returns
    -------
    Path
        Path to the schema file.

    Raises
    ------
    FileNotFoundError
        If none of the locations holds the schema.
    """
    override = os.environ.get("VISUALPDE_RESEARCH_SCHEMA")
    if override:
        return Path(override)
    here = Path(__file__).resolve().parent
    # Repository layout: <repo>/python/src/visualpde_research/spec.py -> <repo>/spec/
    candidates = [
        here.parents[2] / "spec" / "visualpde-research.schema.json",
        here / "schema.json",
    ]
    for path in candidates:
        if path.is_file():
            return path
    raise FileNotFoundError(
        "Could not find the VisualPDE Research JSON Schema (looked in "
        + ", ".join(str(p) for p in candidates)
        + "). Set VISUALPDE_RESEARCH_SCHEMA to its path."
    )


@cache
def _validator() -> Validator:
    schema = json.loads(schema_path().read_text(encoding="utf-8"))
    cls = validators.validator_for(schema)
    cls.check_schema(schema)
    return cls(schema)


def validate_spec(spec: dict[str, Any]) -> None:
    """Check a spec against the schema and the rules the schema can't express.

    Parameters
    ----------
    spec : dict
        A decoded spec, as read from JSON.

    Raises
    ------
    SpecError
        If the spec's major or minor version differs from `SPEC_VERSION`, it fails the
        schema, or its species, diffusion matrix and domain are inconsistent.
    """
    version = spec.get("specVersion") if isinstance(spec, dict) else None
    if isinstance(version, str):
        major_minor = ".".join(version.split(".")[:2])
        if major_minor != ".".join(SPEC_VERSION.split(".")[:2]):
            raise SpecError(f"Unsupported specVersion {version} (this code reads {SPEC_VERSION})")

    errors = list(_validator().iter_errors(spec))
    if errors:
        e = exceptions.best_match(errors)
        where = "/".join(str(p) for p in e.absolute_path) or "<root>"
        raise SpecError(
            f"{where}: {e.message}" + (f" (+{len(errors) - 1} more)" if len(errors) > 1 else ""),
            ".".join(str(p) for p in e.absolute_path),
        )

    n = len(spec["species"])
    if len(spec["diffusion"]) != n or any(len(row) != n for row in spec["diffusion"]):
        raise SpecError(f"diffusion must be {n}x{n} to match the species")
    names = [
        *(s["name"] for s in spec["species"]),
        *spec.get("parameters", {}),
        *spec.get("substitutions", {}),
    ]
    repeated = sorted({name for name in names if names.count(name) > 1})
    if repeated:
        raise SpecError(f"species, parameter and substitution names must differ: {repeated}")
    if len(spec["domain"]["bounds"]) != spec["domain"]["dimension"]:
        raise SpecError("domain.bounds must have one [min, max] pair per dimension")
    sides = set(SIDES[: 2 * spec["domain"]["dimension"]])
    for i, species in enumerate(spec["species"]):
        if set(species["boundaryConditions"]) != sides:
            raise SpecError(
                f"Species {species['name']} needs a boundary condition on each of {sorted(sides)}, "
                f"not {sorted(species['boundaryConditions'])}",
                f"species.{i}.boundaryConditions",
            )


def load_spec(path: str | os.PathLike[str]) -> dict[str, Any]:
    """Read and validate a spec from a JSON file.

    Parameters
    ----------
    path : str or PathLike
        Path to the JSON file.

    Returns
    -------
    dict
        The validated spec.

    Raises
    ------
    SpecError
        If the spec is invalid (see `validate_spec`).
    """
    spec = json.loads(Path(path).read_text(encoding="utf-8"))
    validate_spec(spec)
    return spec

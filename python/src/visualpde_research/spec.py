"""Loading and validating VisualPDE Research problem specifications."""

from __future__ import annotations

import json
import os
from functools import cache
from pathlib import Path
from typing import Any

import jsonschema

SPEC_VERSION = "0.1.0"


class SpecError(ValueError):
    """Raised when a spec is invalid or uses a version this code doesn't support."""


def schema_path() -> Path:
    """Path to the JSON Schema.

    In order: $VISUALPDE_RESEARCH_SCHEMA, the repository's spec/ (development checkouts), then
    a schema.json next to this module (reserved for bundling into wheels: TODO before the
    first release, as hatch's force-include breaks editable installs).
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
def _validator() -> jsonschema.protocols.Validator:
    schema = json.loads(schema_path().read_text())
    cls = jsonschema.validators.validator_for(schema)
    cls.check_schema(schema)
    return cls(schema)


def validate_spec(spec: dict[str, Any]) -> None:
    """Validate a spec against the schema and the semantic rules the schema can't express."""
    version = spec.get("specVersion") if isinstance(spec, dict) else None
    if isinstance(version, str):
        major_minor = ".".join(version.split(".")[:2])
        if major_minor != ".".join(SPEC_VERSION.split(".")[:2]):
            raise SpecError(f"Unsupported specVersion {version} (this code reads {SPEC_VERSION})")

    errors = list(_validator().iter_errors(spec))
    if errors:
        e = jsonschema.exceptions.best_match(errors)
        where = "/".join(str(p) for p in e.absolute_path) or "<root>"
        raise SpecError(f"{where}: {e.message}" + (f" (+{len(errors) - 1} more)" if len(errors) > 1 else ""))

    n = len(spec["species"])
    if len(spec["diffusion"]) != n or any(len(row) != n for row in spec["diffusion"]):
        raise SpecError(f"diffusion must be {n}x{n} to match the species")
    names = [s["name"] for s in spec["species"]]
    if len(set(names)) != n:
        raise SpecError(f"species names must be unique: {names}")
    if len(spec["domain"]["bounds"]) != spec["domain"]["dimension"]:
        raise SpecError("domain.bounds must have one [min, max] pair per dimension")


def load_spec(path: str | os.PathLike[str]) -> dict[str, Any]:
    """Read and validate a spec from a JSON file."""
    spec = json.loads(Path(path).read_text())
    validate_spec(spec)
    return spec

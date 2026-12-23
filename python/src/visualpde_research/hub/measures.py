"""Setting up sweeps in the hub, and the measures that compare their runs (ADR 0012)."""

from __future__ import annotations

from importlib.util import find_spec
from pathlib import Path
from typing import Any

import numpy as np

from ..discretisation import discretise
from ..problem import Problem
from ..run_directory import check_quantities
from ..sensitivity import METHODS, sensitivity_indices, sensitivity_samples
from ..sweeps import Sweep, grid_samples, read_sweep

MAX_SAMPLES = 20000
# Recorded for every species, so that they can be chosen between once a sweep is done.
STANDARD = ("mean", "max", "min", "std")


def has_salib() -> bool:
    """Say whether sensitivity analysis can run, as SALib is an optional dependency."""
    return find_spec("SALib") is not None


def choose_samples(design: dict[str, Any]) -> dict[str, Any]:
    """Choose a sweep's samples from what the page sends.

    ``{"type": "grid", "ranges": {name: [lo, hi]}, "counts": {name: n}}`` gives equally spaced
    values, and ``{"type": "sobol" | "efast", "ranges": ..., "n": n}`` a sensitivity analysis.
    """
    try:
        kind = design["type"]
        ranges = {name: (float(lo), float(hi)) for name, (lo, hi) in design["ranges"].items()}
        n = int(design["n"]) if kind in METHODS else 0
        counts = {name: int(design["counts"][name]) for name in ranges} if kind == "grid" else {}
    except (AttributeError, KeyError, OverflowError, TypeError) as exc:
        raise ValueError(f"The sweep's design is incomplete or malformed: {exc!r}") from exc
    if kind in METHODS:
        _limit(n * (len(ranges) + 2 if kind == "sobol" else len(ranges)))
        return sensitivity_samples(ranges, kind, n)
    if kind != "grid":
        raise ValueError(f"Unknown design {kind!r}")
    if any(n < 1 for n in counts.values()):
        raise ValueError("Each parameter needs at least one value")
    _limit(int(np.prod([float(n) for n in counts.values()])))
    return grid_samples({name: np.linspace(*ranges[name], n) for name, n in counts.items()})


def _limit(total: int) -> None:
    if total > MAX_SAMPLES:
        raise ValueError(f"That is {total} runs; the hub allows at most {MAX_SAMPLES}")


def all_measures(spec: dict[str, Any], own: dict[str, dict[str, str]]) -> dict[str, dict[str, str]]:
    """Join the standard measures of each species to the user's own, checking that these work."""
    if not isinstance(own, dict):
        raise ValueError("Expected the measures as a JSON object")
    check_quantities(own)
    standard = {
        f"{reduce}_{s['name']}": {"expression": s["name"], "reduce": reduce}
        for s in spec["species"]
        for reduce in STANDARD
    }
    if repeated := standard.keys() & own.keys():
        raise ValueError(f"The hub already records {', '.join(sorted(repeated))}")
    if own:
        ode = discretise(Problem(spec))
        for name, measure in own.items():
            try:
                # Any step will do, as only the expression is being checked.
                step = 1.0 if ode.uses_dt else None
                ode.quantity(measure["expression"], measure["reduce"])(ode.t0, ode.y0, step)
            except (ValueError, NotImplementedError, ArithmeticError, TypeError) as exc:
                raise ValueError(f"The measure {name} doesn't work: {exc}") from exc
    return standard | own


def describe(directory: Path, definition: dict[str, Any]) -> dict[str, Any]:
    """Describe a finished sweep, but for its measures' values."""
    sweep = read_sweep(directory)
    solved = next(i for i in range(len(sweep.samples)) if i not in sweep.errors)
    return {
        "parameters": sweep.parameters,
        "samples": sweep.samples.tolist(),
        "design": sweep.design,
        "t": [float(t) for t in sweep.t[solved]],
        "quantities": definition["quantities"],
        "errors": sweep.errors,
    }


def evaluate(directory: Path, quantity: str, when: str) -> dict[str, Any]:
    """Give a measure of every run, and its sensitivity indices if the samples allow them."""
    sweep = read_sweep(directory)
    values = sweep.measure(quantity, int(when) if when.isdigit() else when)
    return {"values": _listed(values)} | _sensitivity(sweep, values)


def _sensitivity(sweep: Sweep, values: np.ndarray) -> dict[str, Any]:
    if sweep.design["type"] not in METHODS:
        return {"indices": None, "problem": None}
    if not has_salib():
        return {"indices": None, "problem": "SALib isn't installed, so there are no indices."}
    try:
        found = sensitivity_indices(sweep, values)
    except ValueError as exc:
        return {"indices": None, "problem": str(exc)}
    return {"indices": {key: _listed(v) for key, v in found.items()}, "problem": None}


def _listed(values: np.ndarray) -> list[float | None]:
    # JSON has no infinity or NaN: an undefined value is null.
    return [float(v) if np.isfinite(v) else None for v in values]

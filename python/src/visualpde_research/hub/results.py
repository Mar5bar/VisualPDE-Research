"""Reading a finished run's results for the hub's viewer."""

from __future__ import annotations

import csv
import functools
import io
import json
import threading
import zipfile
from collections.abc import Callable
from pathlib import Path
from typing import IO, Any, TypeVar, cast

import h5py
import numpy as np

from .. import spectral
from ..discretisation import SIDES, SemiDiscrete
from ..grid import AXIS_NAMES
from ..run_directory import discretise_run, read_outline

T = TypeVar("T")
# Compiling an expression adds to its discretisation, which requests share.
_compiling = threading.RLock()


def outline(path: Path) -> dict[str, Any]:
    """Everything about a result but the fields, which the viewer fetches a frame at a time."""
    if not path.exists():
        raise KeyError(path)
    t, grid, options, attributes = read_outline(path)
    with h5py.File(path, "r") as f:
        species = list(cast(h5py.Group, f["species"]))
    return {
        "t": t.tolist(),
        "axes": [axis.tolist() for axis in grid.axes],
        "species": species,
        "attributes": attributes | options,
    }


def tail(spec: dict[str, Any], path: Path) -> float:
    """Return the size of the finest modes at the end time, for the species with the most."""
    dimension = spec["domain"]["dimension"]
    tails = []
    for species in spec["species"]:
        conditions = species["boundaryConditions"]
        symmetries = [spectral.SYMMETRIES[conditions[low]["type"]] for low, _ in SIDES[:dimension]]
        tails.append(spectral.tail(stored(path, species["name"], -1), symmetries[::-1]))
    return max(tails)


def stored(path: Path, species: str, index: int) -> np.ndarray:
    """Read a species at one output time, x varying fastest."""
    if not path.exists():
        raise KeyError(path)
    with h5py.File(path, "r") as f:
        field = cast(h5py.Dataset, f[f"species/{species}"])
        if not -1 <= index < field.shape[0]:
            raise KeyError(index)
        return np.asarray(field[index])


def field(directory: Path, expression: str, index: int) -> np.ndarray:
    """Evaluate a species, or any expression of the model's, at one output time.

    It is NaN outside a mask, where a solution is stored as its boundary value.
    """
    path = directory / "result.h5"
    masked = spec_of(directory)["domain"].get("shape") == "mask"
    if not masked and expression in outline(path)["species"]:
        return stored(path, expression, index)
    ode = _discretised(directory)
    y = _unknowns(path, ode, index)
    found = outline(path)
    t, dt = found["t"][index], found["attributes"].get("dt")
    return _working(expression, lambda: ode.expression(expression)(t, y, dt))


def history(directory: Path, expression: str, reduce: str) -> dict[str, Any]:
    """Reduce an expression over the domain, such as to its mean, at every output time.

    ``scale`` is the largest size of the expression itself, reduced in the same way. A mean of
    zero is only ever zero to within rounding of this.
    """
    path = directory / "result.h5"
    ode = _discretised(directory)
    found = outline(path)
    times, dt = found["t"], found["attributes"].get("dt")

    def evaluate() -> dict[str, Any]:
        measure = ode.quantity(expression, reduce)
        size = ode.quantity(
            f"abs({expression})", reduce if reduce in ("mean", "integral") else "max"
        )
        states = ((t, _unknowns(path, ode, k)) for k, t in enumerate(times))
        values, sizes = np.transpose([(measure(t, y, dt), size(t, y, dt)) for t, y in states])
        return {
            "t": times,
            # JSON has no NaN or infinity.
            "values": [float(v) if np.isfinite(v) else None for v in values],
            "scale": float(np.max(sizes[np.isfinite(sizes)], initial=0)),
        }

    return _working(expression, evaluate)


def table(directory: Path, expression: str, index: int) -> str:
    """Write every species at one output time as CSV, with a row for each node.

    The expression has a column too, if it isn't a species.
    """
    found = outline(directory / "result.h5")
    axes = [np.asarray(a) for a in found["axes"]]
    columns = dict.fromkeys([*found["species"], expression])
    return _csv(axes, {name: field(directory, name, index) for name in columns})


def write_tables(directory: Path, expression: str, file: IO[bytes]) -> None:
    """Write a ZIP archive of the `table` at each output time.

    ``times.csv`` gives the time of each file. All are in one folder, named after the run.
    """
    found = outline(directory / "result.h5")
    digits = len(str(len(found["t"]) - 1))
    names = [f"{k:0{digits}}.csv" for k in range(len(found["t"]))]
    with zipfile.ZipFile(file, "w", zipfile.ZIP_DEFLATED, compresslevel=1) as archive:
        times = "".join(f"{n},{t:.12g}\n" for n, t in zip(names, found["t"], strict=True))
        archive.writestr(f"{directory.name}/times.csv", "file,t\n" + times)
        for k, name in enumerate(names):
            archive.writestr(f"{directory.name}/{name}", table(directory, expression, k))


def _csv(axes: list[np.ndarray], fields: dict[str, np.ndarray]) -> str:
    # The last axis varies fastest in the fields, and the first in the columns.
    coordinates = np.meshgrid(*axes[::-1], indexing="ij")[::-1]
    text = io.StringIO()
    csv.writer(text, lineterminator="\n").writerow([*AXIS_NAMES[: len(axes)], *fields])
    columns = [c.ravel() for c in (*coordinates, *fields.values())]
    np.savetxt(text, np.column_stack(columns), fmt="%.12g", delimiter=",")
    return text.getvalue()


def _unknowns(path: Path, ode: SemiDiscrete, index: int) -> np.ndarray:
    names = ode.problem.species_names
    return ode.unknowns({name: stored(path, name, index) for name in names})


def _discretised(directory: Path) -> SemiDiscrete:
    path = directory / "result.h5"
    if not path.exists():
        raise KeyError(path)
    ode = _discretise_once(directory, path.stat().st_mtime_ns)
    if ode.grid.shape != tuple(len(a) for a in reversed(outline(path)["axes"])):
        raise ValueError("This run's grid couldn't be rebuilt, so only its species can be shown")
    return ode


@functools.lru_cache(maxsize=4)
def _discretise_once(directory: Path, modified: int) -> SemiDiscrete:
    return discretise_run(directory)[1]


def _working(expression: str, evaluate: Callable[[], T]) -> T:
    try:
        with _compiling:
            return evaluate()
    except (ValueError, NotImplementedError, ArithmeticError, TypeError) as exc:
        raise ValueError(f"The hub can't show {expression}: {exc}") from exc


def spec_of(directory: Path) -> dict[str, Any]:
    return json.loads((directory / "spec.json").read_text(encoding="utf-8"))

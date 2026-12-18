"""Solving the problem in a run directory (docs/decisions/0005-run-directory.md)."""

from __future__ import annotations

import dataclasses
import json
import math
import os
import platform
import time
from collections.abc import Callable
from pathlib import Path
from typing import Any, cast

import h5py
import numpy as np

from .discretisation import discretise
from .grid import AXIS_NAMES, Grid
from .integration import Solution, solve
from .problem import Problem
from .spec import load_spec
from .version import __version__

RUN_OPTIONS = {
    "backend",
    "spacing",
    "gridType",
    "method",
    "tEnd",
    "outputTimes",
    "rtol",
    "atol",
    "dt",
}
NUMERICAL_ATTRIBUTES = ("method", "gridType", "spacing", "rtol", "atol", "dt")
REPORT_INTERVAL = 0.25  # seconds between progress lines


def run(directory: str | os.PathLike[str]) -> None:
    """Solve the problem in a run directory and write the results there.

    Reads ``spec.json`` and ``run.json`` (optional), and writes ``status.json``,
    ``progress.jsonl`` and, on success, ``result.h5``, as docs/decisions/0005-run-directory.md
    describes.

    Parameters
    ----------
    directory : str or PathLike
        The run directory.

    Raises
    ------
    Exception
        Whatever made the run fail, after recording it in ``status.json``.
    """
    directory = Path(directory)
    for stale in ("progress.jsonl", "result.h5"):
        (directory / stale).unlink(missing_ok=True)
    _write_json(directory / "status.json", {"state": "running"})
    try:
        _solve(directory)
    except BaseException as exc:
        # Record the failure, including an interrupt, for whoever started the run; then let
        # it propagate.
        _write_json(
            directory / "status.json", {"state": "failed", "error": f"{type(exc).__name__}: {exc}"}
        )
        raise
    _write_json(directory / "status.json", {"state": "done"})


def read_result(path: str | os.PathLike[str]) -> tuple[Solution, dict[str, Any]]:
    """Read a ``result.h5`` written by any backend.

    Parameters
    ----------
    path : str or PathLike
        The results file.

    Returns
    -------
    Solution
        The solution, with ``options`` holding the numerical choices that were used.
    dict
        The other attributes: ``specVersion``, ``backend``, ``backendVersion`` and
        ``wallTime``.
    """
    t, grid, options, attributes = read_outline(path)
    with h5py.File(path, "r") as f:
        species = cast(h5py.Group, f["species"])
        fields = {name: np.asarray(data) for name, data in species.items()}
    return Solution(t, grid, fields, options), attributes


def read_outline(
    path: str | os.PathLike[str],
) -> tuple[np.ndarray, Grid, dict[str, Any], dict[str, Any]]:
    """Read everything in a ``result.h5`` but the fields: times, grid, options and attributes."""
    with h5py.File(path, "r") as f:
        axes = tuple(np.asarray(f[a]) for a in AXIS_NAMES if a in f)
        attributes = {k: _plain(v) for k, v in f.attrs.items()}
        t = np.asarray(f["t"])
    options = {k: attributes.pop(k) for k in NUMERICAL_ATTRIBUTES if k in attributes}
    if "spacing" in options:
        options["spacing"] = tuple(float(h) for h in np.atleast_1d(options["spacing"]))
    return t, Grid(axes), options, attributes


def _solve(directory: Path) -> None:
    start = time.monotonic()
    spec = load_spec(directory / "spec.json")
    options = _read_options(directory / "run.json")
    ode = discretise(
        Problem(spec), spacing=options.get("spacing"), grid_type=options.get("gridType", "vertex")
    )
    # The log (log.txt in the hub) says what is being solved, and then how it went.
    nodes = " x ".join(str(len(axis)) for axis in ode.grid.axes)
    title = spec.get("title", "the untitled model")
    print(
        f"Solving {title} on a grid of {nodes} nodes, with the Python backend "
        f"{_backend_version()}.",
        flush=True,
    )
    t_end = options.get("tEnd")
    progress = _Progress(
        directory / "progress.jsonl", ode.t0, ode.t_end if t_end is None else t_end, start
    )
    ode = dataclasses.replace(ode, rhs=progress.watch(ode.rhs))
    sol = solve(
        ode,
        method=options.get("method"),
        t_end=t_end,
        output_times=options.get("outputTimes"),
        rtol=options.get("rtol"),
        atol=options.get("atol"),
        dt=options.get("dt"),
    )
    progress.report(float(sol.t[-1]), force=True)
    wall_time = time.monotonic() - start
    print(
        f"Solved from t = {sol.t[0]:g} to {sol.t[-1]:g} in {wall_time:.1f} s, with "
        f"{_describe(sol.options)}.",
        flush=True,
    )
    _write_result(directory / "result.h5", sol, spec["specVersion"], wall_time)


def _read_options(path: Path) -> dict[str, Any]:
    if not path.exists():
        return {}
    # null, or an empty list, means absent: MATLAB's jsondecode cannot tell them apart.
    options = {
        k: v for k, v in json.loads(path.read_text(encoding="utf-8")).items() if v not in (None, [])
    }
    unknown = set(options) - RUN_OPTIONS
    if unknown:
        raise ValueError(
            f"Unknown run.json options {sorted(unknown)}; expected {sorted(RUN_OPTIONS)}"
        )
    return options


class _Progress:
    """Appends the furthest time reached to progress.jsonl, at most every REPORT_INTERVAL."""

    def __init__(self, path: Path, t0: float, t_end: float | None, start: float) -> None:
        self.path, self.t0, self.t_end, self.start = path, t0, t_end, start
        self.furthest = t0
        self.last = -math.inf

    def watch(
        self, rhs: Callable[[float, np.ndarray], np.ndarray]
    ) -> Callable[[float, np.ndarray], np.ndarray]:
        def watched(t: float, y: np.ndarray) -> np.ndarray:
            self.report(t)
            return rhs(t, y)

        return watched

    def report(self, t: float, force: bool = False) -> None:
        self.furthest = max(self.furthest, t)
        now = time.monotonic()
        if not force and now - self.last < REPORT_INTERVAL:
            return
        self.last = now
        fraction = None
        if self.t_end is not None and self.t_end > self.t0:
            fraction = min(1.0, (self.furthest - self.t0) / (self.t_end - self.t0))
        line = {"t": self.furthest, "fraction": fraction, "wallTime": now - self.start}
        with self.path.open("a") as f:
            f.write(json.dumps(line) + "\n")


def _write_result(path: Path, sol: Solution, spec_version: str, wall_time: float) -> None:
    # Write beside the target and rename, so that readers never see a partial file.
    partial = path.with_suffix(".h5.part")
    with h5py.File(partial, "w") as f:
        f["t"] = sol.t
        for name, axis in zip(AXIS_NAMES, sol.grid.axes, strict=False):
            f[name] = axis
        for name, field in sol.fields.items():
            f[f"species/{name}"] = field
        f.attrs["specVersion"] = spec_version
        f.attrs["backend"] = "python"
        f.attrs["backendVersion"] = _backend_version()
        f.attrs["wallTime"] = wall_time
        for key, value in sol.options.items():
            f.attrs[key] = value
    partial.replace(path)


def _backend_version() -> str:
    return f"{__version__} (Python {platform.python_version()})"


def _describe(options: dict[str, Any]) -> str:
    """Describe the numerical choices used, such as "method BDF, spacing 0.5 x 0.5"."""

    def shown(value: Any) -> str:
        return (
            value if isinstance(value, str) else " x ".join(f"{v:g}" for v in np.atleast_1d(value))
        )

    return ", ".join(f"{key} {shown(value)}" for key, value in options.items())


def _write_json(path: Path, content: dict[str, Any]) -> None:
    partial = path.with_suffix(".json.part")
    partial.write_text(json.dumps(content))
    partial.replace(path)


def _plain(value: Any) -> Any:
    """Convert an HDF5 attribute to a Python value."""
    if isinstance(value, bytes | np.bytes_):
        return value.decode()
    if isinstance(value, np.ndarray) and value.size == 1:
        # MATLAB writes scalars as arrays of one element.
        return _plain(value.reshape(()).item())
    if isinstance(value, np.generic):
        return value.item()
    return value

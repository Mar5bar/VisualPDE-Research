"""The runs in a workspace, and the processes that solve them.

Each is a run directory (ADR 0005) or a parameter sweep (ADR 0012).
"""

from __future__ import annotations

import json
import os
import re
import shutil
import signal
import subprocess
import sys
import threading
import time
from collections.abc import Callable
from pathlib import Path
from typing import Any, cast

import h5py
import numpy as np

from ..convergence import base_spacing, compare_solutions
from ..grid import Grid
from ..integration import Solution
from ..problem import Problem
from ..run_directory import read_outline
from ..spec import validate_spec
from ..sweeps import write_sweep
from .backends import command, environment
from .editor import used_features

CANCEL_GRACE = 10  # seconds a backend has to stop before it is killed
# A convergence check's runs have spacing h / 2**level for levels from -MAX_COARSER to
# MAX_FINER, the run itself being level 0 (ADR 0009).
MAX_COARSER = 2
MAX_FINER = 3
# A check of the error in time (ADR 0015) divides the tolerances by this, while they stay well
# above rounding error, or halves the time step of a method of known order.
TIGHTER = 100
SMALLEST_RTOL = 1e-13
ORDERS = {
    "forwardEuler": 1,
    "adamsBashforth2": 2,
    "midpoint": 2,
    "rungeKutta4": 4,
    "symplectic": 4,
}


class Runs:
    """The run directories in a workspace, and the backend processes started for them."""

    def __init__(self, workspace: Path) -> None:
        self.workspace = workspace
        self.processes: dict[str, subprocess.Popen[bytes]] = {}
        self.lock = threading.Lock()
        self.refinable: dict[str, tuple[float, int]] = {}  # see refinement()
        # Each run's title, and what its sweep varies. Neither changes, and both files can be large.
        self.described: dict[str, dict[str, Any]] = {}

    def create(self, spec: dict[str, Any], options: dict[str, Any]) -> str:
        """Write a new run directory and return its name."""
        validate_spec(spec)
        directory = self._new_directory(spec)
        directory.mkdir(parents=True)
        # spec.json marks a run directory, so it is written last.
        (directory / "run.json").write_text(json.dumps(options, indent=2), encoding="utf-8")
        (directory / "spec.json").write_text(json.dumps(spec, indent=2), encoding="utf-8")
        return directory.name

    def create_sweep(
        self,
        spec: dict[str, Any],
        options: dict[str, Any],
        samples: dict[str, Any],
        quantities: dict[str, dict[str, str]],
    ) -> str:
        """Write a new sweep's directory and return its name."""
        directory = self._new_directory(spec)
        write_sweep(directory, spec, samples, quantities, options)
        return directory.name

    def _new_directory(self, spec: dict[str, Any]) -> Path:
        slug = re.sub(r"[^A-Za-z0-9]+", "-", spec.get("title", "run")).strip("-")[:40] or "run"
        stamp = time.strftime("%Y-%m-%d_%H%M%S")
        name = f"{stamp}_{slug}"
        suffix = 1
        while (self.workspace / name).exists():
            suffix += 1
            name = f"{stamp}_{slug}-{suffix}"
        return self.workspace / name

    def resume(self, name: str, executable: str) -> None:
        """Solve the samples that a sweep hasn't solved."""
        with self.lock:
            summary = self.summary(name)
            if not summary["sweep"] or summary["state"] in ("starting", "running"):
                raise ValueError("Only a sweep that has stopped can be resumed")
            self.start(name, executable)

    def start(self, name: str, executable: str) -> None:
        directory = self.directory(name)
        backend = self.options(name)["backend"]
        # A resumed sweep's last state would otherwise show until the backend starts.
        for stale in ("status.json", "progress.jsonl"):
            (directory / stale).unlink(missing_ok=True)
        with (directory / "log.txt").open("wb") as log:
            # A process group of its own, so that cancelling stops MATLAB's child processes too.
            self.processes[name] = subprocess.Popen(
                command(backend, executable, directory),
                env=environment(),
                stdout=log,
                stderr=subprocess.STDOUT,
                stdin=subprocess.DEVNULL,
                start_new_session=True,  # POSIX
                creationflags=getattr(subprocess, "CREATE_NEW_PROCESS_GROUP", 0),  # Windows
            )

    def refinement(self, name: str) -> tuple[float, int]:
        """Give the spacing a finished run's check halves and doubles, and how often it may double.

        On the vertex grid a coarser grid must have half the steps along every side, so that
        the grids nest, and at least four. On the web grid it must have at least four cells.
        """
        if name not in self.refinable:
            self._finished(name)
            directory = self.directory(name)
            spec = json.loads((directory / "spec.json").read_text(encoding="utf-8"))
            options = self.options(name)
            grid_type = options.get("gridType", "vertex")
            _, grid, _, _ = read_outline(directory / "result.h5")
            spacing = base_spacing(spec, grid, grid_type, options.get("spacing"))
            # The grid's own bounds, as the spec's may be expressions.
            bounds = [(float(a[0]), float(a[-1])) for a in grid.axes]
            steps = [len(axis) - 1 for axis in grid.axes]
            coarsest = 0
            for level in range(1, MAX_COARSER + 1):
                if grid_type == "web":
                    # floor(L / 2h) = floor(floor(L / h) / 2), and the web grid has a node per cell.
                    coarse = [len(a) // 2**level for a in grid.axes]
                    nested = True
                else:
                    h = spacing * 2**level
                    coarse = [len(a) - 1 for a in Grid.from_bounds(bounds, h).axes]
                    nested = [n * 2**level for n in coarse] == steps
                if not nested or min(coarse) < 4:
                    break
                coarsest = level
            self.refinable[name] = (spacing, coarsest)
        return self.refinable[name]

    def _finished(self, name: str) -> None:
        summary = self.summary(name)
        if summary["sweep"]:
            raise ValueError("Check a single run, rather than a sweep")
        if summary["state"] != "done":
            raise ValueError("Only a finished run can be checked")

    def check_convergence(
        self, name: str, coarser: int, finer: int, executable: Callable[[], str]
    ) -> None:
        """Start the runs that check a finished run's convergence, or restart any that stopped.

        The check compares the run with ``coarser`` runs at twice, four times... its spacing
        and ``finer`` at half, a quarter... of it. Runs it already has are kept.
        ``executable`` gives the backend's executable, and is called only if a run starts.
        """
        # One request at a time, so that two tabs pressing the button start one check.
        with self.lock:
            directory = self.directory(name)
            spacing, coarsest = self.refinement(name)
            if not 0 <= coarser <= coarsest:
                raise ValueError(f"This run's grid can be coarsened at most {coarsest} times")
            if not 0 <= finer <= MAX_FINER:
                raise ValueError(f"A check can refine the grid at most {MAX_FINER} times")
            if coarser + finer < 2:
                raise ValueError("A check needs at least three spacings to estimate an order")
            if reason := self.uncheckable(name):
                raise ValueError(reason)
            spec = json.loads((directory / "spec.json").read_text(encoding="utf-8"))
            options = self.options(name)
            _, _, used, _ = read_outline(directory / "result.h5")
            path = directory / "convergence.json"
            levels = _levels(json.loads(path.read_text(encoding="utf-8"))) if path.exists() else {}
            levels[0] = name
            restart = ("new", "failed", "cancelled")
            fresh = []
            for level in range(-coarser, finer + 1):
                kept = level in levels and self.exists(levels[level])
                if kept and self.summary(levels[level])["state"] not in restart:
                    continue
                refined = options | {"spacing": spacing / 2**level}
                if "dt" in used:
                    # Finer grids need a smaller step to stay stable. Coarser ones keep the run's,
                    # as a larger one could break a stability limit set by the reactions.
                    refined["dt"] = used["dt"] / 4 ** max(level, 0)
                levels[level] = self.create(spec, refined)
                fresh.append(levels[level])
            # Written before any run starts, so that a failed start can be retried.
            check = {"levels": {str(k): v for k, v in sorted(levels.items())}}
            _write_json(path, check | {"range": [-coarser, finer]})
            if fresh:
                path_to_backend = executable()
                for run_name in fresh:
                    self.start(run_name, path_to_backend)

    def uncheckable(self, name: str) -> str | None:
        """Say why a run's convergence can't be checked, if it can't."""
        spec = json.loads((self.directory(name) / "spec.json").read_text(encoding="utf-8"))
        if "whiteNoise" in used_features(spec):
            return (
                "This model has white noise, which is drawn afresh on every grid and at every "
                "step, so solutions with different ones can't be compared."
            )
        return None

    def convergence(self, name: str) -> dict[str, Any]:
        """Describe a run's convergence check: its levels, then their comparison when done."""
        directory = self.directory(name)
        if reason := self.uncheckable(name):
            return {"refused": reason, "levels": [], "comparison": None}
        spacing, coarsest = self.refinement(name)
        described: dict[str, Any] = {"spacing": spacing, "coarsest": coarsest, "finest": MAX_FINER}
        path = directory / "convergence.json"
        if not path.exists():
            return described | {"levels": [], "comparison": None}
        check = json.loads(path.read_text(encoding="utf-8"))
        levels = _levels(check)
        lo, hi = check.get("range", [min(levels), max(levels)])
        # A deleted run reads as stopped, so that checking again makes it afresh.
        missing = {"name": None, "state": "deleted"}
        shown = [
            {
                "level": k,
                "spacing": spacing / 2**k,
                "run": self.summary(levels[k]) if self.exists(levels.get(k)) else missing,
            }
            for k in range(lo, hi + 1)
        ]
        described |= {"levels": shown, "comparison": None}
        if any(level["run"]["state"] != "done" for level in shown):
            return described
        names = [levels[k] for k in range(lo, hi + 1)]
        if check.get("comparison", {}).get("runs") != names:
            finals = [_final(self.directory(n)) for n in names]
            spec = json.loads((directory / "spec.json").read_text(encoding="utf-8"))
            result = compare_solutions(Problem(spec), finals)
            comparison = {
                "runs": names,
                "spacings": result.spacings.tolist(),
                "nodes": [int(np.prod(s.grid.shape)) for s in finals],
                "differences": _listed(result.differences),
                "orders": _listed(result.orders),
                "rmsDifferences": _listed(result.rms_differences),
                "rmsOrders": _listed(result.rms_orders),
                # The size of each species, against which to read its differences.
                "scales": {
                    k: _finite(np.nanmax(np.abs(v[-1]))) for k, v in finals[-1].fields.items()
                },
            }
            # Kept only if the check didn't change, or its folder go, while comparing.
            with self.lock:
                if (
                    path.exists()
                    and _levels(json.loads(path.read_text(encoding="utf-8"))) == levels
                ):
                    _write_json(path, check | {"comparison": comparison})
            return described | {"comparison": comparison}
        return described | {"comparison": check["comparison"]}

    def check_time(self, name: str, executable: Callable[[], str]) -> None:
        """Start the run that checks a finished run's error in time, unless it has one."""
        backend = executable()
        with self.lock:
            described = self.time_check(name)
            if reason := described.get("refused"):
                raise ValueError(reason)
            run = described["run"]
            if run is not None and run["state"] not in ("new", "failed", "cancelled"):
                return
            directory = self.directory(name)
            spec = json.loads((directory / "spec.json").read_text(encoding="utf-8"))
            finer = self.create(spec, self.options(name) | described["finer"])
            _write_json(directory / "time-check.json", {"run": finer})
            self.start(finer, backend)
            if run is not None:  # the one that didn't finish
                self._forget(run["name"])

    def time_check(self, name: str) -> dict[str, Any]:
        """Describe the check of a run's error in time: its run, then the errors when done.

        The errors are at the end time. For a fixed-step method they allow for the error that
        remains with smaller steps, which is known from the method's order.
        """
        self._finished(name)
        if reason := self.uncheckable(name):
            return {"refused": reason}
        directory = self.directory(name)
        times, _, used, _ = read_outline(directory / "result.h5")
        spec = json.loads((directory / "spec.json").read_text(encoding="utf-8"))
        # Steps are shortened to land on the output times, so none is longer than these gaps.
        gaps = np.diff(times, prepend=spec.get("time", {}).get("start", 0))
        if gaps.max() == 0:
            return {"refused": "This run has no output after its start, so nothing to check."}
        if "dt" in used:
            finer = {"dt": min(used["dt"], float(gaps.max())) / 2}
        elif used["rtol"] < TIGHTER * SMALLEST_RTOL:
            return {"refused": "This run's tolerances are too close to rounding error to tighten."}
        else:
            finer = {key: used[key] / TIGHTER for key in ("rtol", "atol")}
        run = (_read_json(directory / "time-check.json") or {}).get("run")
        described: dict[str, Any] = {"finer": finer, "run": None, "comparison": None}
        if run is None or not self.exists(run):
            return described
        described["run"] = self.summary(run)
        if described["run"]["state"] != "done":
            return described
        ours, theirs = _final(directory), _final(self.directory(run))
        found = compare_solutions(Problem(spec), [ours, theirs])
        remaining = 1.0
        if "dt" in used:
            fine, coarse = (
                _step_errors(gaps, dt, used["method"]) for dt in (finer["dt"], used["dt"])
            )
            remaining = 1 / (1 - fine / coarse)
        described["comparison"] = {
            "errors": {k: _finite(remaining * d[0]) for k, d in found.differences.items()},
            "rmsErrors": {k: _finite(remaining * d[0]) for k, d in found.rms_differences.items()},
            "scales": {k: _finite(np.nanmax(np.abs(v[-1]))) for k, v in theirs.fields.items()},
            # The largest values during the run, as a species may have decayed by its end.
            "peaks": {k: _finite(_peak(directory, k)) for k in theirs.fields},
        }
        return described

    def checks(self) -> dict[str, dict[str, Any]]:
        """Map each run made to check another to that run, and its level in a grid check.

        The run of a check in time has no level.
        """
        found = {}
        for name in self.names():
            path = self.workspace / name / "convergence.json"
            if path.exists():
                for level, run in _levels(json.loads(path.read_text(encoding="utf-8"))).items():
                    if run != name:
                        found[run] = {"checkOf": name, "level": level}
            if finer := _read_json(self.workspace / name / "time-check.json"):
                found[finer["run"]] = {"checkOf": name, "level": None}
        return found

    def cancel(self, name: str) -> None:
        process = self.processes.get(name)
        if process is None or process.poll() is not None:
            return
        if sys.platform == "win32":
            subprocess.run(["taskkill", "/T", "/F", "/PID", str(process.pid)], check=False)
            process.wait()
            return
        try:
            os.killpg(process.pid, signal.SIGTERM)
            try:
                process.wait(timeout=CANCEL_GRACE)
            except subprocess.TimeoutExpired:
                os.killpg(process.pid, signal.SIGKILL)
                process.wait()
        except (ProcessLookupError, PermissionError):
            # It ended just before the signal; macOS reports EPERM for an exited group.
            process.wait()

    def delete(self, name: str) -> list[str]:
        """Delete a run's folder, and those of its checks' runs; list them."""
        with self.lock:
            path = self.directory(name) / "convergence.json"
            check = _levels(json.loads(path.read_text(encoding="utf-8"))) if path.exists() else {}
            finer = _read_json(self.directory(name) / "time-check.json") or {}
            made = [*check.values(), finer.get("run")]
            names = [name, *(n for n in made if n != name and self.exists(n))]
            if any(self.summary(n)["state"] in ("starting", "running") for n in names):
                raise ValueError("Stop the run, and its checks, before deleting it")
            for n in names:
                self._forget(n)
            return names

    def _forget(self, name: str) -> None:
        shutil.rmtree(self.directory(name))
        for known in (self.processes, self.refinable, self.described):
            known.pop(name, None)

    def exists(self, name: str | None) -> bool:
        try:
            return name is not None and self.directory(name).is_dir()
        except KeyError:
            return False

    def names(self) -> list[str]:
        """List the runs in the workspace, newest first."""
        if not self.workspace.is_dir():
            return []
        found = [d.name for d in self.workspace.iterdir() if (d / "spec.json").is_file()]
        return sorted(found, reverse=True)

    def directory(self, name: str) -> Path:
        directory = (self.workspace / name).resolve()
        if directory.parent != self.workspace.resolve() or not (directory / "spec.json").is_file():
            raise KeyError(name)
        return directory

    def options(self, name: str) -> dict[str, Any]:
        return _read_json(self.directory(name) / "run.json") or {}  # optional (ADR 0005)

    def summary(self, name: str) -> dict[str, Any]:
        """Describe the run: its title, backend, state and latest progress."""
        directory = self.directory(name)
        if name not in self.described:
            spec = json.loads((directory / "spec.json").read_text(encoding="utf-8"))
            sweep = _read_json(directory / "sweep.json")
            self.described[name] = {
                "title": spec.get("title", name),
                "sweep": sweep
                and {"parameters": sweep["parameters"], "design": sweep["design"]["type"]},
            }
        status = _read_json(directory / "status.json") or {}
        return {
            "name": name,
            **self.described[name],
            "backend": self.options(name).get("backend"),
            "state": self.state(name, status.get("state")),
            "error": status.get("error"),
            "failed": status.get("failed", 0),  # samples of a sweep
            "progress": last_progress(directory),
        }

    def state(self, name: str, recorded: str | None) -> str:
        """Correct the recorded state for a process that ended without recording one."""
        process = self.processes.get(name)
        alive = process is not None and process.poll() is None
        if alive:
            return recorded or "starting"
        if recorded == "running":
            return "cancelled"  # the backend was stopped before it could say (ADR 0005)
        return recorded or ("failed" if process is not None else "new")


def _levels(check: dict[str, Any]) -> dict[int, str]:
    """Read the runs in a check by level, from either form of convergence.json."""
    if "levels" in check:
        return {int(k): v for k, v in check["levels"].items()}
    return dict(enumerate(check["runs"]))  # the run, then half and a quarter of its spacing


def _step_errors(gaps: np.ndarray, dt: float, method: str) -> float:
    """Return the size of a fixed-step method's error, from the steps it takes over each gap."""
    order = ORDERS[method]
    if method == "symplectic":  # which divides each gap equally
        steps = np.maximum(np.ceil(gaps / dt - 1e-9), 1)
        return float(np.sum(steps * (gaps / steps) ** (order + 1)))
    whole = np.floor(gaps / dt + 1e-9)
    last = np.maximum(gaps - whole * dt, 0)
    return float(np.sum(whole * dt ** (order + 1) + last ** (order + 1)))


def _peak(directory: Path, species: str) -> float:
    with h5py.File(directory / "result.h5", "r") as f:
        field = cast(h5py.Dataset, f[f"species/{species}"])
        return max(float(np.nanmax(np.abs(field[k]))) for k in range(field.shape[0]))


def _finite(x: float) -> float | None:
    # JSON has no infinity or NaN: an undefined value is null.
    return float(x) if np.isfinite(x) else None


def _listed(values: dict[str, np.ndarray]) -> dict[str, list[float | None]]:
    return {k: [_finite(x) for x in v] for k, v in values.items()}


def _write_json(path: Path, data: dict[str, Any]) -> None:
    # Replaced whole, so that a reader never sees half a file.
    partial = path.with_name(path.name + ".partial")
    partial.write_text(json.dumps(data), encoding="utf-8")
    os.replace(partial, path)


def last_progress(directory: Path) -> dict[str, Any] | None:
    path = directory / "progress.jsonl"
    if not path.exists():
        return None
    # A line without its newline may still be being written.
    lines = path.read_text(encoding="utf-8").splitlines(keepends=True)
    complete = [line for line in lines if line.endswith("\n")]
    return json.loads(complete[-1]) if complete else None


def _final(directory: Path) -> Solution:
    """Read a run's solution at its last output time only, which is all a comparison needs."""
    t, grid, options, _ = read_outline(directory / "result.h5")
    with h5py.File(directory / "result.h5", "r") as f:
        species = cast(h5py.Group, f["species"])
        fields = {n: np.asarray(cast(h5py.Dataset, d)[-1:]) for n, d in species.items()}
    return Solution(t[-1:], grid, fields, options)


def _read_json(path: Path) -> dict[str, Any] | None:
    return json.loads(path.read_text(encoding="utf-8")) if path.exists() else None

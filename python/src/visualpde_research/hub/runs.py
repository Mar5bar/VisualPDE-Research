"""The runs in a workspace: run directories (ADR 0005) and the processes that solve them."""

from __future__ import annotations

import json
import os
import re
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
from ..integration import Solution
from ..run_directory import read_outline
from ..spec import validate_spec
from .backends import command, environment

CANCEL_GRACE = 10  # seconds a backend has to stop before it is killed
REFINEMENTS = (2, 4)  # a convergence check's runs divide the spacing by these (ADR 0007)


class Runs:
    """The run directories in a workspace, and the backend processes started for them."""

    def __init__(self, workspace: Path) -> None:
        self.workspace = workspace
        self.processes: dict[str, subprocess.Popen[bytes]] = {}
        self.lock = threading.Lock()

    def create(self, spec: dict[str, Any], options: dict[str, Any]) -> str:
        """Write a new run directory and return its name."""
        validate_spec(spec)
        slug = re.sub(r"[^A-Za-z0-9]+", "-", spec.get("title", "run")).strip("-")[:40] or "run"
        stamp = time.strftime("%Y-%m-%d_%H%M%S")
        name = f"{stamp}_{slug}"
        suffix = 1
        while (self.workspace / name).exists():
            suffix += 1
            name = f"{stamp}_{slug}-{suffix}"
        directory = self.workspace / name
        directory.mkdir(parents=True)
        # spec.json marks a run directory, so it is written last.
        (directory / "run.json").write_text(json.dumps(options, indent=2), encoding="utf-8")
        (directory / "spec.json").write_text(json.dumps(spec, indent=2), encoding="utf-8")
        return name

    def start(self, name: str, executable: str) -> None:
        directory = self.directory(name)
        backend = self.options(name)["backend"]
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

    def check_convergence(self, name: str, executable: Callable[[], str]) -> None:
        """Start the runs that check a finished run's convergence, or restart any that stopped.

        ``executable`` gives the backend's executable, and is called only if a run starts.
        """
        # One request at a time, so that two tabs pressing the button start one check.
        with self.lock:
            directory = self.directory(name)
            if self.summary(name)["state"] != "done":
                raise ValueError("Only a finished run's convergence can be checked")
            path = directory / "convergence.json"
            names = json.loads(path.read_text(encoding="utf-8"))["runs"] if path.exists() else []
            names += [None] * (1 + len(REFINEMENTS) - len(names))
            names[0] = name
            spec = json.loads((directory / "spec.json").read_text(encoding="utf-8"))
            options = self.options(name)
            _, grid, used, _ = read_outline(directory / "result.h5")
            spacing = base_spacing(
                spec, grid, options.get("gridType", "vertex"), options.get("spacing")
            )
            restart = ("new", "failed", "cancelled")
            fresh = []
            for i, k in enumerate(REFINEMENTS, start=1):
                if names[i] is not None and self.summary(names[i])["state"] not in restart:
                    continue
                refined = options | {"spacing": spacing / k}
                if "dt" in used:
                    refined["dt"] = used["dt"] / k**2  # keeps a fixed-step scheme stable
                names[i] = self.create(spec, refined)
                fresh.append(names[i])
            # Written before any run starts, so that a failed start can be retried.
            path.write_text(json.dumps({"runs": names}), encoding="utf-8")
            if fresh:
                path_to_backend = executable()
                for refined_name in fresh:
                    self.start(refined_name, path_to_backend)

    def convergence(self, name: str) -> dict[str, Any] | None:
        """Describe a run's convergence check, if any: its runs, then their comparison."""
        path = self.directory(name) / "convergence.json"
        if not path.exists():
            return None
        check = json.loads(path.read_text(encoding="utf-8"))
        runs = [self.summary(n) for n in check["runs"]]
        if any(run["state"] != "done" for run in runs):
            return {"runs": runs, "comparison": None}
        if "comparison" not in check:
            result = compare_solutions([_final(self.directory(n)) for n in check["runs"]])
            check["comparison"] = {
                "spacings": result.spacings.tolist(),
                "differences": {k: v.tolist() for k, v in result.differences.items()},
                # JSON has no infinity or NaN: an undefined order is null.
                "orders": {
                    k: [float(x) if np.isfinite(x) else None for x in v]
                    for k, v in result.orders.items()
                },
            }
            path.write_text(json.dumps(check), encoding="utf-8")
        return {"runs": runs, "comparison": check["comparison"]}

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
        spec = json.loads((directory / "spec.json").read_text(encoding="utf-8"))
        status = _read_json(directory / "status.json") or {}
        return {
            "name": name,
            "title": spec.get("title", name),
            "backend": self.options(name).get("backend"),
            "state": self.state(name, status.get("state")),
            "error": status.get("error"),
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

"""Solving a problem for many parameter values (docs/decisions/0012-parameter-sweeps.md)."""

from __future__ import annotations

import contextlib
import itertools
import json
import os
import queue
import subprocess
import sys
import threading
import time
from collections.abc import Generator, Iterable, Sequence
from dataclasses import dataclass
from pathlib import Path
from typing import Any, cast

import h5py
import numpy as np
from scipy.integrate import trapezoid

from .problem import Problem
from .run_directory import check_quantities, read_quantities, run, write_json
from .spec import load_spec, validate_spec

SEED = "random.seed"  # swept like a parameter
SWEEP_KEYS = {"parameters", "samples", "design", "quantities"}


@dataclass(frozen=True)
class Sweep:
    """The results of a parameter sweep.

    Attributes
    ----------
    parameters : list of str
        The names of the parameters that were varied. ``"random.seed"`` is the random seed.
    samples : numpy.ndarray
        Their values, with a row per run and a column per parameter.
    design : dict
        How the samples were chosen.
    t : numpy.ndarray
        The output times of each run, of shape ``(runs, times)``.
    quantities : dict
        Each quantity by name, of the same shape as ``t``. NaN for runs that failed.
    errors : dict
        What went wrong in each run that failed, by its row in ``samples``.
    """

    parameters: list[str]
    samples: np.ndarray
    design: dict[str, Any]
    t: np.ndarray
    quantities: dict[str, np.ndarray]
    errors: dict[int, str]

    def measure(self, quantity: str, when: str | int = "end") -> np.ndarray:
        """Reduce a quantity to one number per run.

        Parameters
        ----------
        quantity : str
            The quantity's name.
        when : {"end", "mean", "max", "min"} or int, default "end"
            Its value at the end, its average, largest or smallest value over time, or the index
            of an output time.

        Returns
        -------
        numpy.ndarray
            The number for each run, NaN for those that failed.
        """
        values = self.quantities[quantity]
        if when == "mean":
            if values.shape[1] == 1:
                return values[:, 0]
            lengths = self.t[:, -1] - self.t[:, 0]
            return trapezoid(values, self.t, axis=1) / lengths
        if when in ("max", "min"):
            return getattr(np, str(when))(values, axis=1)
        if isinstance(when, str) and when != "end":
            raise ValueError(f'when must be "end", "mean", "max", "min" or an index, not {when!r}')
        index = -1 if when == "end" else int(when)
        if not -1 <= index < values.shape[1]:
            raise ValueError(f"There are only {values.shape[1]} output times, not {index + 1}")
        return values[:, index]


def grid_samples(values: dict[str, Iterable[float]]) -> dict[str, Any]:
    """Choose every combination of some parameters' values.

    Parameters
    ----------
    values : dict
        The values of each parameter, by name.

    Returns
    -------
    dict
        The ``parameters``, ``samples`` and ``design`` for `write_sweep`. The last parameter
        varies fastest.
    """
    columns = [[float(v) for v in column] for column in values.values()]
    return {
        "parameters": list(values),
        "samples": [list(row) for row in itertools.product(*columns)],
        "design": {"type": "grid", "shape": [len(column) for column in columns]},
    }


def write_sweep(
    directory: str | os.PathLike[str],
    spec: dict[str, Any],
    samples: dict[str, Any],
    quantities: dict[str, dict[str, str]],
    options: dict[str, Any] | None = None,
) -> None:
    """Write the files that define a sweep, for `run_sweep` or MATLAB to solve.

    Parameters
    ----------
    directory : str or PathLike
        The sweep's directory, which is made if need be.
    spec : dict
        The problem.
    samples : dict
        The output of `grid_samples` or `sensitivity_samples`.
    quantities : dict
        What to compute from each solution: ``{name: {"expression": ..., "reduce": ...}}``,
        where ``reduce`` is ``"mean"``, ``"integral"``, ``"max"``, ``"min"`` or ``"std"`` (the
        standard deviation) over the domain.
    options : dict, optional
        The numerical choices for every run, as in ``run.json``
        (docs/decisions/0005-run-directory.md).

    Raises
    ------
    ValueError
        If the samples or quantities don't suit the problem.
    """
    validate_spec(spec)
    definition = samples | {"quantities": quantities}
    _check(definition, spec)
    directory = Path(directory)
    directory.mkdir(parents=True, exist_ok=True)
    write_json(directory / "sweep.json", definition)
    write_json(directory / "run.json", options or {})
    write_json(directory / "spec.json", spec)


def run_sweep(directory: str | os.PathLike[str], workers: int | None = None) -> None:
    """Solve every run of a sweep, skipping those already done, and collect their quantities.

    Reads ``spec.json``, ``run.json`` and ``sweep.json``, and writes a run directory per sample
    in ``runs``, ``status.json``, ``progress.jsonl`` and ``quantities.h5``, as
    docs/decisions/0012-parameter-sweeps.md describes. A run that fails doesn't stop the others.

    Parameters
    ----------
    directory : str or PathLike
        The sweep's directory.
    workers : int, optional
        How many runs to solve at once. Defaults to one fewer than the computer's processors.

    Raises
    ------
    ValueError
        If the sweep isn't valid.
    RuntimeError
        If every run failed.
    """
    directory = Path(directory)
    for stale in ("progress.jsonl", "quantities.h5"):
        (directory / stale).unlink(missing_ok=True)
    write_json(directory / "status.json", {"state": "running"})
    try:
        failed = _solve_all(directory, workers or max(1, (os.cpu_count() or 2) - 1))
    except BaseException as exc:
        # As in run(): record the failure, or the interrupt, and let it propagate.
        write_json(
            directory / "status.json", {"state": "failed", "error": f"{type(exc).__name__}: {exc}"}
        )
        raise
    write_json(directory / "status.json", {"state": "done", "failed": failed})


def read_sweep(directory: str | os.PathLike[str]) -> Sweep:
    """Read the results of a sweep solved by any backend.

    Parameters
    ----------
    directory : str or PathLike
        The sweep's directory.

    Returns
    -------
    Sweep
        The results.
    """
    directory = Path(directory)
    definition = json.loads((directory / "sweep.json").read_text(encoding="utf-8"))
    with h5py.File(directory / "quantities.h5", "r") as f:
        t = np.asarray(f["t"])
        quantities = {
            name: np.asarray(data) for name, data in cast(h5py.Group, f["quantities"]).items()
        }
    errors = {}
    for i in range(len(definition["samples"])):
        status = _status(run_folder(directory, i))
        if status.get("state") != "done":
            errors[i] = status.get("error", "The run didn't finish")
    return Sweep(
        definition["parameters"],
        np.array(definition["samples"], dtype=float),
        definition["design"],
        t,
        quantities,
        errors,
    )


def run_folder(directory: Path, index: int) -> Path:
    """Return the directory of the run for a row of the samples."""
    return directory / "runs" / f"{index + 1:04d}"


def _check(definition: dict[str, Any], spec: dict[str, Any]) -> None:
    if set(definition) != SWEEP_KEYS:
        raise ValueError(f"A sweep has {sorted(SWEEP_KEYS)}, not {sorted(definition)}")
    parameters, samples = definition["parameters"], definition["samples"]
    known = [*spec.get("parameters", {}), SEED]
    if unknown := [name for name in parameters if name not in known]:
        raise ValueError(f"The model has no parameters {unknown}, only {known}")
    if not parameters or len(set(parameters)) < len(parameters):
        raise ValueError(f"A sweep needs one or more different parameters, not {parameters}")
    if not samples or any(len(row) != len(parameters) for row in samples):
        raise ValueError(f"Each sample needs a value for each of {parameters}")
    if not np.isfinite(np.array(samples, dtype=float)).all():
        raise ValueError("Every sample must be a finite number")
    if SEED in parameters:
        seeds = [row[parameters.index(SEED)] for row in samples]
        if any(seed != int(seed) or seed < 1 for seed in seeds):
            raise ValueError("Random seeds must be positive whole numbers")
    if not definition["quantities"]:
        raise ValueError("A sweep needs a quantity to compute from each solution")
    check_quantities(definition["quantities"])


def _solve_all(directory: Path, workers: int) -> int:
    """Solve the runs that aren't done, and return how many failed."""
    start = time.monotonic()
    spec = load_spec(directory / "spec.json")
    Problem(spec)
    definition = json.loads((directory / "sweep.json").read_text(encoding="utf-8"))
    _check(definition, spec)
    total = len(definition["samples"])
    waiting = _prepare(directory, definition)
    done = total - len(waiting)
    print(f"Solving {spec.get('title', 'the untitled model')} for {total} samples.", flush=True)
    if done:
        print(f"{done} of them were already done.", flush=True)

    def report(done: int) -> None:
        line = {"done": done, "total": total, "fraction": done / total}
        line["wallTime"] = time.monotonic() - start
        with (directory / "progress.jsonl").open("a") as f:
            f.write(json.dumps(line) + "\n")

    report(done)
    for folder, error in _solved(waiting, min(workers, len(waiting))):
        done += 1
        report(done)
        if error:
            print(f"Run {folder.name} failed: {error}", flush=True)
    failed = _collect(directory, definition)
    print(
        f"Solved {total - failed} of {total} samples in {time.monotonic() - start:.1f} s.",
        flush=True,
    )
    return failed


def _prepare(directory: Path, definition: dict[str, Any]) -> list[Path]:
    """Write each sample's run directory, and return those that aren't already done."""
    # The spec is copied as it is, and the values given as options, because MATLAB can't
    # rewrite a spec without changing its shape.
    spec = (directory / "spec.json").read_bytes()
    path = directory / "run.json"
    options = json.loads(path.read_text(encoding="utf-8")) if path.exists() else {}
    options |= {"quantities": definition["quantities"], "fields": "final"}
    waiting = []
    for i, row in enumerate(definition["samples"]):
        folder = run_folder(directory, i)
        values = dict(zip(definition["parameters"], row, strict=True))
        seed = values.pop(SEED, None)
        chosen = options | {"parameters": options.get("parameters", {}) | values}
        if seed is not None:
            chosen["seed"] = int(seed)
        if _status(folder).get("state") == "done" and (
            (folder / "spec.json").read_bytes() == spec
            and json.loads((folder / "run.json").read_text(encoding="utf-8")) == chosen
        ):
            continue
        folder.mkdir(parents=True, exist_ok=True)
        (folder / "status.json").unlink(missing_ok=True)
        (folder / "spec.json").write_bytes(spec)
        write_json(folder / "run.json", chosen)
        waiting.append(folder)
    return waiting


def _solved(
    folders: Sequence[Path], workers: int
) -> Generator[tuple[Path, str | None], None, None]:
    """Solve run directories, yielding each with its error, if any, as it finishes."""
    if workers <= 1:
        yield from ((folder, _solve_one(folder)) for folder in folders)
        return
    waiting: queue.SimpleQueue[Path] = queue.SimpleQueue()
    finished: queue.SimpleQueue[tuple[Path, str | None] | OSError] = queue.SimpleQueue()
    for folder in folders:
        waiting.put(folder)
    processes = [_start_worker() for _ in range(workers)]
    stopping = threading.Event()
    feeders = [
        threading.Thread(target=_feed, args=(processes, k, waiting, finished, stopping))
        for k in range(workers)
    ]
    for feeder in feeders:
        feeder.start()
    try:
        for _ in folders:
            result = finished.get()
            if isinstance(result, OSError):
                raise result
            yield result
    finally:
        # Killing a worker frees its feeder. One may just have started another, so look again.
        stopping.set()
        while any(feeder.is_alive() for feeder in feeders):
            for process in processes:
                process.kill()
            feeders[0].join(0.1)
            feeders = [feeder for feeder in feeders if feeder.is_alive()] or feeders[:1]
        for process in processes:
            process.kill()
            process.communicate()


def _start_worker() -> subprocess.Popen[str]:
    """Start a process that solves the run directories named on its standard input."""
    # Not multiprocessing, which runs the caller's own script again in every process.
    code = str(Path(__file__).resolve().parents[1])
    paths = [code, os.environ.get("PYTHONPATH", "")]
    return subprocess.Popen(
        [sys.executable, "-c", "from visualpde_research.sweeps import _work; _work()"],
        env=os.environ | {"PYTHONPATH": os.pathsep.join(p for p in paths if p)},
        stdin=subprocess.PIPE,
        stdout=subprocess.PIPE,
        text=True,
    )


def _work() -> None:
    # Replies have a stream of their own, as a library might print to standard output.
    with os.fdopen(os.dup(1), "w", encoding="utf-8") as replies:
        os.dup2(2, 1)
        for line in sys.stdin:
            print(json.dumps(_solve_one(Path(json.loads(line)))), file=replies, flush=True)


def _feed(
    processes: list[subprocess.Popen[str]],
    k: int,
    waiting: queue.SimpleQueue[Path],
    finished: queue.SimpleQueue[tuple[Path, str | None] | OSError],
    stopping: threading.Event,
) -> None:
    """Give one worker a run directory at a time until none are left."""
    while not stopping.is_set():
        try:
            folder = waiting.get_nowait()
        except queue.Empty:
            return
        process = processes[k]
        assert process.stdin is not None and process.stdout is not None
        try:
            process.stdin.write(json.dumps(str(folder)) + "\n")
            process.stdin.flush()
            answer = process.stdout.readline()
        except OSError:
            answer = ""
        if answer:
            finished.put((folder, json.loads(answer)))
            continue
        if stopping.is_set():
            return
        # The process died, perhaps for want of memory. The others can go on.
        error = f"The process solving it stopped, with status {process.wait()}"
        try:
            write_json(folder / "status.json", {"state": "failed", "error": error})
            with contextlib.suppress(OSError):
                process.stdin.close()
            processes[k] = _start_worker()
        except OSError as exc:
            finished.put(exc)  # for the main thread to raise
            return
        finished.put((folder, error))


def _solve_one(folder: Path) -> str | None:
    """Solve one run directory, returning what went wrong, if anything."""
    with (folder / "log.txt").open("w", encoding="utf-8") as log, contextlib.redirect_stdout(log):
        try:
            run(folder)
        except Exception as exc:  # any failure is this sample's alone, and run() records it
            return f"{type(exc).__name__}: {exc}"
    return None


def _collect(directory: Path, definition: dict[str, Any]) -> int:
    """Gather every run's quantities into quantities.h5, and return how many failed."""
    total = len(definition["samples"])
    results = {}
    for i in range(total):
        folder = run_folder(directory, i)
        if _status(folder).get("state") == "done":
            results[i] = read_quantities(folder / "result.h5")
    if not results:
        error = _status(run_folder(directory, 0)).get("error")
        raise RuntimeError(f"Every run failed. The first said: {error}")
    count = max(len(t) for t, _ in results.values())
    partial = directory / "quantities.h5.part"
    with h5py.File(partial, "w") as f:
        for name in ("t", *definition["quantities"]):
            table = np.full((total, count), np.nan)
            for i, (t, quantities) in results.items():
                table[i] = t if name == "t" else quantities[name]
            f["t" if name == "t" else f"quantities/{name}"] = table
    partial.replace(directory / "quantities.h5")
    return total - len(results)


def _status(folder: Path) -> dict[str, Any]:
    path = folder / "status.json"
    return json.loads(path.read_text(encoding="utf-8")) if path.exists() else {}

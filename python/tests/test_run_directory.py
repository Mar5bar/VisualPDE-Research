import json
import os
import subprocess
import sys
from pathlib import Path

import numpy as np
import pytest
from conftest import EXAMPLES, FIXTURES, REPO, find_matlab, load

from visualpde_research import (
    SPEC_VERSION,
    Problem,
    discretise,
    grid_samples,
    read_result,
    read_sweep,
    run,
    run_sweep,
    solve,
    write_sweep,
)


def make_run(directory: Path, spec: dict, options: dict | None = None) -> Path:
    directory.mkdir(parents=True, exist_ok=True)
    (directory / "spec.json").write_text(json.dumps(spec))
    if options is not None:
        (directory / "run.json").write_text(json.dumps(options))
    return directory


def heat() -> dict:
    return load(next(p for p in EXAMPLES if p.stem == "heat-1d"))


def test_run_writes_the_solution_status_and_progress(tmp_path):
    directory = make_run(tmp_path, heat(), {"backend": "python", "spacing": 0.05})
    run(directory)

    assert json.loads((directory / "status.json").read_text()) == {"state": "done"}
    lines = [json.loads(s) for s in (directory / "progress.jsonl").read_text().splitlines()]
    assert lines[-1]["t"] == pytest.approx(0.1) and lines[-1]["fraction"] == pytest.approx(1)
    sol, meta = read_result(directory / "result.h5")
    direct = solve(discretise(Problem(heat()), spacing=0.05))
    np.testing.assert_allclose(sol.fields["T"], direct.fields["T"])
    np.testing.assert_allclose(sol.t, direct.t)
    assert sol.fields["T"].shape == (5, 21)
    assert sol.options["method"] == "RK45" and sol.options["rtol"] == 1e-6
    assert meta["backend"] == "python" and meta["specVersion"] == SPEC_VERSION


def test_run_says_what_it_solves_and_how_it_went(tmp_path, capsys):
    run(make_run(tmp_path, heat(), {"spacing": 0.05}))
    first, last = capsys.readouterr().out.splitlines()
    assert first.startswith(f"Solving {heat()['title']} on a grid of 21 nodes, with the Python")
    assert last.startswith("Solved from t = 0 to 0.1 in ")
    assert last.endswith(
        " s, with method RK45, gridType vertex, space finiteDifference, spacing 0.05, "
        "rtol 1e-06, atol 1e-09."
    )


def lopsided() -> dict:
    """Gray-Scott on a 40 by 20 box with an off-centre bump, so a transposed field shows."""
    spec = load(next(p for p in EXAMPLES if p.stem == "gray-scott-2d"))
    spec["domain"]["bounds"] = [[0, 40], [0, 20]]
    spec["species"][1]["initialCondition"] = "Bump(L_x/3, L_y/4, 3)"
    return spec


def test_two_dimensional_fields_have_time_first_then_y_then_x(tmp_path):
    run(make_run(tmp_path, lopsided(), {"spacing": 1, "tEnd": 1, "outputTimes": [1]}))
    sol, _ = read_result(tmp_path / "result.h5")
    assert sol.fields["v"].shape == (1, 21, 41)
    assert sol.options["spacing"] == (1.0, 1.0)


def test_null_run_options_are_absent(tmp_path):
    run(make_run(tmp_path, heat(), {"spacing": 0.1, "tEnd": None, "outputTimes": []}))
    lines = (tmp_path / "progress.jsonl").read_text().splitlines()
    assert json.loads(lines[-1])["fraction"] == pytest.approx(1)


def test_a_new_run_removes_the_previous_results(tmp_path):
    run(make_run(tmp_path, heat(), {"spacing": 0.1}))
    make_run(tmp_path, heat(), {"spacing": 0.1, "method": "mystery"})
    with pytest.raises(ValueError):
        run(tmp_path)
    assert not (tmp_path / "result.h5").exists()


def test_run_options_override_the_spec(tmp_path):
    options = {"spacing": 0.1, "method": "rungeKutta4", "dt": 1e-4, "tEnd": 0.02}
    options |= {"gridType": "web"}
    run(make_run(tmp_path, heat(), options))
    sol, _ = read_result(tmp_path / "result.h5")
    assert sol.t[-1] == pytest.approx(0.02) and sol.options["dt"] == 1e-4
    assert sol.options["method"] == "rungeKutta4" and sol.options["gridType"] == "web"
    assert sol.grid.axes[0][0] == pytest.approx(0.05)


def test_failed_run_records_the_error(tmp_path):
    spec = heat()
    spec["time"]["end"] = None
    spec["time"].pop("outputTimes")
    directory = make_run(tmp_path, spec)
    with pytest.raises(ValueError, match="t_end"):
        run(directory)
    status = json.loads((directory / "status.json").read_text())
    assert status["state"] == "failed" and "t_end" in status["error"]
    assert not (directory / "result.h5").exists()


def test_unknown_run_options_are_refused(tmp_path):
    with pytest.raises(ValueError, match="mystery"):
        run(make_run(tmp_path, heat(), {"mystery": 1}))


def test_command_line_runs_a_directory(tmp_path):
    directory = make_run(tmp_path, heat(), {"spacing": 0.1})
    # PYTHONPATH rather than the editable install, which iCloud can hide (see CLAUDE.md).
    env = os.environ | {"PYTHONPATH": str(REPO / "python" / "src")}
    result = subprocess.run(
        [sys.executable, "-m", "visualpde_research", "run", str(directory)],
        env=env,
        capture_output=True,
        text=True,
        timeout=300,
    )
    assert result.returncode == 0, result.stderr
    assert json.loads((directory / "status.json").read_text()) == {"state": "done"}


def supported(spec: dict) -> bool:
    if spec.get("provenance", {}).get("preset") == "Conway":
        return False
    try:
        discretise(Problem(spec), spacing=1e9)
    except NotImplementedError:
        return False
    return True


MATLAB = find_matlab()


@pytest.mark.matlab
@pytest.mark.skipif(MATLAB is None, reason="MATLAB is not installed")
def test_python_and_matlab_agree(tmp_path):
    """Both backends solve the same run directories (ADR 0005) and give the same results."""
    cases = {}
    for path in FIXTURES:
        spec = load(path)
        if supported(spec):
            web = spec["provenance"]["web"]
            dt = web["dt"]
            # Two output times keep the files small: some fixtures have large grids.
            options = {
                "gridType": "web",
                "method": web["timesteppingScheme"],
                "dt": dt,
                "tEnd": 5 * dt,
                "outputTimes": [0, 5 * dt],
            }
            cases[path.stem] = (spec, options, 1e-9)
    for path in EXAMPLES:
        options = {"tEnd": 1, "outputTimes": [0, 1], "rtol": 1e-9, "atol": 1e-11}
        cases[path.stem] = (load(path), options, 1e-5)
        for space in ("finiteDifference", "spectral"):
            exponential = options | {"method": "ETDRK4", "space": space}
            cases[f"{path.stem}-{space}"] = (load(path), exponential, 1e-5)
    for path in FIXTURES:
        if path.stem in ("waveEquation1D", "quantumTunneling"):
            options = {"method": "symplectic", "tEnd": 1, "outputTimes": [0.3, 1], "dt": 0.01}
            cases[f"{path.stem}-symplectic"] = (load(path), options, 1e-9)
    cases["lopsided"] = (lopsided(), {"spacing": 1, "tEnd": 1, "outputTimes": [1]}, 1e-5)
    assert len(cases) > 70

    for name, (spec, options, _) in cases.items():
        for backend in ("python", "matlab"):
            make_run(tmp_path / backend / name, spec, options | {"backend": backend})
        run(tmp_path / "python" / name)
    directories = ", ".join(f"'{tmp_path / 'matlab' / name}'" for name in cases)
    script = (
        f"addpath('{REPO / 'matlab'}'); "
        f"for d = string({{{directories}}}), visualpdeResearch.run(d); end; "
        # MATLAB reads Python's results too.
        f"sol = visualpdeResearch.readResult('{tmp_path / 'python' / 'lopsided' / 'result.h5'}'); "
        "assert(isequal(size(sol.fields.v), [41 21]))"
    )
    result = subprocess.run(
        [str(MATLAB), "-batch", script], capture_output=True, text=True, timeout=1800
    )
    assert result.returncode == 0, result.stdout + result.stderr

    for name, (_, _, tolerance) in cases.items():
        py, _ = read_result(tmp_path / "python" / name / "result.h5")
        ml, meta = read_result(tmp_path / "matlab" / name / "result.h5")
        assert meta["backend"] == "matlab"
        for key in ("method", "gridType", "space"):
            assert ml.options.pop(key) == py.options.pop(key), name
        assert ml.options.keys() == py.options.keys(), name
        for key, value in py.options.items():
            np.testing.assert_allclose(ml.options[key], value, rtol=1e-12, err_msg=name)
        np.testing.assert_allclose(ml.t, py.t, atol=1e-12, err_msg=name)
        for d, axis in enumerate(py.grid.axes):
            np.testing.assert_allclose(ml.grid.axes[d], axis, atol=1e-12, err_msg=name)
        for species, field in py.fields.items():
            assert field.shape == (len(py.t), *py.grid.shape), name
            scale = max(1.0, float(np.abs(field).max()))
            np.testing.assert_allclose(
                ml.fields[species], field, rtol=0, atol=tolerance * scale, err_msg=name
            )


@pytest.mark.matlab
@pytest.mark.skipif(MATLAB is None, reason="MATLAB is not installed")
def test_python_and_matlab_sweeps_agree(tmp_path):
    """Both backends solve the same sweep, and MATLAB resumes one that Python did."""
    quantities = {"total": {"expression": "u + v", "reduce": "integral"}}
    quantities["peak"] = {"expression": "v", "reduce": "max"}
    options = {"spacing": 2, "tEnd": 20, "outputTimes": [10, 20], "rtol": 1e-9, "atol": 1e-11}
    samples = grid_samples({"a": [0.03, 0.037], "b": [0.055, 0.06]})
    for backend in ("python", "matlab"):
        write_sweep(tmp_path / backend, lopsided(), samples, quantities, options)
    run_sweep(tmp_path / "python")
    script = (
        f"addpath('{REPO / 'matlab'}'); visualpdeResearch.sweep('{tmp_path / 'matlab'}'); "
        f"visualpdeResearch.sweep('{tmp_path / 'python'}');"
    )
    before = (tmp_path / "python" / "runs" / "0001" / "result.h5").stat().st_mtime_ns
    result = subprocess.run(
        [str(MATLAB), "-batch", script], capture_output=True, text=True, timeout=900
    )
    assert result.returncode == 0, result.stdout + result.stderr
    assert (tmp_path / "python" / "runs" / "0001" / "result.h5").stat().st_mtime_ns == before
    py, ml = read_sweep(tmp_path / "python"), read_sweep(tmp_path / "matlab")
    assert py.errors == ml.errors == {}
    np.testing.assert_allclose(ml.t, py.t)
    for name, values in py.quantities.items():
        np.testing.assert_allclose(ml.quantities[name], values, rtol=1e-5)

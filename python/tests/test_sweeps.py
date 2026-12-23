"""Quantities, parameter sweeps and sensitivity analysis (docs/decisions/0012)."""

import json
import subprocess
import sys

import numpy as np
import pytest
from conftest import EXAMPLES, load
from test_solve import NEUMANN, PERIODIC, masked, species, system_1d

from visualpde_research import (
    Problem,
    Sweep,
    discretise,
    grid_samples,
    read_quantities,
    read_result,
    read_sweep,
    run,
    run_sweep,
    sensitivity_indices,
    sensitivity_samples,
    solve,
    sweeps,
    write_sweep,
)
from visualpde_research.cli import main

PEAK = {"peak": {"expression": "T", "reduce": "max"}}


def heat() -> dict:
    return load(next(p for p in EXAMPLES if p.stem == "heat-1d"))


def measure(spec: dict, expression: str, reduce: str, spacing: float = 0.1, grid="vertex") -> float:
    ode = discretise(Problem(spec), spacing=spacing, grid_type=grid)
    return ode.quantity(expression, reduce)(ode.t0, ode.y0)


def ramp(sides=NEUMANN) -> dict:
    return system_1d([species("u", "0", "x", sides)], [["1"]], end=1)


def test_quantities_reduce_an_expression_over_the_domain():
    spec = ramp()
    spec["domain"]["bounds"] = [[0, 2]]
    assert measure(spec, "3*u", "integral") == pytest.approx(6)
    assert measure(spec, "3*u", "mean") == pytest.approx(3)
    assert measure(spec, "u*(2 - u)", "max") == pytest.approx(1)
    assert measure(spec, "u_x", "min") == pytest.approx(0)  # at the insulated ends
    assert measure(spec, "u/Int(u)", "integral") == pytest.approx(1)


def test_quantities_count_a_periodic_end_once_and_only_the_inside_of_a_mask():
    periodic = system_1d([species("u", "0", "1 + sin(2*pi*x)", PERIODIC)], [["1"]], end=1)
    for grid in ("vertex", "web"):
        assert measure(periodic, "u", "mean", grid=grid) == pytest.approx(1)
        assert measure(periodic, "u", "std", grid=grid) == pytest.approx(np.sqrt(0.5))
    fixed = {"type": "dirichlet", "value": "9"}
    spec = masked(system_1d([species("u", "0", "x", fixed)], [["1"]], end=1), "x < 0.45")
    spec["species"][0]["boundaryConditions"]["right"] = fixed
    assert measure(spec, "x", "max") == pytest.approx(0.4)
    assert measure(spec, "2", "mean") == pytest.approx(2)


def test_mistakes_in_quantities_are_reported():
    for expression, reduce in [("mystery", "mean"), ("u", "median"), ("WhiteNoise", "mean")]:
        with pytest.raises((ValueError, NotImplementedError)):
            measure(ramp(), expression, reduce)


def test_solve_measures_quantities_at_every_output_time():
    sol = solve(discretise(Problem(heat()), spacing=0.05), quantities=PEAK)
    np.testing.assert_allclose(sol.quantities["peak"], sol.fields["T"].max(axis=1))


def test_a_run_can_change_values_and_keep_only_the_final_state(tmp_path):
    options = {"spacing": 0.05, "parameters": {"k": 0.1}, "quantities": PEAK, "fields": "final"}
    (tmp_path / "spec.json").write_text(json.dumps(heat()))
    (tmp_path / "run.json").write_text(json.dumps(options))
    run(tmp_path)
    sol, _ = read_result(tmp_path / "result.h5")
    t, quantities = read_quantities(tmp_path / "result.h5")
    assert sol.fields["T"].shape == (1, 21) and sol.t.tolist() == [t[-1]]
    spec = heat()
    spec["parameters"]["k"]["value"] = "0.1"
    direct = solve(discretise(Problem(spec), spacing=0.05))
    np.testing.assert_array_equal(sol.fields["T"][0], direct.fields["T"][-1])
    np.testing.assert_array_equal(quantities["peak"], direct.fields["T"].max(axis=1))


@pytest.mark.parametrize("workers", [1, 2])
def test_a_sweep_solves_every_combination(tmp_path, workers):
    samples = grid_samples({"k": [0.5, 1], "m": [1, 2, 3]})
    write_sweep(tmp_path, heat(), samples, PEAK, {"spacing": 0.02})
    run_sweep(tmp_path, workers)
    sweep = read_sweep(tmp_path)
    assert sweep.parameters == ["k", "m"] and sweep.design["shape"] == [2, 3]
    assert sweep.samples.tolist() == [[k, m] for k in (0.5, 1) for m in (1, 2, 3)]
    k, m = sweep.samples.T[:, :, np.newaxis]
    exact = np.exp(-k * (m * np.pi) ** 2 * sweep.t)
    np.testing.assert_allclose(sweep.quantities["peak"], exact, atol=2e-3)
    assert sweep.errors == {}
    assert json.loads((tmp_path / "status.json").read_text()) == {"state": "done", "failed": 0}
    last = json.loads((tmp_path / "progress.jsonl").read_text().splitlines()[-1])
    assert last["done"] == last["total"] == 6 and last["fraction"] == 1


def test_a_failed_run_leaves_a_gap_and_running_again_solves_only_what_is_missing(tmp_path):
    spec = heat()
    spec["species"][0]["reaction"] = "ind(k < 0)*sqrt(k)"  # NaN for negative k
    options = {"spacing": 0.1, "method": "forwardEuler", "dt": 1e-3}
    write_sweep(tmp_path, spec, grid_samples({"k": [-1, 1]}), PEAK, options)
    run_sweep(tmp_path, 1)
    sweep = read_sweep(tmp_path)
    assert list(sweep.errors) == [0] and "blew up" in sweep.errors[0]
    assert np.isnan(sweep.quantities["peak"][0]).all()
    assert np.isfinite(sweep.quantities["peak"][1]).all()

    kept = tmp_path / "runs" / "0002" / "result.h5"
    before = kept.stat().st_mtime_ns
    write_sweep(tmp_path, spec, grid_samples({"k": [0.5, 1]}), PEAK, options)
    run_sweep(tmp_path, 1)
    assert read_sweep(tmp_path).errors == {}
    assert kept.stat().st_mtime_ns == before


def test_a_sweep_fails_if_every_run_does(tmp_path):
    write_sweep(tmp_path, heat(), grid_samples({"k": [1, 2]}), PEAK, {"method": "mystery"})
    with pytest.raises(RuntimeError, match="Every run failed"):
        run_sweep(tmp_path, 1)
    assert json.loads((tmp_path / "status.json").read_text())["state"] == "failed"


def test_random_seeds_can_be_swept(tmp_path):
    spec = heat()
    spec["species"][0]["initialCondition"] = "RAND"
    write_sweep(tmp_path, spec, grid_samples({"random.seed": [1, 2, 1]}), PEAK, {"spacing": 0.1})
    run_sweep(tmp_path, 1)
    first, second, again = read_sweep(tmp_path).quantities["peak"][:, 0]
    assert first == again != second


@pytest.mark.parametrize(
    ("samples", "quantities"),
    [
        (grid_samples({"mystery": [1]}), PEAK),
        (grid_samples({"k": [np.nan]}), PEAK),
        (grid_samples({"k": []}), PEAK),
        (grid_samples({"random.seed": [1.5]}), PEAK),
        (grid_samples({"k": [1]}), {}),
        (grid_samples({"k": [1]}), {"t": PEAK["peak"]}),
        (grid_samples({"k": [1]}), {"peak": {"expression": "T"}}),
    ],
)
def test_invalid_sweeps_are_refused(tmp_path, samples, quantities):
    with pytest.raises(ValueError):
        write_sweep(tmp_path / "sweep", heat(), samples, quantities)
    assert not (tmp_path / "sweep").exists()


def results(samples: dict, quantity: np.ndarray) -> Sweep:
    values = np.array(samples["samples"])
    column = quantity[:, np.newaxis]
    return Sweep(samples["parameters"], values, samples["design"], 0 * column, {"q": column}, {})


@pytest.mark.parametrize(("method", "n"), [("sobol", 1024), ("efast", 1025)])
def test_indices_of_the_ishigami_function(method, n):
    # Its exact indices are known, and x3 matters only through its interaction with x1.
    a, b = 7, 0.1
    samples = sensitivity_samples(dict.fromkeys(["x1", "x2", "x3"], (-np.pi, np.pi)), method, n)
    x1, x2, x3 = np.array(samples["samples"]).T
    found = sensitivity_indices(
        results(samples, np.sin(x1) + a * np.sin(x2) ** 2 + b * x3**4 * np.sin(x1)), "q"
    )
    v1 = (1 + b * np.pi**4 / 5) ** 2 / 2
    v2, v13 = a**2 / 8, 8 * b**2 * np.pi**8 / 225
    total = v1 + v2 + v13
    np.testing.assert_allclose(found["first"], np.array([v1, v2, 0]) / total, atol=0.05)
    np.testing.assert_allclose(found["total"], np.array([v1 + v13, v2, v13]) / total, atol=0.06)
    for key in ("first_error", "total_error"):
        assert np.isnan(found[key]).all() if method == "efast" else (found[key] > 0).all()


def test_measures_reduce_a_quantity_over_time():
    t = np.array([[0.0, 1, 3]] * 2)
    q = np.array([[0.0, 2, 1], [np.nan] * 3])
    sweep = Sweep(["a"], np.zeros((2, 1)), {"type": "list"}, t, {"q": q}, {1: "blew up"})
    for when, value in {"end": 1, "mean": 4 / 3, "max": 2, "min": 0, 1: 2}.items():
        measured = sweep.measure("q", when)
        assert measured[0] == pytest.approx(value) and np.isnan(measured[1])
    with pytest.raises(ValueError, match="only 3 output times"):
        sweep.measure("q", 3)
    with pytest.raises(ValueError, match="when must be"):
        sweep.measure("q", "median")


def test_sensitivity_of_a_solved_model(tmp_path):
    # u(1) = a + 2 b, whose variance is split 1 : 4 between a and b.
    spec = system_1d([species("u", "a + 2*b", "0", NEUMANN)], [["0"]], end=1)
    spec["parameters"] = {"a": {"value": "1"}, "b": {"value": "1"}}
    samples = sensitivity_samples({"a": (0, 1), "b": (0, 1)}, n=32)
    assert len(samples["samples"]) == 32 * 4
    mean = {"mean": {"expression": "u", "reduce": "mean"}}
    write_sweep(tmp_path, spec, samples, mean, {"spacing": 0.5, "outputTimes": [1]})
    run_sweep(tmp_path, 2)
    sweep = read_sweep(tmp_path)
    found = sensitivity_indices(sweep, "mean")
    np.testing.assert_allclose(found["first"], [0.2, 0.8], atol=0.1)
    np.testing.assert_allclose(found["total"], [0.2, 0.8], atol=0.1)
    # A measure of the caller's own, which depends on b alone.
    own = sensitivity_indices(sweep, sweep.measure("mean") - sweep.samples[:, 0])
    np.testing.assert_allclose(own["total"], [0, 1], atol=0.1)


def test_sensitivity_mistakes_are_reported():
    unit = {"a": (0, 1), "b": (0, 1)}
    for ranges, method, n in [
        (unit, "mystery", 64),
        (unit, "sobol", 100),
        (unit, "efast", 64),
        ({"a": (0, 1)}, "sobol", 64),
        ({"a": (0, 1), "b": (1, 1)}, "sobol", 64),
        ({"a": (0, 1), "random.seed": (1, 9)}, "sobol", 64),
    ]:
        with pytest.raises(ValueError):
            sensitivity_samples(ranges, method, n)
    samples = sensitivity_samples(unit, n=8)
    ones = np.ones(32)
    with pytest.raises(ValueError, match="same in every run"):
        sensitivity_indices(results(samples, ones), "q")
    with pytest.raises(ValueError, match="1 of 32"):
        sensitivity_indices(results(samples, np.where(np.arange(32) == 3, np.nan, 1)), "q")
    with pytest.raises(ValueError, match="grid"):
        sensitivity_indices(results(grid_samples({"a": [1], "b": [1]}), np.ones(1)), "q")


def test_the_command_line_runs_a_sweep(tmp_path):
    write_sweep(tmp_path, heat(), grid_samples({"k": [1, 2]}), PEAK, {"spacing": 0.1})
    assert main(["sweep", str(tmp_path), "--workers", "1"]) == 0
    assert read_sweep(tmp_path).errors == {}


def test_a_sweep_keeps_the_other_values_that_its_options_give(tmp_path):
    options = {"spacing": 0.02, "parameters": {"m": 1}}
    write_sweep(tmp_path, heat(), grid_samples({"k": [0.5]}), PEAK, options)
    run_sweep(tmp_path, 1)
    peak = read_sweep(tmp_path).measure("peak")[0]
    assert peak == pytest.approx(np.exp(-0.5 * np.pi**2 * 0.1), abs=1e-3)


def test_quantities_of_an_empty_domain_have_no_value():
    fixed = {"type": "dirichlet", "value": "9"}
    spec = masked(system_1d([species("u", "0", "x", fixed)], [["1"]], end=1), "0.5 - t")
    ode = discretise(Problem(spec), spacing=0.1)
    for reduce in ("max", "mean", "std", "integral"):
        assert np.isnan(ode.quantity("u", reduce)(1.0, ode.y0))


def test_stopping_a_sweep_starts_no_more_workers(tmp_path, monkeypatch):
    start = sweeps._start_worker
    started = []
    monkeypatch.setattr(sweeps, "_start_worker", lambda: started.append(start()) or started[-1])
    write_sweep(tmp_path, heat(), grid_samples({"k": range(1, 30)}), PEAK, {"spacing": 0.05})
    folders = sweeps._prepare(tmp_path, json.loads((tmp_path / "sweep.json").read_text()))
    solving = sweeps._solved(folders, 2)
    next(solving)
    solving.close()  # as an interrupt does
    assert len(started) == 2 and all(process.poll() is not None for process in started)
    states = [sweeps._status(folder).get("state") for folder in folders]
    assert "failed" not in states


def test_what_a_library_prints_does_not_disturb_the_workers():
    code = (
        "import os; from visualpde_research import sweeps;"
        "sweeps._solve_one = lambda folder: os.write(1, b'noise') and None; sweeps._work()"
    )
    worker = subprocess.run(
        [sys.executable, "-c", code], input='"a"\n', capture_output=True, text=True
    )
    assert worker.stdout == "null\n" and "noise" in worker.stderr


def test_a_worker_that_dies_fails_only_its_own_run(tmp_path, monkeypatch):
    start = sweeps._start_worker
    started = []

    def fragile():
        started.append(start())
        if len(started) == 1:
            started[0].kill()
            started[0].wait()
        return started[-1]

    monkeypatch.setattr(sweeps, "_start_worker", fragile)
    samples = grid_samples({"k": [1, 2, 3, 4]})
    write_sweep(tmp_path, heat(), samples, PEAK, {"spacing": 0.1})
    run_sweep(tmp_path, 2)
    errors = read_sweep(tmp_path).errors
    assert len(errors) == 1 and "stopped" in next(iter(errors.values()))
    assert len(started) == 3

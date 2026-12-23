"""The symplectic method (docs/decisions/0016)."""

import numpy as np
import pytest
from conftest import REPO, load
from test_spectral import model

from visualpde_research import Problem, discretise, solve


def oscillator(forced: bool = False) -> dict:
    drives = ("v + cos(3*t)", "-sin(u) + sin(2*t)") if forced else ("v", "-sin(u)")
    species = {"u": (drives[0], "1", ["periodic"]), "v": (drives[1], "0", ["periodic"])}
    return model(species, [[0, 1]], [["0", "0"], ["0", "0"]], end=5)


def wave(damping: str = "0", end: float = 1) -> dict:
    species = {"u": ("v", "cos(pi*x)", ["neumann"]), "v": ("0", "0", ["neumann"])}
    return model(species, [[0, 1]], [[damping, "0"], ["1", "0"]], end=end)


@pytest.mark.parametrize("forced", [False, True])
def test_the_method_is_fourth_order(forced):
    ode = discretise(Problem(oscillator(forced)), spacing=0.5)
    exact = solve(ode, output_times=[0, 5], rtol=1e-12, atol=1e-13).fields
    errors = []
    for dt in (0.5, 0.25, 0.125):
        found = solve(ode, method="symplectic", output_times=[0, 5], dt=dt).fields
        errors.append(max(np.abs(found[k][-1] - exact[k][-1]).max() for k in "uv"))
    np.testing.assert_allclose(np.log2(np.divide(errors[:-1], errors[1:])), 4, atol=0.4)


@pytest.mark.parametrize("space", ["finiteDifference", "spectral"])
def test_a_wave_is_accurate_with_the_step_that_is_chosen(space):
    ode = discretise(Problem(wave()), spacing=0.1, space=space)
    sol = solve(ode, method="symplectic")
    frequency = np.pi if space == "spectral" else 20 * np.sin(np.pi / 20)
    fastest = 10 * np.pi if space == "spectral" else 20
    assert sol.options["dt"] == pytest.approx(1 / fastest, rel=0.1)
    exact = np.cos(np.pi * ode.grid.axes[0]) * np.cos(frequency * sol.t[:, None])
    np.testing.assert_allclose(sol.fields["u"], exact, atol=1e-5)


def test_the_energy_of_a_wave_does_not_drift():
    ode = discretise(Problem(wave(end=400)), spacing=0.1)
    changes = {}
    for method, options in {"symplectic": {}, "RK45": {"rtol": 1e-5}}.items():
        sol = solve(ode, method=method, output_times=np.linspace(0, 400, 21), **options)
        u, v = sol.fields["u"], sol.fields["v"]
        total = (np.diff(u) ** 2).sum(axis=1) / 0.1 + 0.1 * np.trapezoid(v**2, axis=1)
        changes[method] = np.abs(total / total[0] - 1)
    assert changes["symplectic"].max() < 1e-5
    assert changes["RK45"][-1] > 20 * changes["symplectic"].max()


def test_steps_divide_the_time_between_outputs_equally():
    ode = discretise(Problem(oscillator()), spacing=0.5)
    times = [0.1, 0.35, 2.9, 5]
    sol = solve(ode, method="symplectic", output_times=times, dt=0.1)
    exact = solve(ode, output_times=times, rtol=1e-11, atol=1e-12)
    np.testing.assert_allclose(sol.fields["u"], exact.fields["u"], atol=1e-5)


def test_only_models_with_two_groups_suit():
    for path, suits in {
        "waveEquation1D": True,
        "waveEquationICs": True,
        "waveEquation": False,
    }.items():
        ode = discretise(Problem(load(REPO / "fixtures" / "presets" / f"{path}.json")), spacing=20)
        if suits:
            groups = ode.separate()
            assert [g.species for g in groups] == [[0], [1]]
        else:
            with pytest.raises(NotImplementedError, match=r"that of u, which diffuses with .*C\*D"):
                ode.separate()
    # Each drives the next, in a ring of three.
    ring = {k: (d, "1", ["periodic"]) for k, d in {"u": "v", "v": "w", "w": "u"}.items()}
    ode = discretise(Problem(model(ring, [[0, 1]], [["0"] * 3] * 3)), spacing=0.5)
    with pytest.raises(NotImplementedError, match="two groups"):
        solve(ode, method="symplectic")


def test_too_long_a_step_is_reported():
    ode = discretise(Problem(wave(end=100)), spacing=0.1)
    with pytest.raises(RuntimeError, match="blew up"), np.errstate(all="ignore"):
        solve(ode, method="symplectic", dt=1)


def test_a_step_longer_than_the_time_between_outputs_is_cut_to_it():
    ode = discretise(Problem(oscillator()), spacing=0.5)
    a, b = (solve(ode, method="symplectic", output_times=[0.1], dt=dt) for dt in (0.1, 1e10))
    np.testing.assert_array_equal(a.fields["u"], b.fields["u"])
    # With no time to cover, there is no step to choose.
    np.testing.assert_array_equal(solve(ode, method="symplectic", output_times=[0]).fields["u"], 1)

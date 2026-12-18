import copy

import numpy as np
import pytest
from conftest import EXAMPLES, FIXTURES, load

from visualpde_research import Problem, discretise, solve


def by_name(name: str) -> dict:
    return load(next(p for p in EXAMPLES if p.stem == name))


def spec_1d(reaction: str, diffusion: str, ic: str, left: dict, right: dict) -> dict:
    return {
        "specVersion": "0.1.1",
        "domain": {"dimension": 1, "shape": "box", "bounds": [[0, 1]]},
        "species": [
            {
                "name": "u",
                "kind": "dynamic",
                "reaction": reaction,
                "initialCondition": ic,
                "boundaryConditions": {"left": left, "right": right},
            }
        ],
        "diffusion": [[diffusion]],
        "time": {"start": 0, "end": 0.5},
    }


def max_error(spec: dict, spacing: float, exact, name: str = "u") -> float:
    ode = discretise(Problem(spec), spacing=spacing)
    sol = solve(ode, rtol=1e-11, atol=1e-13)
    coords = ode.grid.coordinates()
    return float(np.abs(sol.fields[name][-1] - exact(t=sol.t[-1], **coords)).max())


def order(errors: list[float]) -> float:
    return float(np.log2(errors[-2] / errors[-1]))


def test_heat_example_converges_at_second_order():
    def exact(t, x):
        return np.exp(-((2 * np.pi) ** 2) * t) * np.cos(2 * np.pi * x)

    errors = [max_error(by_name("heat-1d"), h, exact, "T") for h in (0.04, 0.02, 0.01)]
    assert order(errors) == pytest.approx(2, abs=0.1)


def test_variable_diffusion_with_mixed_boundary_data_converges_at_second_order():
    # u = exp(-t) cos(x) solves u_t = ((1+x) u_x)_x + exp(-t) (sin(x) + x cos(x)).
    spec = spec_1d(
        reaction="exp(-t)*(sin(x) + x*cos(x))",
        diffusion="1 + x",
        ic="cos(x)",
        left={"type": "dirichlet", "value": "exp(-t)"},
        right={"type": "neumann", "value": "-exp(-t)*sin(1)"},
    )

    def exact(t, x):
        return np.exp(-t) * np.cos(x)

    errors = [max_error(spec, h, exact) for h in (0.1, 0.05, 0.025)]
    assert order(errors) == pytest.approx(2, abs=0.15)


def test_quadratic_solution_with_neumann_data_is_exact():
    # u = x^2 + 2t has u_t = u_xx, and finite differences are exact for quadratics.
    spec = spec_1d(
        reaction="0",
        diffusion="1",
        ic="x^2",
        left={"type": "neumann", "value": "0"},
        right={"type": "neumann", "value": "2"},
    )
    assert max_error(spec, 0.1, lambda t, x: x**2 + 2 * t) < 1e-8


def test_periodic_and_dirichlet_in_2d_converge_at_second_order():
    spec = by_name("gray-scott-2d")
    spec["domain"]["bounds"] = [[0, 1], [0, 1]]
    spec["species"] = spec["species"][:1]
    sp = spec["species"][0]
    sp["reaction"] = "0"
    sp["initialCondition"] = "cos(2*pi*x)*sin(pi*y)"
    sp["boundaryConditions"]["bottom"] = {"type": "dirichlet", "value": "0"}
    sp["boundaryConditions"]["top"] = {"type": "dirichlet", "value": "0"}
    spec["diffusion"] = [["1"]]
    spec["time"] = {"start": 0, "end": 0.02}

    def exact(t, x, y):
        return np.exp(-5 * np.pi**2 * t) * np.cos(2 * np.pi * x) * np.sin(np.pi * y)

    errors = [max_error(spec, h, exact) for h in (0.1, 0.05, 0.025)]
    assert order(errors) == pytest.approx(2, abs=0.15)


def test_forward_euler_agrees_with_bdf():
    ode = discretise(Problem(by_name("heat-1d")), spacing=0.05)
    euler = solve(ode, method="forwardEuler", dt=1e-5)
    bdf = solve(ode, rtol=1e-10, atol=1e-12)
    np.testing.assert_allclose(euler.fields["T"], bdf.fields["T"], atol=1e-4)
    assert euler.options["dt"] == 1e-5


def numerical_jacobian_outside_pattern(spec: dict, spacing: float) -> int:
    ode = discretise(Problem(spec), spacing=spacing)
    y0 = ode.y0 + 0.1 * np.random.default_rng(0).standard_normal(ode.y0.size)
    f0 = ode.rhs(0.0, y0)
    jac = np.empty((f0.size, y0.size))
    for k in range(y0.size):
        dy = np.zeros_like(y0)
        dy[k] = 1e-6
        jac[:, k] = (ode.rhs(0.0, y0 + dy) - f0) / 1e-6
    pattern = ode.jac_sparsity.toarray() != 0
    return int(np.sum((np.abs(jac) > 1e-8) & ~pattern))


def test_jacobian_sparsity_covers_the_jacobian():
    spec = by_name("gray-scott-2d")
    spec["domain"]["bounds"] = [[0, 1], [0, 1.2]]
    u, v = spec["species"]
    u["reaction"] = "u*v_x + u_yy^2 + H(x - 0.5)"
    v["reaction"] = "u_x*v + Bump(0.5, 0.5, 0.3)"
    u["boundaryConditions"]["bottom"] = {"type": "dirichlet", "value": "v"}
    u["boundaryConditions"]["top"] = {"type": "neumann", "value": "u*v"}
    v["boundaryConditions"]["left"] = {"type": "neumann", "value": "1"}
    v["boundaryConditions"]["right"] = {"type": "dirichlet", "value": "u"}
    v["boundaryConditions"]["top"] = {"type": "robin", "value": "-v"}
    v["boundaryConditions"]["bottom"] = {"type": "robin", "value": "-v"}
    v["initialCondition"] = "x*y + sin(3*x)"
    for side in ("left", "right"):
        u["boundaryConditions"][side] = {"type": "neumann", "value": "0"}
    spec["diffusion"] = [["1 + u^2", "0.1*v*u_x"], ["0", "1"]]
    assert numerical_jacobian_outside_pattern(spec, 0.2) == 0


def test_jacobian_sparsity_covers_derivative_coefficients_near_dirichlet_ends():
    # u_y at a Dirichlet end reads the extrapolated ghost, two nodes inward.
    spec = by_name("gray-scott-2d")
    spec["domain"]["bounds"] = [[0, 1], [0, 1.2]]
    u, w = spec["species"]
    for sp in (u, w):
        for side in ("left", "right", "bottom", "top"):
            sp["boundaryConditions"][side] = {"type": "neumann", "value": "0"}
    u["boundaryConditions"]["bottom"] = {"type": "dirichlet", "value": "0"}
    u["initialCondition"] = "x*y + sin(3*y)"
    spec["diffusion"] = [["1", "0"], ["0", "1 + u_y^2 + u_yy"]]
    assert numerical_jacobian_outside_pattern(spec, 0.2) == 0


def test_output_times_default_to_the_whole_span_when_t_end_is_given():
    ode = discretise(Problem(by_name("heat-1d")), spacing=0.1)
    assert solve(ode).t.tolist() == [0, 0.025, 0.05, 0.075, 0.1]
    np.testing.assert_allclose(solve(ode, t_end=0.01).t, np.linspace(0, 0.01, 101))


@pytest.mark.parametrize("times", [[], [0.05, 0.01], [0, 0.2]])
def test_invalid_output_times_are_refused(times):
    ode = discretise(Problem(by_name("heat-1d")), spacing=0.1)
    with pytest.raises(ValueError, match="Output times"):
        solve(ode, output_times=times)


def test_zero_tolerance_is_kept():
    ode = discretise(Problem(by_name("heat-1d")), spacing=0.1)
    assert solve(ode, atol=0).options["atol"] == 0


def test_rk45_is_a_portable_method():
    ode = discretise(Problem(by_name("heat-1d")), spacing=0.1)
    sol = solve(ode, method="RK45", rtol=1e-8, atol=1e-10)
    bdf = solve(ode, rtol=1e-8, atol=1e-10)
    np.testing.assert_allclose(sol.fields["T"], bdf.fields["T"], atol=1e-6)


def test_grid_steps_round_halves_up():
    spec = by_name("heat-1d")
    spec["domain"]["bounds"] = [[0, 25]]
    assert len(discretise(Problem(spec), spacing=2).grid.axes[0]) == 14


def test_fractional_power_of_a_negative_number_is_nan():
    spec = by_name("heat-1d")
    spec["parameters"]["k"]["value"] = "-8"
    spec["species"][0]["reaction"] = "k^(1/3) + (T - 2)^0.5"
    ode = discretise(Problem(spec), spacing=0.1)
    with np.errstate(invalid="ignore"):
        assert np.isnan(ode.rhs(0.0, ode.y0)).all()


def test_species_that_disagree_on_periodicity_are_refused():
    spec = by_name("gray-scott-2d")
    for side in ("left", "right"):
        spec["species"][1]["boundaryConditions"][side] = {"type": "neumann", "value": "0"}
    with pytest.raises(NotImplementedError, match="periodic"):
        discretise(Problem(spec), spacing=10)


def test_reversed_bounds_are_refused():
    spec = by_name("heat-1d")
    spec["domain"]["bounds"] = [[1, 0]]
    with pytest.raises(ValueError, match="min < max"):
        discretise(Problem(spec), spacing=0.1)


def test_bounds_may_refer_to_the_side_lengths():
    spec = by_name("heat-1d")
    spec["domain"]["bounds"] = [["-L_x/2", "(-L_x/2)+(4)"]]
    ode = discretise(Problem(spec), spacing=0.5)
    np.testing.assert_allclose(ode.grid.axes[0][[0, -1]], [-2, 2])
    assert ode.constants["L_x"] == 4


def test_open_ended_spec_needs_an_end_time():
    spec = by_name("gray-scott-2d")
    spec["time"]["end"] = None
    ode = discretise(Problem(spec), spacing=10)
    with pytest.raises(ValueError, match="t_end"):
        solve(ode)


def test_substitutions_are_expanded():
    spec = by_name("heat-1d")
    spec["substitutions"] = {"rate": "2*k", "decay": "rate*T"}
    spec["species"][0]["reaction"] = "-decay"
    ode = discretise(Problem(spec), spacing=0.1)
    y = np.ones_like(ode.y0)
    np.testing.assert_allclose(ode.rhs(0.0, y), -2.0)


def test_undefined_names_are_reported():
    spec = by_name("heat-1d")
    spec["species"][0]["reaction"] = "mystery*T"
    with pytest.raises(ValueError, match="mystery"):
        discretise(Problem(spec), spacing=0.1)


PORTABLE = [p for p in FIXTURES if not load(p)["features"]]


@pytest.mark.parametrize("path", PORTABLE, ids=lambda p: p.stem)
def test_portable_fixtures_take_finite_steps_as_in_the_browser(path):
    """ADR 0004: each portable fixture takes a few steps on the web's grid, scheme and step."""
    spec = load(path)
    try:
        ode = discretise(Problem(copy.deepcopy(spec)), grid_type="web")
    except NotImplementedError as exc:
        pytest.skip(str(exc))
    web = spec["provenance"]["web"]
    end = ode.t0 + 3 * web["dt"]
    method = web["timesteppingScheme"]
    sol = solve(ode, method=method, dt=web["dt"], t_end=end, output_times=[ode.t0, end])
    assert all(np.isfinite(f).all() for f in sol.fields.values())


def test_most_portable_fixtures_are_supported():
    supported = 0
    for path in PORTABLE:
        try:
            discretise(Problem(load(path)))
        except NotImplementedError:
            continue
        supported += 1
    assert supported >= 70


def forced_decay(dt: float, method: str, output_times: list[float] | np.ndarray) -> np.ndarray:
    """Solve u' = -u + cos(t), u(0) = 1, which stays uniform in space, to the last time."""
    spec = spec_1d(
        reaction="-u + cos(t)",
        diffusion="1",
        ic="1",
        left={"type": "neumann", "value": "0"},
        right={"type": "neumann", "value": "0"},
    )
    ode = discretise(Problem(spec), spacing=0.25)
    return solve(ode, method=method, dt=dt, output_times=output_times).fields["u"][-1]


@pytest.mark.parametrize(
    ("method", "expected"),
    [("forwardEuler", 1), ("adamsBashforth2", 2), ("midpoint", 2), ("rungeKutta4", 4)],
)
def test_web_schemes_converge_at_their_order(method, expected):
    # The steps don't divide the output intervals, so steps are shortened, which AB2 must
    # allow for.
    exact = (np.cos(0.5) + np.sin(0.5) + np.exp(-0.5)) / 2
    times = np.linspace(0, 0.5, 8)
    errors = [
        float(np.abs(forced_decay(dt, method, times) - exact).max()) for dt in (0.03, 0.015, 0.0075)
    ]
    assert order(errors) == pytest.approx(expected, abs=0.15)


def test_adams_bashforth_takes_its_first_missing_slope_before_the_start():
    # As in the browser: u1 = u0 + h (3/2 f(0, u0) - 1/2 f(-h, u0)), with f(t, u) = -u + cos t.
    h = 0.1
    expected = 1 + h * (1.5 * (-1 + 1) - 0.5 * (-1 + np.cos(-h)))
    np.testing.assert_allclose(forced_decay(h, "adamsBashforth2", [0, h]), expected, rtol=1e-14)


def test_web_grid_puts_nodes_at_cell_centres_and_shortens_the_sides():
    spec = spec_1d(
        reaction="0",
        diffusion="1",
        ic="0",
        left={"type": "neumann", "value": "0"},
        right={"type": "neumann", "value": "0"},
    )
    ode = discretise(Problem(spec), spacing=0.3, grid_type="web")
    np.testing.assert_allclose(ode.grid.axes[0], [0.15, 0.45, 0.75])
    assert ode.constants["L_x"] == pytest.approx(0.9)
    assert ode.grid.spacing == pytest.approx((0.3,))
    for side in ("left", "right"):
        spec["species"][0]["boundaryConditions"][side] = {"type": "periodic"}
    periodic = discretise(Problem(spec), spacing=0.3, grid_type="web")
    np.testing.assert_allclose(periodic.grid.axes[0], [0.15, 0.45, 0.75, 1.05])


def test_web_grid_evaluates_the_bounds_with_its_shortened_sides():
    spec = spec_1d(
        reaction="0",
        diffusion="1",
        ic="0",
        left={"type": "neumann", "value": "0"},
        right={"type": "neumann", "value": "0"},
    )
    spec["domain"]["bounds"] = [["-L_x/2", "-L_x/2 + 1"]]
    ode = discretise(Problem(spec), spacing=0.3, grid_type="web")
    # L_x is 0.9 there, so the domain starts at -0.45, as in the browser.
    np.testing.assert_allclose(ode.grid.axes[0], [-0.3, 0.0, 0.3], atol=1e-12)


def test_web_grid_converges_at_second_order():
    spec = spec_1d(
        reaction="0",
        diffusion="1",
        ic="cos(2*pi*x)",
        left={"type": "periodic"},
        right={"type": "periodic"},
    )
    spec["time"]["end"] = 0.01

    def error(h: float) -> float:
        ode = discretise(Problem(spec), spacing=h, grid_type="web")
        sol = solve(ode, rtol=1e-11, atol=1e-13)
        x = ode.grid.axes[0]
        exact = np.exp(-4 * np.pi**2 * sol.t[-1]) * np.cos(2 * np.pi * x)
        return float(np.abs(sol.fields["u"][-1] - exact).max())

    assert order([error(h) for h in (0.05, 0.025, 0.0125)]) == pytest.approx(2, abs=0.1)


def test_unknown_grid_types_are_refused():
    with pytest.raises(ValueError, match="mystery"):
        discretise(Problem(by_name("heat-1d")), grid_type="mystery")


def test_an_unstable_time_step_is_reported():
    ode = discretise(Problem(by_name("heat-1d")), spacing=0.05)
    with pytest.raises(RuntimeError, match="too large to be stable"):
        solve(ode, method="forwardEuler", dt=0.01, t_end=10)

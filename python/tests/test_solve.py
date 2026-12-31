import copy

import numpy as np
import pytest
from conftest import EXAMPLES, FIXTURES, load

from visualpde_research import Problem, discretise, integration, solve


def by_name(name: str) -> dict:
    return load(next(p for p in EXAMPLES if p.stem == name))


def spec_1d(reaction: str, diffusion: str, ic: str, left: dict, right: dict) -> dict:
    return {
        "specVersion": "0.1.4",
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
    assert ode.jac_sparsity is not None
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
    assert solve(ode, method="ETDRK4", atol=0).options["atol"] == 0
    with pytest.raises(ValueError, match="absolute tolerance above zero"):
        solve(ode, atol=0)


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


NEUMANN = {"type": "neumann", "value": "0"}
PERIODIC = {"type": "periodic"}


def species(name: str, reaction: str, ic: str, sides: dict | list[dict], kind="dynamic") -> dict:
    """Return a species with the same condition on both sides, or one for each of [left, right]."""
    left, right = sides if isinstance(sides, list) else (sides, sides)
    return {
        "name": name,
        "kind": kind,
        "reaction": reaction,
        "initialCondition": ic,
        "boundaryConditions": {"left": left, "right": right},
    }


def system_1d(species: list[dict], diffusion: list[list[str]], end: float) -> dict:
    return {
        "specVersion": "0.1.4",
        "domain": {"dimension": 1, "shape": "box", "bounds": [[0, 1]]},
        "species": species,
        "diffusion": diffusion,
        "time": {"start": 0, "end": end},
    }


def test_biharmonic_through_an_algebraic_species_converges_at_second_order():
    # u_t = -w_xx with w = u_xx, so cos(kx) decays at the rate k^4.
    spec = system_1d(
        [
            species("u", "0", "cos(2*pi*x)", PERIODIC),
            species("w", "0", "0", PERIODIC, "algebraic"),
        ],
        [["0", "-1"], ["1", "0"]],
        end=5e-4,
    )

    def exact(t, x):
        return np.exp(-((2 * np.pi) ** 4) * t) * np.cos(2 * np.pi * x)

    assert order([max_error(spec, h, exact) for h in (0.1, 0.05, 0.025)]) == pytest.approx(
        2, abs=0.1
    )


def test_algebraic_species_are_evaluated_in_the_order_they_depend_on_each_other():
    # a needs b, which is listed after it. b's timescale divides its equation.
    b = species("b", "4*u", "0", NEUMANN, "algebraic") | {"timescale": "2"}
    spec = system_1d(
        [species("u", "-a", "1", NEUMANN), species("a", "b + 1", "0", NEUMANN, "algebraic"), b],
        [["0"] * 3] * 3,
        end=1,
    )
    ode = discretise(Problem(spec), spacing=0.25)
    np.testing.assert_allclose(ode.fields(0.0, ode.y0)["a"], 3)
    np.testing.assert_allclose(ode.rhs(0.0, ode.y0), -3)


def test_algebraic_species_that_depend_on_each_other_in_a_cycle_are_refused():
    spec = system_1d(
        [
            species("u", "-a", "1", NEUMANN),
            species("a", "b", "0", NEUMANN, "algebraic"),
            species("b", "a_x", "0", NEUMANN, "algebraic"),
        ],
        [["0"] * 3] * 3,
        end=1,
    )
    with pytest.raises(ValueError, match=r"cycle: \['a', 'b'\]"):
        discretise(Problem(spec), spacing=0.25)


def test_periodic_species_forced_by_one_that_is_not_converges_at_second_order():
    # u_t = u_xx + c with c = x, whose Fourier series jumps where u joins up.
    spec = system_1d(
        [species("u", "c", "0", PERIODIC), species("c", "0", "x", NEUMANN)],
        [["1", "0"], ["0", "0"]],
        end=0.05,
    )

    def exact(t, x):
        n = np.arange(1, 2000)[:, None]
        rate = (2 * np.pi * n) ** 2
        modes = np.sin(2 * np.pi * n * x) / (np.pi * n) * (1 - np.exp(-rate * t)) / rate
        return t / 2 - modes.sum(axis=0)

    assert order([max_error(spec, h, exact) for h in (0.1, 0.05, 0.025)]) == pytest.approx(
        2, abs=0.1
    )


def test_web_grid_wraps_a_periodic_species_beside_one_that_is_not():
    def rate(other: dict) -> np.ndarray:
        spec = system_1d(
            [species("u", "u_x", "sin(2*pi*x) + x", PERIODIC), species("c", "0", "0", other)],
            [["1 + u", "0"], ["0", "0"]],
            end=1,
        )
        ode = discretise(Problem(spec), spacing=0.1, grid_type="web")
        assert ode.y0.size == 20
        return ode.rhs(0.0, ode.y0)[:10]

    np.testing.assert_allclose(rate(NEUMANN), rate(PERIODIC), rtol=1e-12)


def masked(spec: dict, indicator: str) -> dict:
    spec = copy.deepcopy(spec)
    spec["domain"] |= {"shape": "mask", "mask": {"indicator": indicator}}
    return spec


@pytest.mark.parametrize(
    ("side", "diffusion", "indicator"),
    [
        # Nodes are 0.1 apart. Neumann and Robin conditions act on the last node inside, and
        # Dirichlet values on the first node outside, so each mask gives the box [0, 0.5].
        ({"type": "neumann", "value": "1 + t"}, "1 + u", "x < 0.55"),
        ({"type": "robin", "value": "1 - u"}, "1 + u", "0.55 - x"),
        # Coefficients aren't read outside, so only a uniform one matches exactly.
        ({"type": "dirichlet", "value": "2 + t"}, "3", "x < 0.45"),
    ],
)
def test_mask_that_cuts_a_box_gives_the_smaller_box(side, diffusion, indicator):
    spec = system_1d([species("u", "u*u_x", "2 + x", side)], [[diffusion]], end=0.1)
    whole = solve(discretise(Problem(masked(spec, indicator)), spacing=0.1), rtol=1e-9)
    spec["domain"]["bounds"] = [[0, 0.5]]
    half = solve(discretise(Problem(spec), spacing=0.1), rtol=1e-9)
    np.testing.assert_allclose(whole.fields["u"][:, :6], half.fields["u"], rtol=1e-7)


def test_neumann_mask_one_node_wide_balances_the_two_fluxes():
    # A single node is a cell of width h, gaining (g_left + g_right)/h.
    sides = [{"type": "neumann", "value": "1"}, {"type": "neumann", "value": "2"}]
    spec = system_1d([species("u", "0", "5", sides)], [["3"]], end=1)
    ode = discretise(Problem(masked(spec, "abs(x - 0.5) < 0.05")), spacing=0.1)
    np.testing.assert_allclose(ode.rhs(0.0, ode.y0), [3 * (1 + 2) / 0.1])


def disk(side: dict, reaction: str = "0", ic: str = "1") -> dict:
    spec = spec_1d(reaction, "1", ic, side, side)
    spec["species"][0]["boundaryConditions"] |= {"bottom": side, "top": side}
    spec["domain"] = {"dimension": 2, "bounds": [[-1, 1], [-1, 1]]}
    return masked(spec, "0.64 - x^2 - y^2")


def test_heat_in_a_masked_disk_converges():
    # J_0(kr) decays at the rate k^2 when its first zero is on the boundary.
    spec = disk({"type": "dirichlet", "value": "0"}, ic="1 - (x^2 + y^2)/0.64")
    spec["time"]["end"] = 0.3
    rates = []
    for h in (0.1, 0.05, 0.025):
        sol = solve(discretise(Problem(spec), spacing=h), output_times=[0.2, 0.3], method="BDF")
        u = sol.fields["u"].max(axis=(1, 2))
        rates.append(np.log(u[0] / u[1]) / 0.1)
    errors = np.abs(np.array(rates) - (2.404825557695773 / 0.8) ** 2)
    # The staircase puts the boundary within a grid step of the circle.
    assert errors[2] < errors[0] / 2
    assert errors[2] < 0.05 * rates[2]


def test_insulated_masked_disk_keeps_a_uniform_state():
    ode = discretise(Problem(disk(NEUMANN)), spacing=0.1)
    np.testing.assert_array_equal(ode.rhs(0.0, ode.y0), 0)
    u = ode.fields(0.0, ode.y0)["u"]
    assert u.sum() == ode.y0.size and u[0, 0] == 0


def test_masks_may_use_a_species_that_never_changes():
    spec = system_1d(
        [
            species("u", "0", "1", {"type": "dirichlet", "value": "0"}),
            species("w", "0", "H(x - 0.5)", {"type": "dirichlet", "value": "w"}),
        ],
        [["1", "0"], ["0", "0"]],
        end=1,
    )
    ode = discretise(Problem(masked(spec, "w < 0.4")), spacing=0.1)
    fields = ode.fields(0.0, ode.y0)
    np.testing.assert_allclose(fields["u"], [0, 1, 1, 1, 1, 0, 0, 0, 0, 0, 0])
    np.testing.assert_allclose(fields["w"], [0, 0, 0, 0, 0, 0.5, 1, 1, 1, 1, 1])


@pytest.mark.parametrize(
    ("sides", "indicator", "error", "message"),
    [
        (NEUMANN, "u_x < 2", NotImplementedError, r"only the coordinates.*\['u_x'\]"),
        (PERIODIC, "x < 0.5", NotImplementedError, "periodic"),
        ([{"type": "dirichlet", "value": "0"}, NEUMANN], "x", NotImplementedError, "every side"),
        (NEUMANN, "-1", ValueError, "no grid nodes"),
    ],
)
def test_unsupported_masks_are_refused(sides, indicator, error, message):
    spec = system_1d([species("u", "-u", "1", sides)], [["1"]], end=1)
    with pytest.raises(error, match=message):
        discretise(Problem(masked(spec, indicator)), spacing=0.1)


def test_jacobian_sparsity_covers_algebraic_species_and_mixed_periodicity():
    spec = by_name("gray-scott-2d")
    spec["domain"]["bounds"] = [[0, 1], [0, 1.2]]
    u, v = spec["species"]
    w = copy.deepcopy(u) | {"name": "w", "kind": "algebraic", "reaction": "u_x*v"}
    u |= {"reaction": "w_y*v + x", "initialCondition": "x*y + sin(3*x)"}
    v |= {"reaction": "u*w", "initialCondition": "1 + x*y^2"}
    for side in ("left", "right"):
        v["boundaryConditions"][side] = {"type": "robin", "value": "u - v"}
        w["boundaryConditions"][side] = {"type": "neumann", "value": "u"}
    spec["species"].append(w)
    spec["diffusion"] = [["1", "0", "u"], ["0.1*w", "1", "0"], ["1", "v", "0"]]
    assert numerical_jacobian_outside_pattern(spec, 0.2) == 0


def test_jacobian_sparsity_covers_a_masked_domain():
    spec = disk({"type": "robin", "value": "-u^2"}, reaction="u*u_x", ic="1 + x*y")
    spec["diffusion"] = [["1 + u_y^2"]]
    assert numerical_jacobian_outside_pattern(spec, 0.2) == 0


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


# Conway is a cellular automaton, not a PDE: v is given by its own last value.
MODELS = [p for p in FIXTURES if p.stem != "Conway"]


@pytest.mark.parametrize("path", MODELS, ids=lambda p: p.stem)
def test_fixtures_take_finite_steps_as_in_the_browser(path):
    """ADR 0004: each supported fixture takes a few steps on the web's grid, scheme and step."""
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


def test_most_fixtures_are_supported():
    supported = 0
    for path in MODELS:
        try:
            discretise(Problem(load(path)))
        except NotImplementedError:
            continue
        supported += 1
    assert supported >= 224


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


@pytest.mark.parametrize("dt", [0, -1])
@pytest.mark.parametrize("method", ["forwardEuler", "symplectic"])
def test_time_steps_must_be_positive(method, dt):
    pair = [species("u", "v", "1", NEUMANN), species("v", "-u", "0", NEUMANN)]
    spec = system_1d(pair, [["0", "0"], ["0", "0"]], 1)
    with pytest.raises(ValueError, match=f"must be positive, not {dt}"):
        solve(discretise(Problem(spec), spacing=0.5), method=method, dt=dt)


@pytest.mark.parametrize("method", ["RK45", "BDF", "ETDRK4", "rungeKutta4"])
def test_a_solve_can_end_at_its_start(method):
    ode = discretise(Problem(by_name("heat-1d")), spacing=0.1)
    sol = solve(ode, method=method, t_end=0, output_times=[0], dt=0.1)
    np.testing.assert_array_equal(sol.fields["T"], ode.fields(0, ode.y0)["T"][np.newaxis])


@pytest.mark.parametrize("method", ["RK45", "BDF"])
def test_rates_that_are_undefined_from_the_start_are_reported(method):
    spec = spec_1d("sqrt(u)", "0.1", "x - 1", NEUMANN, NEUMANN)
    with pytest.raises(RuntimeError, match="aren't finite"), np.errstate(invalid="ignore"):
        solve(discretise(Problem(spec), spacing=0.1), method=method)


def solve_with_bdf(spec: dict, monkeypatch, iterative_from: int):
    """Solve on a 2D grid, and return the solution and the number of factorisations."""
    factorised = []
    splu = integration.splu
    monkeypatch.setattr(integration, "splu", lambda *a, **k: factorised.append(1) or splu(*a, **k))
    monkeypatch.setattr(integration, "_ITERATIVE_FROM", iterative_from)
    sol = solve(discretise(Problem(spec), spacing=2), method="BDF", t_end=50, output_times=[50])
    return sol.fields["u"], len(factorised)


def test_bdf_solves_iteratively_on_large_grids(monkeypatch):
    spec = by_name("gray-scott-2d")
    iterative, count = solve_with_bdf(spec, monkeypatch, iterative_from=0)
    direct, usual_count = solve_with_bdf(spec, monkeypatch, iterative_from=10**9)
    assert count < usual_count / 4
    np.testing.assert_allclose(iterative, direct, atol=1e-4)


def test_bdf_factorises_where_iterating_fails(monkeypatch):
    spec = by_name("gray-scott-2d")
    direct, _ = solve_with_bdf(spec, monkeypatch, iterative_from=10**9)
    monkeypatch.setattr(integration, "gmres", lambda matrix, b, **options: (b, 1))
    fallen_back, count = solve_with_bdf(spec, monkeypatch, iterative_from=0)
    assert count > 0
    np.testing.assert_allclose(fallen_back, direct, atol=1e-4)


def test_only_etdrk4_works_without_an_absolute_tolerance():
    ode = discretise(Problem(by_name("heat-1d")), spacing=0.1)
    solve(ode, method="ETDRK4", atol=0)
    for method, rtol in (("RK45", 1e-6), ("ETDRK4", 0)):
        with pytest.raises(ValueError, match="absolute tolerance above zero"):
            solve(ode, method=method, rtol=rtol, atol=0)

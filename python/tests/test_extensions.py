"""The extensions a spec may list in `features` (spec/README.md, docs/decisions/0011)."""

import base64
import copy
import io

import numpy as np
import pytest
from PIL import Image
from test_solve import NEUMANN, PERIODIC, masked, max_error, order, species, system_1d

from visualpde_research import Problem, convergence_test, discretise, solve


def single(reaction: str, ic: str, sides=NEUMANN, diffusion: str = "0", end: float = 1) -> dict:
    return system_1d([species("u", reaction, ic, sides)], [[diffusion]], end)


def initial(spec: dict, spacing: float, grid_type: str = "vertex", name: str = "u") -> np.ndarray:
    ode = discretise(Problem(copy.deepcopy(spec)), spacing=spacing, grid_type=grid_type)
    return ode.fields(ode.t0, ode.y0)[name]


def rate(spec: dict, spacing: float, grid_type: str = "vertex") -> np.ndarray:
    ode = discretise(Problem(spec), spacing=spacing, grid_type=grid_type)
    return ode.rhs(ode.t0, ode.y0)


def in_2d(spec: dict) -> dict:
    spec["domain"] = {"dimension": 2, "shape": "box", "bounds": [[0, 2], [0, 1]]}
    for s in spec["species"]:
        s["boundaryConditions"] |= {"bottom": NEUMANN, "top": NEUMANN}
    return spec


def test_random_fields_are_the_seeded_mersenne_twister_with_x_fastest():
    spec = in_2d(single("0", "RAND"))
    spec["discretisation"] = {"spacing": 0.5}
    spec["random"] = {"seed": 7}
    # MATLAB's RandStream("mt19937ar", Seed=7) gives the same sequence.
    expected = np.random.RandomState(7).random_sample(15).reshape(3, 5)
    np.testing.assert_array_equal(initial(spec, 0.5), expected)


def test_refining_the_grid_keeps_the_random_initial_condition():
    spec = single("0", "RANDN")
    spec["discretisation"] = {"spacing": 0.1}
    coarse, fine = initial(spec, 0.1), initial(spec, 0.05)
    np.testing.assert_allclose(fine[::2], coarse, rtol=1e-12)
    np.testing.assert_allclose(fine[1::2], (coarse[1:] + coarse[:-1]) / 2, rtol=1e-9)


def test_random_names_mean_one_field_each_and_the_numbered_ones_are_independent():
    spec = system_1d(
        [species("u", "0", "RANDN - RANDN_1", NEUMANN), species("v", "0", "RANDN_2", NEUMANN)],
        [["0", "0"], ["0", "0"]],
        end=1,
    )
    assert np.all(initial(spec, 0.001) == 0)
    v = initial(spec, 0.001, name="v")
    w = initial(single("0", "RANDN"), 0.001)
    assert abs(v.mean()) < 0.15 and abs(v.std() - 1) < 0.1
    assert abs(np.corrcoef(v[::10], w[::10])[0, 1]) < 0.35


def test_random_fields_outside_initial_conditions_are_refused():
    with pytest.raises(NotImplementedError, match="WhiteNoise"):
        rate(single("RAND", "0"), 0.1)


def png(pixels: list) -> str:
    out = io.BytesIO()
    Image.fromarray(np.array(pixels, dtype=np.uint8), "RGBA").save(out, "PNG")
    return "data:image/png;base64," + base64.b64encode(out.getvalue()).decode()


def test_images_are_sampled_at_the_nearest_pixel_with_the_first_row_at_the_top():
    red, green, blue, grey = [255, 0, 0, 255], [0, 255, 0, 255], [0, 0, 255, 0], [51, 51, 51, 255]
    spec = in_2d(single("0", "I_S"))
    spec["images"] = {"I_S": png([[red, green], [blue, grey]])}
    mean = initial(spec, 0.5)
    np.testing.assert_allclose(mean[0, [0, -1]], [1 / 3, 0.2])
    np.testing.assert_allclose(mean[-1, [0, -1]], [1 / 3, 1 / 3])
    spec["species"][0]["initialCondition"] = "I_SR + 2*I_SG + 4*I_SB + 8*I_SA"
    np.testing.assert_allclose(initial(spec, 0.5)[-1, [0, -1]], [9, 10])
    np.testing.assert_allclose(initial(spec, 0.5)[0, [0, -1]], [4, 0.2 * 7 + 8])
    # Points off the image take its edge.
    spec["species"][0]["initialCondition"] = "I_SR(x - 10, y + 10)"
    np.testing.assert_allclose(initial(spec, 0.5), 1)


def test_missing_images_are_refused():
    with pytest.raises(NotImplementedError, match="I_T"):
        rate(single("I_T", "0"), 0.1)


def test_integral_of_a_quadratic_is_the_trapezium_rule():
    # On the web grid it is the midpoint rule. A periodic axis counts its end node once.
    np.testing.assert_allclose(rate(single("Int(u^2)", "x"), 0.1), (1 + 0.01 / 2) / 3)
    np.testing.assert_allclose(rate(single("Int(u^2)", "x"), 0.1, "web"), (1 - 0.01 / 4) / 3)
    np.testing.assert_allclose(rate(single("Int(u)", "2", PERIODIC), 0.1, "web"), 2)


def test_nonlocal_logistic_growth_matches_its_exact_solution():
    spec = single("u*(1 - Int(u)/L_x)", "0.1", diffusion="1", end=2)
    exact = 1 / (1 + 9 * np.exp(-2))
    for method in ("RK45", "BDF"):
        sol = solve(discretise(Problem(spec), spacing=0.05), method=method, rtol=1e-8, atol=1e-10)
        np.testing.assert_allclose(sol.fields["u"][-1], exact, rtol=1e-6)


@pytest.mark.parametrize("grid_type", ["vertex", "web"])
def test_values_elsewhere_wrap_on_periodic_axes_and_stop_at_other_ends(grid_type):
    wave = rate(single("u[x + 2*dx, y] - u[x - 0.25, y]", "sin(2*pi*x)", PERIODIC), 0.05, grid_type)
    x = np.arange(20) * 0.05 + (0.025 if grid_type == "web" else 0)
    expected = np.sin(2 * np.pi * (x + 0.1)) - np.sin(2 * np.pi * (x - 0.25))
    np.testing.assert_allclose(wave, expected, atol=1e-12)
    ends = rate(single("u[x + 5, y]", "x"), 0.1, grid_type)
    np.testing.assert_allclose(ends, 0.95 if grid_type == "web" else 1)


def test_values_elsewhere_are_interpolated():
    np.testing.assert_allclose(rate(single("u[x/2, y]", "3*x"), 0.1), 1.5 * np.linspace(0, 1, 11))


@pytest.mark.parametrize(("name", "shift"), [("u_xb", -0.05), ("u_xf", 0.05)])
def test_one_sided_derivatives_of_a_quadratic(name, shift):
    # They are exact half a step away.
    x = np.linspace(0, 1, 11)
    np.testing.assert_allclose(rate(single(name, "x^2"), 0.1)[1:-1], 2 * (x[1:-1] + shift))


def test_ghost_values_replace_the_node_beyond_the_end():
    ghost = {"type": "ghost", "value": "v"}
    spec = system_1d(
        [species("u", "0", "1", ghost), species("v", "0", "3", NEUMANN)],
        [["1", "0"], ["0", "0"]],
        end=1,
    )
    np.testing.assert_allclose(rate(spec, 0.5)[:3], [(3 - 1) / 0.25, 0, (3 - 1) / 0.25])


def test_grid_spacing_and_the_outermost_nodes_have_names():
    np.testing.assert_allclose(
        rate(single("dx + exterior - interior", "0"), 0.25), [1.25, *3 * [-0.75], 1.25]
    )


def test_white_noise_has_the_variance_of_an_ornstein_uhlenbeck_process():
    # The mean over the domain obeys dm = -m dt + dW, as the noise has unit intensity.
    spec = single("-u + WhiteNoise", "0", PERIODIC, end=2000)
    ode = discretise(Problem(spec), spacing=0.25)
    sol = solve(ode, dt=0.02, output_times=np.arange(10, 2000, 2.0))
    assert sol.options["method"] == "forwardEuler"
    means = sol.fields["u"][:, :-1].mean(axis=1)
    assert means.var() == pytest.approx(0.5, rel=0.2)
    again = solve(ode, dt=0.02, output_times=[0, 10])
    np.testing.assert_array_equal(again.fields["u"][-1], sol.fields["u"][0])


def test_white_noise_needs_forward_euler_and_has_no_convergence_check():
    problem = Problem(single("WhiteNoise", "0"))
    with pytest.raises(ValueError, match="forwardEuler"):
        solve(discretise(problem, spacing=0.1), method="RK45")
    with pytest.raises(ValueError, match="White noise"):
        convergence_test(problem, spacings=[0.2, 0.1])


def test_a_growing_mask_starts_new_nodes_from_the_values_outside():
    # The boundary passes a node every 0.1. u = 2 outside, and grows at rate 1 inside.
    spec = masked(single("1", "0", {"type": "dirichlet", "value": "2"}), "x < 0.35 + t")
    ode = discretise(Problem(spec), spacing=0.1)
    sol = solve(ode, dt=0.01, output_times=[0, 0.2])
    np.testing.assert_allclose(sol.fields["u"][0], [2, 0, 0, 0, *7 * [2]])
    u = sol.fields["u"][-1]
    np.testing.assert_allclose(u[1:4], 0.2)
    assert 2.1 < u[4] < 2.2 and 2 < u[5] < 2.1
    np.testing.assert_allclose(u[6:], 2)
    with pytest.raises(ValueError, match="fixed-step"):
        solve(ode, method="BDF")


def test_parameters_may_refer_to_later_ones_but_not_in_a_cycle():
    spec = single("a", "0")
    spec["parameters"] = {"a": {"value": "2*b"}, "b": {"value": "3"}}
    np.testing.assert_allclose(rate(spec, 0.5), 6)
    spec["parameters"]["b"]["value"] = "a"
    with pytest.raises(ValueError, match="cycle"):
        rate(spec, 0.5)


def test_upwind_advection_converges_at_first_order():
    spec = single("-u_xb", "sin(2*pi*x)", PERIODIC, end=0.25)
    errors = [
        max_error(spec, h, lambda t, x: np.sin(2 * np.pi * (x - t))) for h in (0.02, 0.01, 0.005)
    ]
    assert order(errors) == pytest.approx(1, abs=0.1)


def test_integrals_cover_only_the_inside_of_a_mask():
    fixed = {"type": "dirichlet", "value": "0"}
    for integrand in ("1", "exterior + interior"):
        spec = masked(single(f"Int({integrand})", "1", fixed), "x < 0.45")
        # Four unknowns, as x = 0 is a Dirichlet node with half a cell.
        np.testing.assert_allclose(rate(spec, 0.1), [0.45] * 4)


def test_integrals_in_initial_conditions_are_refused():
    with pytest.raises(NotImplementedError, match="initial condition"):
        rate(single("0", "Int(x)"), 0.1)


def test_white_noise_inside_an_integral_is_still_noise():
    ode = discretise(Problem(single("Int(WhiteNoise)", "0", PERIODIC)), spacing=0.1)
    assert ode.noise is not None
    drawn = ode.noise()(0.1)
    expected = 0.1 * drawn["WhiteNoise"][:-1].sum()
    np.testing.assert_allclose(ode.rhs(0, ode.y0, drawn), expected)


@pytest.mark.parametrize("sides", [NEUMANN, PERIODIC])
def test_undefined_points_give_undefined_values(sides):
    assert np.isnan(rate(single("u[sqrt(u - 2), y]", "0", sides), 0.1)).all()


def test_undefined_coordinates_give_undefined_pixels():
    spec = in_2d(single("0", "I_S(sqrt(x - 0.4), y)"))
    spec["images"] = {"I_S": png([[[255, 255, 255, 255]]])}
    values = initial(spec, 0.5)
    assert np.isnan(values[:, 0]).all() and (values[:, 1:] == 1).all()


@pytest.mark.parametrize("text", ["u[x]", "u[x, y, x]", "u[u[x, y], y]"])
def test_malformed_points_are_refused(text):
    with pytest.raises(ValueError):
        rate(single(text, "0"), 0.1)


def test_images_in_2d_need_both_coordinates():
    spec = in_2d(single("0", "I_S(x)"))
    spec["images"] = {"I_S": png([[[0, 0, 0, 255]]])}
    with pytest.raises(ValueError, match="2 coordinates"):
        initial(spec, 0.5)


def saved_state(points: list[int], **values: np.ndarray) -> dict:
    """Return a spec's ``initialState``. The values are indexed [y, x], as fields are."""
    encoded = {k: base64.b64encode(v.astype("<f4").tobytes()).decode() for k, v in values.items()}
    return {"points": points, "values": encoded}


def test_a_saved_state_is_interpolated_between_the_centres_of_its_cells():
    spec = in_2d(single("0", "7"))
    x, y = np.meshgrid(0.125 + 0.25 * np.arange(8), 0.125 + 0.25 * np.arange(4))
    spec["initialState"] = saved_state([8, 4], u=x + 10 * y)
    spec["features"] = ["initialStateFile"]
    np.testing.assert_allclose(initial(spec, 0.25, "web"), x + 10 * y)
    x, y = np.meshgrid([0.125, 0.5, 1, 1.5, 1.875], [0.125, 0.5, 0.875])
    np.testing.assert_allclose(initial(spec, 0.5), x + 10 * y)


def test_species_left_out_of_a_saved_state_keep_their_initial_conditions():
    pair = [species("u", "0", "7", NEUMANN), species("v", "0", "8", NEUMANN)]
    spec = system_1d(pair, [["0", "0"], ["0", "0"]], 1)
    spec["initialState"] = saved_state([2], u=np.array([1.0, 3.0]))
    np.testing.assert_allclose(initial(spec, 0.25), [1, 1, 2, 3, 3])
    np.testing.assert_array_equal(initial(spec, 0.25, name="v"), 8)


def test_a_missing_or_misshapen_saved_state_is_refused():
    spec = single("0", "0") | {"features": ["initialStateFile"]}
    with pytest.raises(NotImplementedError, match="doesn't include the initial state"):
        initial(spec, 0.5)
    for points in ([3], [2, 1]):
        spec["initialState"] = saved_state([2], u=np.ones(2)) | {"points": points}
        with pytest.raises(ValueError, match="initial"):
            initial(spec, 0.5)

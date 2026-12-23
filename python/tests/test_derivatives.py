"""Derivatives of expressions, and equations that use the time step (docs/decisions/0018)."""

import numpy as np
import pytest
from test_extensions import in_2d, initial, rate, single
from test_solve import NEUMANN, PERIODIC, masked, species, system_1d

from visualpde_research import Problem, convergence_test, discretise, solve
from visualpde_research.expressions import numpy_function, parse_expression
from visualpde_research.integration import USE_DT

X = np.linspace(0, 1, 11)


def neumann(value: str) -> dict:
    return {"type": "neumann", "value": value}


def dirichlet(value: str) -> dict:
    return {"type": "dirichlet", "value": value}


def cubic_in_2d(reaction: str) -> dict:
    """Make a model of u = x^2 y^2 + x, with its own normal derivatives on each side."""
    spec = in_2d(single(reaction, "x^2*y^2 + x"))
    spec["species"][0]["boundaryConditions"] = {
        "left": neumann("-(2*x*y^2 + 1)"),
        "right": neumann("2*x*y^2 + 1"),
        "bottom": neumann("-2*x^2*y"),
        "top": neumann("2*x^2*y"),
    }
    return spec


@pytest.mark.parametrize("grid_type", ["vertex", "web"])
@pytest.mark.parametrize("sides", [NEUMANN, PERIODIC, dirichlet("1")])
@pytest.mark.parametrize(
    ("written", "same"),
    [
        ("(u)_x", "u_x"),
        ("(u)_xx", "u_xx"),
        ("(u)_xf", "u_xf"),
        ("(u)_xb", "u_xb"),
        ("(u)_xf2", "u_xf2"),
        ("(u_x)_x", "(u)_xx"),
        ("((u)_xf)_xb", "u_xx"),
        ("(3*u + x)_x", "3*u_x + 1"),
        ("(sin(x))_x", "sin(dx/2)/(dx/2)*cos(x)"),
        ("(u_xx)_xx", "u_xxxx"),
    ],
)
def test_ways_of_writing_a_derivative_agree(written, same, sides, grid_type):
    spec = single(f"{written} - ({same})", "cos(2*pi*x) + x*(1 - x)", sides)
    np.testing.assert_allclose(rate(spec, 0.1, grid_type), 0, atol=1e-8)


@pytest.mark.parametrize("grid_type", ["vertex", "web"])
@pytest.mark.parametrize("coefficient", ["1 + x", "1 + u^2"])
def test_the_flux_form_is_that_of_diffusion(coefficient, grid_type):
    # On a periodic domain, whose ends need no half cells. The coefficient is read between the
    # nodes, rather than averaged.
    def difference(spacing: float) -> float:
        wave = "2 + cos(2*pi*x)"
        written = rate(single(f"(({coefficient})*u_x)_x", wave, PERIODIC), spacing, grid_type)
        solved = rate(single("0", wave, PERIODIC, diffusion=coefficient), spacing, grid_type)
        inner = slice(1, -1) if coefficient == "1 + x" else slice(None)
        return np.abs(written - solved)[inner].max()

    assert difference(0.0125) < 1e-9 or np.log2(difference(0.025) / difference(0.0125)) > 1.9


def test_second_order_one_sided_derivatives_are_exact_for_quadratics_up_to_the_ends():
    sides = {"left": neumann("0"), "right": neumann("2")}
    for name in ("u_xf2", "u_xb2"):
        spec = single(name, "x^2")
        spec["species"][0]["boundaryConditions"] = sides
        np.testing.assert_allclose(rate(spec, 0.1), 2 * X, atol=1e-12)
    # Dirichlet values are extrapolated quadratically. v reads u's derivative at the ends.
    ends = {"left": dirichlet("0"), "right": dirichlet("1")}
    for name in ("u_xf2", "u_xb2", "(u)_xx + 2*x - 2"):
        spec = system_1d(
            [species("u", "0", "x^2", NEUMANN), species("v", name, "0", NEUMANN)],
            [["0", "0"], ["0", "0"]],
            end=1,
        )
        spec["species"][0]["boundaryConditions"] = ends
        np.testing.assert_allclose(rate(spec, 0.1)[9:], 2 * X, atol=1e-11)


@pytest.mark.parametrize("grid_type", ["vertex", "web"])
def test_mixed_derivatives_are_right_at_sides_and_corners(grid_type):
    if grid_type == "vertex":
        exact = rate(cubic_in_2d("4*x*y"), 0.25)
        np.testing.assert_allclose(rate(cubic_in_2d("u_xy"), 0.25), exact, atol=1e-10)
        np.testing.assert_allclose(rate(cubic_in_2d("(u_y)_x"), 0.25), exact, atol=1e-10)
        both = rate(cubic_in_2d("(x*u_y)_x - x*u_xy - u_y"), 0.25)
        np.testing.assert_allclose(both, rate(cubic_in_2d("0"), 0.25), atol=1.6 * 0.25**2)
    # A periodic axis meets another condition at its corners.
    spec = in_2d(single("u_xy", "sin(pi*x)*y^2"))
    spec["species"][0]["boundaryConditions"] = {
        "left": PERIODIC,
        "right": PERIODIC,
        "bottom": neumann("0"),
        "top": neumann("2*y*sin(pi*x)"),
    }
    if grid_type == "vertex":
        slope = np.sin(np.pi * 0.25) / 0.25
        spec["species"][0]["reaction"] = f"u_xy - {slope}*2*y*cos(pi*x)"
        np.testing.assert_allclose(rate(spec, 0.25), 0, atol=1e-10)
    else:
        assert np.isfinite(rate(spec, 0.25, "web")).all()


def test_derivatives_mirror_at_the_edge_of_a_mask():
    # The domain ends at the node at 0.4, where u = x^2 has slope 0.8.
    spec = masked(single("u_xf2 - 2*x", "x^2"), "x < 0.45")
    spec["species"][0]["boundaryConditions"] = {"left": neumann("0"), "right": neumann("0.8")}
    np.testing.assert_allclose(rate(spec, 0.1), 0, atol=1e-12)
    spec["species"][0]["reaction"] = "(u*u_x)_x"
    box = single("(u*u_x)_x", "x^2")
    box["domain"]["bounds"] = [[0, 0.4]]
    box["species"][0]["boundaryConditions"] = spec["species"][0]["boundaryConditions"]
    np.testing.assert_allclose(rate(spec, 0.1), rate(box, 0.1), atol=1e-12)


def test_derivatives_read_only_the_inside_of_a_mask():
    # A disc has nodes whose diagonal neighbour alone is outside, where the field is zero.
    spec = masked(in_2d(single("abs(u_xy) + abs((u)_xxyy)", "5")), "0.2 - (x - 1)^2 - (y - 0.5)^2")
    np.testing.assert_allclose(rate(spec, 0.1), 0, atol=1e-9)


def test_derivatives_move_the_coordinates_within_functions():
    moved = numpy_function(parse_expression("exp(-(x - 0.5)^2)"), ["x"])
    expected = (moved(X + 0.05) - moved(X - 0.05)) / 0.1
    np.testing.assert_allclose(rate(single("(exp(-(x - 0.5)^2))_x", "0"), 0.1), expected)
    # An initial condition may use them too, and so may a substitution.
    np.testing.assert_allclose(initial(single("0", "(exp(-(x - 0.5)^2))_x"), 0.1), expected)
    spec = single("(f)_x", "0")
    spec["substitutions"] = {"f": "Bump(0.5, 0, 0.4)"}
    centred = rate(spec, 0.1)
    np.testing.assert_allclose(centred, -centred[::-1], atol=1e-12)
    assert np.abs(centred).max() > 1
    # A value elsewhere is read elsewhere again, and an integral is the same everywhere.
    np.testing.assert_allclose(rate(single("(u[x/2, y])_x", "x"), 0.1)[1:-1], 0.5)
    np.testing.assert_allclose(rate(single("(x*Int(u))_x", "2"), 0.1), 2)


def test_jacobian_pattern_covers_derivatives_of_expressions():
    spec = in_2d(single("(u*(u_xx)_y)_x + u_yf2", "x*y", diffusion="1 + (u*u_x)_y"))
    ode = discretise(Problem(spec), spacing=0.125)
    y = np.sin(np.arange(1.0, ode.y0.size + 1) ** 2)
    base = ode.rhs(0, y)
    jac = np.array([ode.rhs(0, y + 1e-6 * e) - base for e in np.eye(y.size)]).T
    pattern = ode.jac_sparsity
    assert pattern is not None and pattern.nnz < 0.9 * y.size**2
    assert not np.any((jac != 0) & (pattern.toarray() == 0))


@pytest.mark.parametrize("method", ["RK45", "BDF"])
def test_a_nonlinear_diffusion_written_as_a_derivative_is_solved(method):
    # The Barenblatt solution of u_t = (u u_x)_x, before it reaches the ends.
    front = "max(1 - (x - 0.5)^2/(6*0.2^2)*6, 0)"
    end = 0.004
    spec = single("(u*u_x)_x", front, end=end)
    written = solve(discretise(Problem(spec), spacing=0.02), method=method).fields["u"][-1]
    spec = single("0", front, diffusion="u", end=end)
    solved = solve(discretise(Problem(spec), spacing=0.02), method=method).fields["u"][-1]
    np.testing.assert_allclose(written, solved, atol=1e-4)


@pytest.mark.parametrize(
    ("reaction", "error", "reason"),
    [
        ("(WhiteNoise)_x", ValueError, "Random fields"),
        ("(u)_y", ValueError, "no y"),
        ("u_xy", ValueError, "no y"),
        ("(u))_x", ValueError, "bracket"),
        ("(mystery)_x", ValueError, "mystery"),
    ],
)
def test_what_has_no_derivative_is_refused(reaction, error, reason):
    with pytest.raises(error, match=reason):
        rate(single(reaction, "0"), 0.1)


def test_boundary_values_and_spectral_methods_refuse_derivatives_of_species():
    with pytest.raises(ValueError, match="can't be used here"):
        rate(single("0", "0", neumann("(u^2)_x")), 0.1)
    for reaction in ("(u^2)_x", "u_xf2", "u_xxx"):
        with pytest.raises(NotImplementedError, match="Spectral"):
            discretise(Problem(single(reaction, "0")), space="spectral")


def test_clamp_and_smoothstep_are_those_of_glsl():
    names = ["s"]
    s = np.array([-1, 0, 0.25, 0.5, 1, 2])
    clamp = numpy_function(parse_expression("clamp(s, 0, 0.5)"), names)
    np.testing.assert_allclose(clamp(s), [0, 0, 0.25, 0.5, 0.5, 0.5])
    step = numpy_function(parse_expression("smoothstep(0, 1, s)"), names)
    np.testing.assert_allclose(step(s), [0, 0, 0.15625, 0.5, 1, 1])


def test_atan_of_two_numbers_is_the_angle_of_a_point():
    angle = numpy_function(parse_expression("atan(y, x) + atan(1)"), ["x", "y"])
    np.testing.assert_allclose(angle(-1.0, 1.0), np.pi)


def test_dt_is_the_length_of_each_step():
    # u' = dt adds h^2 in a step of length h. The outputs shorten some steps.
    ode = discretise(Problem(single("dt", "0")), spacing=0.5)
    for method in ("forwardEuler", "midpoint", "rungeKutta4", "adamsBashforth2"):
        sol = solve(ode, method=method, dt=0.1, output_times=[0.25, 1])
        slopes = [0.1**2 * 2 + 0.05**2, 0.1**2 * 9 + 0.05**2 * 2]
        if method != "adamsBashforth2":  # which also uses the last step's slope
            np.testing.assert_allclose(sol.fields["u"][:, 0], slopes, rtol=1e-9)
        assert sol.options["dt"] == 0.1


def test_relaxing_over_a_time_step_with_forward_euler_removes_everything():
    ode = discretise(Problem(single("-u/dt", "1 + x")), spacing=0.1)
    sol = solve(ode, method="forwardEuler", dt=0.03, output_times=[0, 0.05])
    np.testing.assert_allclose(sol.fields["u"][-1], 0, atol=1e-15)


def test_only_fixed_steps_solve_equations_that_use_them():
    spec = single("-u/dt", "1")
    ode = discretise(Problem(spec), spacing=0.1)
    assert ode.uses_dt
    assert solve(ode, dt=0.1).options["method"] == "rungeKutta4"
    for method in ("RK45", "BDF", "ETDRK4"):
        with pytest.raises(ValueError, match="fixed steps"):
            solve(ode, method=method)
    with pytest.raises(ValueError, match="pass its value"):
        ode.rhs(0, ode.y0)
    assert convergence_test(Problem(spec), [0.2, 0.1], dt=0.1).solutions[1].options["dt"] == 0.025
    # Neither an initial nor a boundary value has a step.
    for wrong in (single("0", "dt"), single("0", "0", neumann("dt"))):
        with pytest.raises(NotImplementedError, match="dt"):
            rate(wrong, 0.1)


def test_symplectic_steps_have_a_length_but_must_be_given_it():
    parts = [species("u", "v", "1", NEUMANN), species("v", "-u*(1 + dt)", "0", NEUMANN)]
    spec = system_1d(parts, [["0", "0"], ["0", "0"]], end=1)
    ode = discretise(Problem(spec), spacing=0.5)
    sol = solve(ode, method="symplectic", dt=0.01, output_times=[1])
    np.testing.assert_allclose(sol.fields["u"][-1], np.cos(np.sqrt(1.01)), rtol=1e-8)
    with pytest.raises(ValueError, match="pass dt"):
        solve(ode, method="symplectic")
    assert "symplectic" in USE_DT


def test_outputs_can_use_dt_when_the_steps_are_fixed():
    ode = discretise(Problem(single("0", "1")), spacing=0.5)
    wanted = {"scaled": {"expression": "u/dt", "reduce": "mean"}}
    sol = solve(ode, method="forwardEuler", dt=0.1, output_times=[1], quantities=wanted)
    np.testing.assert_allclose(sol.quantities["scaled"], 10)
    with pytest.raises(ValueError, match="fixed-step"):
        solve(ode, output_times=[1], quantities=wanted)


@pytest.mark.parametrize("name", ["dx", "WhiteNoise", "RAND"])
def test_parameters_shadow_built_in_names_in_derivatives(name):
    spec = single(f"({name}*x*u)_x + {name}*u", "x^2")
    spec["parameters"] = {name: {"value": "3"}}
    ode = discretise(Problem(spec), spacing=0.1)
    assert ode.noise is None
    x = X[1:-1]
    expected = 9 * x**2 + 1.5 * 0.1**2 + 3 * x**2
    np.testing.assert_allclose(ode.rhs(0, ode.y0)[1:-1], expected, atol=1e-12)

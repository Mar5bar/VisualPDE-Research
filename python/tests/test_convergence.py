import numpy as np
import pytest
from conftest import EXAMPLES, load

from visualpde_research import Problem, compare_solutions, convergence_test, discretise, solve


def heat() -> Problem:
    return Problem(load(next(p for p in EXAMPLES if p.stem == "heat-1d")))


def test_the_heat_equation_converges_at_second_order():
    result = convergence_test(heat(), [0.04, 0.02, 0.01], rtol=1e-11, atol=1e-13)
    assert result.differences["T"].shape == (2,)
    assert result.orders["T"] == pytest.approx([2], abs=0.1)
    assert np.all(result.rms_differences["T"] <= result.differences["T"])
    assert result.rms_orders["T"] == pytest.approx([2], abs=0.1)


def test_grids_needn_t_nest():
    # The vertex grids have 33, 67, 133 and 267 steps, so no grid's nodes contain another's.
    # Interpolating between them adds noise to the coarser orders.
    spacings = [0.03, 0.015, 0.0075, 0.00375]
    result = convergence_test(heat(), spacings, rtol=1e-12, atol=1e-14)
    assert [len(s.grid.axes[0]) - 1 for s in result.solutions] == [33, 67, 133, 267]
    assert result.orders["T"][-1] == pytest.approx(2, abs=0.05)


def heat_2d() -> Problem:
    # A rectangle, so that swapping the axes anywhere would fail.
    spec = load(next(p for p in EXAMPLES if p.stem == "heat-1d"))
    spec["domain"] = {"dimension": 2, "shape": "box", "bounds": [[0, 1], [0, 2]]}
    species = spec["species"][0]
    species["initialCondition"] = "cos(m*pi*x/L_x)*cos(pi*y/L_y)"
    neumann = {"type": "neumann", "value": "0"}
    species["boundaryConditions"] = dict.fromkeys(("left", "right", "bottom", "top"), neumann)
    return Problem(spec)


def test_rectangles_converge_at_second_order():
    result = convergence_test(heat_2d(), [0.1, 0.05, 0.025], rtol=1e-11, atol=1e-13)
    assert result.solutions[0].fields["T"].shape[1:] == (21, 11)
    assert result.orders["T"] == pytest.approx([2], abs=0.1)


def test_web_grids_refine_the_spec_s_spacing_exactly():
    # Measured from the nodes, 0.2 on [0, 5] is 0.20000000000000004, and refining that
    # would give 49 and 99 cells.
    problem = heat()
    problem.spec["domain"]["bounds"] = [[0, 5]]
    problem.spec["discretisation"]["spacing"] = 0.2
    result = convergence_test(problem, grid_type="web", rtol=1e-8, atol=1e-10)
    assert [len(s.grid.axes[0]) for s in result.solutions] == [25, 50, 100]


def test_fixed_step_schemes_scale_dt_with_the_square_of_the_spacing():
    result = convergence_test(heat(), [0.04, 0.02, 0.01], method="forwardEuler", dt=4e-4)
    assert [s.options["dt"] for s in result.solutions] == pytest.approx([4e-4, 1e-4, 2.5e-5])
    assert result.orders["T"] == pytest.approx([2], abs=0.1)


def test_spacings_default_to_the_spec_s_halved_twice():
    problem = heat()
    problem.spec["discretisation"]["spacing"] = 0.05
    result = convergence_test(problem, rtol=1e-8, atol=1e-10)
    assert result.spacings == pytest.approx([0.05, 0.025, 0.0125])  # 20, 40 and 80 steps


@pytest.mark.parametrize("spacings", [[0.1], [0.05, 0.1], [0.1, 0], [0.1, 0.1]])
def test_spacings_must_decrease(spacings):
    with pytest.raises(ValueError, match="decreasing"):
        convergence_test(heat(), spacings)


def test_solutions_must_end_together():
    ode = discretise(heat(), spacing=0.1)
    early, late = (solve(ode, t_end=end) for end in (0.05, 0.1))
    with pytest.raises(ValueError, match="different times"):
        compare_solutions(ode.problem, [early, late])


def test_an_exact_solution_has_no_differences():
    # With k = 1, u = x^2 + 2t is exact for second-order finite differences, so every
    # difference is zero.
    spec = load(next(p for p in EXAMPLES if p.stem == "heat-1d"))
    spec["species"][0]["initialCondition"] = "x^2"
    spec["species"][0]["boundaryConditions"]["right"]["value"] = "2"
    result = convergence_test(Problem(spec), [0.1, 0.05, 0.025], rtol=1e-12, atol=1e-14)
    assert np.all(result.differences["T"] < 1e-9)

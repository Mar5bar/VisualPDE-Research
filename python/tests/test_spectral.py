"""Spectral space and the exponential integrator (docs/decisions/0013)."""

import dataclasses

import numpy as np
import pytest
from conftest import EXAMPLES, load

from visualpde_research import Problem, convergence_test, discretise, solve
from visualpde_research.spectral import derivative, from_modes, tail, to_modes

SIDES = ("left", "right", "bottom", "top")
KINDS = {
    "periodic": {"type": "periodic"},
    "neumann": {"type": "neumann", "value": "0"},
    "dirichlet": {"type": "dirichlet", "value": "0"},
}


def model(species: dict, bounds: list, diffusion: list, end: float = 0.5) -> dict:
    """Make a spec from {name: (reaction, initial condition, conditions along each axis)}."""
    return {
        "specVersion": "0.1.4",
        "domain": {"dimension": len(bounds), "shape": "box", "bounds": bounds},
        "species": [
            {
                "name": name,
                "kind": "dynamic",
                "reaction": reaction,
                "initialCondition": initial,
                "boundaryConditions": {
                    side: KINDS[kinds[k // 2]] if isinstance(kinds[k // 2], str) else kinds[k // 2]
                    for k, side in enumerate(SIDES[: 2 * len(bounds)])
                },
            }
            for name, (reaction, initial, kinds) in species.items()
        ],
        "diffusion": diffusion,
        "time": {"start": 0, "end": end},
    }


def solved(spec: dict, spacing: float, method: str, space: str = "spectral", tol: float = 1e-10):
    ode = discretise(Problem(spec), spacing=spacing, space=space)
    return solve(ode, method=method, output_times=[0, spec["time"]["end"]], rtol=tol, atol=tol)


def count_evaluations(ode, **options) -> int:
    calls = []

    def rhs(t, y):
        calls.append(t)
        return ode.rhs(t, y)

    solve(dataclasses.replace(ode, rhs=rhs), **options)
    return len(calls)


@pytest.mark.parametrize("steps", [8, 9])
@pytest.mark.parametrize(
    ("symmetry", "f", "df"),
    [
        ("periodic", lambda x: np.sin(2 * x), lambda x: 2 * np.cos(2 * x)),
        ("even", lambda x: np.cos(1.5 * x), lambda x: -1.5 * np.sin(1.5 * x)),
        ("odd", lambda x: np.sin(1.5 * x), lambda x: 1.5 * np.cos(1.5 * x)),
    ],
)
def test_derivatives_of_modes_are_exact(symmetry, f, df, steps):
    x = np.linspace(0, 2 * np.pi, steps + 1)
    h = x[1]
    u = np.stack([f(x), 2 * f(x)])
    np.testing.assert_allclose(derivative(u, 1, symmetry, h, 1)[1], 2 * df(x), atol=1e-13)
    second = derivative(u, 1, symmetry, h, 2)[0]
    np.testing.assert_allclose(
        second, -((2 if symmetry == "periodic" else 1.5) ** 2) * f(x), atol=1e-12
    )


@pytest.mark.parametrize("symmetries", [["periodic", "even"], ["odd", "periodic"], ["even", "odd"]])
def test_transforms_invert(symmetries):
    u = np.random.default_rng(1).random((6, 7))
    np.testing.assert_allclose(
        from_modes(to_modes(u, symmetries), symmetries, u.shape), u, atol=1e-14
    )


@pytest.mark.parametrize("method", ["RK45", "ETDRK4"])
@pytest.mark.parametrize(
    ("kinds", "shape"),
    [
        (("periodic", "dirichlet"), lambda x, y: np.cos(2 * np.pi * x) * np.sin(2 * np.pi * y)),
        (("neumann", "periodic"), lambda x, y: np.cos(2 * np.pi * x) * np.sin(2 * np.pi * y)),
        (("dirichlet", "neumann"), lambda x, y: np.sin(2 * np.pi * x) * np.cos(2 * np.pi * y)),
    ],
)
def test_the_heat_equation_is_exact_on_a_coarse_grid(kinds, shape, method):
    names = ["cos" if shape(0, 0.25) or shape(0, 0) else "sin", "cos" if shape(0.25, 0) else "sin"]
    initial = f"{names[0]}(2*pi*x)*{names[1]}(2*pi*y)"
    spec = model({"u": ("0", initial, kinds)}, [[0, 1], [0, 2]], [[["0.1", "0.05"]]])
    sol = solved(spec, 0.125, method)
    c = sol.grid.coordinates()
    exact = np.exp(-4 * np.pi**2 * 0.15 * 0.5) * shape(c["x"], c["y"])
    np.testing.assert_allclose(sol.fields["u"][-1], exact, atol=1e-9)


@pytest.mark.parametrize(
    ("reaction", "diffusion", "exact"),
    [
        # Diffusion and advection that vary in space, and a derivative in a coefficient.
        ("exp(-t)*(sin(x) + sin(2*x))", "2 + cos(x)", lambda t, x: np.exp(-t) * np.sin(x)),
        ("-u_x + 0.1*u + 0.1*u_xx", "0", lambda t, x: np.sin(x - t)),
    ],
)
def test_smooth_periodic_problems_are_solved_to_the_tolerance(reaction, diffusion, exact):
    spec = model({"u": (reaction, "sin(x)", ["periodic"])}, [[0, "2*pi"]], [[diffusion]])
    sol = solved(spec, 0.4, "RK45")
    x = sol.grid.axes[0]
    np.testing.assert_allclose(sol.fields["u"][-1], exact(0.5, x), atol=1e-8)


def test_spectral_solutions_converge_faster_than_any_fixed_order():
    spec = model({"u": ("u - u^3", "0.3*cos(pi*x) + 0.2", ["neumann"])}, [[0, 1]], [["0.01"]], 2)
    options = {"spacings": [1 / 4, 1 / 8, 1 / 16], "rtol": 1e-11, "atol": 1e-11}
    result = convergence_test(Problem(spec), space="spectral", method="ETDRK4", **options)
    assert result.orders["u"][-1] > 6


@pytest.mark.parametrize(
    "ends",
    [
        "periodic",
        "neumann",
        "dirichlet",
        {"type": "neumann", "value": "0.5"},
        {"type": "dirichlet", "value": "1 + 0.1*t"},
    ],
    ids=str,
)
def test_etdrk4_agrees_with_rk45_on_finite_differences(ends):
    spec = model(
        {
            "u": ("0.1 - u + u^2*v", "1 + 0.1*cos(2*pi*x)", [ends]),
            "v": ("0.9 - u^2*v", "0.9", ["neumann"]),
        },
        [[0, 1]],
        [["0.05", "0"], ["0", "0.5"]],
    )
    ours = solved(spec, 0.05, "ETDRK4", "finiteDifference", 1e-8)
    theirs = solved(spec, 0.05, "RK45", "finiteDifference", 1e-10)
    for name in "uv":
        np.testing.assert_allclose(ours.fields[name], theirs.fields[name], atol=1e-6)


@pytest.mark.parametrize("space", ["finiteDifference", "spectral"])
def test_etdrk4_treats_cross_diffusion_exactly(space):
    # The second matrix's eigenvalues are complex.
    for matrix in ([["1", "0.5"], ["0.2", "0.4"]], [["1", "-2"], ["2", "1"]]):
        spec = model(
            {
                "u": ("-u*v", "1 + cos(pi*x)", ["neumann"]),
                "v": ("u - v", "cos(2*pi*x)", ["neumann"]),
            },
            [[0, 1]],
            matrix,
            0.1,
        )
        ours, theirs = (solved(spec, 0.05, m, space, 1e-9) for m in ("ETDRK4", "RK45"))
        np.testing.assert_allclose(ours.fields["v"], theirs.fields["v"], atol=1e-7)


def test_etdrk4_takes_far_fewer_steps_when_diffusion_is_stiff():
    spec = model({"u": ("u - u^3", "0.1*cos(pi*x)", ["neumann"])}, [[0, 1]], [["1"]], 2)
    ode = discretise(Problem(spec), spacing=0.02)
    ours = count_evaluations(ode, method="ETDRK4", output_times=[2])
    assert ours < count_evaluations(ode, method="RK45", output_times=[2]) / 50


def test_etdrk4_meets_uneven_output_times_and_reports_a_blow_up():
    spec = model({"u": ("u", "1", ["periodic"])}, [[0, 1]], [["1"]], 3)
    ode = discretise(Problem(spec), spacing=0.25, space="spectral")
    times = np.array([0, 0.1, 0.35, 2.9, 3])
    sol = solve(ode, method="ETDRK4", output_times=times, rtol=1e-9, atol=1e-9)
    np.testing.assert_allclose(sol.fields["u"][:, 0], np.exp(times), rtol=1e-6)
    assert sol.options["space"] == "spectral" and sol.options["rtol"] == 1e-9
    spec["species"][0]["reaction"] = "u^2"
    with pytest.raises(RuntimeError, match="ETDRK4 failed at t = "):
        solve(discretise(Problem(spec), spacing=0.25), method="ETDRK4", t_end=2)


def refusals() -> list:
    line, box = [[0, 1]], [[0, 1], [0, 1]]
    robin = {"type": "robin", "value": "u"}
    mixed = model({"u": ("0", "x", ["neumann"])}, line, [["1"]])
    mixed["species"][0]["boundaryConditions"]["left"] = KINDS["dirichlet"]
    one = {"type": "dirichlet", "value": "1"}
    return [
        ("spectral", mixed, "left and right"),
        ("spectral", model({"u": ("0", "1", [one])}, line, [["1"]]), "both zero"),
        ("spectral", model({"u": ("0", "1", [robin])}, line, [["1"]]), "no-flux"),
        ("spectral", model({"u": ("u_xb", "1", ["periodic"])}, line, [["1"]]), "one-sided"),
        ("spectral", model({"u": ("u[0, 0]", "1", ["periodic"])}, line, [["1"]]), "elsewhere"),
        ("finiteDifference", mixed, "same type"),
        ("finiteDifference", model({"u": ("0", "1", [robin])}, line, [["1"]]), "same type"),
        ("finiteDifference", model({"u": ("0", "1", ["periodic"])}, line, [["u"]]), "that of u"),
        (
            "finiteDifference",
            model(
                {"u": ("0", "1", ["periodic"] * 2), "v": ("0", "1", ["neumann"] * 2)},
                box,
                [["1", "1"], ["0", "1"]],
            ),
            "cross-diffusion",
        ),
        (
            "finiteDifference",
            model(
                {"u": ("0", "1", ["periodic"]), "v": ("0", "1", ["periodic"])},
                line,
                [["1", "1"], ["0", "1"]],
            ),
            "diagonalisable",
        ),
    ]


@pytest.mark.parametrize(("space", "spec", "reason"), refusals())
def test_problems_that_do_not_suit_are_refused_with_the_reason(space, spec, reason):
    with pytest.raises(NotImplementedError, match=reason):
        solve(discretise(Problem(spec), spacing=0.1, space=space), method="ETDRK4")


@pytest.mark.parametrize("space", ["finiteDifference", "spectral"])
def test_total_mass_is_conserved_when_the_reactions_cancel(space):
    species = {
        "u": ("-u^2*v + 0.1*v", "1 + 0.5*cos(pi*x)", ["neumann"]),
        "v": ("u^2*v - 0.1*v", "1 + 0.3*cos(2*pi*x)", ["neumann"]),
    }
    spec = model(species, [[0, 1]], [["0.01", "0"], ["0", "1"]], 5)
    ode = discretise(Problem(spec), spacing=0.05, space=space)
    mass = {"mass": {"expression": "u + v", "reduce": "integral"}}
    sol = solve(ode, method="ETDRK4", quantities=mass)
    np.testing.assert_allclose(sol.quantities["mass"], 2, rtol=1e-13)


def test_implicit_methods_are_refused_in_spectral_space():
    ode = discretise(
        Problem(model({"u": ("0", "1", ["periodic"])}, [[0, 1]], [["1"]])), space="spectral"
    )
    with pytest.raises(ValueError, match="too slow"):
        solve(ode, method="BDF")


def test_the_tail_shows_whether_a_grid_resolves_a_field():
    x = np.linspace(0, 1, 33)
    assert tail(np.cos(np.pi * x), ["even"]) < 1e-12
    assert tail(np.tanh((x - 0.5) / 0.005), ["even"]) > 1e-3
    assert tail(np.zeros(33), ["odd"]) == 0
    assert tail(1000 + np.tanh((x - 0.5) / 0.005), ["even"]) > 1e-3
    assert tail(np.full(33, 7.0), ["even"]) == 0


def test_gray_scott_agrees_with_finite_differences():
    spec = load(next(p for p in EXAMPLES if p.stem == "gray-scott-2d"))
    # The example's spots have sharp edges, which take a finer grid than this test can afford.
    spec["species"][0]["initialCondition"] = "1 - 0.5*Gauss(L_x/2, L_y/2, 8)*400"
    spec["species"][1]["initialCondition"] = "0.25*Gauss(L_x/2, L_y/2, 8)*400"
    fine = solve(discretise(Problem(spec), spacing=1), method="RK45", output_times=[20])
    ours = solve(
        discretise(Problem(spec), spacing=2, space="spectral"), method="ETDRK4", output_times=[20]
    )
    np.testing.assert_allclose(ours.fields["u"][0], fine.fields["u"][0][::2, ::2], atol=1e-3)


@pytest.mark.parametrize("kind", ["neumann", "periodic"])
def test_varying_diffusion_damps_the_finest_mode(kind):
    spec = model({"u": ("0", "cos(16*pi*x)", [kind])}, [[0, 1]], [["0.1*(1 + 0.5*cos(2*pi*x))"]])
    assert np.abs(solved(spec, 1 / 16, "RK45").fields["u"][-1]).max() < 1e-3


def test_etdrk4_keeps_exact_zeros():
    # Rounding would switch the reaction on where v is 0, and make the root of -1e-17.
    species = {
        "u": ("ind(v > 0) - u", "0", ["neumann"]),
        "v": ("-v^1.5", "H(x - 0.5)", ["neumann"]),
    }
    spec = model(species, [[0, 1]], [["0.01", "0"], ["0", "0"]])
    a, b = (solved(spec, 1 / 16, m, "finiteDifference", 1e-8) for m in ("RK45", "ETDRK4"))
    np.testing.assert_allclose(b.fields["u"], a.fields["u"], atol=1e-6)
    np.testing.assert_array_equal(b.fields["v"][-1][:8], 0)


@pytest.mark.parametrize("space", ["finiteDifference", "spectral"])
@pytest.mark.parametrize(("reaction", "initial", "end"), [("0", "1", 1), ("t", "0", 0.125)])
def test_etdrk4_can_start_from_a_steady_state(space, reaction, initial, end):
    spec = model({"u": (reaction, initial, ["neumann"])}, [[0, 1]], [["1"]])
    final = solved(spec, 0.25, "ETDRK4", space).fields["u"][-1]
    np.testing.assert_allclose(final, end, rtol=1e-9)


def test_etdrk4_couples_only_the_species_that_cross_diffuse():
    species = {
        "u": ("0", "cos(pi*x)", ["neumann"]),
        "v": ("0", "1 + cos(pi*x)", ["neumann"]),
        "w": ("0", "sin(2*pi*x)", ["periodic"]),
        "s": ("-s", "1", ["periodic"]),
    }
    diffusion = [["1", "0.5", "0", "0"], ["0.2", "1", "0", "0"], ["0", "0", "1", "0"], ["0"] * 4]
    spec = model(species, [[0, 1]], diffusion, end=0.1)
    spec["species"][3]["timescale"] = "1 + x"  # which doesn't matter without diffusion
    a, b = (solved(spec, 1 / 8, m, tol=1e-9) for m in ("RK45", "ETDRK4"))
    for name in species:
        np.testing.assert_allclose(b.fields[name], a.fields[name], atol=1e-7)


def test_spectral_checks_see_past_grids_that_do_not_nest():
    spec = model(
        {"u": ("0", "cos(3*pi*x)*cos(3*pi*y/1.05)", ["neumann", "neumann"])},
        [[0, 1], [0, 1.05]],
        [["0.01"]],
        end=0.1,
    )
    test = convergence_test(Problem(spec), [0.1, 0.05, 0.025], space="spectral", method="ETDRK4")
    assert test.differences["u"].max() < 1e-7


def test_a_solve_that_fails_at_once_says_so():
    # Spectral derivatives overshoot below zero at the jump, where the root is undefined.
    spec = model({"u": ("u^1.5", "H(x - 0.5)", ["neumann"])}, [[0, 1]], [["0.01"]])
    with (
        pytest.raises(RuntimeError, match="RK45 failed after t = 0"),
        np.errstate(invalid="ignore"),
    ):
        solved(spec, 1 / 32, "RK45")

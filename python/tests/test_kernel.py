"""The compiled loop against NumPy, which is the reference (docs/decisions/0019)."""

import copy

import numpy as np
import pytest
from conftest import FIXTURES, load
from test_extensions import single

from visualpde_research import Problem, SemiDiscrete, discretise, kernel, solve
from visualpde_research.expressions import FUNCTIONS

# Periodic along each side, as the copies of a corner on a periodic axis must agree.
DIRICHLET = {"type": "dirichlet", "value": "sin(2*pi*x/L_x)*cos(2*pi*y/L_y) + t"}
NEUMANN = {"type": "neumann", "value": "cos(2*pi*x/L_x) - sin(2*pi*y/L_y)"}
ROBIN = {"type": "robin", "value": "u*v"}
GHOST = {"type": "ghost", "value": "x*u"}
PERIODIC = {"type": "periodic"}
# Arguments for the functions that aren't defined everywhere, or that take more than one.
ARGUMENTS = {
    **dict.fromkeys(("asin", "acos", "atanh"), "u/4"),
    **dict.fromkeys(("log", "log2", "sqrt", "inversesqrt"), "1 + u^2"),
    **{"acosh": "2 + u^2", "pow": "1 + u^2, u", "min": "u, x, 0.2", "max": "u, x, 0.2"},
    **{"mod": "u, 0.7", "clamp": "u, -0.5, x", "smoothstep": "-0.5, 1 + x, u"},
    **{"step": "x - 0.5, u", "mix": "u, x, 0.3", "Bump": "0.5, 0.4", "Gauss": "0.5, 0.4"},
}


def both_ways(monkeypatch, spec: dict, **options) -> tuple[SemiDiscrete, SemiDiscrete]:
    """Discretise a problem to be solved with NumPy, and with the compiled loop."""
    monkeypatch.setattr(kernel, "LEAST_UNKNOWNS", 10**12)
    plain = discretise(Problem(copy.deepcopy(spec)), **options)
    monkeypatch.setattr(kernel, "LEAST_UNKNOWNS", 0)
    return plain, discretise(Problem(copy.deepcopy(spec)), **options)


def check_rates(monkeypatch, spec: dict, **options) -> None:
    plain, compiled = both_ways(monkeypatch, spec, **options)
    y = plain.y0 + 0.1 * np.sin(np.arange(plain.y0.size) ** 2.0)
    dt = 0.01 if plain.uses_dt else None
    expected = plain.rhs(0.3, y, dt=dt)
    size = np.abs(expected).max()
    np.testing.assert_allclose(compiled.rhs(0.3, y, dt=dt), expected, rtol=0, atol=1e-12 * size)


@pytest.fixture(autouse=True)
def loops(monkeypatch) -> list[kernel.Kernel]:
    """Record the loops that are used, as falling back to NumPy would pass every comparison."""
    used = []
    call = kernel.Kernel.__call__

    def recorded(self, *args):
        used.append(self)
        return call(self, *args)

    monkeypatch.setattr(kernel.Kernel, "__call__", recorded)
    return used


def two_species(u_sides: list[dict], v_sides: list[dict]) -> dict:
    ends = ("left", "right", "bottom", "top")
    species = [
        ("u", "u_x*v + u_yb*v_yy + t*H(x - 0.5) + u_xf", "sin(3*x + y)", "1", u_sides),
        ("v", "(u*v_x)_y + (v)_xf2 - v^3 + Int(u)", "cos(x*y)", "1 + u^2", v_sides),
    ]
    return {
        "specVersion": "0.1.4",
        "domain": {"dimension": 2, "shape": "box", "bounds": [[0, 1], [0, 1.2]]},
        "species": [
            {
                "name": name,
                "kind": "dynamic",
                "timescale": timescale,
                "reaction": reaction,
                "initialCondition": ic,
                "boundaryConditions": dict(zip(ends, sides, strict=True)),
            }
            for name, reaction, ic, timescale, sides in species
        ],
        "diffusion": [["1 + u*v", "0.1"], ["x*y", "2"]],
        "time": {"start": 0, "end": 1},
    }


@pytest.mark.parametrize("grid_type", ["vertex", "web"])
@pytest.mark.parametrize("spacing", [0.05, 0.12])
@pytest.mark.parametrize(
    ("u_sides", "v_sides"),
    [
        ([DIRICHLET, ROBIN, NEUMANN, GHOST], [NEUMANN, DIRICHLET, ROBIN, NEUMANN]),
        ([PERIODIC, PERIODIC, NEUMANN, ROBIN], [PERIODIC, PERIODIC, DIRICHLET, ROBIN]),
        ([PERIODIC] * 4, [PERIODIC] * 4),
        ([PERIODIC] * 4, [NEUMANN, DIRICHLET, PERIODIC, PERIODIC]),
    ],
    ids=["mixed", "periodic in x", "periodic", "periodic for one species"],
)
def test_the_loop_gives_numpys_rates(monkeypatch, loops, u_sides, v_sides, spacing, grid_type):
    spec = two_species(u_sides, v_sides)
    check_rates(monkeypatch, spec, spacing=spacing, grid_type=grid_type)
    assert loops


@pytest.mark.parametrize("name", sorted(FUNCTIONS.keys() - {"Int"}))
def test_functions_match_numpys(monkeypatch, loops, name):
    call = f"{name}({ARGUMENTS.get(name, 'u')})"
    check_rates(monkeypatch, single(call, "3*x - 1.5"), spacing=0.01)
    assert loops


@pytest.mark.parametrize(
    "text",
    [
        "u^3 + u^-5 + u^2 - u^17",
        "ind(u > 0 && x < 0.7 || u < -1 || x > 0.9)",
        "ind(u)",
        "u*dt + e",
        "H(u, x)",
    ],
)
def test_operators_match_numpys(monkeypatch, loops, text):
    check_rates(monkeypatch, single(text, "3*x - 1.5"), spacing=0.01)
    assert loops


def test_the_wrong_number_of_arguments_is_refused(monkeypatch):
    _, ode = both_ways(monkeypatch, single("H(u, 1, 2)", "x"), spacing=0.1)
    with pytest.raises(TypeError, match="too many"):
        ode.rhs(0, ode.y0)


def test_undefined_values_stay_undefined(monkeypatch):
    text = "min(sqrt(x - 0.5), 1) + max(1, sqrt(x - 0.5)) + clamp(sqrt(x - 0.5), 0, 1)"
    for ode in both_ways(monkeypatch, single(text, "0"), spacing=0.1):
        with np.errstate(invalid="ignore"):
            rates = ode.rhs(0, ode.y0)
        np.testing.assert_array_equal(np.isnan(rates), np.arange(11) < 5)


@pytest.mark.parametrize("name", ["CahnHilliard", "StochasticGrayScott", "synchroRotors"])
def test_algebraic_species_noise_and_values_elsewhere_match_numpys(monkeypatch, loops, name):
    spec = load(next(p for p in FIXTURES if p.stem == name))
    odes = both_ways(monkeypatch, spec)
    options = {"method": "forwardEuler", "dt": 1e-6, "output_times": [2e-6], "t_end": 2e-6}
    expected, found = (solve(ode, **options).fields for ode in odes)
    for species, values in expected.items():
        np.testing.assert_allclose(found[species], values, rtol=1e-9, atol=1e-12)
    assert loops


def test_groups_of_species_match_numpys(monkeypatch):
    plain, compiled = both_ways(monkeypatch, two_species([NEUMANN] * 4, [NEUMANN] * 4), spacing=0.1)
    for group in ([0], [1]):
        expected = plain.rhs(0, plain.y0, None, group)
        np.testing.assert_allclose(compiled.rhs(0, plain.y0, None, group), expected, atol=1e-10)


def test_problems_that_differ_only_in_numbers_share_their_code(monkeypatch):
    monkeypatch.setattr(kernel, "LEAST_UNKNOWNS", 0)
    kernel._compiled.cache_clear()
    for value in ("1", "2.5"):
        spec = single("a*u*(1 - u)", "x", diffusion="a")
        spec["parameters"] = {"a": {"value": value}}
        ode = discretise(Problem(spec), spacing=0.1)
        ode.rhs(0, ode.y0)
    assert kernel._compiled.cache_info().misses == 1


def test_small_problems_and_those_without_numba_use_numpy(monkeypatch, loops):
    spec = single("u", "x")
    small = discretise(Problem(spec), spacing=0.1)
    monkeypatch.setattr(kernel, "LEAST_UNKNOWNS", 0)
    monkeypatch.setattr(kernel, "is_available", lambda: False)
    without = discretise(Problem(spec), spacing=0.1)
    for ode in (small, without):
        np.testing.assert_allclose(ode.rhs(0, ode.y0), np.linspace(0, 1, 11))
    assert not loops

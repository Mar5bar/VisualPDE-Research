import numpy as np
import pytest
import sympy as sp

from visualpde_research import parse_expression
from visualpde_research.expressions import H, expand_spatial_functions, ind, numpy_function


def test_caret_is_power():
    u, v = sp.symbols("u v")
    expected = -u * v**2 + 0.037 * (1 - u)
    assert sp.simplify(parse_expression("-u*v^2 + 0.037*(1.0 - u)") - expected) == 0


def test_sympy_reserved_names_are_plain_symbols():
    # S, N, E, I, Q are SymPy objects by default; in VisualPDE they're user names.
    expr = parse_expression("S + N + I + Q")
    assert all(isinstance(s, sp.Symbol) for s in expr.free_symbols)
    assert {str(s) for s in expr.free_symbols} == {"S", "N", "I", "Q"}


def test_builtin_functions_and_constants():
    expr = parse_expression("H(x - L_x/2) + ind(x < 1) + max(u, 1) + pi")
    assert expr.has(H) and expr.has(ind) and expr.has(sp.pi)


def test_subscripted_names():
    expr = parse_expression("k_1u * u_x")
    assert {str(s) for s in expr.free_symbols} == {"k_1u", "u_x"}


def test_python_keywords_are_valid_names():
    expr = parse_expression("lambda*n - beta_n*n^2")
    assert "lambda" in {str(s) for s in expr.free_symbols}


def test_user_names_shadow_constants():
    assert parse_expression("e + 1", names=["e"]).free_symbols == {sp.Symbol("e")}
    assert parse_expression("e + 1").free_symbols == set()


def evaluate(expr: str, dimension: int = 2, **values):
    parsed = expand_spatial_functions(parse_expression(expr), dimension)
    args = sorted(values)
    return numpy_function(parsed, args)(*(values[a] for a in args))


def test_heaviside_is_the_web_smoothstep():
    s = np.array([-1.0, -0.01, 0.0, 0.005, 0.01, 1.0])
    np.testing.assert_allclose(evaluate("H(s)", s=s), [0, 0, 0.5, 0.84375, 1, 1])
    np.testing.assert_allclose(evaluate("H(s, 1)", s=s + 1), evaluate("H(s)", s=s))


def test_pow_and_fract_are_those_of_glsl():
    s = np.array([-0.25, 0, 1.5])
    np.testing.assert_allclose(evaluate("pow(s, 2)", s=s), s**2)
    np.testing.assert_allclose(evaluate("fract(s)", s=s), [0.75, 0, 0.5])


def test_indicator_and_minmax_broadcast():
    x = np.array([0.0, 0.5, 1.0])
    np.testing.assert_allclose(evaluate("ind(x > 0.25)", x=x), [0, 1, 1])
    np.testing.assert_allclose(evaluate("ind(x == 0.5) + ind(x != 0)", x=x), [0, 2, 1])
    np.testing.assert_allclose(evaluate("min(x, 0.6) + max(x, 0.2, 0.4)", x=x), [0.4, 1.0, 1.6])


def test_logical_operators_bind_as_on_the_web():
    x = np.array([0.0, 1.0, 2.0, 3.0])
    # && binds tighter than ||, and both more loosely than comparisons.
    np.testing.assert_allclose(evaluate("ind(x < 1 || x > 1 && x < 3)", x=x), [1, 0, 1, 0])
    np.testing.assert_allclose(evaluate("ind((x < 1 || x > 1) && x < 2)", x=x), [1, 0, 0, 0])
    np.testing.assert_allclose(evaluate("max(ind(x > 0 && a > 0), 0.5)", x=x, a=1), [0.5, 1, 1, 1])


def test_bump_is_one_at_the_centre_and_zero_outside():
    x = np.array([1.0, 1.5, 3.0])
    y = np.ones(3)
    np.testing.assert_allclose(evaluate("Bump(1, 1, 1)", x=x, y=y), [1, np.exp(1 - 4 / 3), 0])
    # The two-argument form centres in y at L_y/2; in 1D the y offset vanishes.
    np.testing.assert_allclose(evaluate("Bump(1, 1)", x=x, y=y, L_y=2), [1, np.exp(1 - 4 / 3), 0])
    np.testing.assert_allclose(
        evaluate("Bump(1, 5, 1)", dimension=1, x=x), [1, np.exp(1 - 4 / 3), 0]
    )


def test_gauss_matches_the_bivariate_normal_density():
    x, y = np.array([0.3]), np.array([-0.2])
    sx, sy, rho = 0.5, 0.8, 0.3
    zx, zy = x / sx, y / sy
    density = np.exp(-(zx**2 - 2 * rho * zx * zy + zy**2) / (2 * (1 - rho**2))) / (
        2 * np.pi * sx * sy * np.sqrt(1 - rho**2)
    )
    np.testing.assert_allclose(evaluate(f"Gauss(0, 0, {sx}, {sy}, {rho})", x=x, y=y), density)


@pytest.mark.parametrize(
    "text",
    [
        "__import__('os').getpid()",
        "x.real",
        "u1 . conjugate()",
        "[x][0]",
        "x; y",
        "_x + 1",
        "u**2",
        "u!",
        "1_000",
        "0x10",
        "1.5j",
    ],
)
def test_text_outside_the_web_syntax_is_refused_before_parsing(text):
    with pytest.raises(ValueError, match="outside the web syntax"):
        parse_expression(text)


@pytest.mark.parametrize("text", ["u, v", "u = 1", "Int()", "Int(u, v)", "2*Int(u, v) + 1"])
def test_text_that_is_not_one_expression_is_refused(text):
    with pytest.raises(ValueError, match=r"single expression|write ==|one argument"):
        parse_expression(text)


def test_the_web_syntax_is_accepted():
    parse_expression("ind(u_x > 0.5) * ind(v != 1.5e-3) + .5*H(t, 2)^2 - min(a, b, c)")


def test_huge_powers_overflow_rather_than_run_for_ever():
    with np.errstate(over="ignore"):
        assert evaluate("9^9^9") == np.inf


def test_division_by_zero_is_refused():
    with pytest.raises(ValueError, match="divides by zero"):
        numpy_function(parse_expression("1/0"), [])


def test_rounding_and_mixing_functions_are_those_of_glsl():
    s = np.array([-2.5, -0.4, 0.5, 1.7, np.nan])

    def of(text):
        return numpy_function(parse_expression(text), ["s"])(s)

    np.testing.assert_array_equal(of("step(0.5, s)"), [0, 0, 1, 1, np.nan])
    np.testing.assert_array_equal(of("round(s)"), [-3, 0, 1, 2, np.nan])
    np.testing.assert_array_equal(of("trunc(s)"), [-2, 0, 0, 1, np.nan])
    np.testing.assert_allclose(of("mix(2, 4, s)"), 2 + 2 * s)
    np.testing.assert_allclose(of("log2(exp2(s)) + asinh(sinh(s))"), 2 * s)
    np.testing.assert_allclose(of("atanh(tanh(s)) + acosh(cosh(s))"), s + np.abs(s), atol=1e-12)
    np.testing.assert_allclose(of("inversesqrt(exp2(s))^2"), 2**-s)

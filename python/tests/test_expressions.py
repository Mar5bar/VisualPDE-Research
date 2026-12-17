import sympy as sp

from visualpde_research import parse_expression
from visualpde_research.expressions import H, ind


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

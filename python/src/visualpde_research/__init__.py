"""VisualPDE Research: research-grade numerics for problems built in VisualPDE."""

from .expressions import parse_expression
from .problem import Problem, discretise, solve
from .spec import SPEC_VERSION, SpecError, load_spec, validate_spec

__all__ = [
    "SPEC_VERSION",
    "Problem",
    "SpecError",
    "discretise",
    "load_spec",
    "parse_expression",
    "solve",
    "validate_spec",
]

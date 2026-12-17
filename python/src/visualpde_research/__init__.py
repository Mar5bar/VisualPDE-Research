"""VisualPDE Research: research-grade numerics for problems built in VisualPDE."""

from .discretisation import SemiDiscrete, discretise
from .expressions import parse_expression
from .grid import Grid
from .integration import Solution, solve
from .problem import Problem
from .spec import SPEC_VERSION, SpecError, load_spec, validate_spec

__all__ = [
    "SPEC_VERSION",
    "Grid",
    "Problem",
    "SemiDiscrete",
    "Solution",
    "SpecError",
    "discretise",
    "load_spec",
    "parse_expression",
    "solve",
    "validate_spec",
]

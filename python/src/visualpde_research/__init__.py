"""VisualPDE Research: research-grade numerics for problems built in VisualPDE."""

from .convergence import Convergence, compare_solutions, convergence_test
from .discretisation import SemiDiscrete, discretise
from .expressions import parse_expression
from .grid import Grid
from .integration import Solution, solve
from .problem import Problem
from .run_directory import read_result, run
from .spec import SPEC_VERSION, SpecError, load_spec, validate_spec
from .version import __version__

__all__ = [
    "SPEC_VERSION",
    "Convergence",
    "Grid",
    "Problem",
    "SemiDiscrete",
    "Solution",
    "SpecError",
    "__version__",
    "compare_solutions",
    "convergence_test",
    "discretise",
    "load_spec",
    "parse_expression",
    "read_result",
    "run",
    "solve",
    "validate_spec",
]

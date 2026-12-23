"""VisualPDE Research: research-grade numerics for problems built in VisualPDE."""

from .convergence import Convergence, compare_solutions, convergence_test
from .discretisation import SemiDiscrete, discretise
from .expressions import parse_expression
from .grid import Grid
from .integration import Solution, solve
from .problem import Problem
from .run_directory import read_quantities, read_result, run
from .sensitivity import sensitivity_indices, sensitivity_samples
from .spec import SPEC_VERSION, SpecError, load_spec, validate_spec
from .sweeps import Sweep, grid_samples, read_sweep, run_sweep, write_sweep
from .version import __version__

__all__ = [
    "SPEC_VERSION",
    "Convergence",
    "Grid",
    "Problem",
    "SemiDiscrete",
    "Solution",
    "SpecError",
    "Sweep",
    "__version__",
    "compare_solutions",
    "convergence_test",
    "discretise",
    "grid_samples",
    "load_spec",
    "parse_expression",
    "read_quantities",
    "read_result",
    "read_sweep",
    "run",
    "run_sweep",
    "sensitivity_indices",
    "sensitivity_samples",
    "solve",
    "validate_spec",
    "write_sweep",
]

"""The problem, discretisation and solve pipeline.

The shape follows docs/decisions/0001-api-shape.md:

    spec = load_spec("problem.json")
    prob = Problem(spec)                    # maths only, no numerics
    ode  = discretise(prob, spacing=0.5)    # method-of-lines semi-discretisation
    sol  = solve(ode, method="BDF", t_end=100)

`discretise` and `solve` are not implemented yet.
"""

from __future__ import annotations

from dataclasses import dataclass, field
from typing import Any

import sympy as sp

from .expressions import parse_expression
from .spec import validate_spec


@dataclass
class Species:
    name: str
    kind: str
    timescale: sp.Expr
    reaction: sp.Expr
    initial_condition: sp.Expr
    boundary_conditions: dict[str, dict[str, Any]]


@dataclass
class Problem:
    """The mathematical problem described by a spec, with its expressions parsed.

    Parameters
    ----------
    spec : dict
        A spec, as returned by `load_spec`. It is validated again here.

    Attributes
    ----------
    species : list of Species
        Each species with its timescale, reaction, initial condition and boundary conditions.
    diffusion : list of list
        The diffusion matrix. An entry is an expression, or a tuple of expressions (one per
        dimension) for anisotropic diffusion.
    parameters : dict
        Parameter values by name.

    Raises
    ------
    SpecError
        If the spec is invalid.
    NotImplementedError
        If the spec uses web-only features (its ``features`` list is non-empty).
    """

    spec: dict[str, Any]
    species: list[Species] = field(init=False)
    diffusion: list[list[sp.Expr | tuple[sp.Expr, ...]]] = field(init=False)
    parameters: dict[str, sp.Expr] = field(init=False)

    def __post_init__(self) -> None:
        validate_spec(self.spec)
        unsupported = self.spec.get("features", [])
        if unsupported:
            raise NotImplementedError(f"Spec uses features not yet supported: {unsupported}")
        names = (
            [s["name"] for s in self.spec["species"]]
            + list(self.spec.get("parameters", {}))
            + list(self.spec.get("substitutions", {}))
        )

        def parse(e: str) -> sp.Expr:
            return parse_expression(e, names)

        self.parameters = {k: parse(v["value"]) for k, v in self.spec.get("parameters", {}).items()}
        self.species = [
            Species(
                name=s["name"],
                kind=s["kind"],
                timescale=parse(s.get("timescale", "1")),
                reaction=parse(s["reaction"]),
                initial_condition=parse(s["initialCondition"]),
                boundary_conditions=s["boundaryConditions"],
            )
            for s in self.spec["species"]
        ]
        self.diffusion = [
            [
                tuple(parse(d) for d in entry) if isinstance(entry, list) else parse(entry)
                for entry in row
            ]
            for row in self.spec["diffusion"]
        ]

    @property
    def dimension(self) -> int:
        return self.spec["domain"]["dimension"]

    @property
    def species_names(self) -> list[str]:
        return [s.name for s in self.species]


def discretise(problem: Problem, **options: Any) -> Any:
    """Semi-discretise a problem in space by the method of lines. Not implemented yet."""
    raise NotImplementedError("discretise() is not implemented yet")


def solve(ode: Any, **options: Any) -> Any:
    """Integrate a semi-discretised problem in time. Not implemented yet."""
    raise NotImplementedError("solve() is not implemented yet")

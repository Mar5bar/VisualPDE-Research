"""Problem / discretisation / solve pipeline (stubs).

The shape follows docs/decisions/0001-api-shape.md:

    spec = load_spec("problem.json")
    prob = Problem(spec)                    # maths only, no numerics
    ode  = discretise(prob, spacing=0.5)    # method-of-lines semi-discretisation
    sol  = solve(ode, method="BDF", t_end=100)

Only Problem is implemented so far; discretise and solve are placeholders for WP1.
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
    """The mathematical problem described by a spec, with expressions parsed."""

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
                tuple(parse(d) for d in entry)
                if isinstance(entry, list)
                else parse(entry)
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
    """Method-of-lines semi-discretisation. Not yet implemented (WP1)."""
    raise NotImplementedError("discretise() is planned for WP1")


def solve(ode: Any, **options: Any) -> Any:
    """Time integration of a semi-discretised problem. Not yet implemented (WP1)."""
    raise NotImplementedError("solve() is planned for WP1")

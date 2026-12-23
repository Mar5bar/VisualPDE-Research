import copy

import pytest
from conftest import EXAMPLES, FIXTURES, load

from visualpde_research import Problem, SpecError, load_spec, validate_spec
from visualpde_research.spec import SUPPORTED_FEATURES


def test_fixtures_present():
    assert len(FIXTURES) > 100, "Run scripts/sync_fixtures.sh to generate fixtures/presets"
    assert len(EXAMPLES) >= 2


@pytest.mark.parametrize("path", FIXTURES, ids=lambda p: p.stem)
def test_every_preset_fixture_is_valid(path):
    validate_spec(load(path))


@pytest.mark.parametrize(
    "path",
    [p for p in FIXTURES if set(load(p)["features"]) <= SUPPORTED_FEATURES],
    ids=lambda p: p.stem,
)
def test_portable_fixtures_build_a_problem(path):
    """Every fixture whose features are supported must parse fully into a Problem."""
    prob = Problem(load(path))
    assert prob.species_names


def test_examples_load(example_path):
    spec = load_spec(example_path)
    prob = Problem(spec)
    assert prob.dimension == spec["domain"]["dimension"]


def test_rejects_unknown_minor_version():
    spec = load(EXAMPLES[0])
    spec["specVersion"] = "0.2.0"
    with pytest.raises(SpecError):
        validate_spec(spec)


def test_rejects_non_square_diffusion():
    spec = copy.deepcopy(load(EXAMPLES[0]))
    spec["diffusion"] = [["1"]]
    with pytest.raises(SpecError, match="diffusion"):
        validate_spec(spec)


def test_rejects_bc_without_value():
    spec = load(EXAMPLES[0])
    spec["species"][0]["boundaryConditions"]["left"] = {"type": "dirichlet"}
    with pytest.raises(SpecError):
        validate_spec(spec)


def test_schema_errors_name_the_field():
    spec = load(EXAMPLES[0])
    spec["species"][0]["reaction"] = ""
    with pytest.raises(SpecError) as error:
        validate_spec(spec)
    assert error.value.path == "species.0.reaction"


def test_rejects_missing_or_extra_sides():
    [path] = [p for p in EXAMPLES if p.stem == "heat-1d"]
    spec = load(path)
    del spec["species"][0]["boundaryConditions"]["right"]
    with pytest.raises(SpecError, match="each of") as error:
        validate_spec(spec)
    assert error.value.path == "species.0.boundaryConditions"
    spec["species"][0]["boundaryConditions"] |= {
        "right": {"type": "neumann", "value": "0"},
        "top": {"type": "neumann", "value": "0"},
    }
    with pytest.raises(SpecError, match="each of"):
        validate_spec(spec)


def test_problem_refuses_unsupported_features():
    spec = load(EXAMPLES[0])
    spec["features"] = ["initialStateFile"]
    with pytest.raises(NotImplementedError):
        Problem(spec)


def test_rejects_unknown_major_version_with_friendly_message():
    spec = load(EXAMPLES[0])
    spec["specVersion"] = "1.0.0"
    with pytest.raises(SpecError, match="Unsupported specVersion"):
        validate_spec(spec)


def test_rejects_a_parameter_named_like_a_substitution():
    spec = load(EXAMPLES[0])
    spec["substitutions"] = {"a": "2"}
    with pytest.raises(SpecError, match="must differ"):
        validate_spec(spec)

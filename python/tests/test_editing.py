"""Changes to a model's structure in the hub's editor (docs/decisions/0014)."""

import numpy as np
import pytest
from conftest import EXAMPLES, FIXTURES, load

from visualpde_research import Problem, discretise
from visualpde_research.hub.editing import _names, blank, edit
from visualpde_research.hub.editor import check
from visualpde_research.spec import SUPPORTED_FEATURES, validate_spec

SUPPORTED = [p for p in FIXTURES if set(load(p)["features"]) <= SUPPORTED_FEATURES]


def gray_scott() -> dict:
    return load(next(p for p in EXAMPLES if p.stem == "gray-scott-2d"))


def rate(spec: dict) -> np.ndarray:
    ode = discretise(Problem(spec), spacing=10)
    return ode.rhs(ode.t0, ode.y0, dt=0.1)


def errors(spec: dict) -> dict[str, str]:
    validate_spec(spec)
    return {e["path"]: e["message"] for e in check(spec)["errors"]}


@pytest.mark.parametrize("path", SUPPORTED, ids=lambda p: p.stem)
def test_renaming_everything_and_back_returns_the_same_preset(path):
    spec = load(path)
    names = sorted(_names(spec))
    renamed = spec
    for name in names:
        renamed = edit(renamed, {"action": "rename", "name": name, "to": f"new_{name}_name"})
    assert _names(renamed) == {f"new_{name}_name" for name in names}
    assert [e["path"] for e in check(renamed)["errors"]] == [
        e["path"] for e in check(spec)["errors"]
    ]
    for name in names:
        renamed = edit(renamed, {"action": "rename", "name": f"new_{name}_name", "to": name})
    assert renamed == spec


def test_renaming_changes_whole_names_and_derivatives_but_not_the_solution():
    spec = gray_scott()
    spec["parameters"]["uv"] = {"value": "2"}
    spec["species"][0]["reaction"] += " + uv*u_x + u_yy*u_xb + u[x, y]"
    spec["features"] = ["oneSidedDerivative", "nonLocal"]
    renamed = edit(spec, {"action": "rename", "name": "u", "to": "prey"})
    assert "uv*prey_x + prey_yy*prey_xb + prey[x, y]" in renamed["species"][0]["reaction"]
    np.testing.assert_array_equal(rate(renamed), rate(spec))
    assert spec["species"][0]["name"] == "u"  # the original is untouched


@pytest.mark.parametrize("name", ["v", "a", "x", "sin", "RAND", "I_S", "p_x", "v_x", "2p", ""])
def test_names_that_would_clash_are_refused(name):
    with pytest.raises(ValueError):
        edit(gray_scott(), {"action": "rename", "name": "u", "to": name})


def test_a_name_may_shadow_a_constant_that_nothing_uses():
    spec = gray_scott()
    assert "e" in edit(spec, {"action": "rename", "name": "a", "to": "e"})["parameters"]
    spec["species"][0]["reaction"] += " + e"
    with pytest.raises(ValueError, match="already means something"):
        edit(spec, {"action": "rename", "name": "a", "to": "e"})


def test_removing_a_species_marks_the_expressions_that_used_it():
    spec = gray_scott()
    spec["outputs"] = {"plot": "v", "colourRange": [0, 1]}
    removed = edit(spec, {"action": "remove", "name": "v"})
    assert removed["diffusion"] == [spec["diffusion"][0][:1]]
    assert removed["outputs"] == {"plot": "u"}
    assert errors(removed) == {"species.0.reaction": "Nothing in the model is called v."}
    with pytest.raises(ValueError, match="at least one species"):
        edit(removed, {"action": "remove", "name": "u"})


def test_added_parts_are_neutral_and_avoid_names_in_use():
    spec = gray_scott()
    before = rate(spec)
    for kind in ("species", "parameters", "substitutions"):
        spec = edit(spec, {"action": "add", "kind": kind})
    assert errors(spec) == {}
    assert spec["species"][-1]["name"] == "w" and "c" in spec["parameters"]
    after = rate(spec)
    np.testing.assert_array_equal(after[: before.size], before)
    assert not after[before.size :].any()

    left = edit(gray_scott(), {"action": "remove", "name": "v"})
    assert edit(left, {"action": "add", "kind": "species"})["species"][-1]["name"] == "w"


def test_the_dimension_can_change_both_ways():
    spec = gray_scott()
    spec["domain"]["bounds"][0] = ["-L_x/2", "-L_x/2 + 100"]
    spec["species"][0]["boundaryConditions"]["left"] = {"type": "periodic"}
    spec["species"][0]["boundaryConditions"]["right"] = {"type": "periodic"}
    for side in ("left", "right"):
        spec["species"][1]["boundaryConditions"][side] = {"type": "neumann", "value": "0"}
    spec["diffusion"][0][0] = ["1", "2"]
    line = edit(spec, {"action": "setDimension", "dimension": 1})
    assert line["diffusion"][0][0] == "1"
    assert all("no y" in message for message in errors(line).values()) and errors(line)
    for species in line["species"]:
        species["initialCondition"] = "x"
    assert errors(line) == {}
    box = edit(line, {"action": "setDimension", "dimension": 2})
    assert box["domain"]["bounds"][1] == ["-L_y/2", "-L_y/2 + 100"]
    tops = [s["boundaryConditions"]["top"]["type"] for s in box["species"]]
    assert tops == ["periodic", "neumann"] and errors(box) == {}


def test_a_mask_can_be_added_and_removed():
    spec = gray_scott()
    for side in spec["species"][0]["boundaryConditions"]:
        spec["species"][0]["boundaryConditions"][side] = {"type": "periodic"}
    masked = edit(spec, {"action": "setMask", "masked": True})
    assert errors(masked) == {}
    ode = discretise(Problem(masked), spacing=2)
    area = ode.quantity("1", "integral")(ode.t0, ode.y0)
    assert area == pytest.approx(np.pi * 50**2, rel=0.03)
    box = edit(masked, {"action": "setMask", "masked": False})
    assert box["domain"] == spec["domain"]


def test_an_algebraic_species_does_not_diffuse():
    spec = edit(gray_scott(), {"action": "setKind", "name": "v", "kind": "algebraic"})
    assert spec["diffusion"][1][1] == "0" and spec["species"][1]["kind"] == "algebraic"


def test_the_blank_model_can_be_solved():
    spec = blank()
    assert errors(spec) == {} and np.abs(rate(spec)).max() > 0
    assert errors(edit(spec, {"action": "setDimension", "dimension": 1})) == {}


@pytest.mark.parametrize(
    "change",
    [{}, {"action": "explode"}, {"action": "rename", "name": "u"}, {"action": "add", "kind": 3}],
)
def test_malformed_changes_are_refused(change):
    with pytest.raises(ValueError):
        edit(gray_scott(), change)


def test_a_coordinate_gained_by_the_domain_must_not_be_a_name():
    line = edit(blank(), {"action": "setDimension", "dimension": 1})
    named = edit(line, {"action": "rename", "name": "D", "to": "y"})
    with pytest.raises(ValueError, match="rename your y"):
        edit(named, {"action": "setDimension", "dimension": 2})


@pytest.mark.parametrize("name", ["end", "greater", "a" * 64])
def test_names_that_a_backend_cannot_use_are_refused(name):
    with pytest.raises(ValueError, match="choose"):
        edit(blank(), {"action": "rename", "name": "D", "to": name})


def test_a_plot_of_a_removed_species_falls_back():
    spec = edit(blank(), {"action": "add", "kind": "species"})
    added = spec["species"][1]["name"]
    spec["outputs"]["plot"] = f"{added}_x"
    assert edit(spec, {"action": "remove", "name": added})["outputs"]["plot"] == "u"


def test_a_model_the_editor_cannot_evaluate_is_refused():
    with pytest.raises(ValueError):
        edit(
            blank() | {"features": ["webFunctions"]},
            {"action": "setMask", "masked": True},
        )


def test_a_saved_state_follows_the_species_it_holds():
    spec = edit(blank(), {"action": "add", "kind": "species"})
    spec["initialState"] = {"points": [2, 2], "values": {"u": "AAAA", "v": "BBBB"}}
    renamed = edit(spec, {"action": "rename", "name": "u", "to": "w"})
    assert renamed["initialState"]["values"] == {"w": "AAAA", "v": "BBBB"}
    left = edit(spec, {"action": "remove", "name": "u"})
    assert left["initialState"]["values"] == {"v": "BBBB"}
    left = edit(spec, {"action": "setDimension", "dimension": 1})
    assert "initialState" not in left
    assert spec["initialState"]["values"] == {"u": "AAAA", "v": "BBBB"}

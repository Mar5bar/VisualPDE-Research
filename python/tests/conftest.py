import json
import os
from pathlib import Path

import pytest

from visualpde_research.hub import backends

REPO = Path(__file__).resolve().parents[2]
FIXTURES = sorted((REPO / "fixtures" / "presets").glob("*.json"))
EXAMPLES = sorted((REPO / "spec" / "examples").glob("*.json"))


def load(path: Path) -> dict:
    return json.loads(path.read_text())


@pytest.fixture(params=EXAMPLES, ids=lambda p: p.stem)
def example_path(request) -> Path:
    return request.param


def find_julia() -> str | None:
    """Julia at $VISUALPDE_RESEARCH_JULIA, or as the hub finds it."""
    return os.environ.get("VISUALPDE_RESEARCH_JULIA") or backends.find_julia()


def find_matlab() -> str | None:
    """MATLAB at $VISUALPDE_RESEARCH_MATLAB, or as the hub finds it."""
    return os.environ.get("VISUALPDE_RESEARCH_MATLAB") or backends.find_matlab()

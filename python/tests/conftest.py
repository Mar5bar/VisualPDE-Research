import json
from pathlib import Path

import pytest

REPO = Path(__file__).resolve().parents[2]
FIXTURES = sorted((REPO / "fixtures" / "presets").glob("*.json"))
EXAMPLES = sorted((REPO / "spec" / "examples").glob("*.json"))


def load(path: Path) -> dict:
    return json.loads(path.read_text())


@pytest.fixture(params=EXAMPLES, ids=lambda p: p.stem)
def example_path(request) -> Path:
    return request.param

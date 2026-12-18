import glob
import json
import os
import shutil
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


def find_matlab() -> str | None:
    """The MATLAB executable: $VISUALPDE_RESEARCH_MATLAB, PATH, or a standard install."""
    override = os.environ.get("VISUALPDE_RESEARCH_MATLAB")
    if override:
        return override
    found = shutil.which("matlab")
    if found:
        return found
    patterns = [
        "/Applications/MATLAB_R*.app/bin/matlab",
        "/usr/local/MATLAB/R*/bin/matlab",
        "C:/Program Files/MATLAB/R*/bin/matlab.exe",
    ]
    installs = sorted(p for pattern in patterns for p in glob.glob(pattern))
    return installs[-1] if installs else None

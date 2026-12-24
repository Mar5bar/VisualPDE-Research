"""The hub's settings: where runs are kept, and where to find backends."""

from __future__ import annotations

import json
import os
import sys
from pathlib import Path
from typing import Any

# "updates" is "off" if the hub shouldn't look for them, and otherwise absent.
KEYS = {"workspace", "matlab", "julia", "updates"}


def default_path() -> Path:
    """Return the settings file, in the usual place for application settings on this OS."""
    if sys.platform == "win32":
        base = Path(os.environ.get("APPDATA", Path.home() / "AppData" / "Roaming"))
    elif sys.platform == "darwin":
        base = Path.home() / "Library" / "Application Support"
    else:
        base = Path(os.environ.get("XDG_CONFIG_HOME", Path.home() / ".config"))
    return base / "visualpde-research" / "settings.json"


def default_workspace() -> Path:
    return Path.home() / "VisualPDE Research"


def load(path: Path) -> dict[str, Any]:
    return json.loads(path.read_text(encoding="utf-8")) if path.exists() else {}


def check(settings: dict[str, Any]) -> None:
    """Refuse unknown settings, and values that aren't text."""
    unknown = set(settings) - KEYS
    if unknown:
        raise ValueError(f"Unknown settings {sorted(unknown)}; expected {sorted(KEYS)}")
    if "workspace" not in settings:
        raise ValueError("Choose a folder for runs")
    for key, value in settings.items():
        if not isinstance(value, str):
            raise ValueError(f"The {key} setting must be text, not {value!r}")


def save(path: Path, settings: dict[str, Any]) -> None:
    check(settings)
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(settings, indent=2), encoding="utf-8")

"""Finding the backends and the commands that solve a run directory (ADR 0005)."""

from __future__ import annotations

import glob
import os
import shutil
import sys
from pathlib import Path

BACKENDS = ("python", "matlab")

# Standard install locations, newest release last once sorted.
MATLAB_INSTALLS = (
    "/Applications/MATLAB_R*.app/bin/matlab",
    "/usr/local/MATLAB/R*/bin/matlab",
    "C:/Program Files/MATLAB/R*/bin/matlab.exe",
)

# Where this package lives, added to the backend's path in case its environment can't find it.
PYTHON_CODE = Path(__file__).resolve().parents[2]

# The MATLAB package, when running from a checkout of the repository.
MATLAB_CODE = Path(__file__).resolve().parents[4] / "matlab"


def find_matlab(setting: str | None = None) -> str | None:
    """Find MATLAB: the setting, then PATH, then the newest standard install."""
    if setting:
        if setting.endswith(".app"):  # the macOS application, as users tend to give it
            setting = str(Path(setting) / "bin" / "matlab")
        return setting if os.access(setting, os.X_OK) and Path(setting).is_file() else None
    found = shutil.which("matlab")
    if found:
        return found
    installs = sorted(p for pattern in MATLAB_INSTALLS for p in glob.glob(pattern))
    return installs[-1] if installs else None


def executables(matlab_setting: str | None = None) -> dict[str, str | None]:
    """Each backend's executable, or None where it can't be found or can't run."""
    matlab = find_matlab(matlab_setting) if (MATLAB_CODE / "+visualpdeResearch").is_dir() else None
    return {"python": sys.executable, "matlab": matlab}


def environment() -> dict[str, str]:
    """Return the environment for a backend process."""
    paths = [os.environ.get("PYTHONPATH", ""), str(PYTHON_CODE)]
    # The log is UTF-8, whatever Windows' code page, so that any model title can be printed.
    return os.environ | {
        "PYTHONPATH": os.pathsep.join(p for p in paths if p),
        "PYTHONIOENCODING": "utf-8",
    }


def command(backend: str, executable: str, directory: Path) -> list[str]:
    """Return the command that solves the run directory, or sweep, with the backend."""
    action = "sweep" if (directory / "sweep.json").is_file() else "run"
    if backend == "python":
        return [executable, "-m", "visualpde_research", action, str(directory)]
    if backend == "matlab":
        code, target = _matlab_text(MATLAB_CODE), _matlab_text(directory)
        script = f"addpath({code}); visualpdeResearch.{action}({target})"
        return [executable, "-batch", script]
    raise ValueError(f"Unknown backend {backend!r}; expected one of {BACKENDS}")


def _matlab_text(path: Path) -> str:
    return "'" + str(path).replace("'", "''") + "'"

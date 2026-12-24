"""Finding the backends and the commands that solve a run directory (ADR 0005)."""

from __future__ import annotations

import glob
import importlib
import os
import re
import shutil
import subprocess
import sys
from pathlib import Path
from typing import Any

BACKENDS = ("python", "matlab", "julia")

# Standard install locations, newest release last once sorted.
MATLAB_INSTALLS = (
    "/Applications/MATLAB_R*.app/bin/matlab",
    "/usr/local/MATLAB/R*/bin/matlab",
    "C:/Program Files/MATLAB/R*/bin/matlab.exe",
)

JULIA_INSTALLS = (
    "~/.juliaup/bin/julia",
    "/Applications/Julia-*.app/Contents/Resources/julia/bin/julia",
    "/opt/julia*/bin/julia",
    "~/AppData/Local/Programs/Julia-*/bin/julia.exe",
)

# Where this package lives, added to the backend's path in case its environment can't find it.
PYTHON_CODE = Path(__file__).resolve().parents[2]

# The MATLAB and Julia packages, when running from a copy of the repository.
REPO = Path(__file__).resolve().parents[4]
MATLAB_CODE = REPO / "matlab"
JULIA_CODE = REPO / "julia" / "app"

SCRIPTS = "https://raw.githubusercontent.com/Mar5bar/VisualPDE-Research/main/scripts"


def find_matlab(setting: str | None = None) -> str | None:
    """Find MATLAB: the setting, then PATH, then the newest standard install."""
    if setting:
        if setting.endswith(".app"):  # the macOS application, as users tend to give it
            setting = str(Path(setting) / "bin" / "matlab")
        return _runnable(setting)
    found = shutil.which("matlab")
    if found:
        return found
    installs = sorted(p for pattern in MATLAB_INSTALLS for p in glob.glob(pattern))
    return installs[-1] if installs else None


def find_julia(setting: str | None = None) -> str | None:
    """Find Julia: the setting, then PATH, then juliaup's, then the newest standard install."""
    if setting:
        if setting.endswith(".app"):
            setting = str(Path(setting) / "Contents" / "Resources" / "julia" / "bin" / "julia")
        return _runnable(setting)
    found = shutil.which("julia")
    if found:
        return found
    for pattern in JULIA_INSTALLS:
        if installs := glob.glob(str(Path(pattern).expanduser())):
            return max(installs, key=_version_numbers)
    return None


def _runnable(path: str) -> str | None:
    return path if os.access(path, os.X_OK) and Path(path).is_file() else None


def _version_numbers(path: str) -> list[int]:
    # As numbers, so that 1.12 is newer than 1.9.
    return [int(n) for n in re.findall(r"\d+", path)]


def executables(settings: dict[str, Any]) -> dict[str, str | None]:
    """Each backend's executable, or None where it can't be found or can't run."""
    has_matlab = (MATLAB_CODE / "+visualpdeResearch").is_dir()
    has_julia = (JULIA_CODE / "main.jl").is_file()
    return {
        "python": sys.executable,
        "matlab": find_matlab(settings.get("matlab")) if has_matlab else None,
        "julia": find_julia(settings.get("julia")) if has_julia else None,
    }


def install_numba() -> None:
    """Add Numba, which the Python backend uses if it is there, to the hub's environment."""
    uv = os.environ.get("UV")  # set by uv for what it runs
    if uv is None:
        raise ValueError("The hub wasn't started with uv, so install Numba as you did the hub")
    # The hub's own files are in use, so only packages are added, and none removed.
    options = ["--frozen", "--inexact", "--no-install-project", "--no-dev"]
    extras = ["--extra", "sensitivity", "--extra", "fast"]
    project = ["--project", str(PYTHON_CODE.parent)]
    done = subprocess.run([uv, "sync", *options, *extras, *project], capture_output=True, text=True)
    if done.returncode:
        raise ValueError(f"Numba couldn't be installed: {done.stderr.strip()}")
    importlib.invalidate_caches()


def update_command() -> str:
    """Return what the user types to update this copy (docs/decisions/0020-installers.md)."""
    if (REPO / ".git").exists():
        return f'git -C "{REPO}" pull'
    if sys.platform == "win32":
        return f'powershell -ExecutionPolicy Bypass -c "irm {SCRIPTS}/install.ps1 | iex"'
    return f"curl -LsSf {SCRIPTS}/install.sh | sh"


def uninstall_command() -> str | None:
    """Return what the user types to remove this copy, or None if the installer didn't make it."""
    if not (REPO / ".installed").exists():
        return None
    if sys.platform == "win32":
        script = REPO / "scripts" / "uninstall.ps1"
        return f'powershell -ExecutionPolicy Bypass -File "{script}"'
    return f'sh "{REPO / "scripts" / "uninstall.sh"}"'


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
    if backend == "julia":
        # A sweep solves a run on each thread. One processor is left for everything else.
        threads = max(1, (os.cpu_count() or 2) - 1)
        options = [f"--project={JULIA_CODE}", "--startup-file=no", f"--threads={threads}"]
        return [executable, *options, str(JULIA_CODE / "main.jl"), action, str(directory)]
    raise ValueError(f"Unknown backend {backend!r}; expected one of {BACKENDS}")


def _matlab_text(path: Path) -> str:
    return "'" + str(path).replace("'", "''") + "'"

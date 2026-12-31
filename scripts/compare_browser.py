"""Compare the web grid and schemes (docs/decisions/0007) with the browser's own fields.

Takes the directory that scripts/dump_browser.mjs wrote, from the repository's root:

    uv run --project python scripts/compare_browser.py <directory>

For each preset it prints the largest difference between Python and the browser after one step and
after the last, relative to the size of the browser's field.
"""

from __future__ import annotations

import base64
import json
import sys
import warnings
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "python" / "src"))

from visualpde_research.discretisation import discretise
from visualpde_research.integration import solve
from visualpde_research.problem import Problem


def lag_algebraic_species(spec: dict) -> bool:
    """Make algebraic species lag by a step, as the browser's do (docs/decisions/0010).

    A forward Euler step of ``tau dt v' = F - tau v`` sets ``v`` to ``F / tau`` from the last state.
    """
    lagged = [s for s in spec["species"] if s["kind"] == "algebraic"]
    for s in lagged:
        s["reaction"] = f"({s['reaction']}) - ({s['timescale']})*{s['name']}"
        s["timescale"] = f"({s['timescale']})*{spec['provenance']['web']['dt']!r}"
        s["kind"] = "dynamic"
    return bool(lagged)


def differences(path: Path) -> dict[str, tuple[float, float]] | str:
    """Return each species' relative differences after the first and last steps, or a reason."""
    dump = json.loads(path.read_text())
    spec = dump["spec"]
    web = spec["provenance"]["web"]
    lagged = lag_algebraic_species(spec)
    if lagged and web["timesteppingScheme"] != "forwardEuler":
        return "its algebraic species lag, which can be copied only with forwardEuler"
    try:
        ode = discretise(Problem(spec), grid_type="web")
        times = [ode.t0 + web["dt"], ode.t0 + dump["steps"] * web["dt"]]
        method = "forwardEuler" if ode.noise else web["timesteppingScheme"]
        sol = solve(ode, method, times[-1], times, dt=web["dt"])
    except (NotImplementedError, ValueError, RuntimeError) as error:
        return str(error)
    points = spec["discretisation"]["webPoints"]
    # Without the last node of a periodic axis, which repeats the first.
    nodes = (slice(None), *(slice(n) for n in reversed(points)))
    found = {}
    for name, values in sol.fields.items():
        errors = []
        for ours, theirs in zip(values[nodes], (dump["first"], dump["last"]), strict=True):
            field = np.frombuffer(base64.b64decode(theirs[name]), "<f4").reshape(ours.shape)
            errors.append(float(np.abs(ours - field).max() / max(np.abs(field).max(), 1e-12)))
        found[name] = (errors[0], errors[1])
    return found


def main() -> None:
    paths = sorted(Path(sys.argv[1]).glob("*.json"))
    with ProcessPoolExecutor(
        max_workers=6, initializer=warnings.simplefilter, initargs=("ignore",)
    ) as pool:
        for path, found in zip(paths, pool.map(differences, paths), strict=True):
            if isinstance(found, str):
                print(f"{path.stem:36} refused: {found[:100]}")
                continue
            worst = max(found, key=lambda s: np.nan_to_num(found[s][0], nan=np.inf))
            first, last = found[worst][0], max(e[1] for e in found.values())
            print(f"{path.stem:36} {first:8.1e} {last:8.1e}  worst in {worst}")


if __name__ == "__main__":
    main()

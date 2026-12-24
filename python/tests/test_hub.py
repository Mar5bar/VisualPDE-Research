import http.client
import io
import json
import re
import shutil
import subprocess
import sys
import threading
import time
import zipfile
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from urllib.parse import quote

import numpy as np
import pytest
from conftest import EXAMPLES, FIXTURES, REPO, load

from visualpde_research.hub import backends, editor, results, server
from visualpde_research.hub.runs import _step_errors
from visualpde_research.hub.server import STATIC, Hub
from visualpde_research.spec import SPEC_VERSION, SUPPORTED_FEATURES
from visualpde_research.version import __version__


class Client:
    def __init__(self, hub: Hub, workspace: Path) -> None:
        self.port = hub.server_address[1]
        self.token = hub.token
        self.workspace = workspace

    def request(self, method, path, body=None, token=True, host=None):
        connection = http.client.HTTPConnection("127.0.0.1", self.port, timeout=30)
        headers = {"Content-Type": "application/json"}
        if token:
            headers["X-Hub-Token"] = self.token
        if host:
            headers["Host"] = host
        connection.request(method, path, json.dumps(body) if body is not None else None, headers)
        response = connection.getresponse()
        return response.status, response.read()

    def json(self, method, path, body=None):
        status, content = self.request(method, path, body)
        assert status == 200, content
        return json.loads(content)

    def wait(self, name, until, timeout=120):
        deadline = time.monotonic() + timeout
        while time.monotonic() < deadline:
            run = self.json("GET", f"/api/runs/{name}")
            if until(run):
                return run
            time.sleep(0.1)
        raise TimeoutError(run)


@pytest.fixture
def client(tmp_path):
    hub = Hub(0, tmp_path / "settings.json")
    thread = threading.Thread(target=hub.serve_forever, daemon=True)
    thread.start()
    client = Client(hub, tmp_path / "runs")
    client.json("POST", "/api/settings", {"workspace": str(client.workspace)})
    yield client
    for name in list(hub.runs.processes):
        hub.runs.cancel(name)
    hub.shutdown()
    hub.server_close()


SUPPORTED = [p for p in FIXTURES if set(load(p)["features"]) <= SUPPORTED_FEATURES]


def example(stem: str) -> dict:
    return load(next(p for p in EXAMPLES if p.stem == stem))


def test_first_launch_asks_for_a_workspace(tmp_path):
    hub = Hub(0, tmp_path / "settings.json")
    try:
        threading.Thread(target=hub.serve_forever, daemon=True).start()
        state = Client(hub, tmp_path / "runs").json("GET", "/api/state")
        assert state["needsSetup"] and state["workspace"].endswith("VisualPDE Research")
        assert state["backends"]["python"]
    finally:
        hub.shutdown()
        hub.server_close()


def test_settings_persist(client, tmp_path):
    settings = json.loads((tmp_path / "settings.json").read_text())
    assert settings == {"workspace": str(tmp_path / "runs")}
    assert not client.json("GET", "/api/state")["needsSetup"]


def test_api_needs_the_token_and_a_local_host(client):
    assert client.request("GET", "/api/runs", token=False)[0] == 403
    assert client.request("POST", "/api/runs", {}, token=False)[0] == 403
    assert client.request("GET", "/api/runs", host=f"evil.example:{client.port}")[0] == 403
    assert client.request("GET", "/api/runs")[0] == 200


def test_pages_never_hold_the_token(client):
    status, page = client.request("GET", "/", token=False)
    assert status == 200 and client.token.encode() not in page
    assert client.request("GET", "/../settings.py", token=False)[0] == 404
    assert client.request("GET", "/colourmaps.js", token=False)[0] == 200


def test_bad_settings_are_refused_and_change_nothing(client, tmp_path):
    before = client.json("GET", "/api/state")
    for changes in ({"workspace": ""}, {"workspace": 5}, {"mystery": "x"}):
        status, _ = client.request("POST", "/api/settings", changes)
        assert status == 400, changes
    assert client.json("GET", "/api/state") == before


def test_the_hub_says_how_to_update_it(client, monkeypatch, tmp_path):
    state = client.json("GET", "/api/state")
    assert state["version"] == __version__ and state["specVersion"] == SPEC_VERSION
    monkeypatch.setattr(backends, "REPO", tmp_path)
    readme = (REPO / "README.md").read_text(encoding="utf-8")
    for platform in ("darwin", "linux", "win32"):
        monkeypatch.setattr(backends.sys, "platform", platform)
        assert f"\n{backends.update_command()}\n" in readme
    (tmp_path / ".git").mkdir()
    assert backends.update_command() == f'git -C "{tmp_path}" pull'


def test_the_hub_says_how_to_uninstall_only_what_the_installer_made(tmp_path, monkeypatch):
    monkeypatch.setattr(backends, "REPO", tmp_path)
    assert backends.uninstall_command() is None
    (tmp_path / ".installed").touch()
    for platform, script in (("darwin", "uninstall.sh"), ("win32", "uninstall.ps1")):
        monkeypatch.setattr(sys, "platform", platform)
        command = backends.uninstall_command()
        assert command and f'"{tmp_path / "scripts" / script}"' in command
        assert (REPO / "scripts" / script).is_file()


def test_the_hub_finds_the_latest_version_where_it_is_kept():
    # updates.js reads this file from GitHub.
    address = re.search(r"/main/(\S+)\"", (STATIC / "updates.js").read_text(encoding="utf-8"))
    assert address
    text = (REPO / address[1]).read_text(encoding="utf-8")
    assert f'__version__ = "{__version__}"' in text


def test_the_backends_share_a_version():
    matlab = (REPO / "matlab/+visualpdeResearch/packageVersion.m").read_text(encoding="utf-8")
    julia = (REPO / "julia/Project.toml").read_text(encoding="utf-8")
    assert f'"{__version__}"' in matlab
    assert f'\nversion = "{__version__}"\n' in julia


def test_numba_can_be_installed_from_the_hub(client, monkeypatch):
    commands = []

    def run(command, **_):
        commands.append(command)
        return subprocess.CompletedProcess(command, returncode=len(commands) - 1, stderr="offline")

    monkeypatch.setattr(backends.subprocess, "run", run)
    monkeypatch.setenv("UV", "/path/to/uv")
    assert "numba" in client.json("POST", "/api/numba")
    assert commands[0][:2] == ["/path/to/uv", "sync"]
    status, content = client.request("POST", "/api/numba")
    assert status == 400 and b"offline" in content
    monkeypatch.delenv("UV")
    status, content = client.request("POST", "/api/numba")
    assert status == 400 and b"uv" in content


def test_a_run_goes_from_start_to_viewable_result(client):
    options = {"backend": "python", "spacing": 0.1}
    name = client.json("POST", "/api/runs", {"spec": example("heat-1d"), "options": options})[
        "name"
    ]
    run = client.wait(name, lambda r: r["state"] not in ("starting", "running"))
    assert run["state"] == "done", run
    assert run["progress"]["fraction"] == pytest.approx(1)

    outline = client.json("GET", f"/api/runs/{name}/result")
    assert len(outline["axes"][0]) == 11 and outline["attributes"]["backend"] == "python"
    status, frame = client.request("GET", f"/api/runs/{name}/frame?expression=T&index=0")
    assert status == 200 and len(frame) == 4 * 11
    assert client.request("GET", f"/api/runs/{name}/frame?expression=T&index=999")[0] == 404
    assert [r["name"] for r in client.json("GET", "/api/runs")] == [name]


def test_progress_streams_until_the_run_ends(client):
    options = {"backend": "python", "spacing": 0.1}
    name = client.json("POST", "/api/runs", {"spec": example("heat-1d"), "options": options})[
        "name"
    ]
    status, stream = client.request("GET", f"/api/runs/{name}/events?token={client.token}")
    events = [json.loads(line[6:]) for line in stream.decode().splitlines() if line]
    assert status == 200 and events[-1]["state"] == "done"


def test_cancelled_runs_say_so(client):
    options = {"backend": "python", "tEnd": 1e6, "method": "forwardEuler", "dt": 1e-3}
    body = {"spec": example("gray-scott-2d"), "options": options}
    name = client.json("POST", "/api/runs", body)["name"]
    client.wait(name, lambda r: r["state"] == "running")
    assert client.json("POST", f"/api/runs/{name}/cancel")["state"] == "cancelled"


def check(client, name, coarser, finer):
    body = {"coarser": coarser, "finer": finer}
    return [
        level["run"]["name"]
        for level in client.json("POST", f"/api/runs/{name}/convergence", body)["levels"]
    ]


def test_a_convergence_check_refines_a_finished_run_and_compares_the_three(client):
    options = {"backend": "python", "spacing": 0.1, "method": "forwardEuler", "dt": 1e-3}
    name = client.json("POST", "/api/runs", {"spec": example("heat-1d"), "options": options})[
        "name"
    ]
    client.wait(name, lambda r: r["state"] == "done")
    unchecked = client.json("GET", f"/api/runs/{name}/convergence")
    assert unchecked["levels"] == [] and unchecked["comparison"] is None
    assert unchecked["spacing"] == pytest.approx(0.1)

    runs = check(client, name, 0, 2)
    assert runs[0] == name and len(set(runs)) == 3
    # Pressing the button again starts nothing.
    assert check(client, name, 0, 2) == runs
    for refined, k in zip(runs[1:], (2, 4), strict=True):
        run = client.wait(refined, lambda r: r["state"] not in ("starting", "running"))
        assert run["state"] == "done", run
        assert run["options"]["spacing"] == pytest.approx(0.1 / k)
        assert run["options"]["dt"] == pytest.approx(1e-3 / k**2)
        assert run["checkOf"] == name

    comparison = client.json("GET", f"/api/runs/{name}/convergence")["comparison"]
    assert comparison["spacings"] == pytest.approx([0.1, 0.05, 0.025])
    assert comparison["nodes"] == [11, 21, 41]
    assert len(comparison["differences"]["T"]) == 2
    assert comparison["orders"]["T"] == [pytest.approx(2, abs=0.2)]
    assert comparison["rmsOrders"]["T"] == [pytest.approx(2, abs=0.2)]
    assert comparison["scales"]["T"] > 0
    listed = {r["name"]: r for r in client.json("GET", "/api/runs")}
    assert [listed[n].get("level") for n in runs] == [None, 1, 2]


def test_a_check_can_coarsen_while_the_grids_nest(client):
    # 10 steps halve to 5, but not again: the next grid has 3 steps.
    options = {"backend": "python", "spacing": 0.1, "method": "forwardEuler", "dt": 1e-3}
    name = client.json("POST", "/api/runs", {"spec": example("heat-1d"), "options": options})[
        "name"
    ]
    client.wait(name, lambda r: r["state"] == "done")
    assert client.json("GET", f"/api/runs/{name}/convergence")["coarsest"] == 1
    status, content = client.request(
        "POST", f"/api/runs/{name}/convergence", {"coarser": 2, "finer": 0}
    )
    assert status == 400 and b"at most 1" in content

    runs = check(client, name, 1, 1)
    assert runs[1] == name
    coarse = client.wait(runs[0], lambda r: r["state"] not in ("starting", "running"))
    assert coarse["options"]["spacing"] == pytest.approx(0.2)
    assert coarse["options"]["dt"] == pytest.approx(1e-3)  # a coarser grid keeps the step
    client.wait(runs[2], lambda r: r["state"] not in ("starting", "running"))
    comparison = client.json("GET", f"/api/runs/{name}/convergence")["comparison"]
    assert comparison["spacings"] == pytest.approx([0.2, 0.1, 0.05])

    # Adding a finer level keeps the runs already made, and compares all four.
    more = check(client, name, 1, 2)
    assert more[:3] == runs and len(more) == 4
    client.wait(more[3], lambda r: r["state"] not in ("starting", "running"))
    comparison = client.json("GET", f"/api/runs/{name}/convergence")["comparison"]
    assert comparison["spacings"] == pytest.approx([0.2, 0.1, 0.05, 0.025])


def test_a_check_needs_three_spacings(client):
    options = {"backend": "python", "spacing": 0.1}
    name = client.json("POST", "/api/runs", {"spec": example("heat-1d"), "options": options})[
        "name"
    ]
    client.wait(name, lambda r: r["state"] == "done")
    for body in ({"coarser": 0, "finer": 1}, {"coarser": 0, "finer": 4}, {"finer": 2}):
        status, _ = client.request("POST", f"/api/runs/{name}/convergence", body)
        assert status == 400, body


def test_a_stopped_convergence_check_restarts_only_its_stopped_runs(client):
    # No spacing in the options: the check refines the result's.
    # A small step, so that the finest run is still going when it is cancelled.
    options = {"backend": "python", "method": "forwardEuler", "dt": 1e-5}
    spec = example("heat-1d") | {"discretisation": {"spacing": 0.05}}
    name = client.json("POST", "/api/runs", {"spec": spec, "options": options})["name"]
    client.wait(name, lambda r: r["state"] == "done")
    first = check(client, name, 0, 2)
    client.json("POST", f"/api/runs/{first[2]}/cancel")
    client.wait(first[1], lambda r: r["state"] == "done")
    assert client.json("GET", f"/api/runs/{name}/convergence")["comparison"] is None

    second = check(client, name, 0, 2)
    assert second[:2] == first[:2] and second[2] != first[2]
    run = client.wait(second[2], lambda r: r["state"] not in ("starting", "running"))
    assert run["options"]["spacing"] == pytest.approx(0.0125)
    comparison = client.json("GET", f"/api/runs/{name}/convergence")["comparison"]
    assert comparison["spacings"] == pytest.approx([0.05, 0.025, 0.0125])
    # The comparison is kept, so reopening the run doesn't read the results again.
    saved = json.loads((client.workspace / name / "convergence.json").read_text())
    assert saved["comparison"] == comparison


def test_checks_saved_in_the_first_form_are_read(client):
    options = {"backend": "python", "spacing": 0.1, "method": "forwardEuler", "dt": 1e-3}
    name = client.json("POST", "/api/runs", {"spec": example("heat-1d"), "options": options})[
        "name"
    ]
    client.wait(name, lambda r: r["state"] == "done")
    runs = check(client, name, 0, 2)
    for refined in runs[1:]:
        client.wait(refined, lambda r: r["state"] not in ("starting", "running"))
    (client.workspace / name / "convergence.json").write_text(json.dumps({"runs": runs}))
    described = client.json("GET", f"/api/runs/{name}/convergence")
    assert [level["level"] for level in described["levels"]] == [0, 1, 2]
    assert described["comparison"]["spacings"] == pytest.approx([0.1, 0.05, 0.025])


def test_only_finished_runs_can_be_checked(client):
    options = {"backend": "python", "tEnd": 1e6, "method": "forwardEuler", "dt": 1e-3}
    body = {"spec": example("gray-scott-2d"), "options": options}
    name = client.json("POST", "/api/runs", body)["name"]
    status, content = client.request(
        "POST", f"/api/runs/{name}/convergence", {"coarser": 0, "finer": 2}
    )
    assert status == 400 and b"finished" in content
    status, content = client.request("GET", f"/api/runs/{name}/convergence")
    assert status == 400 and b"finished" in content


def test_colour_ranges_may_use_the_parameters(client):
    spec = example("gray-scott-2d")
    spec["outputs"] |= {"colourRange": ["-a", "2*a"]}
    options = {"backend": "python", "spacing": 10, "tEnd": 1}
    name = client.json("POST", "/api/runs", {"spec": spec, "options": options})["name"]
    assert client.json("GET", f"/api/runs/{name}")["colourRange"] == [-0.037, 0.074]


def test_invalid_specs_are_refused_with_the_reason(client):
    spec = example("heat-1d")
    del spec["species"]
    status, content = client.request(
        "POST", "/api/runs", {"spec": spec, "options": {"backend": "python"}}
    )
    assert status == 400 and "species" in json.loads(content)["error"]
    status, _ = client.request("POST", "/api/runs", {"options": {"backend": "python"}})
    assert status == 400


def test_matlab_is_found_in_the_newest_standard_install(tmp_path, monkeypatch):
    for release in ("R2023b", "R2025a"):
        executable = tmp_path / release / "bin" / "matlab"
        executable.parent.mkdir(parents=True)
        executable.touch(mode=0o755)
    monkeypatch.setenv("PATH", str(tmp_path / "empty"))
    monkeypatch.setattr(backends, "MATLAB_INSTALLS", (str(tmp_path / "R*/bin/matlab"),))
    assert backends.find_matlab() == str(tmp_path / "R2025a" / "bin" / "matlab")
    chosen = str(tmp_path / "R2023b" / "bin" / "matlab")
    assert backends.find_matlab(chosen) == chosen
    assert backends.find_matlab(str(tmp_path / "missing")) is None


def test_julia_is_found_in_the_newest_standard_install(tmp_path, monkeypatch):
    for release in ("Julia-1.9", "Julia-1.12"):
        executable = tmp_path / release / "bin" / "julia"
        executable.parent.mkdir(parents=True)
        executable.touch(mode=0o755)
    monkeypatch.setenv("PATH", str(tmp_path / "empty"))
    monkeypatch.setattr(backends, "JULIA_INSTALLS", (str(tmp_path / "Julia-*/bin/julia"),))
    assert backends.find_julia() == str(tmp_path / "Julia-1.12" / "bin" / "julia")
    chosen = str(tmp_path / "Julia-1.9" / "bin" / "julia")
    assert backends.find_julia(chosen) == chosen
    assert backends.find_julia(str(tmp_path / "missing")) is None


def test_julia_runs_the_script_in_the_repository(tmp_path):
    command = backends.command("julia", "julia", tmp_path)
    assert command[0] == "julia" and command[-2:] == ["run", str(tmp_path)]
    assert Path(command[-3]).is_file()


def test_sweeps_have_their_own_command(tmp_path):
    (tmp_path / "sweep.json").write_text("{}")
    assert backends.command("python", "py", tmp_path)[-2:] == ["sweep", str(tmp_path)]
    assert "visualpdeResearch.sweep(" in backends.command("matlab", "m", tmp_path)[-1]
    assert backends.command("julia", "j", tmp_path)[-2:] == ["sweep", str(tmp_path)]


def test_matlab_commands_quote_paths():
    script = backends.command("matlab", "matlab", Path("/runs/it's here"))[-1]
    assert "visualpdeResearch.run('/runs/it''s here')" in script


def test_checks_name_the_field_at_fault(client):
    spec = example("heat-1d")
    assert client.json("POST", "/api/check", {"spec": spec})["errors"] == []
    spec["species"][0]["reaction"] = "T +* 2"
    spec["species"][0]["boundaryConditions"]["left"]["value"] = "__import__('os')"
    result = client.json("POST", "/api/check", {"spec": spec})
    paths = {e["path"] for e in result["errors"]}
    assert paths == {"species.0.reaction", "species.0.boundaryConditions.left.value"}
    assert result["tex"] is None


def test_checks_report_problems_with_the_whole_spec(client):
    spec = example("heat-1d")
    spec["substitutions"] = {"F": "G", "G": "F"}
    [error] = client.json("POST", "/api/check", {"spec": spec})["errors"]
    assert error["path"] == "" and "cycle" in error["message"]


def test_the_editor_changes_a_model_through_the_api(client):
    spec = client.json("GET", "/api/blank")
    change = {"action": "rename", "name": "D", "to": "k"}
    renamed = client.json("POST", "/api/edit", {"spec": spec, "change": change})
    assert renamed["diffusion"] == [["k"]]
    status, body = client.request(
        "POST", "/api/edit", {"spec": spec, "change": {**change, "to": "u"}}
    )[:2]
    assert status == 400 and "taken" in str(body)


@pytest.mark.parametrize("ends", [[1, 1], ["2", "1"], ["", "1"], ["y", "1"]])
def test_checks_report_a_domain_without_a_size(ends):
    spec = example("heat-1d")
    spec["domain"]["bounds"] = [ends]
    assert editor.check(spec)["errors"]


def test_checks_say_which_methods_do_not_suit_a_model():
    spec = example("heat-1d")
    unsuitable = editor.check(spec)["needs"]["unsuitable"]
    assert list(unsuitable) == ["symplectic"]
    assert "unlike that of T, which diffuses with coefficient k" in unsuitable["symplectic"]
    spec["diffusion"] = [["1 + T"]]
    unsuitable = editor.check(spec)["needs"]["unsuitable"]
    assert list(unsuitable) == ["ETDRK4", "symplectic"]
    assert "constant diffusion" in unsuitable["ETDRK4"]
    wave = load(REPO / "fixtures" / "presets" / "waveEquation1D.json")
    assert "symplectic" not in editor.check(wave)["needs"]["unsuitable"]


def test_checks_say_when_a_solution_will_stay_uniform():
    def uniform(spec):
        return editor.check(spec)["needs"]["uniform"]

    # The website's Gray-Scott model waits for a click.
    spec = load(REPO / "fixtures" / "presets" / "GrayScott.json")
    found = uniform(spec)
    assert found == {"changes": False, "species": 0, "value": "Bump(L_x/2, L_y/2, L_min/10)"}
    spec["species"][0]["initialCondition"] = found["value"]
    assert uniform(spec) is None

    spec = example("heat-1d")
    for side in ("left", "right"):
        spec["species"][0]["boundaryConditions"][side] = {"type": "neumann", "value": "0"}
    spec["species"][0] |= {"reaction": "1", "initialCondition": "2"}
    assert uniform(spec) == {"changes": True, "species": 0, "value": "2 + Bump(L_x/2, L_min/10)"}
    # A source that varies, or a boundary that doesn't match, makes it uneven.
    spec["species"][0]["reaction"] = "x"
    assert uniform(spec) is None
    spec["species"][0]["reaction"] = "1"
    spec["species"][0]["boundaryConditions"]["left"] = {"type": "dirichlet", "value": "2"}
    assert uniform(spec) is None


def test_a_spectral_run_says_whether_the_grid_resolves_it(client):
    spec = example("heat-1d")
    options = {"backend": "python", "space": "spectral", "method": "ETDRK4", "spacing": 0.05}
    name = client.json("POST", "/api/runs", {"spec": spec, "options": options})["name"]
    client.wait(name, lambda run: run["state"] == "done")
    result = client.json("GET", f"/api/runs/{name}/result")
    assert result["attributes"]["space"] == "spectral" and result["tail"] < 1e-6


def test_a_result_can_show_any_expression_and_its_history(client):
    spec = load(next(p for p in EXAMPLES if p.stem == "gray-scott-2d"))
    options = {"backend": "python", "tEnd": 2, "spacing": 5, "gridType": "web"}
    name = client.json("POST", "/api/runs", {"spec": spec, "options": options})["name"]
    client.wait(name, lambda run: run["state"] == "done")

    def shown(expression, part="frame"):
        query = f"expression={quote(expression)}&index=1"
        status, content = client.request("GET", f"/api/runs/{name}/{part}?{query}")
        assert status == 200, content
        return content

    u, v, both = (np.frombuffer(shown(e), "<f4") for e in ("u", "v", "u - 2*v"))
    np.testing.assert_allclose(both, u - 2 * v, atol=1e-6)
    assert np.frombuffer(shown("u_x"), "<f4").any()

    lines = shown("u - 2*v", "table").decode().splitlines()
    assert lines[0] == "x,y,u,v,u - 2*v" and len(lines) == u.size + 1
    rows = np.array([[float(c) for c in line.split(",")] for line in lines[1:]])
    np.testing.assert_allclose(rows[:, 2:], np.transpose([u, v, both]), atol=1e-6)
    assert rows[1, 0] > rows[0, 0] and rows[1, 1] == rows[0, 1]

    path = f"/api/runs/{name}/history?expression=u&reduce="
    history = client.json("GET", path + "max")
    assert len(history["t"]) == len(history["values"]) == 101
    assert history["values"][1] == pytest.approx(u.max(), rel=1e-6)
    # The scale is the size of the expression, even if the measure of it is tiny.
    odd = path.replace("=u&", f"={quote('sin(2*pi*x/L_x)')}&") + "mean"
    history = client.json("GET", odd)
    assert max(map(abs, history["values"])) < 1e-12 < 0.5 < history["scale"]
    for bad in (
        path + "sum",
        path.replace("=u&", "=mystery&") + "max",
        path.replace("=u&", "=u%2B*2&") + "max",
        path.replace("=u&", "=u,v&") + "max",
    ):
        assert client.request("GET", bad)[0] == 400


def test_requests_at_once_do_not_share_integrals(client):
    name = finished(client, {"outputTimes": [0, 0.1]})
    directory = client.workspace / name
    total = results.field(directory, "Int(T + 1)", 1)[0]
    interval = sys.getswitchinterval()
    sys.setswitchinterval(1e-6)
    try:
        with ThreadPoolExecutor(6) as pool:
            scaled = lambda k: results.field(directory, f"Int({k}*(T + 1))", 1)[0]  # noqa: E731
            found = list(pool.map(scaled, range(1, 40)))
    finally:
        sys.setswitchinterval(interval)
    np.testing.assert_allclose(found, total * np.arange(1, 40))


def test_values_outside_a_mask_are_undefined(client):
    spec = example("heat-1d")
    spec["domain"] |= {"shape": "mask", "mask": {"indicator": "0.09 - (x - 0.5)^2"}}
    options = {"backend": "python", "spacing": 0.1, "outputTimes": [0, 0.1]}
    name = client.json("POST", "/api/runs", {"spec": spec, "options": options})["name"]
    assert client.wait(name, lambda r: r["state"] not in ("starting", "running"))["state"] == "done"
    for shown in ("T", "T%2B1"):
        path = f"/api/runs/{name}/table?expression={shown}&index=1"
        rows = client.request("GET", path)[1].decode().splitlines()[1:]
        assert [row.endswith(",nan") for row in (rows[0], rows[5], rows[-1])] == [True, False, True]


def test_checks_mark_every_use_of_a_name_that_means_nothing():
    spec = example("heat-1d")
    spec["species"][0] |= {"reaction": "T_x*v + v_xx", "initialCondition": "Bump(0, 0, 1) + y"}
    result = editor.check(spec)
    errors = {e["path"]: e["message"] for e in result["errors"]}
    assert errors == {
        "species.0.reaction": "Nothing in the model is called v or v_xx.",
        "species.0.initialCondition": "The domain is 1D, so it has no y.",
    }
    assert result["tex"] is not None
    spec["species"][0] |= {"reaction": "T_yy + T[x, y]", "initialCondition": "RAND"}
    assert [e["path"] for e in editor.check(spec)["errors"]] == ["species.0.reaction"]
    spec["species"][0]["reaction"] = "T[x, y]"
    assert editor.check(spec)["errors"] == []


def test_equations_are_typeset_in_the_order_written():
    spec = load(REPO / "fixtures" / "presets" / "crossDiffusionSchnakenberg.json")
    tex = editor.check(spec)["tex"]
    assert tex.startswith(r"\begin{aligned}\pd{u}{t} &= \nabla^2 u + \vnabla \cdot")
    assert r"\\ \pd{v}{t}" in tex
    gray_scott = editor.check(example("gray-scott-2d"))["tex"]
    assert r"&= \vnabla \cdot \left(0.04 \vnabla u\right) - u v^{2} + a" in gray_scott


@pytest.mark.parametrize(
    ("field", "text"),
    [("initialCondition", "1/0"), ("initialCondition", "H(x, 1, 2)"), ("reaction", "H(T, 1, 2)")],
)
def test_checks_report_expressions_that_fail_when_evaluated(client, field, text):
    spec = example("heat-1d")
    spec["species"][0][field] = text
    [error] = client.json("POST", "/api/check", {"spec": spec})["errors"]
    assert error["message"]


def test_checks_put_schema_errors_beside_their_field():
    spec = example("heat-1d")
    spec["species"][0]["reaction"] = ""
    assert [e["path"] for e in editor.check(spec)["errors"]] == ["species.0.reaction"]


@pytest.mark.parametrize("path", SUPPORTED, ids=lambda p: p.stem)
def test_every_portable_preset_is_typeset(path):
    assert editor.check(load(path))["tex"].startswith(r"\begin{aligned}")


def test_equations_bracket_sums_and_simplify_unit_coefficients():
    spec = example("heat-1d")
    spec["diffusion"] = [["1 + T"]]
    spec["species"][0]["timescale"] = "1.0"
    assert r"\vnabla \cdot \left(\left(1 + T\right) \vnabla T\right)" in editor.check(spec)["tex"]
    assert r"\pd{T}{t} &=" in editor.check(spec)["tex"]
    spec["diffusion"] = [["1.0"]]
    assert r"&= \nabla^2 T" in editor.check(spec)["tex"]


def test_the_example_is_served_and_is_the_web_default_model(client):
    status, body = client.request("GET", "/examples/gray-scott.json", token=False)
    assert status == 200
    example = json.loads(body)
    assert editor.check(example)["errors"] == []
    default = json.loads((REPO / "fixtures" / "presets" / "default.json").read_text())
    assert example["specVersion"] == default["specVersion"]
    assert example["diffusion"] == default["diffusion"]
    assert [s["reaction"] for s in example["species"]] == [
        s["reaction"] for s in default["species"]
    ]
    assert re.search(r'id="example-link"', (STATIC / "index.html").read_text())


def test_help_pages_are_served_and_link_to_each_other(client):
    pages = sorted((STATIC / "help").glob("*.md"))
    names = {page.stem for page in pages}
    for page in pages:
        status, body = client.request("GET", f"/help/{page.name}")
        assert status == 200
        for target in re.findall(r"\]\(([\w-]+)\.md\)", body.decode()):
            assert target in names, f"{page.name} links to a missing page {target}"
    listed = re.search(r"const HELP = \{(.*?)\};", (STATIC / "hub.js").read_text(), re.S)
    assert listed is not None
    assert set(re.findall(r'^\s*"?([\w-]+)"?:', listed.group(1), re.M)) == names
    assert set(re.findall(r'data-help="([\w-]+)"', (STATIC / "index.html").read_text())) <= names
    status, _ = client.request("GET", "/help/getting-started.md", token=False)
    assert status == 200  # help needs no token, so it can be read before the hub is set up


def test_the_import_page_needs_no_token_and_holds_none(client):
    for name in ("import.html", "import.js", "handoff.js"):
        status, body = client.request("GET", f"/{name}", token=False)
        assert status == 200 and client.token.encode() not in body


def test_the_import_page_accepts_models_only_from_visualpde():
    script = (STATIC / "handoff.js").read_text()
    listed = re.search(r"const ORIGINS = \[(.*?)\];", script, re.S)
    assert listed is not None
    assert set(re.findall(r'"([^"]+)"', listed.group(1))) == {
        "https://visualpde.com",
        "https://canary.visualpde.com",
        "http://localhost:4000",
        "http://127.0.0.1:4000",
    }
    assert "if (!ORIGINS.includes(origin)) return;" in script


def test_the_simulator_can_send_models_back_to_the_hubs_tab():
    page = (STATIC / "index.html").read_text()
    for link in ("simulator-link", "visualpde-link"):
        tag = re.search(rf'<a\s[^>]*id="{link}"[^>]*>', page)
        assert tag is not None and 'rel="opener"' in tag.group()


def test_opening_the_hub_again_shows_the_one_that_is_running(client, tmp_path, monkeypatch):
    address = tmp_path / "hub-address"
    url = f"http://127.0.0.1:{client.port}/#token={client.token}"
    server.remember(url, address)
    if sys.platform != "win32":
        assert address.stat().st_mode & 0o077 == 0  # it carries the token
    opened = []
    monkeypatch.setattr(server.hub_settings, "default_path", lambda: tmp_path / "settings.json")
    monkeypatch.setattr(server.webbrowser, "open", opened.append)
    server.serve()
    assert opened == [url]


def test_a_hub_that_has_stopped_is_not_shown_again(client, tmp_path):
    address = tmp_path / "hub-address"
    assert server.running(address) is None
    server.remember(f"http://127.0.0.1:{client.port}/#token=old", address)
    assert server.running(address) is None
    with Hub(0, tmp_path / "settings.json") as stopped:
        server.remember(stopped.url, address)
    assert server.running(address) is None


def test_the_runs_folder_opens_in_the_file_manager(client, monkeypatch):
    opened = []
    monkeypatch.setattr(server.subprocess, "Popen", lambda args, **_: opened.append(args))
    client.json("POST", "/api/workspace/show")
    assert opened == [[opened[0][0], str(client.workspace)]]


def finished(client, options) -> str:
    body = {"spec": example("heat-1d"), "options": {"backend": "python", "spacing": 0.1} | options}
    name = client.json("POST", "/api/runs", body)["name"]
    client.wait(name, lambda r: r["state"] == "done")
    return name


@pytest.mark.parametrize(
    ("options", "finer"),
    [
        ({"rtol": 1e-4, "atol": 1e-6}, {"rtol": 1e-6, "atol": 1e-8}),
        ({"method": "forwardEuler", "dt": 1e-3}, {"dt": 5e-4}),
    ],
)
def test_a_time_check_measures_the_error_in_time(client, options, finer):
    name = finished(client, options)
    path = f"/api/runs/{name}/time-check"
    assert client.json("GET", path)["run"] is None
    run = client.json("POST", path)["run"]["name"]
    assert client.wait(run, lambda r: r["state"] == "done")["options"].items() >= finer.items()
    assert client.json("POST", path)["run"]["name"] == run  # it has one, so none is made

    exact = finished(client, {"rtol": 1e-11, "atol": 1e-13})
    ours, best = (
        np.frombuffer(client.request("GET", f"/api/runs/{n}/frame?expression=T&index=-1")[1], "<f4")
        for n in (name, exact)
    )
    comparison = client.json("GET", path)["comparison"]
    assert comparison["errors"]["T"] == pytest.approx(np.abs(ours - best).max(), rel=0.05, abs=1e-7)
    assert 0 < comparison["rmsErrors"]["T"] < comparison["errors"]["T"] < comparison["scales"]["T"]

    listed = {r["name"]: r for r in client.json("GET", "/api/runs")}
    assert listed[run]["checkOf"] == name and listed[run]["level"] is None
    assert sorted(client.json("POST", f"/api/runs/{name}/delete")["deleted"]) == [name, run]


def test_a_time_check_allows_for_steps_shortened_to_the_outputs(client):
    # The output times are 0.001 apart, so steps of 0.0015 are taken as 0.001.
    times = np.linspace(0, 0.1, 101).tolist()
    name = finished(client, {"method": "forwardEuler", "dt": 1.5e-3, "outputTimes": times})
    path = f"/api/runs/{name}/time-check"
    described = client.json("POST", path)
    assert described["finer"] == {"dt": pytest.approx(5e-4)}
    client.wait(described["run"]["name"], lambda r: r["state"] == "done")
    exact = finished(client, {"rtol": 1e-11, "atol": 1e-13})
    ours, best = (
        np.frombuffer(client.request("GET", f"/api/runs/{n}/frame?expression=T&index=-1")[1], "<f4")
        for n in (name, exact)
    )
    error = client.json("GET", path)["comparison"]["errors"]["T"]
    assert error == pytest.approx(np.abs(ours - best).max(), rel=0.05)


@pytest.mark.parametrize("dt", [0.07, 0.1, 0.13])
def test_the_error_of_uneven_steps_is_estimated(dt):
    # y' = -y by forward Euler, with outputs 0.1 apart.
    def solved(step):
        y = 1.0
        for _ in range(10):
            left = 0.1
            while left > 1e-12:
                h = min(step, left)
                y, left = y * (1 - h), left - h
        return y

    gaps, finer = np.full(10, 0.1), min(dt, 0.1) / 2
    share = _step_errors(gaps, finer, "forwardEuler") / _step_errors(gaps, dt, "forwardEuler")
    estimate = (solved(finer) - solved(dt)) / (1 - share)
    assert estimate == pytest.approx(np.exp(-1) - solved(dt), rel=0.1)


def test_a_time_check_measures_the_error_of_the_symplectic_method(client):
    spec = load(REPO / "fixtures" / "presets" / "waveEquation1D.json")
    spec["species"][0]["initialCondition"] = "cos(2*pi*x/L_x)"
    spec["species"][1]["initialCondition"] = "0"
    options = {"backend": "python", "spacing": 5, "tEnd": 100, "outputTimes": [0, 30, 100]}

    def run(**more):
        body = {"spec": spec, "options": options | more}
        name = client.json("POST", "/api/runs", body)["name"]
        assert client.wait(name, lambda r: r["state"] != "running" and r["state"] != "starting")
        return name

    name, exact = run(method="symplectic", dt=8), run(rtol=1e-12, atol=1e-14)
    path = f"/api/runs/{name}/time-check"
    check = client.json("POST", path)["run"]["name"]
    client.wait(check, lambda r: r["state"] == "done")
    ours, best = (results.field(client.workspace / n, "u", -1) for n in (name, exact))
    error = client.json("GET", path)["comparison"]["errors"]["u"]
    assert error == pytest.approx(np.abs(ours - best).max(), rel=0.1)


def test_restarting_a_time_check_replaces_the_run_that_did_not_finish(client):
    name = finished(client, {})
    path = f"/api/runs/{name}/time-check"
    first = client.json("POST", path)["run"]["name"]
    client.wait(first, lambda r: r["state"] == "done")
    folder = client.workspace / first
    (folder / "result.h5").unlink()
    (folder / "status.json").write_text(json.dumps({"state": "failed", "error": "stopped"}))
    second = client.json("POST", path)["run"]["name"]
    assert second != first and not folder.exists()


def test_a_time_check_needs_tolerances_it_can_tighten(client):
    name = finished(client, {"rtol": 1e-12, "atol": 1e-13})
    path = f"/api/runs/{name}/time-check"
    assert "rounding" in client.json("GET", path)["refused"]
    assert client.request("POST", path)[0] == 400


def test_every_output_time_can_be_saved_at_once(client):
    name = finished(client, {"outputTimes": [0, 0.05, 0.1]})
    path = f"/api/runs/{name}"
    status, content = client.request("GET", f"{path}/tables?expression=T_x")
    assert status == 200
    with zipfile.ZipFile(io.BytesIO(content)) as archive:
        files = {n: archive.read(n) for n in archive.namelist()}
    assert files.pop(f"{name}/times.csv") == b"file,t\n0.csv,0\n1.csv,0.05\n2.csv,0.1\n"
    assert files == {
        f"{name}/{k}.csv": client.request("GET", f"{path}/table?expression=T_x&index={k}")[1]
        for k in range(3)
    }
    assert client.request("GET", f"{path}/tables?expression=mystery")[0] == 400


def test_exports_include_every_species(client):
    options = {"backend": "python", "spacing": 25, "tEnd": 1}
    body = {"spec": example("gray-scott-2d"), "options": options}
    name = client.json("POST", "/api/runs", body)["name"]
    client.wait(name, lambda r: r["state"] == "done")

    def exported(shown):
        path = f"/api/runs/{name}/table?expression={shown}&index=-1"
        return client.request("GET", path)[1].decode().splitlines()

    assert exported("u") == exported("v")
    heading, *rows = exported("u*v")
    assert heading == "x,y,u,v,u*v"
    values = np.array([[float(v) for v in row.split(",")] for row in rows])
    np.testing.assert_allclose(values[:, 4], values[:, 2] * values[:, 3], atol=1e-11)


def test_deleting_a_run_deletes_its_convergence_check(client):
    options = {"backend": "python", "spacing": 0.1, "method": "forwardEuler", "dt": 1e-3}
    name = client.json("POST", "/api/runs", {"spec": example("heat-1d"), "options": options})[
        "name"
    ]
    client.wait(name, lambda r: r["state"] == "done")
    runs = check(client, name, 1, 1)
    for run in runs:
        client.wait(run, lambda r: r["state"] not in ("starting", "running"))

    # Deleting one of the check's runs leaves a gap that checking again fills.
    assert client.json("POST", f"/api/runs/{runs[2]}/delete") == {"deleted": [runs[2]]}
    described = client.json("GET", f"/api/runs/{name}/convergence")
    assert described["levels"][2]["run"]["state"] == "deleted"
    assert described["comparison"] is None
    again = check(client, name, 1, 1)
    assert again[:2] == runs[:2]
    client.wait(again[2], lambda r: r["state"] == "done")

    deleted = client.json("POST", f"/api/runs/{name}/delete")["deleted"]
    assert sorted(deleted) == sorted(again)
    assert client.json("GET", "/api/runs") == []
    status, _ = client.request("POST", f"/api/runs/{name}/delete")
    assert status == 404


def test_a_running_run_cannot_be_deleted(client):
    options = {"backend": "python", "tEnd": 1e6, "method": "forwardEuler", "dt": 1e-3}
    body = {"spec": example("gray-scott-2d"), "options": options}
    name = client.json("POST", "/api/runs", body)["name"]
    status, content = client.request("POST", f"/api/runs/{name}/delete")
    assert status == 400 and b"Stop the run" in content
    client.json("POST", f"/api/runs/{name}/cancel")
    client.json("POST", f"/api/runs/{name}/delete")
    assert not (client.workspace / name).exists()


def test_a_check_reads_bounds_given_as_expressions(client):
    spec = example("heat-1d")
    spec["parameters"] = spec["parameters"] | {"L": {"value": "1"}}
    spec["domain"]["bounds"] = [["-L/2", "L/2"]]
    options = {"backend": "python", "spacing": 0.05, "method": "forwardEuler", "dt": 1e-4}
    name = client.json("POST", "/api/runs", {"spec": spec, "options": options})["name"]
    run = client.wait(name, lambda r: r["state"] not in ("starting", "running"))
    assert run["state"] == "done", run
    # 20 steps halve twice, to 5.
    assert client.json("GET", f"/api/runs/{name}/convergence")["coarsest"] == 2


def test_opening_a_missing_folder_is_an_error(client, monkeypatch):
    monkeypatch.setattr(server.subprocess, "Popen", lambda args, **_: None)
    shutil.rmtree(client.workspace)
    status, content = client.request("POST", "/api/workspace/show")
    assert status == 400 and b"doesn't exist" in content


def test_features_in_use_match_those_the_converter_lists():
    for path in FIXTURES:
        spec = load(path)
        # The fixtures leave saved states out, which are how the editor tells that one is used.
        listed = set(spec["features"]) & SUPPORTED_FEATURES - {"initialStateFile"}
        assert editor.used_features(spec | {"features": []}) == sorted(listed), path.stem


def test_checks_follow_the_extensions_as_they_are_typed():
    spec = example("heat-1d")
    needs = editor.check(spec)["needs"]
    assert needs == {
        "features": [],
        "images": [],
        "random": False,
        "methods": None,
        "usesStep": False,
        "unsuitable": {"symplectic": needs["unsuitable"]["symplectic"]},
        "uniform": None,
    }
    spec["species"][0]["initialCondition"] = "RANDN"
    needs = editor.check(spec)["needs"]
    assert needs["features"] == ["randomInInitialCondition"] and needs["random"]
    spec["species"][0]["reaction"] = "WhiteNoise"
    needs = editor.check(spec)["needs"]
    assert "whiteNoise" in needs["features"] and needs["methods"] == ["forwardEuler"]
    spec["species"][0] |= {"reaction": "-T/dt + (T^2)_x + T_xf2", "initialCondition": "x"}
    result = editor.check(spec)
    assert result["errors"] == []
    assert result["needs"]["features"] == [
        "expressionDerivative",
        "secondOrderOneSidedDerivative",
        "timeStep",
    ]
    assert result["needs"]["usesStep"] and result["needs"]["methods"][0] == "rungeKutta4"
    assert r"\left(T^{2}\right)_{x}" in result["tex"] and r"\Delta t" in result["tex"]


def test_a_missing_image_is_asked_for_beside_its_field():
    spec = example("heat-1d")
    spec["species"][0]["reaction"] = "I_TR(x/2, y)"
    result = editor.check(spec)
    assert [e["path"] for e in result["errors"]] == ["images.I_T"]
    assert result["needs"]["images"] == ["I_T"] and result["tex"]


def test_masks_are_checked_and_moving_ones_need_fixed_steps():
    spec = load(REPO / "fixtures" / "presets" / "FHNGrowingHeart.json")
    result = editor.check(spec)
    assert result["errors"] == [] and "forwardEuler" in result["needs"]["methods"]
    spec["domain"]["mask"]["indicator"] = "x +* 2"
    assert [e["path"] for e in editor.check(spec)["errors"]] == ["domain.mask.indicator"]


def test_a_small_masked_domain_passes_the_check():
    spec = example("heat-1d")
    spec["domain"] |= {"shape": "mask", "mask": {"indicator": "0.01 - (x - 0.3)^2"}}
    for side in spec["species"][0]["boundaryConditions"]:
        spec["species"][0]["boundaryConditions"][side] = {"type": "neumann", "value": "0"}
    assert editor.check(spec)["errors"] == []


def test_the_extensions_are_typeset():
    spec = example("heat-1d")
    spec["species"][0]["reaction"] = "Int(T + 1) + T[x + dx, y] + WhiteNoise + ind(x > 0 && x < 1)"
    tex = editor.check(spec)["tex"]
    assert r"\int_\Omega \left(T + 1\right) \,\mathrm{d}\Omega" in tex
    assert r"T\left(x + \Delta x, y\right)" in tex
    assert r"\xi" in tex and r"\mathbb{1}\left[x > 0 \wedge x < 1\right]" in tex


def test_a_run_with_white_noise_has_no_convergence_check(client):
    spec = example("heat-1d")
    spec["species"][0]["reaction"] = "WhiteNoise"
    spec["features"] = ["whiteNoise"]
    options = {"backend": "python", "spacing": 0.1, "tEnd": 0.01, "dt": 0.001}
    name = client.json("POST", "/api/runs", {"spec": spec, "options": options})["name"]
    client.wait(name, lambda run: run["state"] == "done")
    assert "white noise" in client.json("GET", f"/api/runs/{name}/convergence")["refused"]
    status, _ = client.request("POST", f"/api/runs/{name}/convergence", {"coarser": 1, "finer": 1})
    assert status == 400


def sweep_of(client, **changes):
    """Start a sweep of a finished heat equation run."""
    body = {"spec": example("heat-1d"), "options": {"backend": "python", "spacing": 0.1}}
    run = client.json("POST", "/api/runs", body)["name"]
    client.wait(run, lambda r: r["state"] == "done")
    grid = {"type": "grid", "ranges": {"k": [0.5, 1], "m": [1, 3]}, "counts": {"k": 2, "m": 3}}
    return {"run": run, "design": grid, "measures": {}} | changes


def test_a_sweep_goes_from_a_run_to_its_measures(client):
    own = {"heat": {"expression": "T^2", "reduce": "integral"}}
    name = client.json("POST", "/api/sweeps", sweep_of(client, measures=own))["name"]
    finished = client.wait(name, lambda r: r["state"] not in ("starting", "running"))
    assert finished["state"] == "done", client.request("GET", f"/api/runs/{name}/log")
    assert finished["sweep"] == {"parameters": ["k", "m"], "design": "grid"}
    assert finished["progress"]["done"] == finished["progress"]["total"] == 6

    sweep = client.json("GET", f"/api/runs/{name}/sweep")
    assert set(sweep["quantities"]) == {"mean_T", "max_T", "min_T", "std_T", "heat"}
    assert sweep["samples"][-1] == [1, 3] and sweep["errors"] == {}
    for when in ("end", "mean", "max", "min", "0"):
        path = f"/api/runs/{name}/measure?quantity=heat&when={when}"
        answer = client.json("GET", path)
        assert len(answer["values"]) == 6 and answer["indices"] is None
    assert client.request("GET", f"/api/runs/{name}/measure?quantity=no&when=end")[0] == 404
    assert client.request("GET", f"/api/runs/{name}/measure?quantity=heat&when=999")[0] == 400

    outline = client.json("GET", f"/api/runs/{name}/samples/5/result")
    assert len(outline["t"]) == 1
    status, frame = client.request("GET", f"/api/runs/{name}/samples/5/frame?species=T&index=0")
    assert status == 200 and len(frame) == 4 * len(outline["axes"][0])
    assert client.request("GET", f"/api/runs/{name}/samples/6/result")[0] == 404
    levels = {"coarser": 0, "finer": 2}
    assert client.request("POST", f"/api/runs/{name}/convergence", levels)[0] == 400

    # Resuming a finished sweep finds nothing left to solve.
    assert client.json("POST", f"/api/runs/{name}/resume")["state"] in ("starting", "running")
    client.wait(name, lambda r: r["state"] == "done")
    assert client.json("POST", f"/api/runs/{name}/delete")["deleted"] == [name]


def test_a_sensitivity_analysis_gives_indices_for_any_measure(client):
    design = {"type": "sobol", "ranges": {"k": [0.01, 0.02], "m": [1, 2]}, "n": 16}
    name = client.json("POST", "/api/sweeps", sweep_of(client, design=design))["name"]
    client.wait(name, lambda r: r["state"] == "done")
    answer = client.json("GET", f"/api/runs/{name}/measure?quantity=std_T&when=end")
    assert len(answer["values"]) == 16 * 4 and answer["problem"] is None
    assert len(answer["indices"]["total"]) == 2
    # Every run starts from the same largest value, so nothing explains its variance.
    answer = client.json("GET", f"/api/runs/{name}/measure?quantity=max_T&when=0")
    assert answer["indices"] is None and "same in every run" in answer["problem"]


def test_sweeps_with_mistakes_are_refused_before_they_start(client):
    body = sweep_of(client)
    before = client.json("GET", "/api/runs")
    ranges = {"k": [0, 1], "m": [1, 2]}
    for changes in (
        {"measures": {"bad": {"expression": "mystery", "reduce": "mean"}}},
        {"measures": {"mean_T": {"expression": "T", "reduce": "mean"}}},
        {"measures": {"two words": {"expression": "T", "reduce": "mean"}}},
        {"design": {"type": "grid", "ranges": {}, "counts": {}}},
        {"design": {"type": "grid", "ranges": ranges, "counts": {"k": 1000, "m": 1000}}},
        {"design": {"type": "sobol", "ranges": ranges, "n": 100}},
        {"design": "grid"},
        {"design": {"type": "grid", "ranges": [1], "counts": {}}},
        {"design": {"type": "grid", "ranges": {"k": [None, 1]}, "counts": {"k": 2}}},
        {"design": {"type": "grid", "ranges": {"k": [0, 1]}, "counts": {"k": float("inf")}}},
        {"measures": ["T"]},
        {"measures": {"bad": {"expression": 1, "reduce": "mean"}}},
        {"measures": {"bad": {"expression": "", "reduce": "mean"}}},
        {"measures": {"bad": {"reduce": "mean"}}},
        {"run": 5},
    ):
        assert client.request("POST", "/api/sweeps", body | changes)[0] == 400, changes
    assert client.json("GET", "/api/runs") == before


def test_the_size_of_the_domain_is_evaluated_for_the_editor_and_runs(client):
    spec = example("gray-scott-2d")
    spec["domain"]["bounds"] = [["-L_x/2", "-L_x/2 + 80"], [0, "1000*a + 3"]]
    assert editor.check(spec)["bounds"] == [(-40, 40), (0, pytest.approx(40))]
    spec["domain"]["bounds"][0][1] = "mystery"
    assert editor.check(spec)["bounds"] is None
    body = {
        "spec": example("heat-1d"),
        "options": {"backend": "python", "rtol": 1e-4, "atol": 1e-7},
    }
    name = client.json("POST", "/api/runs", body)["name"]
    run = client.wait(name, lambda r: r["state"] == "done")
    assert run["bounds"] == [[0, 1]]
    used = client.json("GET", f"/api/runs/{name}/result")["attributes"]
    assert (used["rtol"], used["atol"]) == (1e-4, 1e-7)

import http.client
import json
import threading
import time
from pathlib import Path

import pytest
from conftest import EXAMPLES, load

from visualpde_research.hub import backends
from visualpde_research.hub.server import Hub


class Client:
    def __init__(self, hub: Hub) -> None:
        self.port = hub.server_address[1]
        self.token = hub.token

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
    client = Client(hub)
    client.json("POST", "/api/settings", {"workspace": str(tmp_path / "runs")})
    yield client
    for name in list(hub.runs.processes):
        hub.runs.cancel(name)
    hub.shutdown()
    hub.server_close()


def example(stem: str) -> dict:
    return load(next(p for p in EXAMPLES if p.stem == stem))


def test_first_launch_asks_for_a_workspace(tmp_path):
    hub = Hub(0, tmp_path / "settings.json")
    try:
        threading.Thread(target=hub.serve_forever, daemon=True).start()
        state = Client(hub).json("GET", "/api/state")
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
    status, frame = client.request("GET", f"/api/runs/{name}/frame?species=T&index=0")
    assert status == 200 and len(frame) == 4 * 11
    assert client.request("GET", f"/api/runs/{name}/frame?species=T&index=999")[0] == 404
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


def test_matlab_commands_quote_paths():
    script = backends.command("matlab", "matlab", Path("/runs/it's here"))[-1]
    assert "visualpdeResearch.run('/runs/it''s here')" in script

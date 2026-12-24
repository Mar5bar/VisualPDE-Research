"""The hub's web server (docs/decisions/0006-hub.md)."""

from __future__ import annotations

import errno
import http.client
import json
import mimetypes
import os
import secrets
import shutil
import signal
import subprocess
import sys
import tempfile
import time
import webbrowser
from http import HTTPStatus
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer
from pathlib import Path
from typing import Any, cast
from urllib.parse import parse_qs, urlsplit

import numpy as np

from .. import kernel
from ..discretisation import constant_value
from ..problem import Problem
from ..spec import SPEC_VERSION, SpecError
from ..sweeps import run_folder
from ..version import __version__
from . import editing, measures, results
from . import settings as hub_settings
from .backends import executables, install_numba, uninstall_command, update_command
from .editor import check, evaluated_bounds
from .runs import Runs

STATIC = Path(__file__).resolve().parent / "static"
PORTS = range(8737, 8747)
EVENT_INTERVAL = 0.25  # seconds between checks for progress


def show_folder(folder: Path) -> None:
    """Open a folder in the system's file manager, as the hub runs on the user's computer."""
    if not folder.is_dir():
        raise ValueError(f"The folder {folder} doesn't exist yet")
    opener = {"darwin": "open", "win32": "explorer"}.get(sys.platform, "xdg-open")
    subprocess.Popen([opener, str(folder)], stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)


class Hub(ThreadingHTTPServer):
    daemon_threads = True

    def __init__(self, port: int, settings_path: Path) -> None:
        super().__init__(("127.0.0.1", port), Handler)
        self.settings_path = settings_path
        self.settings = hub_settings.load(settings_path)
        self.token = secrets.token_urlsafe(24)
        workspace = self.settings.get("workspace")
        self.runs = Runs(Path(workspace) if workspace else hub_settings.default_workspace())

    @property
    def url(self) -> str:
        """The hub's address, carrying the token in the fragment, which is never sent."""
        return f"http://127.0.0.1:{self.server_address[1]}/#token={self.token}"


def serve(port: int | None = None, open_browser: bool = True) -> None:
    """Run the hub until interrupted, or show the one that is already running.

    Parameters
    ----------
    port : int, optional
        The port to listen on, which always starts another hub. Defaults to the first free one of
        8737 to 8746.
    open_browser : bool, default True
        Whether to open the hub in the default web browser.
    """
    settings_path = hub_settings.default_path()
    address = settings_path.with_name("hub-address")
    if port is None and open_browser and (url := running(address)):
        print(f"VisualPDE Research is already open, at {url}")
        webbrowser.open(url)
        return
    hub = _bind([port] if port is not None else list(PORTS), settings_path)
    remember(hub.url, address)
    print(f"VisualPDE Research hub at {hub.url} (Ctrl-C to stop)", flush=True)
    if open_browser:
        webbrowser.open(hub.url)
    # Closing the terminal sends SIGHUP, which would end the hub without stopping its runs.
    for name in ("SIGHUP", "SIGTERM"):
        if hasattr(signal, name):
            signal.signal(getattr(signal, name), signal.default_int_handler)
    try:
        hub.serve_forever()
    except KeyboardInterrupt:
        pass
    finally:
        for name in list(hub.runs.processes):
            hub.runs.cancel(name)
        hub.server_close()
        address.unlink(missing_ok=True)


def remember(url: str, address: Path) -> None:
    """Record a hub's address where only this user can read it, as it carries the token."""
    address.parent.mkdir(parents=True, exist_ok=True)
    address.unlink(missing_ok=True)
    address.touch(mode=0o600)
    address.write_text(url, encoding="utf-8")


def running(address: Path) -> str | None:
    """Return the recorded address if a hub still answers there."""
    if not address.exists():
        return None
    url = address.read_text(encoding="utf-8")
    parts = urlsplit(url)
    connection = http.client.HTTPConnection(parts.netloc, timeout=2)
    try:
        connection.request(
            "GET", "/api/state", headers={"X-Hub-Token": parts.fragment.removeprefix("token=")}
        )
        return url if connection.getresponse().status == HTTPStatus.OK else None
    except (OSError, http.client.HTTPException):
        return None
    finally:
        connection.close()


def _bind(ports: list[int], settings_path: Path) -> Hub:
    for port in ports:
        try:
            return Hub(port, settings_path)
        except OSError as exc:
            if exc.errno != errno.EADDRINUSE:
                raise
    raise OSError(f"No free port among {ports}; pass another with --port")


class Handler(BaseHTTPRequestHandler):
    server: Hub  # pyright: ignore[reportIncompatibleVariableOverride]

    def do_GET(self) -> None:
        self._dispatch("GET")

    def do_POST(self) -> None:
        self._dispatch("POST")

    def log_message(self, format: str, *args: Any) -> None:
        pass  # the terminal shows the hub's address, not every request

    def _dispatch(self, method: str) -> None:
        url = urlsplit(self.path)
        self.query = {k: v[0] for k, v in parse_qs(url.query).items()}
        parts = [p for p in url.path.split("/") if p]
        # The Host check stops DNS rebinding. The token stops other websites, and other users of
        # this computer: it reaches the page only in the address the hub opens (ADR 0006).
        port = self.server.server_address[1]
        if self.headers.get("Host") not in (f"127.0.0.1:{port}", f"localhost:{port}"):
            return self._error(HTTPStatus.FORBIDDEN, "Unexpected Host header")
        try:
            if parts[:1] != ["api"]:
                return self._static(parts) if method == "GET" else self._not_found()
            token = self.headers.get("X-Hub-Token") or self.query.get("token")
            if not secrets.compare_digest(token or "", self.server.token):
                return self._error(HTTPStatus.FORBIDDEN, "Missing or wrong hub token")
            self._api(method, parts[1:])
        except (SpecError, ValueError, OSError) as exc:
            self._error(HTTPStatus.BAD_REQUEST, str(exc))
        except KeyError:
            self._not_found()

    def _api(self, method: str, parts: list[str]) -> None:
        runs = self.server.runs
        match method, parts:
            case "GET", ["state"]:
                self._json(self._state())
            case "POST", ["settings"]:
                self._save_settings(self._body())
            case "POST", ["numba"]:
                install_numba()
                self._json(self._state())
            case "POST", ["workspace", "show"]:
                show_folder(self.server.runs.workspace)
                self._json({})
            case "POST", ["check"]:
                spec = self._body().get("spec")
                if not isinstance(spec, dict):
                    raise ValueError("Expected a spec, as a JSON object")
                self._json(check(spec))
            case "GET", ["blank"]:
                self._json(editing.blank())
            case "POST", ["edit"]:
                body = self._body()
                if not all(isinstance(body.get(key), dict) for key in ("spec", "change")):
                    raise ValueError("Expected a spec and a change, each a JSON object")
                self._json(editing.edit(body["spec"], body["change"]))
            case "GET", ["runs"]:
                checks = runs.checks()
                self._json([runs.summary(n) | checks.get(n, {}) for n in runs.names()])
            case "POST", ["runs"]:
                self._json({"name": self._create_run(self._body())})
            case "POST", ["sweeps"]:
                self._json({"name": self._create_sweep(self._body())})
            case "POST", ["runs", name, "resume"]:
                runs.resume(name, self._executable(runs.options(name)))
                self._json(runs.summary(name))
            case "GET", ["runs", name, "sweep"]:
                directory = self._finished_sweep(name)
                definition = json.loads((directory / "sweep.json").read_text(encoding="utf-8"))
                self._json(measures.describe(directory, definition))
            case "GET", ["runs", name, "measure"]:
                directory = self._finished_sweep(name)
                self._json(measures.evaluate(directory, self.query["quantity"], self.query["when"]))
            case "GET", ["runs", name, "samples", index, ("result" | "frame") as part]:
                path = run_folder(runs.directory(name), int(index)) / "result.h5"
                if part == "result":
                    self._json(results.outline(path))
                else:
                    index = int(self.query["index"])
                    self._send_field(results.stored(path, self.query["species"], index))
            case "GET", ["runs", name]:
                directory = runs.directory(name)
                spec = json.loads((directory / "spec.json").read_text(encoding="utf-8"))
                self._json(
                    runs.summary(name)
                    | runs.checks().get(name, {})
                    | {"spec": spec, "options": runs.options(name), "colourRange": _range(spec)}
                    | {"bounds": evaluated_bounds(spec)}
                )
            case "POST", ["runs", name, "convergence"]:
                body = self._body()
                coarser, finer = body.get("coarser"), body.get("finer")
                if not isinstance(coarser, int) or not isinstance(finer, int):
                    raise ValueError("Expected the numbers of coarser and finer runs")
                runs.check_convergence(
                    name, coarser, finer, lambda: self._executable(runs.options(name))
                )
                self._json(runs.convergence(name))
            case "GET", ["runs", name, "convergence"]:
                self._json(runs.convergence(name))
            case "POST", ["runs", name, "time-check"]:
                runs.check_time(name, lambda: self._executable(runs.options(name)))
                self._json(runs.time_check(name))
            case "GET", ["runs", name, "time-check"]:
                self._json(runs.time_check(name))
            case "POST", ["runs", name, "delete"]:
                self._json({"deleted": runs.delete(name)})
            case "POST", ["runs", name, "cancel"]:
                runs.cancel(name)
                self._json(runs.summary(name))
            case "GET", ["runs", name, "log"]:
                log = runs.directory(name) / "log.txt"
                text = log.read_text(encoding="utf-8", errors="replace") if log.exists() else ""
                self._send(HTTPStatus.OK, "text/plain; charset=utf-8", text.encode())
            case "GET", ["runs", name, "events"]:
                self._events(name)
            case "GET", ["runs", name, "result"]:
                directory = runs.directory(name)
                outline = results.outline(directory / "result.h5")
                if outline["attributes"].get("space") == "spectral":
                    outline["tail"] = results.tail(
                        results.spec_of(directory), directory / "result.h5"
                    )
                self._json(outline)
            case "GET", ["runs", name, "frame"]:
                expression, index = self.query["expression"], int(self.query["index"])
                self._send_field(results.field(runs.directory(name), expression, index))
            case "GET", ["runs", name, "history"]:
                expression, reduce = self.query["expression"], self.query["reduce"]
                self._json(results.history(runs.directory(name), expression, reduce))
            case "GET", ["runs", name, "table"]:
                expression, index = self.query["expression"], int(self.query["index"])
                table = results.table(runs.directory(name), expression, index)
                self._send(HTTPStatus.OK, "text/csv; charset=utf-8", table.encode())
            case "GET", ["runs", name, "tables"]:
                # On disk rather than in memory, as fine grids make large files.
                with tempfile.TemporaryFile() as file:
                    results.write_tables(runs.directory(name), self.query["expression"], file)
                    size = file.tell()
                    file.seek(0)
                    self._start(HTTPStatus.OK, "application/zip", size)
                    shutil.copyfileobj(file, self.wfile)
            case _:
                self._not_found()

    def _state(self) -> dict[str, Any]:
        settings = self.server.settings
        return {
            "settings": settings,
            "needsSetup": "workspace" not in settings,
            "workspace": str(self.server.runs.workspace),
            "backends": executables(settings),
            "processors": os.cpu_count() or 1,
            "sensitivity": measures.has_salib(),
            "numba": kernel.is_available(),
            "version": __version__,
            "specVersion": SPEC_VERSION,
            "updateCommand": update_command(),
            "uninstallCommand": uninstall_command(),
        }

    def _save_settings(self, changes: dict[str, Any]) -> None:
        settings = {k: v for k, v in (self.server.settings | changes).items() if v is not None}
        hub_settings.check(settings)
        workspace = Path(settings["workspace"]).expanduser()
        if not workspace.is_absolute():
            raise ValueError(f"The folder for runs must be a full path, not {str(workspace)!r}")
        workspace.mkdir(parents=True, exist_ok=True)
        settings["workspace"] = str(workspace)
        hub_settings.save(self.server.settings_path, settings)
        self.server.settings = settings
        self.server.runs.workspace = workspace
        self._json(self._state())

    def _create_run(self, body: dict[str, Any]) -> str:
        spec, options = body.get("spec"), body.get("options")
        if not isinstance(spec, dict) or not isinstance(options, dict):
            raise ValueError("Expected a spec and options, each a JSON object")
        executable = self._executable(options)
        runs = self.server.runs
        name = runs.create(spec, options)
        runs.start(name, executable)
        return name

    def _create_sweep(self, body: dict[str, Any]) -> str:
        """Start a sweep of a finished run's parameters."""
        runs = self.server.runs
        if not isinstance(body.get("run"), str):
            raise ValueError("Expected the name of the run to sweep")
        source = runs.directory(body["run"])
        spec = json.loads((source / "spec.json").read_text(encoding="utf-8"))
        options = runs.options(body["run"])
        executable = self._executable(options)
        samples = measures.choose_samples(body.get("design", {}))
        quantities = measures.all_measures(spec, body.get("measures", {}))
        name = runs.create_sweep(spec, options, samples, quantities)
        runs.start(name, executable)
        return name

    def _finished_sweep(self, name: str) -> Path:
        directory = self.server.runs.directory(name)
        if not (directory / "quantities.h5").is_file():
            raise KeyError(name)
        return directory

    def _send_field(self, field: np.ndarray) -> None:
        content = np.asarray(field, dtype="<f4").tobytes()
        self._send(HTTPStatus.OK, "application/octet-stream", content)

    def _executable(self, options: dict[str, Any]) -> str:
        backend = str(options.get("backend"))
        executable = executables(self.server.settings).get(backend)
        if executable is None:
            raise ValueError(f"The {backend} backend is not available on this computer")
        return executable

    def _events(self, name: str) -> None:
        """Stream the run's progress and state as server-sent events until it ends."""
        runs = self.server.runs
        runs.directory(name)  # an unknown run is a 404, before the stream starts
        self.send_response(HTTPStatus.OK)
        self.send_header("Content-Type", "text/event-stream")
        self.send_header("Cache-Control", "no-store")
        self.end_headers()
        sent = None
        try:
            while True:
                summary = runs.summary(name)
                if summary != sent:
                    self.wfile.write(f"data: {json.dumps(summary)}\n\n".encode())
                    self.wfile.flush()
                    sent = summary
                if summary["state"] not in ("starting", "running"):
                    return
                time.sleep(EVENT_INTERVAL)
        except (BrokenPipeError, ConnectionResetError):
            return  # the page was closed

    def _static(self, parts: list[str]) -> None:
        path = (STATIC / "/".join(parts or ["index.html"])).resolve()
        if not path.is_relative_to(STATIC) or not path.is_file():
            return self._not_found()
        content = path.read_bytes()
        kind = mimetypes.guess_type(path.name)[0] or "application/octet-stream"
        if kind == "text/javascript" or path.suffix == ".js":
            kind = "text/javascript"
        if kind.startswith("text/"):
            kind += "; charset=utf-8"
        self._send(HTTPStatus.OK, kind, content)

    def _body(self) -> dict[str, Any]:
        length = int(self.headers.get("Content-Length", 0))
        body = json.loads(self.rfile.read(length) or b"{}")
        if not isinstance(body, dict):
            raise ValueError("Expected a JSON object")
        return cast(dict[str, Any], body)

    def _json(self, content: Any) -> None:
        self._send(HTTPStatus.OK, "application/json", json.dumps(content).encode())

    def _error(self, status: HTTPStatus, message: str) -> None:
        self._send(status, "application/json", json.dumps({"error": message}).encode())

    def _not_found(self) -> None:
        self._error(HTTPStatus.NOT_FOUND, f"Nothing at {self.path}")

    def _send(self, status: HTTPStatus, kind: str, content: bytes) -> None:
        self._start(status, kind, len(content))
        self.wfile.write(content)

    def _start(self, status: HTTPStatus, kind: str, length: int) -> None:
        self.send_response(status)
        self.send_header("Content-Type", kind)
        self.send_header("Content-Length", str(length))
        self.send_header("Cache-Control", "no-store")
        self.send_header("X-Frame-Options", "DENY")
        self.end_headers()


def _range(spec: dict[str, Any]) -> list[float] | str:
    """Evaluate the colour range for ``outputs.plot``, or give "auto" to fit each frame."""
    limits = spec.get("outputs", {}).get("colourRange", "auto")
    if limits == "auto":
        return "auto"
    try:
        problem = Problem(spec)
        return [constant_value(problem, limit) for limit in limits]
    except ValueError:
        return "auto"  # a range the hub can't evaluate shouldn't stop the result being shown

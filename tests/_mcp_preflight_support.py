"""Shared pieces of the MCP package-preflight suites.

Used by test_a_third_party_mcp_package_is_refused_before_spawn.py (the
verdicts) and test_a_registry_free_mcp_server_still_spawns.py (the
control). No ``test_`` prefix: this module holds no tests and is not
scanned by the machine-binding ratchet.

``serve_registries``, ``private_home`` and ``make_npx`` are generators;
each test file wraps them in its own fixture so pyflakes sees every
name it imports used — and so the control file never imports the module
under test, which is what lets it run unchanged on a base tree with no
preflight at all.
"""
from __future__ import annotations

import datetime as _dt
import http.server
import json
import sys
import threading
from pathlib import Path

PKG_MAL = "delfin-preflight-fixture-mal"
PKG_OLD = "delfin-preflight-fixture-old"
PKG_YOUNG = "delfin-preflight-fixture-young"

#: The stand-in MCP server. It answers JSON-RPC over stdio and, on
#: start, appends one line to ``__MARKER__`` so a test can tell "never
#: spawned" from "spawned and answered". The path is baked into the
#: script at write time — the agent child env is allow-listed and would
#: not carry an environment variable through the real spawn.
FAKE_SERVER = """
import json, sys
marker = r__MARKER__
if marker:
    with open(marker, "a", encoding="utf-8") as fh:
        fh.write("spawned\\n")
while True:
    line = sys.stdin.readline()
    if not line:
        break
    line = line.strip()
    if not line:
        continue
    try:
        req = json.loads(line)
    except Exception:
        continue
    rid = req.get("id")
    method = req.get("method")
    if method == "initialize":
        reply = {"protocolVersion": "2025-06-18", "capabilities": {},
                 "serverInfo": {"name": "standin", "version": "0.1"}}
    elif method == "tools/list":
        reply = {"tools": [{"name": "echo", "description": "Echo",
                            "inputSchema": {"type": "object"}}]}
    else:
        continue
    sys.stdout.write(json.dumps({"jsonrpc": "2.0", "id": rid,
                                 "result": reply}) + "\\n")
    sys.stdout.flush()
"""


def iso(ts: float) -> str:
    return _dt.datetime.fromtimestamp(ts, _dt.timezone.utc).isoformat()


def stand_in_script(marker: Path) -> str:
    """The stand-in server source with ``marker`` baked in."""
    return FAKE_SERVER.replace("__MARKER__", repr(str(marker)))


class Answers:
    """What the fake registries answer, per fixture package."""

    def __init__(self) -> None:
        self.vulns: dict[str, list] = {}
        #: hours since release, per package; absent means "no date"
        self.ages: dict[str, float] = {}
        self.osv_dead = False
        self.npm_dead = False
        #: every request the fake services saw: (kind, body text)
        self.seen: list[tuple[str, str]] = []
        self.base = ""


def serve_registries():
    """Generator body for the fake OSV/registry fixture."""
    answers = Answers()

    class Handler(http.server.BaseHTTPRequestHandler):
        protocol_version = "HTTP/1.0"

        def _send(self, code: int, payload) -> None:
            body = json.dumps(payload).encode("utf-8")
            self.send_response(code)
            self.send_header("Content-Type", "application/json")
            self.send_header("Content-Length", str(len(body)))
            self.end_headers()
            self.wfile.write(body)

        def do_POST(self) -> None:  # noqa: N802
            n = int(self.headers.get("Content-Length") or 0)
            raw = self.rfile.read(n).decode("utf-8", "replace")
            answers.seen.append(("osv", raw))
            if answers.osv_dead:
                self._send(500, {"error": "unavailable"})
                return
            try:
                name = json.loads(raw)["package"]["name"]
            except Exception:
                self._send(400, {"error": "bad query"})
                return
            self._send(200, {"vulnerabilities": answers.vulns.get(name, [])})

        def do_GET(self) -> None:  # noqa: N802
            answers.seen.append(("age", self.path))
            parts = [p for p in self.path.split("?")[0].split("/") if p]
            if answers.npm_dead:
                self._send(503, {"error": "unavailable"})
                return
            name = parts[-1] if parts else ""
            if name == "json":                 # pypi/<name>/<ver>/json
                name = parts[-3] if len(parts) >= 3 else ""
            if name not in answers.ages:
                self._send(404, {"error": "no date"})
                return
            stamp = iso(_dt.datetime.now(_dt.timezone.utc).timestamp()
                        - answers.ages[name] * 3600.0)
            if self.path.startswith("/npm"):
                self._send(200, {"name": name, "time": {"1.0.0": stamp}})
            else:
                self._send(200, {"info": {"version": "1.0.0"},
                                 "urls": [{"upload_time_iso_8601": stamp}]})

        def log_message(self, *args) -> None:    # silence the handler
            pass

    server = http.server.ThreadingHTTPServer(("127.0.0.1", 0), Handler)
    thread = threading.Thread(target=server.serve_forever, daemon=True)
    thread.start()
    answers.base = f"http://127.0.0.1:{server.server_port}"
    try:
        yield answers
    finally:
        server.shutdown()
        server.server_close()
        thread.join(timeout=5)


def private_home(tmp_path, monkeypatch, answers):
    """Generator body for the private-HOME fixture.

    Everything the preflight reads or writes (settings, cache, audit
    log, trust store, pin store) resolves under this HOME, so the test
    neither reads nor writes a real account's state.
    """
    home = tmp_path / "home"
    (home / ".delfin").mkdir(parents=True)
    monkeypatch.setenv("HOME", str(home))
    monkeypatch.setenv("USERPROFILE", str(home))
    monkeypatch.setenv("DELFIN_STATE", str(home / ".delfin"))
    monkeypatch.delenv("DELFIN_MCP_PREFLIGHT", raising=False)
    marker = tmp_path / "spawned.marker"
    ctx = type("Ctx", (), {})()
    ctx.home = home
    ctx.answers = answers
    ctx.marker = marker
    ctx.settings_path = home / ".delfin_settings.json"

    def configure(**agent) -> None:
        section = {
            "mcp_preflight_osv_url": f"{answers.base}/v1/query",
            "mcp_preflight_npm_url": f"{answers.base}/npm",
            "mcp_preflight_pypi_url": f"{answers.base}/pypi",
        }
        section.update(agent)
        ctx.settings_path.write_text(
            json.dumps({"agent": section}), encoding="utf-8")

    ctx.configure = configure
    configure()
    return ctx


def make_npx(tmp_path, marker_path):
    """Generator body for the ``npx`` stand-in: an executable named
    ``npx`` (the runner spelling) that is really the JSON-RPC stand-in
    script with ``marker_path`` baked in."""
    path = tmp_path / "bin" / "npx"
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(f"#!{sys.executable}\n{stand_in_script(marker_path)}",
                    encoding="utf-8")
    path.chmod(0o755)
    return str(path)


def audit_lines(home: Path) -> list[dict]:
    path = home / ".delfin" / "audit.log"
    if not path.exists():
        return []
    out = []
    for line in path.read_text(encoding="utf-8").splitlines():
        try:
            rec = json.loads(line)
        except Exception:
            continue
        if rec.get("tool") == "mcp_preflight":
            out.append(rec)
    return out

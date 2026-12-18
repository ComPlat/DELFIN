"""A third-party MCP package is checked against known-bad releases BEFORE it spawns.

Input: the real launch path — ``MCPServer.list_tools()`` (which reaches
``initialize`` → ``start`` → the spawn) — for a server whose command is
an executable named ``npx`` (a local stand-in that answers JSON-RPC and
marks its own start in a file), configured to load a fixture package.
The OSV endpoint and the registry date lookups are a local HTTP server
on 127.0.0.1 that only this test talks to: the real network is never
used, and the OSV answer is whatever the test plants.

Output: whether a process was spawned at all (the stand-in writes a
marker when it runs — a refusal must leave no marker), what
``last_error`` the server recorded, and the record written to the audit
log.

Semantics under test (each red on ``origin/main``, which has no
``delfin.agent.mcp_preflight`` at all and spawns whatever the entry
names):

* an OSV answer with ``MAL-2025-0001`` refuses: no process is spawned,
  the refusal names the advisory id, and an audit record is written
  under decision ``denied``;
* a clean answer spawns;
* an OSV outage on a launch with no digest pin refuses (fail closed);
  the same outage for a server the digest-pin store already vouches for
  spawns with a warning that names the outage;
* a release younger than the age floor refuses; an older one spawns;
* a launch naming no version, or a range, cannot be checked and refuses;
* only an ``agent.mcp_preflight_allow`` entry in the person's settings
  lets a known-bad package start, and that too is audited;
* the only bytes that leave DELFIN are the package coordinates.

The control at the end — a ``python -m`` server with no registry
package — spawns on both trees, so a refusal here is the preflight and
not a test harness that cannot spawn anything.
"""
from __future__ import annotations

import datetime as _dt
import http.server
import json
import os
import sys
import threading
from pathlib import Path

import pytest

from delfin.agent import mcp_client as M
from delfin.agent import mcp_preflight as PF

PKG_MAL = "delfin-preflight-fixture-mal"
PKG_OLD = "delfin-preflight-fixture-old"
PKG_YOUNG = "delfin-preflight-fixture-young"

#: The stand-in MCP server. It answers JSON-RPC over stdio and, on
#: start, appends one line to ``__MARKER__`` so a test can tell "never
#: spawned" from "spawned and answered". The path is baked into the
#: script at write time — the agent child env is allow-listed and would
#: not carry an environment variable through the real spawn.
_FAKE_SERVER = """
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


def _iso(ts: float) -> str:
    return _dt.datetime.fromtimestamp(ts, _dt.timezone.utc).isoformat()


class _Answers:
    """What the fake registries answer, per fixture package."""

    def __init__(self) -> None:
        self.vulns: dict[str, list] = {}
        #: hours since release, per package; absent means "no date"
        self.ages: dict[str, float] = {}
        self.osv_dead = False
        self.npm_dead = False
        #: every request the fake services saw: (kind, body text)
        self.seen: list[tuple[str, str]] = []


@pytest.fixture
def fake_registries():
    answers = _Answers()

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
            stamp = _iso(_dt.datetime.now(_dt.timezone.utc).timestamp()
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


@pytest.fixture
def home(tmp_path, monkeypatch, fake_registries):
    """A private HOME + state dir with settings pointing at the fakes.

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
    ctx.answers = fake_registries
    ctx.marker = marker
    ctx.settings_path = home / ".delfin_settings.json"

    def configure(**agent) -> None:
        section = {
            "mcp_preflight_osv_url": f"{fake_registries.base}/v1/query",
            "mcp_preflight_npm_url": f"{fake_registries.base}/npm",
            "mcp_preflight_pypi_url": f"{fake_registries.base}/pypi",
        }
        section.update(agent)
        ctx.settings_path.write_text(
            json.dumps({"agent": section}), encoding="utf-8")

    ctx.configure = configure
    configure()
    return ctx


@pytest.fixture
def npx(tmp_path, home):
    """An executable named ``npx``: the runner spelling, runnable here."""
    path = tmp_path / "bin" / "npx"
    path.parent.mkdir(parents=True, exist_ok=True)
    script = _FAKE_SERVER.replace("__MARKER__", repr(str(home.marker)))
    path.write_text(f"#!{sys.executable}\n{script}", encoding="utf-8")
    path.chmod(0o755)
    return str(path)


def _server(npx: str, args: list[str], name: str = "fixture") -> M.MCPServer:
    return M.MCPServer(name=name, command=npx, args=args)

def _audit_lines(home: Path) -> list[dict]:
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


def test_a_malicious_release_is_refused_and_never_spawns(home, npx):
    """The acceptance case: MAL-2025-0001 means no process, named id, audit."""
    home.answers.vulns[PKG_MAL] = [{"id": "MAL-2025-0001",
                                    "affected": [{"versions": ["1.0.0"]}]}]
    srv = _server(npx, ["-y", f"{PKG_MAL}@1.0.0"])

    tools = srv.list_tools()          # the product path that used to spawn

    assert tools == [], "the malicious package answered with tools"
    assert srv.proc is None, "a process handle exists"
    assert not home.marker.exists(), "the package was spawned anyway"
    assert "MAL-2025-0001" in srv.last_error
    assert "delfin-preflight-fixture-mal" in srv.last_error
    records = _audit_lines(home.home)
    assert records, "no audit record was written"
    assert records[-1]["decision"] == "denied"
    assert "MAL-2025-0001" in json.dumps(records[-1])


def test_a_clean_answer_spawns_and_lists_its_tools(home, npx):
    home.answers.ages[PKG_OLD] = 48.0
    srv = _server(npx, ["-y", f"{PKG_OLD}@1.0.0"])

    tools = srv.list_tools()

    assert [t.name for t in tools] == ["echo"], srv.last_error
    assert home.marker.exists(), "the clean package never started"
    assert srv.last_error == ""
    assert _audit_lines(home.home) == [], "a clean spawn wrote a refusal"


def test_an_osv_outage_refuses_an_unpinned_launch(home, npx):
    """Fail closed: an unreachable reputation service is not a way past."""
    home.answers.ages[PKG_OLD] = 48.0
    home.answers.osv_dead = True
    srv = _server(npx, ["-y", f"{PKG_OLD}@1.0.0"])

    tools = srv.list_tools()

    assert tools == []
    assert not home.marker.exists()
    assert "outage" in srv.last_error.lower() or "refused" in srv.last_error
    assert _audit_lines(home.home)[-1]["decision"] == "denied"


def test_an_osv_outage_warns_for_a_digest_pinned_server(home, npx):
    """The pin the person already accepted downgrades the outage to a
    warning that names the outage — and the warning is recorded."""
    home.answers.ages[PKG_OLD] = 48.0
    srv = _server(npx, ["-y", f"{PKG_OLD}@1.0.0"], name="pinned-one")
    # The person has used this server before: its tool digests are pinned.
    key = M.server_key("pinned-one", srv)
    M.pin_accept(key, "echo", "0" * 64)
    assert (M._pins_now().get(key) or {}).get("tools"), "pin not recorded"
    home.answers.osv_dead = True

    tools = srv.list_tools()

    assert [t.name for t in tools] == ["echo"], srv.last_error
    assert home.marker.exists(), "a pinned server was withheld by the outage"
    records = _audit_lines(home.home)
    assert records and "outage" in json.dumps(records[-1])
    assert "unreachable" in records[-1]["reason"].lower() \
        or "could not" in records[-1]["reason"].lower()


def test_a_release_younger_than_the_floor_is_refused(home, npx):
    home.answers.ages[PKG_YOUNG] = 1.0     # one hour old, floor is 24
    srv = _server(npx, ["-y", f"{PKG_YOUNG}@1.0.0"])

    tools = srv.list_tools()

    assert tools == []
    assert not home.marker.exists()
    assert "age" in srv.last_error or "too new" in srv.last_error


def test_the_age_floor_is_the_persons_setting(home, npx):
    """A 1-hour-old release spawns when the person set the floor to 0:
    the floor read is the setting, not a hard-coded verdict."""
    home.configure(**{"mcp_preflight_min_age_hours": 0})
    home.answers.ages[PKG_YOUNG] = 1.0
    srv = _server(npx, ["-y", f"{PKG_YOUNG}@1.0.0"])

    tools = srv.list_tools()

    assert [t.name for t in tools] == ["echo"], srv.last_error


def test_a_launch_naming_no_version_is_refused_without_a_query(home, npx):
    """"npx -y pkg" tracks the newest release: unchecked, so refused, and
    nothing is asked of the registries for a token that names no release."""
    home.answers.ages[PKG_OLD] = 48.0
    before = len(home.answers.seen)
    srv = _server(npx, ["-y", PKG_OLD])

    tools = srv.list_tools()

    assert tools == []
    assert not home.marker.exists()
    assert "version" in srv.last_error
    assert len(home.answers.seen) == before, "a versionless launch was queried"


def test_a_version_range_is_refused_as_unpinned(home, npx):
    home.answers.ages[PKG_OLD] = 48.0
    srv = _server(npx, ["-y", f"{PKG_OLD}@^1.0.0"])

    tools = srv.list_tools()

    assert tools == []
    assert not home.marker.exists()
    assert "unpinned" in srv.last_error or "range" in srv.last_error


def test_only_a_person_written_allow_entry_lets_it_through(home, npx):
    """The settings allow-list admits the known-bad fixture, audited as
    the person's decision; an entry naming a different package does not."""
    home.answers.vulns[PKG_MAL] = [{"id": "MAL-2025-0001",
                                    "affected": [{"versions": ["1.0.0"]}]}]
    home.configure(**{"mcp_preflight_allow": [f"npm:{PKG_MAL}"]})
    srv = _server(npx, ["-y", f"{PKG_MAL}@1.0.0"])

    tools = srv.list_tools()

    assert [t.name for t in tools] == ["echo"], srv.last_error
    records = _audit_lines(home.home)
    assert records and records[-1]["decision"] == "allowed_by_person"

    home.configure(**{"mcp_preflight_allow": ["npm:some-other-package"]})
    other = _server(npx, ["-y", f"{PKG_MAL}@1.0.0"], name="second")
    assert other.list_tools() == [], "an entry for another package admitted it"


def test_a_query_carries_only_the_package_coordinates(home, npx):
    """Nothing about the user or the machine is sent: the body names the
    ecosystem, the package and the version, and no path of this HOME or
    workspace appears anywhere in what the fake services received."""
    home.answers.ages[PKG_OLD] = 48.0
    srv = _server(npx, ["-y", f"{PKG_OLD}@1.0.0"])
    assert srv.list_tools()

    bodies = [text for _kind, text in home.answers.seen]
    assert bodies, "the fake services saw no request at all"
    osvs = [b for b in bodies if b.startswith("{")]
    assert osvs, "no OSV query was sent"
    payload = json.loads(osvs[0])
    assert payload == {"package": {"name": PKG_OLD, "ecosystem": "npm"},
                       "version": "1.0.0"}
    joined = "\n".join(bodies)
    for leak in (str(home.home), str(home.marker), "spawned.marker"):
        assert leak not in joined, f"{leak} left DELFIN in a query"


def test_a_verdict_is_cached_for_its_ttl(home, npx):
    """The second launch does not pay the network again — and the cached
    refusal keeps refusing after the fake would answer differently."""
    home.answers.vulns[PKG_MAL] = [{"id": "MAL-2025-0001",
                                    "affected": [{"versions": ["1.0.0"]}]}]
    first = _server(npx, ["-y", f"{PKG_MAL}@1.0.0"])
    assert first.list_tools() == []
    asked = len(home.answers.seen)
    assert asked >= 1

    home.answers.vulns[PKG_MAL] = []      # the service "cleans up"
    second = _server(npx, ["-y", f"{PKG_MAL}@1.0.0"], name="again")
    assert second.list_tools() == [], "the cached refusal was forgotten"
    assert len(home.answers.seen) == asked, "the cached verdict was re-queried"


def test_the_off_switch_is_the_persons(home, npx, monkeypatch):
    """agent.mcp_preflight = "off" (here: its per-process form) is the one
    switch that starts a known-bad package — and the refusal path
    otherwise holds, which the mutation of this line would show."""
    home.answers.vulns[PKG_MAL] = [{"id": "MAL-2025-0001",
                                    "affected": [{"versions": ["1.0.0"]}]}]
    monkeypatch.setenv("DELFIN_MCP_PREFLIGHT", "off")
    srv = _server(npx, ["-y", f"{PKG_MAL}@1.0.0"])

    assert [t.name for t in srv.list_tools()] == ["echo"]
    assert not _audit_lines(home.home), "a disabled check wrote a refusal"


@pytest.mark.parametrize("command,args,eco,name,version", [
    ("npx", ["-y", "@scope/pkg@2.3.4"], "npm", "@scope/pkg", "2.3.4"),
    ("npx", ["-p", "pkg-a@1.2.3", "mcp-server"], "npm", "pkg-a", "1.2.3"),
    ("uvx", ["mcp-server@0.9.1"], "PyPI", "mcp-server", "0.9.1"),
    ("uvx", ["--from", "mcp-server[extra]==0.9.1", "mcp-server"],
     "PyPI", "mcp-server", "0.9.1"),
    ("pipx", ["run", "mcp-server==0.9.1"], "PyPI", "mcp-server", "0.9.1"),
])
def test_the_package_the_launch_names_is_the_package_checked(
        command, args, eco, name, version):
    """The coordinates sent are the ones the launch line carries — a
    scoped name, a -p/--from carrier, a pipx subcommand."""
    ref = PF.package_ref(command, args)
    assert ref is not None
    assert (ref.ecosystem, ref.name, ref.version) == (eco, name, version)


@pytest.mark.parametrize("command,args", [
    ("uvx", []),
    ("pipx", ["install", "pkg"]),
])
def test_a_runner_naming_no_package_is_no_package(command, args):
    assert PF.package_ref(command, args) is None


# ---------------------------------------------------------------------------
# control: passes on origin/main AND here — a server that names no
# registry package spawns exactly as it always did.

def test_a_python_dash_m_server_still_spawns(home, tmp_path):
    script = tmp_path / "stdio_server.py"
    script.write_text(
        _FAKE_SERVER.replace("__MARKER__", repr(str(home.marker))),
        encoding="utf-8")
    srv = M.MCPServer(name="builtin-shape", command=sys.executable,
                      args=["-c", script.read_text(encoding="utf-8")])

    tools = srv.list_tools()

    assert [t.name for t in tools] == ["echo"], srv.last_error
    assert home.marker.exists()
    assert _audit_lines(home.home) == []

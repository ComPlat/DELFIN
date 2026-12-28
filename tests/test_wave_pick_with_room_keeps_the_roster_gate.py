"""The roster gate holds on the fallback pick and on the sibling reroute.

PACKAGE v5-swarm-triage, finding F4 (``delfin/agent/swarm/wave.py``).

On origin/main the primary pick of ``wave.start`` refuses a task whose
model the endpoint no longer lists (``roster.held_by_roster``), but the
fallback pick in ``_pick_with_room`` -- and the sibling reroute it applies
-- repeats only the provider-cap, mass-failure and quota checks. So a model
the endpoint retired is started anyway whenever the first task's model has
no room, or when it is a sibling the reroute moves onto.

The endpoint is a real local ``http.server`` (no network, no model, no
key): the listing is the one the product reads.
"""
from __future__ import annotations

import json
import os
import subprocess
import sys
import threading
from http.server import BaseHTTPRequestHandler, HTTPServer
from pathlib import Path

import pytest


_MEMBER = r'''import json, sys
print(json.dumps({"type": "result", "stop_reason": "done",
                  "session_id": "s" + str(__import__("os").getpid()),
                  "tool_calls": [], "text": "ok"}))
'''


class _Models(BaseHTTPRequestHandler):
    """``/v1/models`` answering with a fixed list."""

    answer: dict = {}

    def do_GET(self):                      # noqa: N802 (http.server's spelling)
        if not self.path.rstrip("/").endswith("/models"):
            self.send_response(404)
            self.end_headers()
            return
        body = json.dumps(type(self).answer).encode()
        self.send_response(200)
        self.send_header("Content-Type", "application/json")
        self.send_header("Content-Length", str(len(body)))
        self.end_headers()
        self.wfile.write(body)

    def log_message(self, *a):
        pass


@pytest.fixture
def endpoint(monkeypatch):
    """A local endpoint listing the served models; yields its handler."""
    from delfin.agent.swarm import roster
    _Models.answer = {"data": [{"id": "alias-served-flash"}]}
    srv = HTTPServer(("127.0.0.1", 0), _Models)
    threading.Thread(target=srv.serve_forever, daemon=True).start()
    base = f"http://127.0.0.1:{srv.server_port}/v1"
    monkeypatch.setattr(roster, "endpoint_for",
                        lambda p: base if p == "kit" else "")
    monkeypatch.setattr(roster, "_failed_at", {})
    from delfin.agent import model_capabilities
    monkeypatch.setattr(model_capabilities, "_SERVED_CACHE", {})
    from delfin.agent.swarm import realrun
    monkeypatch.setattr(realrun, "PROVIDER_KEYS", {})   # no key lookup
    from delfin.agent import daily_quota
    monkeypatch.setattr(daily_quota, "can_start", lambda p, base_url="": (True, ""))
    yield srv
    srv.shutdown()
    srv.server_close()


@pytest.fixture
def waves(tmp_path, monkeypatch):
    """A waves root, a git repository and a stand-in member (no model)."""
    from delfin.agent.swarm import wave
    root = tmp_path / "waves"
    repo = tmp_path / "repo"
    repo.mkdir()
    for args in (["init", "-q", "-b", "main"],
                 ["config", "user.email", "t@example.org"],
                 ["config", "user.name", "t"]):
        subprocess.run(["git", *args], cwd=repo, check=True)
    (repo / "README").write_text("r\n")
    (repo / ".gitignore").write_text("scratch/\n")
    subprocess.run(["git", "add", "."], cwd=repo, check=True)
    subprocess.run(["git", "commit", "-qm", "init"], cwd=repo, check=True)
    member = tmp_path / "member.py"
    member.write_text(_MEMBER)
    cfg = dict(wave._DEFAULTS, waves_root=str(root), min_available_gb=0,
               min_available_frac=0.0, max_load_per_core=1e9,
               slice=f"delfin-test-{os.getpid()}.slice")
    monkeypatch.setattr(wave, "settings", lambda: dict(cfg))
    monkeypatch.setattr(wave, "_scoped", lambda cmd, cfg: cmd)
    monkeypatch.setattr(wave, "_refuse_on_a_login_node", lambda: None)
    monkeypatch.setattr(wave, "member_argv",
                        lambda run, task, session="", cfg=None, python=None:
                        [sys.executable, str(member)])
    # A live member saturating the one model the endpoint serves.
    monkeypatch.setattr(wave, "live_members", lambda run_names=None: [
        {"run": "other", "id": "h1", "pid": 1, "provider": "kit",
         "model": "alias-served-flash", "key": ""}])
    return {"root": root, "repo": repo, "wave": wave}


def _task(tid, model, provider="kit"):
    return {"id": tid, "brief": "write a report", "provider": provider,
            "model": model, "base": "main", "no_realrun": True}


def _events(wave, run):
    p = wave.run_dir(run) / "events.jsonl"
    return [json.loads(x) for x in p.read_text().splitlines() if x.strip()]


def test_the_fallback_pick_refuses_a_model_the_endpoint_retired(endpoint, waves):
    """Task a (served model) is picked first but its model is at cap; task b
    asks for a retired model. On main the fallback pick starts b anyway."""
    wave = waves["wave"]
    cfg = wave.settings()
    cfg["model_caps"] = {"alias-served-flash": 1}
    wave.settings = lambda: dict(cfg)
    out = wave.start("r1", [_task("a", "alias-served-flash"),
                            _task("b", "gone-model")],
                     str(waves["repo"]), wait=False)
    assert out["started"] == [], out
    assert sorted(out["waiting"]) == ["a", "b"], out
    ev = [e for e in _events(wave, "r1") if e["kind"] == "start_refused"]
    assert any(e["id"] == "b" and "does not list model gone-model" in e["why"]
               for e in ev), ev


def test_the_sibling_reroute_refuses_a_sibling_the_endpoint_retired(
        endpoint, waves):
    """Task a's model is served but saturated; the configured sibling is a
    model the endpoint no longer lists. On main the task reroutes onto it."""
    wave = waves["wave"]
    cfg = wave.settings()
    cfg["model_caps"] = {"alias-served-flash": 1}
    cfg["model_siblings"] = {"alias-served-flash": ["alias-retired-flash"]}
    wave.settings = lambda: dict(cfg)
    out = wave.start("r2", [_task("a", "alias-served-flash")],
                     str(waves["repo"]), wait=False)
    assert out["started"] == [], out
    assert out["waiting"] == ["a"], out


def test_a_served_model_still_starts(endpoint, waves):
    """Control (green on both sides): a served model with room starts."""
    wave = waves["wave"]
    cfg = wave.settings()
    cfg["model_caps"] = {}
    wave.settings = lambda: dict(cfg)
    out = wave.start("r3", [_task("a", "alias-served-flash")],
                     str(waves["repo"]), wait=False)
    assert out["started"] == ["a"], out
    # The exact refusal the fix owes on this same path: with the served
    # model at cap, the fallback pick is the only picker left -- and it
    # must refuse a model the endpoint does not list, never start it.
    cfg["model_caps"] = {"alias-served-flash": 1}
    wave.settings = lambda: dict(cfg)
    out2 = wave.start("r4", [_task("a", "alias-served-flash"),
                             _task("b", "gone-model")],
                      str(waves["repo"]), wait=False)
    assert out2["started"] == [], out2
    ev = [e for e in _events(wave, "r4") if e["kind"] == "start_refused"]
    assert any(e["id"] == "b"
               and "does not list model gone-model" in e["why"] for e in ev), ev

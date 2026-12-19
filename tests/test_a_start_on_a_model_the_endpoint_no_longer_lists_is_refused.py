"""A start on a model the endpoint no longer lists is refused, with its reason.

2026-12-11 field case: py-a2 and reap-a2 were started on a model the endpoint
had stopped serving; every session ended at once on the HTTP 404 "Model
alias-... not found" with zero commits (package enf made that ending never
final, which stops the lie but still spends the sessions). The start itself
must ask the endpoint what it serves, once, before it spends a session.

The guarantees, through the door the tick drives (``wave.start``):

  1. a start whose provider endpoint lists other models but not this one is
     refused: nothing is launched, and ``start_refused`` names the provider,
     the model and the roster's reason;
  2. the listing is read ONCE per provider per start call, however many
     members are queued for it (the count is asserted, not implied);
  3. an endpoint whose listing cannot be read does not block the start
     (fail-open: a bad minute is not an outage), and a model the listing
     messages with a gateway prefix still matches.

The endpoint is a real local ``http.server`` (no network, no model, no key):
the test drives the product's own start path, so a fake that behaves unlike
the adapter cannot pass it.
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



def _swarm():
    """The two product modules this file drives, imported when a CASE runs.

    Deferred, not module-level: ``roster`` does not exist on main, and a
    module-level import of it made every case uncollectable there -- pytest
    exited at collection, so the land duty held no case at all and could not
    tell "this file needed the change" from "this file never ran". Deferred,
    each case fails on main inside its own test for the reason it names.

    Provenance: measured 2026-12-12 -- the module-level import gave
    ``ImportError: cannot import name 'roster'`` at collection, and the duty
    reported ``notred: pytest exited 4 ... not a verdict`` and then treated its
    whole record as unmeasured, refusing every number the report quoted. The
    file collects now; nothing about what the cases ASSERT moved.
    """
    from delfin.agent.swarm import roster, wave
    return roster, wave

#: The stand-in session: records that it was started and ends 'done'. It
#: imports nothing of delfin, so it writes nothing into a user state.
_MEMBER = r'''import json, sys
print(json.dumps({"type": "result", "stop_reason": "done",
                  "session_id": "s" + str(__import__("os").getpid()),
                  "tool_calls": [], "text": "ok"}))
'''


class _Models(BaseHTTPRequestHandler):
    """``/v1/models`` with a switchable answer, counting every request."""

    path_hits = 0
    answer: dict = {}

    def do_GET(self):                      # noqa: N802 (http.server's spelling)
        type(self).path_hits += 1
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

    def log_message(self, *a):             # keep pytest's output clean
        pass


@pytest.fixture
def endpoint(monkeypatch):
    """A local endpoint listing ``served``; ``endpoint.calls`` counts looks."""
    roster, _ = _swarm()
    _Models.path_hits = 0
    _Models.answer = {"data": [{"id": "alias-served-flash"}]}
    srv = HTTPServer(("127.0.0.1", 0), _Models)
    threading.Thread(target=srv.serve_forever, daemon=True).start()
    base = f"http://127.0.0.1:{srv.server_port}/v1"

    def _endpoint_for(provider):
        return base if provider == "kit" else ""
    monkeypatch.setattr(roster, "endpoint_for", _endpoint_for)
    monkeypatch.setattr(roster, "_failed_at", {})
    # A successful listing is cached per endpoint URL for its TTL
    # (``model_capabilities._SERVED_CACHE``). Other files in the same process
    # list their own local servers on 127.0.0.1, and the OS hands a freed port
    # out again, so a URL this server gets may already be cached: the gate then
    # reads no listing and the count below is 0. Each case starts with no
    # cached listing.
    from delfin.agent import model_capabilities
    monkeypatch.setattr(model_capabilities, "_SERVED_CACHE", {})
    # The credential lookup would reach a real store; a listed model needs
    # none, and the refusal path must not depend on one being present.
    monkeypatch.setattr("delfin.agent.credentials.load_credential", lambda *a, **k: "")
    yield srv
    srv.shutdown()
    srv.server_close()


@pytest.fixture
def waves(tmp_path, monkeypatch):
    """A waves root, a git repository and a stand-in member (no model)."""
    _, wave = _swarm()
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
               max_load_per_core=1e9, slice=f"delfin-test-{os.getpid()}.slice")
    monkeypatch.setattr(wave, "settings", lambda: dict(cfg))
    monkeypatch.setattr(wave, "_scoped", lambda cmd, cfg: cmd)
    monkeypatch.setattr(wave, "_refuse_on_a_login_node", lambda: None)
    monkeypatch.setattr(wave, "member_argv",
                        lambda run, task, session="", cfg=None, python=None:
                        [sys.executable, str(member)])
    return {"root": root, "repo": repo}


def _task(tid, model, provider="kit"):
    return {"id": tid, "brief": "write a report", "provider": provider,
            "model": model, "base": "main", "no_realrun": True}


def _events(run):
    _, wave = _swarm()
    p = wave.run_dir(run) / "events.jsonl"
    return [json.loads(x) for x in p.read_text().splitlines() if x.strip()]


def test_a_start_on_a_model_the_endpoint_no_longer_lists_is_refused(endpoint, waves):
    """RED on main (no gate at all: the member is launched and its session
    spent). Here: nothing started, one start_refused naming the endpoint's
    answer, and the task still visible as waiting."""
    _, wave = _swarm()
    out = wave.start("r1", [_task("m1", "alias-retired-flash")],
                     str(waves["repo"]), wait=False)
    assert out["started"] == [], out
    assert out["waiting"] == ["m1"], out
    assert not (wave.run_dir("r1") / "m1").exists(), "a member was launched"
    ev = [e for e in _events("r1") if e["kind"] == "start_refused"]
    assert len(ev) == 1, ev
    assert ev[0]["id"] == "m1" and ev[0]["model"] == "alias-retired-flash", ev
    assert "does not list model alias-retired-flash" in ev[0]["why"], ev


def test_the_listing_is_read_once_per_provider_not_once_per_member(endpoint, waves):
    """RED on main: a listing asked per member would be 3 here (and the gate
    did not exist). One listing answers every member of the provider."""
    _, wave = _swarm()
    tasks = [_task(f"m{i}", "alias-served-flash") for i in range(3)]
    out = wave.start("r2", tasks, str(waves["repo"]), wait=False)
    assert sorted(out["started"]) == ["m0", "m1", "m2"], out
    assert _Models.path_hits == 1, (
        f"{_Models.path_hits} listings for 3 members -- the gate asked per member")


def test_a_listing_that_cannot_be_read_does_not_block_the_start(endpoint, waves):
    """Control (green on both sides): an unreadable listing is a bad minute,
    not an outage -- the member starts as it always did. The endpoint here
    answers 500, so the roster cannot be read."""
    _, wave = _swarm()
    _Models.answer = {}                     # /models with no "data": nothing read
    out = wave.start("r3", [_task("m1", "alias-anything")],
                     str(waves["repo"]), wait=False)
    assert out["started"] == ["m1"], out
    assert not [e for e in _events("r3") if e["kind"] == "start_refused"]


def test_a_served_id_behind_a_gateway_prefix_still_matches(endpoint, waves):
    """Control (green on both sides): the listing may spell an id with a
    gateway prefix the task does not carry; that is the same model, and
    refusing it would stop a run whose model is fine."""
    _, wave = _swarm()
    _Models.answer = {"data": [{"id": "kit.alias-served-flash"}]}
    out = wave.start("r4", [_task("m1", "alias-served-flash")],
                     str(waves["repo"]), wait=False)
    assert out["started"] == ["m1"], out


def test_the_refusal_is_recorded_once_however_often_the_tick_asks(endpoint, waves):
    """RED on the branch that added the gate: the "recorded once" path -- the
    reason ``refuse_start`` reads the log at all -- raised NameError on the
    log it was reading, because the parse named a module the file never
    imported. Every other test here makes its FIRST start, where the log is
    absent or holds no ``start_refused``, so the read is skipped and the
    suite stayed green while the second tick of every refused run crashed.

    The count is the claim: one event, not two, after two starts."""
    _, wave = _swarm()
    out = wave.start("r5", [_task("m1", "alias-retired-flash")],
                     str(waves["repo"]), wait=False)
    assert out["started"] == [], out
    # The tick repeats seconds later, as the service does.
    out = wave.start("r5", [_task("m1", "alias-retired-flash")],
                     str(waves["repo"]), wait=False)
    assert out["started"] == [], out
    ev = [e for e in _events("r5") if e["kind"] == "start_refused"]
    assert len(ev) == 1, f"{len(ev)} start_refused events for one refusal: {ev}"

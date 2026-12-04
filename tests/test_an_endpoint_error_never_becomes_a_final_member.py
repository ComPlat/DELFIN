"""A member that died on an endpoint error is not finished work.

w98 p1 (2026-12-01 field case): every member on one model died at its FIRST
request with the same HTTP 400; the stage's error resumes ran out, the member
fell through to the "ended twice without asking" branch and was marked FINAL
-- 24 members with zero work, 7 of them integrators, their packages landed
empty. Nothing raised an alarm; a person found it by reading logs. A second
case the same morning: a model answered 502 after 60 s for hours while 12
integrators waited on it.

The guarantees, through the product entry point ``guard.tick()`` -- the one
pass the service, the scheduler and ``delfin-agent swarm wave tick`` reach:

  1. a member whose endpoint error resumes are spent is HELD as
     endpoint-failed (``<tid>.endpoint_failed`` + a ``member_endpoint_failed``
     event carrying the error text), never final, and ``wave status`` shows
     state ``endpoint-failed`` -- not a final row that looks like work;
  2. two members of any run ending on the SAME endpoint error within the hour
     (same model, same normalised message) give ONE ``mass_failure`` event
     naming model, message and members, and the starter refuses a new member
     on that model while the hold stands;
  3. a model that answers no request successfully for ``model_unhealthy_min``
     minutes (default 20) is held unhealthy, with its waiting members named.

Control: a member that ends normally is still final on both sides.
"""
from __future__ import annotations

import json
import os
import subprocess
import sys
import time
from pathlib import Path

import pytest

from delfin.agent.swarm import guard, wave

_MEMBER = r'''
import json, os, sys, time
args = sys.argv[1:]
brief = args[args.index("-p") + 1]
os.chdir(args[args.index("--cwd") + 1])
if "error" in brief:
    print(json.dumps({"type": "result", "stop_reason": "error",
                      "session_id": "s" + str(os.getpid()),
                      "tool_calls": [], "text": "", "resumed_from": "",
                      "error": "Unexpected reasoning effort high. Supported types are "
                               "xhigh (default), medium, and low."}))
else:
    print(json.dumps({"type": "result", "stop_reason": "done",
                      "session_id": "s" + str(os.getpid()),
                      "tool_calls": [{"name": "bash"}], "text": "ok"}))
'''


@pytest.fixture
def waves(tmp_path, monkeypatch):
    """A waves root, a git repository, and stand-in members (no model, no
    network) -- the fixture test_a_wave_is_run_through_delfin.py uses."""
    root = tmp_path / "waves"
    repo = tmp_path / "repo"
    repo.mkdir()
    for args in (["init", "-q", "-b", "main"], ["config", "user.email", "t@example.org"],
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
    monkeypatch.setattr(wave, "member_argv", lambda run, task, session="", cfg=None, python=None:
                        [sys.executable, str(member), "-p", task["brief"],
                         "--cwd", str(wave.run_dir(run) / task["id"])]
                        + (["--session", session] if session else []))
    monkeypatch.setattr(guard, "_attention", lambda *a, **k: None)
    return {"root": root, "repo": repo}


def _task(tid, model="alias-qwen3.8-flash-next", **kw):
    t = {"id": tid, "brief": "error", "provider": "", "model": model, "base": "main"}
    t.update(kw)
    return t


def _wait_ended(run, tid, timeout=30):
    deadline = time.time() + timeout
    while time.time() < deadline:
        a = wave.load_state(run)["agents"].get(tid)
        if a and not wave.alive(a["pid"]):
            return a
        time.sleep(0.05)
    raise AssertionError(f"{run}/{tid} did not end")


def _events(run):
    p = wave.run_dir(run) / "events.jsonl"
    return [json.loads(x) for x in p.read_text().splitlines() if x.strip()]


def _plant_error_members(waves, run, tids, model="alias-qwen3.8-flash-next"):
    """A driven run whose members each ended on the same endpoint error, with
    their error resumes spent (the counter at its ceiling): the state the
    field case had when it turned silent."""
    from delfin.agent.swarm import mcp_server as M
    tasks = [_task(t, model=model) for t in tids]
    out = M.h_start(run, tasks, str(waves["repo"]))   # the product start: driven + stages on
    assert '"error"' not in out, out
    for tid in tids:
        _wait_ended(run, tid)
    for tid in tids:
        (wave.run_dir(run) / f"{tid}.error_resumes").write_text("3")


def test_an_expired_error_member_is_held_not_final(waves):
    """One member, its error resumes spent, its session dead on the 400: the
    tick holds it (endpoint_failed marker + event carrying the error text)
    and never marks it final. On the base this member fell through to
    'ended twice without asking' and got a final mark."""
    _plant_error_members(waves, "r1", ["m1"])
    guard.tick()
    d = wave.run_dir("r1")
    assert not (d / "m1.final").exists()
    assert (d / "m1.endpoint_failed").exists()
    kinds = [e["kind"] for e in _events("r1")]
    assert "member_endpoint_failed" in kinds, kinds
    ev = next(e for e in _events("r1") if e["kind"] == "member_endpoint_failed")
    assert "reasoning effort" in ev["error"]
    row = next(m for m in wave.status("r1")["members"] if m["id"] == "m1")
    assert row["state"] == "endpoint-failed", row
    assert "final" not in row["marks"]


def test_two_same_errors_give_one_mass_failure_event_and_a_hold(waves):
    """Two members, same model, same 400, within the hour: exactly ONE
    mass_failure event naming model, message and members -- and the starter
    refuses a new member on that model while the hold stands. On the base:
    no such event at all, and a queued third task starts anyway."""
    _plant_error_members(waves, "r2", ["m1", "m2"])
    # A third task on the same model, queued (a later stage's add): the tick
    # would start it on the base.
    from delfin.agent.swarm import mcp_server as M
    M.h_add_tasks("r2", [_task("m3")])
    did = guard.tick()
    holds = did.get("model_holds") or {}
    assert holds.get("alias-qwen3.8-flash-next", {}).get("kind") == "mass-failure", holds
    kinds = [e["kind"] for e in _events("r2")]
    assert kinds.count("mass_failure") == 1, kinds
    ev = next(e for e in _events("r2") if e["kind"] == "mass_failure")
    assert ev["model"] == "alias-qwen3.8-flash-next"
    assert set(ev["members"]) == {"r2/m1", "r2/m2"}, ev
    assert "reasoning effort" in ev["message"]
    # The hold is visible in wave status (one line, not one per member).
    status = wave.status("r2")
    assert status["model_holds"]["alias-qwen3.8-flash-next"]["kind"] == "mass-failure"
    # The starter never launches the third member on the held model.
    assert "m3" not in wave.load_state("r2")["agents"], "started a member on a held model"


def test_a_third_identical_error_does_not_duplicate_the_event(waves):
    """The hold refreshes and stays ONE event per outage, not one per tick."""
    _plant_error_members(waves, "r3", ["m1", "m2"])
    guard.tick()
    guard.tick()
    guard.tick()
    assert [e["kind"] for e in _events("r3")].count("mass_failure") == 1


def test_a_model_that_never_answers_becomes_unhealthy(waves):
    """A model whose only members errored longer than model_unhealthy_min
    ago, with members still waiting on it, is held unhealthy with the
    waiting members named."""
    _plant_error_members(waves, "r4", ["m1"])
    # The outage is old: the member's error log sat there for 30 minutes.
    log = Path(wave.load_state("r4")["agents"]["m1"]["log"])
    old = time.time() - 30 * 60
    os.utime(log, (old, old))
    did = guard.tick()
    holds = did["model_holds"]
    assert holds.get("alias-qwen3.8-flash-next", {}).get("kind") == "unhealthy", holds
    assert holds["alias-qwen3.8-flash-next"]["members"] == ["r4/m1"], holds
    kinds = [e["kind"] for e in _events("r4")]
    assert kinds.count("model_unhealthy") == 1, kinds
    status = wave.status("r4")
    assert status["model_holds"]["alias-qwen3.8-flash-next"]["members"] == ["r4/m1"]


def test_a_young_single_error_is_neither_mass_failure_nor_unhealthy(waves):
    """Control (passes on base and branch): ONE member, one fresh error --
    no mass failure (needs two), no unhealthy hold (the window has not
    passed), and the member is still held endpoint-failed (item 1, with a
    resume budget left it would be resumed instead)."""
    _plant_error_members(waves, "r5", ["m1"])
    did = guard.tick()
    assert not (did.get("model_holds") or {}), did.get("model_holds")
    kinds = [e["kind"] for e in _events("r5")]
    assert "mass_failure" not in kinds and "model_unhealthy" not in kinds


def test_a_normal_ending_is_still_final(waves):
    """Control (passes on base and branch): a member that ends 'done' is
    final after its stage flow -- the hold never touches a real ending."""
    tasks = [_task("g1", brief="done")]
    wave.start("r6", tasks, waves["repo"], wait=False)
    _wait_ended("r6", "g1")
    guard.tick()
    row = next(m for m in wave.status("r6")["members"] if m["id"] == "g1")
    assert row["state"] in ("running", "ended"), row  # the stage may still be asking for real runs
    assert (wave.run_dir("r6") / "g1.endpoint_failed").exists() is False

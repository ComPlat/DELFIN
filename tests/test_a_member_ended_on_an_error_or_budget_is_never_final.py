"""A member the endpoint refused, or that ran out of budget with no commit,
is never final.

2026-12-11 field case: py-a2 and reap-a2 ended at the same moment on HTTP
404 "Model alias-... not found" (``stop_reason`` 'error', zero commits);
the stage's ``no_realrun`` path finalised them whatever their stop reason
was ("ended; no real run asked of it"), and the integrator proceeded as if
the arms had delivered. reap-a1 ended 'budget' with no commit and was also
marked final. A final mark is what ``after: [run/tid.final]`` waits for --
an arm that answered nothing closing its package is the defect.

The guarantees, through the stage entry the tick drives
(``wave.start`` + ``stages.advance``):

  1. a member whose session ended ``stop_reason`` 'error' is held as
     undelivered (``<tid>.undelivered`` + one ``member_undelivered`` event
     naming the error, ``wave status`` shows state ``undelivered``), never
     final -- even when it wrote its report and made tool calls (the shape
     the existing endpoint-failed hold deliberately leaves to the normal
     flow: the normal flow must not finalise it either);
  2. a member that ended 'budget' or 'timeout' with ZERO commits on its
     branch is held the same way;
  3. a member that ended 'done' is final as today, and one that ended
     'budget' WITH a commit on its branch is final as today (controls).

Resuming clears the hold: the marker is in ``wave.HOLD_MARKERS``, the one
tuple every way-out path already clears.
"""
from __future__ import annotations

import json
import os
import subprocess
import sys
import time
from pathlib import Path

import pytest

from delfin.agent.swarm import stages, wave

_MEMBER = r'''
import json, os, subprocess, sys
args = sys.argv[1:]
brief = args[args.index("-p") + 1]
os.chdir(args[args.index("--cwd") + 1])
os.makedirs("scratch", exist_ok=True)
# The field shape: an arm that wrote its report (so the stage's error-resume
# path, which owns members WITHOUT a report, is not the one taken) and then
# ended -- the final path is what finalised it on main.
Path_ = __import__("pathlib").Path
Path_("scratch/PR.md").write_text("# report\nunfinished\n")
stop = "done"
if "budget" in brief:
    stop = "budget"
if "timeout" in brief:
    stop = "timeout"
if "error" in brief:
    stop = "error"
# 'commit' in the brief: the member delivers one commit (the control: an
# ending that left something measurable closes as today).
if "commit" in brief:
    Path = __import__("pathlib").Path
    Path("delivered.txt").write_text("work\n")
    for a in (["git", "add", "delivered.txt"],
              ["git", "commit", "-qm", "delivered one file"]):
        subprocess.run(a, check=True)
calls = [{"name": "bash"}]          # the member worked, then the ending came
if stop == "error":
    err = ("Error code: 404 - {\"error\": \"Model alias-glm-5-3-flash "
           "not found\"}")
    print(json.dumps({"type": "result", "stop_reason": "error",
                      "session_id": "s" + str(os.getpid()),
                      "tool_calls": calls, "text": "",
                      "error": err}))
else:
    print(json.dumps({"type": "result", "stop_reason": stop,
                      "session_id": "s" + str(os.getpid()),
                      "tool_calls": calls, "text": "ok"}))
'''


@pytest.fixture
def waves(tmp_path, monkeypatch):
    """A waves root, a git repository, and stand-in members (no model, no
    network) -- the fixture the endpoint-error suite uses. The member stub
    imports nothing of delfin, so the child writes nothing to a user state;
    no conftest.child_env is needed (it is for children that import delfin).
    """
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
    return {"root": root, "repo": repo}


def _task(tid, brief, **kw):
    t = {"id": tid, "brief": brief, "provider": "", "model": "", "base": "main",
         "no_realrun": True}          # a reviewer-shaped member: the measured
    t.update(kw)                      # path finalised it whatever it ended on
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


def _run_member(waves, run, tid, brief, **kw):
    wave.start(run, [_task(tid, brief, **kw)], str(waves["repo"]), wait=False)
    _wait_ended(run, tid)


def test_an_error_ending_is_held_not_final(waves):
    """RED on main: the no_realrun path finalised it. On the branch the tick
    holds it (undelivered marker + event naming the 404) and status shows
    state 'undelivered' -- not a final row that looks like delivered work."""
    _run_member(waves, "r1", "m1", "error")
    did = stages.advance("r1")
    d = wave.run_dir("r1")
    assert not (d / "m1.final").exists(), did
    assert (d / "m1.undelivered").exists(), did
    row = next(r for r in did if r["id"] == "m1")
    assert row["did"] == "held as undelivered", row
    ev = next(e for e in _events("r1") if e["kind"] == "member_undelivered")
    assert "not found" in ev["why"], ev
    member = next(m for m in wave.status("r1")["members"] if m["id"] == "m1")
    assert member["state"] == "undelivered", member
    assert "final" not in member["marks"]
    # A further tick says the hold and does nothing else (no double event).
    again = stages.advance("r1")
    assert next(r for r in again if r["id"] == "m1")["did"] == "held as undelivered"
    assert [e["kind"] for e in _events("r1")].count("member_undelivered") == 1


def test_a_budget_ending_without_commit_is_held_not_final(waves):
    """RED on main: 'budget' fell through the no_realrun path to final with
    the branch 0 commits ahead (reap-a1). The hold names the zero commits."""
    _run_member(waves, "r2", "m1", "budget")
    did = stages.advance("r2")
    d = wave.run_dir("r2")
    assert not (d / "m1.final").exists(), did
    assert "no commit" in (d / "m1.undelivered").read_text(), did
    member = next(m for m in wave.status("r2")["members"] if m["id"] == "m1")
    assert member["state"] == "undelivered", member


def test_a_timeout_ending_without_commit_is_held_not_final(waves):
    _run_member(waves, "r3", "m1", "timeout")
    stages.advance("r3")
    assert not (wave.run_dir("r3") / "m1.final").exists()
    assert (wave.run_dir("r3") / "m1.undelivered").exists()


def test_a_done_ending_is_still_final(waves):
    """Control (green on main and on the branch): the hold never touches a
    normal ending -- the stage flow closes the member as before."""
    _run_member(waves, "r4", "m1", "plain")
    did = stages.advance("r4")
    assert any(r["did"] == "final" for r in did), did
    assert (wave.run_dir("r4") / "m1.final").exists()
    assert not (wave.run_dir("r4") / "m1.undelivered").exists()


def test_a_budget_ending_with_a_commit_is_final(waves):
    """Control (green on both sides): the allowance ran out, but the branch
    carries a commit -- something measurable was delivered, and today's flow
    closes it. The guard holds only what it can PROVE left nothing."""
    _run_member(waves, "r5", "m1", "budget commit")
    did = stages.advance("r5")
    assert any(r["did"] == "final" for r in did), did
    assert (wave.run_dir("r5") / "m1.final").exists()


def test_resuming_clears_the_undelivered_hold(waves):
    """The way out: a resume clears the marker through HOLD_MARKERS -- the
    same contract the endpoint-failed hold has (the member is not invisible
    forever)."""
    assert "undelivered" in wave.HOLD_MARKERS
    _run_member(waves, "r6", "m1", "error")
    stages.advance("r6")
    d = wave.run_dir("r6")
    assert (d / "m1.undelivered").exists()
    # The launch stubbed (no second session needed): the marker's clearing is
    # what resume guarantees at the request AND at the launch.
    monkey_state = wave.resume("r6", "m1", "the model answers again",
                               wait_for_room=False, ignore_caps=True,
                               poll_s=0.05)
    assert monkey_state.get("resumed") or monkey_state.get("queued"), monkey_state
    assert not (d / "m1.undelivered").exists(), "the hold survived the resume"
    wave.stop("r6")

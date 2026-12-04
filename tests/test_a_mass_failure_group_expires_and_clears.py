"""The mass-failure hold is honest: one hour, a told person, a way out.

w98 p1 integrator pass over the arm's first build (2026-12-01 field case:
every member on one model died at its first request with the same HTTP 400
while the queue kept feeding it members). The hold exists; four things about
it were not yet true, each with a test here RED on the tree before it:

  1. "within one hour" meant nothing: the grouping took ANY dead member whose
     last line was the error -- an archive from last month re-raised the
     mass-failure event and re-blocked the model on every tick, forever.
     Only errors from the last hour may group (MASS_FAILURE_WINDOW_S).
  2. a member that ended on an error AFTER making tool calls is not the field
     case: it produced work, and its normal flow (asked / real run / final)
     owns it. Only a member that never got a single tool call answered --
     the first request died -- is an endpoint-failed hold.
  3. a mass failure was visible in the run's events.jsonl and wave status
     only; the tick's own channel to a person (``_attention`` -> the
     attention inbox, which the dashboard's /attention shows) never heard
     of it -- the field case stayed silent for days through that channel
     too. One notice per outage, naming the model, the message, the members.
  4. a held member had no way out: ``wave.resume`` restarted the session but
     the endpoint-failed marker stayed, and stages.advance skips marked
     members before any of its paths -- so the member could never be asked,
     real-run, or final again, silently. The resume clears the hold.

Plus the start door: with every remaining task on a held model,
``wave.start(wait=True)`` must return (the loop used to spin forever once
nothing left to launch was launchable).

Control (passes on both sides): two members that ended normally stay out of
every hold, and one fresh error alone is neither mass failure nor unhealthy.
"""
from __future__ import annotations

import json
import os
import subprocess
import sys
import threading
import time
from pathlib import Path

import pytest

from delfin.agent import attention
from delfin.agent.swarm import guard, wave

_MEMBER = r'''
import json, os, sys
args = sys.argv[1:]
brief = args[args.index("-p") + 1]
os.chdir(args[args.index("--cwd") + 1])
calls = [] if "error" in brief else [{"name": "bash"}]
if brief.startswith("error_worked"):
    calls = [{"name": "bash"}, {"name": "read_file"}]
err = ("Error code: 400 - {"
       "\"error\": \"Unexpected reasoning effort high. Supported types are "
       "xhigh (default), medium, and low.\"}")
if "error" in brief:
    print(json.dumps({"type": "result", "stop_reason": "error",
                      "session_id": "s" + str(os.getpid()),
                      "tool_calls": calls, "text": "", "resumed_from": "",
                      "error": err}))
else:
    print(json.dumps({"type": "result", "stop_reason": "done",
                      "session_id": "s" + str(os.getpid()),
                      "tool_calls": [{"name": "bash"}], "text": "ok"}))
'''

MODEL = "alias-qwen3.8-flash-next"


@pytest.fixture
def waves(tmp_path, monkeypatch):
    """A waves root, a git repository, stand-in members, and the attention
    inbox redirected into the tmp dir (the seam its own docstring names)."""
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
    # NOTE: _attention is NOT stubbed here (unlike the sibling suite): one
    # test needs the real channel; Path.home is patched, so its inbox lands
    # in the tmp dir, not the real ~/.delfin.
    home = tmp_path / "home"
    (home / ".delfin").mkdir(parents=True)
    monkeypatch.setattr(Path, "home", classmethod(lambda cls, *a, **k: home))
    return {"root": root, "repo": repo}


def _task(tid, brief="error", model=MODEL):
    return {"id": tid, "brief": brief, "provider": "", "model": model, "base": "main"}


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


def _plant(waves, run, tids, brief="error", model=MODEL, ages=None):
    """A driven run whose members ended on the endpoint error, resumes
    spent; ``ages`` ages each member's log (its window position)."""
    from delfin.agent.swarm import mcp_server as M
    tasks = [_task(t, brief, model) for t in tids]
    out = M.h_start(run, tasks, str(waves["repo"]))
    assert '"error"' not in out, out
    for tid in tids:
        _wait_ended(run, tid)
    for i, tid in enumerate(tids):
        (wave.run_dir(run) / f"{tid}.error_resumes").write_text("3")
        if ages:
            old = time.time() - ages[i] * 60
            log = Path(wave.load_state(run)["agents"][tid]["log"])
            os.utime(log, (old, old))


def test_an_error_from_before_the_hour_does_not_join_the_group(waves):
    """Two members, the same error, but one ended two hours ago: within one
    hour there is only one, so no mass failure. On the pre-fix tree the old
    member joined the group and the model was blocked by an archive."""
    _plant(waves, "r1", ["m1", "m2"], ages=[120, 5])
    did = guard.tick()
    kinds = [e["kind"] for e in _events("r1")]
    assert "mass_failure" not in kinds, kinds
    # The aged member may be held UNHEALTHY (item 3: no success for >20
    # min) -- that is a different, correct finding. What must not happen is
    # the old archive joining a MASS FAILURE.
    assert (did.get("model_holds") or {}).get(MODEL, {}).get("kind") != "mass-failure", \
        did.get("model_holds")


def test_two_errors_inside_the_hour_do_group(waves):
    """Control for the window (fails if the filter is simply too tight):
    two members 20 minutes apart still make the one event and the hold."""
    _plant(waves, "r2", ["m1", "m2"], ages=[20, 2])
    did = guard.tick()
    kinds = [e["kind"] for e in _events("r2")]
    assert kinds.count("mass_failure") == 1, kinds
    assert (did.get("model_holds") or {}).get(MODEL, {}).get("kind") == "mass-failure"


def test_a_member_that_made_tool_calls_is_not_endpoint_failed(waves):
    """An error after real work is not the field case: the member answered,
    did things, then the endpoint died -- its normal flow owns it, and it
    is never held as endpoint-failed (only a first-request death is)."""
    _plant(waves, "r3", ["w1"], brief="error_worked")
    guard.tick()
    d = wave.run_dir("r3")
    assert not (d / "w1.endpoint_failed").exists()
    row = next(m for m in wave.status("r3")["members"] if m["id"] == "w1")
    assert row["state"] != "endpoint-failed", row


def test_a_mass_failure_reaches_the_attention_inbox(waves):
    """The tick tells a person through the channel the dashboard shows
    (/attention): one record naming the model and the members -- the field
    case was silent here for days."""
    _plant(waves, "r4", ["m1", "m2"])
    guard.tick()
    items = attention.list_pending() or []
    hits = [i for i in items if MODEL in str(i.get("title", "")) + str(i.get("detail", ""))
            and "mass" in (str(i.get("title", "")) + str(i.get("detail", ""))).lower()]
    assert hits, items
    assert "m1" in str(hits[0].get("detail", "")) or "m2" in str(hits[0].get("detail", "")), hits[0]


def test_resuming_a_held_member_clears_the_hold(waves):
    """The way out: a person's `wave resume` restarts the session AND lifts
    the endpoint-failed hold, so stages can ask, real-run and finally mark
    the member -- before the fix the marker stayed and the member was
    skipped by every stage path, invisible forever."""
    _plant(waves, "r5", ["m1"])
    guard.tick()
    d = wave.run_dir("r5")
    assert (d / "m1.endpoint_failed").exists()
    out = wave.resume("r5", "m1", "the model answers again", after_stop=True,
                      wait_for_room=False)
    assert out.get("resumed"), out
    _wait_ended("r5", "m1")
    assert not (d / "m1.endpoint_failed").exists(), "the hold survived the resume"


def test_start_with_every_task_held_returns(waves):
    """wave.start(wait=True) with the only queue on a held model must
    return -- it used to spin in its poll loop forever because the held
    task is left, and the loop only ends when nothing is left."""
    _plant(waves, "r6", ["m1", "m2"])
    guard.tick()
    assert guard.held(MODEL), "no hold built"
    box: dict = {}

    def go():
        try:
            box["out"] = wave.start("r6", [_task("m3")], str(waves["repo"]),
                                    wait=True, poll_s=0.05)
        except BaseException as exc:            # noqa: BLE001 -- report it
            box["err"] = repr(exc)[:200]

    t = threading.Thread(target=go, daemon=True)
    t.start()
    t.join(timeout=10.0)
    assert not t.is_alive(), "wave.start(wait=True) spun forever on the held task"
    assert box.get("err") is None, box
    assert "m3" in box["out"]["waiting"], box["out"]

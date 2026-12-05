"""A member's start is pinned, and a start that hangs is classified, not
counted as the member's failure.

Measured 2026-12-04: eight member logs died inside `import numpy` with a
KeyboardInterrupt, on a 384-core host. What that cost, and what the product
did about it:

* every member's start inherited the tick's own environment and nothing set a
  thread count, so a member launched from a systemd user unit (which exports
  none of the four names) started numpy's BLAS thread pool at the host's width
  while its scope granted two cores. Measured on that host: `import numpy`
  302.7 ms unpinned against 82.6 ms at 1 thread, and the member's whole start
  498 ms against 343 ms pinned at the local limit
  (``experiments/2026-12-04-member-startup-numpy.md``).
* a member that died before its FIRST TURN -- the shape an interrupt inside
  `import numpy` leaves -- was treated as an outside kill by ``stages.advance``:
  it spent one of the three error resumes and, after three, was held as
  ``endpoint-failed`` and reported as if it had answered badly.
* ``guard.find_stalls`` measured "silent" from the log's mtime, and a member
  still in its start-up has written nothing, so a slow import was reported to a
  person as a silent ANSWER (a stalled model turn) after an hour.

Which test is RED on origin/main, and for which named reason:

* ``every_member_start_carries_the_thread_pin`` -- ``wave._launch`` set no
  thread variable: the member's env carried none when the tick's had none.
* ``a_pinned_tick_is_not_overridden`` -- the fix must not take a person's own
  setting away (GREEN on both sides: it is the control).
* ``a_member_that_died_before_its_first_turn_is_a_start_failure`` -- the ending
  was classified ``killed``: one error resume spent, and the status never said
  start.
* ``a_member_killed_during_its_first_turn_is_still_an_outside_kill`` -- the
  control: a log that DID reach a turn must keep the old classification.
* ``a_start_that_has_not_finished_is_not_a_silent_answer`` -- the row was
  ``kind: "silent"``: an import read as a stalled model turn.
* ``a_turn_that_went_quiet_is_still_a_silent_answer`` and
  ``a_start_past_its_own_budget_is_named_as_such`` -- the controls for it.

Every one drives a product entry point: ``M.h_start`` (what
``delfin-agent swarm wave start`` calls), ``guard.tick`` (the scheduler pass the
tick service runs) and ``stages.advance`` (the tick's stage step), against real
stand-in member processes -- no model, no network.
"""
from __future__ import annotations

import json
import os
import subprocess
import sys
import time
from pathlib import Path

import pytest

from delfin.agent.swarm import guard, stages, wave
from delfin.agent.swarm import mcp_server as M

#: The stand-in member, in the three shapes this suite needs: a start that
#: died before its first turn (what an interrupt inside an import leaves), a
#: turn that ran and then went quiet, and an ordinary ending. It writes to the
#: same stream-json the agent does, so the log the product reads is the real
#: shape -- only the model is missing.
_MEMBER = r'''
import json, os, sys, time
args = sys.argv[1:]
brief = args[args.index("-p") + 1]
os.chdir(args[args.index("--cwd") + 1])
if "die-before-turn" in brief:
    sys.stderr.write("Traceback (most recent call last):\n")
    sys.stderr.write("KeyboardInterrupt\n")
    sys.stderr.flush()
    sys.exit(130)
print(json.dumps({"type": "session", "session_id": "s" + str(os.getpid())}))
sys.stdout.flush()
if "quiet" in brief:
    time.sleep(900)
if "turn-then-die" in brief:
    sys.exit(1)
print(json.dumps({"type": "result", "stop_reason": "done",
                  "session_id": "s" + str(os.getpid()),
                  "tool_calls": [{"name": "bash"}], "text": "ok"}))
'''


@pytest.fixture(autouse=True)
def _no_swarm_env(monkeypatch):
    """A member's launch must not be judged by the shell a test happens to run
    in: the values this suite asserts about are set BY the product."""
    for name in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS",
                 "NUMEXPR_NUM_THREADS"):
        monkeypatch.delenv(name, raising=False)


@pytest.fixture
def waves(tmp_path, monkeypatch):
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
    state = {"cfg": dict(wave._DEFAULTS, waves_root=str(root), min_available_gb=0,
                         max_load_per_core=1e9,
                         slice=f"delfin-test-{os.getpid()}.slice")}
    monkeypatch.setattr(wave, "settings", lambda: dict(state["cfg"]))
    monkeypatch.setattr(wave, "_scoped", lambda cmd, cfg: cmd)
    monkeypatch.setattr(wave, "_refuse_on_a_login_node", lambda: None)
    monkeypatch.setattr(wave, "member_argv", lambda run, task, session="", cfg=None, python=None:
                        [sys.executable, str(member), "-p", task["brief"],
                         "--cwd", str(wave.run_dir(run) / task["id"])]
                        + (["--session", session] if session else []))
    monkeypatch.setattr(guard, "_attention", lambda *a, **k: None)
    monkeypatch.setattr(guard, "_systemctl", lambda *a: subprocess.CompletedProcess(a, 0, "", ""))
    monkeypatch.setattr(guard, "_state_file", lambda: root / "guard_state.json")
    monkeypatch.setattr(guard, "outside_envelope", lambda: "")
    return {"root": root, "repo": repo, "cfg": state, "monkey": monkeypatch}


def _task(tid, brief):
    return {"id": tid, "brief": brief, "base": "main"}


def _wait_ended(run, tid, timeout=30):
    deadline = time.time() + timeout
    while time.time() < deadline:
        a = wave.load_state(run)["agents"].get(tid)
        if a and not wave.alive(a["pid"]):
            return a
        time.sleep(0.05)
    raise AssertionError(f"{run}/{tid} did not end")


# -- item 1: the member's environment -------------------------------------------------

def _launched_env(waves, monkeypatch, run, brief="turn"):
    """The env ``wave._launch`` hands the member's process, captured at Popen.

    ``wave.start`` is the product path (``delfin-agent swarm wave start`` via
    ``M.h_start``); the spy only looks at what that path passed.
    """
    seen = []
    real = subprocess.Popen

    def spy(cmd, **kw):
        env = kw.get("env") or {}
        if env.get("DELFIN_AGENT_LABEL") == f"{run}/a":
            seen.append(dict(env))
        return real(cmd, **kw)

    monkeypatch.setattr(wave.subprocess, "Popen", spy)
    out = M.h_start(run, [_task("a", brief)], str(waves["repo"]), stages_on=False)
    assert '"error"' not in out, out
    _wait_ended(run, "a")
    assert seen, "the member's launch was never seen: the product path changed"
    return seen[0]


def test_every_member_start_carries_the_thread_pin(waves, monkeypatch):
    """RED on origin/main: the member's environment carried no thread pin, so a
    tick started without one (a systemd user unit) handed the member none and
    numpy's BLAS sized its pool at the host's width."""
    env = _launched_env(waves, monkeypatch, "r1")
    for name in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS"):
        value = env.get(name, "")
        assert value.isdigit() and int(value) >= 1, (name, env.get(name))
    # Never above the member's own CPU allowance (200 % = two cores): a pin
    # that oversubscribes the scope is the defect, not the fix.
    assert int(env["OPENBLAS_NUM_THREADS"]) <= 2, env["OPENBLAS_NUM_THREADS"]


def test_a_pinned_tick_is_not_overridden(waves, monkeypatch):
    """GREEN on both sides: a person's own setting is theirs. The fix must not
    overwrite what the tick already exported."""
    monkeypatch.setenv("OPENBLAS_NUM_THREADS", "7")
    monkeypatch.setenv("OMP_NUM_THREADS", "7")
    env = _launched_env(waves, monkeypatch, "r2")
    assert env["OPENBLAS_NUM_THREADS"] == "7", env["OPENBLAS_NUM_THREADS"]
    assert env["OMP_NUM_THREADS"] == "7", env["OMP_NUM_THREADS"]


# -- item 1/2: the classification -----------------------------------------------------

def _plant_dead(waves, run, tid, brief):
    """A member started through the product and already ended, with the log the
    stand-in wrote."""
    out = M.h_start(run, [_task(tid, brief)], str(waves["repo"]), stages_on=True)
    assert '"error"' not in out, out
    return _wait_ended(run, tid)


def _plant_live(waves, run, tid, brief, log_text, age_s):
    """A member started through the product that is STILL RUNNING, with the
    start-up it has had modelled: its log left as ``log_text``, written
    ``age_s`` ago, and its recorded start moved back the same ``age_s``.

    Back-dating both is what a start-up that has been going that long looks
    like from the outside (the state's ``started`` is what the guard measures a
    start-up from), without waiting the calibration's minutes in a test.
    """
    out = M.h_start(run, [_task(tid, brief)], str(waves["repo"]), stages_on=False)
    assert '"error"' not in out, out
    a = wave.load_state(run)["agents"][tid]
    for _ in range(200):
        if Path(a["log"]).exists() and ("quiet" in brief) == ("session" in Path(a["log"]).read_text()):
            break
        time.sleep(0.05)
    Path(a["log"]).write_text(log_text)
    os.utime(a["log"], (time.time() - age_s, time.time() - age_s))
    with wave._state_lock(run):
        st = wave.load_state(run)
        st["agents"][tid]["started"] = time.time() - age_s
        wave._save_state(run, st)
    return wave.load_state(run)["agents"][tid]


def test_a_member_that_died_before_its_first_turn_is_started_again_once(
        waves, monkeypatch):
    """RED on origin/main: the ending was an outside kill -- one error resume
    spent, and nothing said the start failed. The first start failure is the
    host's: the member is started again, fresh, and no error resume is spent."""
    _plant_dead(waves, "r3", "a", "die-before-turn")
    calls = []
    monkeypatch.setattr(wave, "resume", lambda run, tid, note="", **kw: (
        calls.append((run, tid, note, kw)) or {"run": run, "id": tid,
                                                "resumed": True}))
    done = stages.advance("r3")
    row = next(r for r in done if r["id"] == "a")
    assert row["did"] == "started again", row
    assert "KeyboardInterrupt" in row["why"], row["why"]
    assert len(calls) == 1 and calls[0][3].get("fresh") is True, calls
    assert not (wave.run_dir("r3") / "a.error_resumes").exists()
    assert not (wave.run_dir("r3") / "a.start_failed").exists()


def test_a_second_start_failure_is_held_and_a_resume_clears_the_hold(
        waves, monkeypatch):
    """A start that fails again is held, visible with its reason; it is not
    restarted forever, and a person's resume lifts the hold."""
    _plant_dead(waves, "r7", "a", "die-before-turn")
    calls = []
    real_resume = wave.resume
    monkeypatch.setattr(wave, "resume", lambda run, tid, note="", **kw: (
        calls.append(tid) or {"run": run, "id": tid, "resumed": True}))
    stages.advance("r7")                       # first failure: started again
    done = stages.advance("r7")                # still no turn: held
    row = next(r for r in done if r["id"] == "a")
    assert row["did"] == "start failed", row
    assert calls == ["a"], "a second start failure must not restart again"
    assert (wave.run_dir("r7") / "a.start_failed").exists()
    status = wave.status("r7")
    member = next(m for m in status["members"] if m["id"] == "a")
    assert member["state"] == "start-failed", member["state"]
    assert "KeyboardInterrupt" in member["start_failed"], member["start_failed"]
    monkeypatch.setattr(wave, "resume", real_resume)
    # The person's resume: the hold markers are cleared before the launch is
    # decided, so the row stops saying start-failed once it goes on.
    monkeypatch.setattr(wave, "_launch_resume", lambda *a, **k: {"resumed": True})
    monkeypatch.setattr(wave, "_queue_resume", lambda *a, **k: {"resumed": False,
                                                                 "why": "queued"})
    wave.resume("r7", "a", "go on", after_stop=True)
    assert not (wave.run_dir("r7") / "a.start_failed").exists()


def test_a_member_killed_during_its_first_turn_is_still_an_outside_kill(waves):
    """GREEN on both sides (the control): a member whose log DID reach a turn
    keeps the old classification, so the fix does not swallow real kills.

    Quiet for longer than the stage's pause (``ERROR_RESUME_AFTER_S``), which is
    what makes an outside kill a resume rather than a wait.
    """
    a = _plant_dead(waves, "r4", "b", "turn-then-die")
    old = time.time() - (stages.ERROR_RESUME_AFTER_S + 60)
    os.utime(a["log"], (old, old))
    first = stages.advance("r4")
    row = next(r for r in first if r["id"] == "b")
    assert row["did"] != "start failed", row
    assert "resumed" in row["did"], row
    assert not (wave.run_dir("r4") / "b.start_failed").exists()
    wave.stop("r4")


# -- item 2: the stall a person is shown ----------------------------------------------

_SESSION_LINE = (json.dumps({"type": "session", "session_id": "sX"}) + "\n")


def test_a_start_that_has_not_finished_is_not_a_silent_answer(waves):
    """RED on origin/main: a member still in its start-up was reported as
    ``kind: "silent"`` -- an import read as a stalled model turn. Within its
    start-up budget it is not a stall at all: nothing is raised."""
    lim = dict(guard._limits(), stall_silent_min=0.0, stall_start_min=60.0)
    a = _plant_live(waves, "r5", "c", "quiet", "", 120.0)
    found = [s for s in guard.find_stalls(lim) if s["run"] == "r5" and s["id"] == "c"]
    assert found == [], found
    assert wave.alive(a["pid"])
    wave.stop("r5")


def test_a_start_past_its_own_budget_is_named_as_such(waves):
    """The other side of the same rule: past the start-up budget the report
    says start-hung, still never a silent answer."""
    # The silent budget is far away: the start budget is checked on its own,
    # so a hung start is named after ITS budget, not after the silent one.
    lim = dict(guard._limits(), stall_silent_min=600.0, stall_start_min=1.0)
    _plant_live(waves, "r6", "d", "quiet", "", 600.0)
    found = [s for s in guard.find_stalls(lim) if s["run"] == "r6" and s["id"] == "d"]
    assert found and {s["kind"] for s in found} == {"start-hung"}, found
    wave.stop("r6")


def test_a_turn_that_went_quiet_is_still_a_silent_answer(waves):
    """GREEN on both sides (the control): a member whose log reached a turn and
    then stopped writing is a silent answer, exactly as before."""
    lim = dict(guard._limits(), stall_silent_min=0.0, stall_start_min=0.0)
    _plant_live(waves, "r7", "e", "quiet", _SESSION_LINE, 600.0)
    found = [s for s in guard.find_stalls(lim) if s["run"] == "r7" and s["id"] == "e"]
    assert found and {s["kind"] for s in found} == {"silent"}, found
    wave.stop("r7")

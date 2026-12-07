"""A fault in one place cannot silently lose the swarm's own state or work.

Two defects were measured on the base (see each test's docstring): the tick's
state file, when it does not parse, was read as "no state" -- which dropped
every model hold and reset the host-envelope counter, so a member started on a
model the last tick had held and a host that left its envelope on four
consecutive ticks was never stopped. And a run whose worktree directory was
gone raised out of ``guard.tick`` through a git refusal, so every later run of
that pass got no stage at all.

Both are driven through the entry points the product uses: ``guard.tick()``
(the pass the systemd unit, the scheduler entry and ``wave tick`` reach) and
``wave.held_by_mass_failure`` / ``wave.start`` (what actually refuses a model).
The member stand-in is a real process writing the same stream-json the other
suites use; nothing here reads the live waves root, the host's slice or a key.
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
from delfin.agent.swarm import mcp_server as M

_MEMBER = r'''
import json, os, sys, time
args = sys.argv[1:]
brief = args[args.index("-p") + 1]
os.chdir(args[args.index("--cwd") + 1])
for word in brief.split():
    if word.startswith("sleep:"):
        time.sleep(float(word[6:]))
if "error" in brief:
    print(json.dumps({"type": "result", "stop_reason": "error",
                      "session_id": "s" + str(os.getpid()),
                      "tool_calls": [], "text": "", "resumed_from": "",
                      "error": "HTTP 400 bad request id=12345"}))
else:
    print(json.dumps({"type": "result", "stop_reason": "done",
                      "session_id": "s" + str(os.getpid()),
                      "tool_calls": [{"name": "bash"}], "text": "ok"}))
'''


@pytest.fixture
def waves(tmp_path, monkeypatch):
    """The same stand-in seam the sibling tick suites use."""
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
               max_load_per_core=1e9,
               slice=f"delfin-test-{os.getpid()}.slice")
    monkeypatch.setattr(wave, "settings", lambda: dict(cfg))
    monkeypatch.setattr(wave, "_scoped", lambda cmd, c: cmd)
    monkeypatch.setattr(wave, "_refuse_on_a_login_node", lambda: None)
    monkeypatch.setattr(wave, "member_argv",
                        lambda run, task, session="", cfg=None, python=None:
                        [sys.executable, str(member), "-p", task["brief"],
                         "--cwd", str(wave.run_dir(run) / task["id"])]
                        + (["--session", session] if session else []))
    monkeypatch.setattr(guard, "_attention", lambda *a, **k: None)
    monkeypatch.setattr(guard, "_systemctl",
                        lambda *a: subprocess.CompletedProcess(a, 0, "", ""))
    monkeypatch.setattr(guard, "_state_file", lambda: root / "guard_state.json")
    monkeypatch.setattr(guard, "outside_envelope", lambda: "")
    return {"root": root, "repo": repo, "cfg": cfg}


def _task(tid, brief="error", model=""):
    return {"id": tid, "brief": brief, "provider": "", "model": model,
            "base": "main"}


def _wait_ended(run, tid, timeout=30):
    deadline = time.time() + timeout
    while time.time() < deadline:
        a = wave.load_state(run)["agents"].get(tid)
        if a and not wave.alive(a["pid"]):
            return a
        time.sleep(0.05)
    raise AssertionError(f"{run}/{tid} did not end")


def _plant(waves, run, tids, brief="error", model="", spent=False):
    """Members that ENDED on the given brief; ``spent`` leaves the error
    resumes at their ceiling, the state a model hold is reached from."""
    out = M.h_start(run, [_task(t, brief, model) for t in tids],
                    str(waves["repo"]), stages_on=True)
    assert '"error"' not in out, out
    for tid in tids:
        _wait_ended(run, tid)
    if spent:
        for tid in tids:
            (wave.run_dir(run) / f"{tid}.error_resumes").write_text("3")


def _age(run, tid, seconds):
    log = Path(wave.load_state(run)["agents"][tid]["log"])
    old = time.time() - seconds
    os.utime(log, (old, old))


# -- MF-1: a state file that does not parse must not read as "no holds" ------


def test_a_corrupt_guard_state_still_holds_the_model_it_held(waves):
    """The holds live in the tick's state so a restarted tick inherits them
    (``_holds``). A truncated file made ``_load`` answer ``{}``, which is
    "no holds": the mass-failing model was released on the very tick that was
    supposed to inherit the hold, and ``wave.start`` launched members on it
    again.

    The hold must survive, and ``wave.held_by_mass_failure`` -- the check
    ``start`` actually runs -- must still refuse the model."""
    _plant(waves, "c1", ["m1", "m2"], model="modelY", spent=True)
    for tid in ("m1", "m2"):
        _age("c1", tid, 30 * 60)
    first = guard.tick()
    assert "modelY" in (first.get("model_holds") or {}), first.get("model_holds")

    state = waves["root"] / "guard_state.json"
    assert state.exists()
    state.write_text('{"model_holds": {"modelY": {"kind": "mass-')  # truncated

    assert wave.held_by_mass_failure("modelY") is not None, (
        "a corrupt guard state released a held model: wave.start would launch "
        "a member on the model the last tick held")

    again = guard.tick()
    assert "modelY" in (again.get("model_holds") or {}), (
        f"the restarted tick lost the hold: {again.get('model_holds')}")
    assert wave.held_by_mass_failure("modelY") is not None


def test_a_corrupt_guard_state_holds_and_says_why(waves, monkeypatch):
    """Fail closed does not mean fail quietly: the tick that finds its state
    unreadable must say so once, in the attention path, so a person knows the
    holds it is enforcing are rebuilt rather than remembered.

    The clean tick before it must say NOTHING about an unreadable state: a
    notice that fires whichever way the state came out tells a person the same
    thing whether or not anything is wrong, and is not a signal. (Measured
    2026-12-07: the assertion used to accept any note mentioning "state", so a
    guard whose ``torn`` test was inverted still passed it.)
    """
    notes = []
    monkeypatch.setattr(guard, "_attention",
                        lambda kind, title, detail: notes.append((kind, title, detail)))
    _plant(waves, "c2", ["m1", "m2"], model="modelZ", spent=True)
    for tid in ("m1", "m2"):
        _age("c2", tid, 30 * 60)
    guard.tick()
    clean = [n for n in notes if "unreadable" in str(n[1]).lower()
             or "unreadable" in str(n[2]).lower()]
    assert clean == [], (
        f"a readable guard state was reported as unreadable: {clean}")

    del notes[:]
    (waves["root"] / "guard_state.json").write_text("{not json at all")
    guard.tick()
    torn = [n for n in notes if "unreadable" in str(n[1]).lower()
            or "unreadable" in str(n[2]).lower()]
    assert len(torn) == 1, (
        f"a corrupt guard state was repaired without exactly one word to a "
        f"person: {notes}")
    detail = str(torn[0][2])
    assert "{not json at all" not in detail, (
        "the notice should name where the bytes were kept, not them: " + detail)


def test_a_corrupt_guard_state_does_not_reset_the_host_envelope(waves, monkeypatch):
    """The envelope stop needs ``outside >= 2`` CONSECUTIVE ticks. A state file
    rewritten corrupt each pass reset the counter to 0 every time, so a host
    that left the envelope on four ticks in a row was never stopped.

    The counter must survive: the stop must fire."""
    waves["root"].mkdir(parents=True, exist_ok=True)
    state = waves["root"] / "guard_state.json"
    monkeypatch.setattr(guard, "outside_envelope",
                        lambda: "load 40.0 > 1.5 per core")
    stops = []
    for _ in range(4):
        state.write_text('{"outside": 9, "model_holds": ')   # torn, each pass
        did = guard.tick()
        stops.append(bool(did.get("stopped")))
    assert any(stops), (
        "the host was outside its envelope on four consecutive ticks and the "
        f"guard never stopped: corrupt state reset the counter each pass {stops}")


# -- MF-2: one run's missing worktree must not take the whole pass down ------


def test_a_run_whose_worktree_is_gone_does_not_stop_the_other_runs(waves):
    """``_launch`` added the worktree with ``-b`` and the branch already
    exists, so git refused (255) and ``advance`` raised ``CalledProcessError``
    -- which ``_tick`` did not catch (it caught only ``wave.WaveError``).
    Every later run in that pass was skipped: the unrelated run got no stage.

    The broken run must be reported for itself; the other run must still be
    advanced. (Its member is not marked final by that: a member that ended
    cleanly is asked for its real runs first, which is the normal flow this
    test must not confuse with a regression.)"""
    _plant(waves, "w1", ["m1"], brief="done")
    _plant(waves, "w2", ["m2"], brief="done")
    gone = Path(wave.load_state("w2")["agents"]["m2"]["worktree"])
    import shutil
    shutil.rmtree(gone)

    did = guard.tick()          # must return, not raise

    rows = (did.get("runs") or {}).get("w1", {}).get("stage") or []
    assert rows, (f"the run whose worktree is intact got no stage at all; "
                  f"tick said {did.get('runs')}")
    assert [r.get("did") for r in rows] == ["asked for a real run"], (
        f"the intact run was not advanced the way it is without the fault: {rows}")


def test_a_run_whose_worktree_is_gone_comes_back_on_its_own_branch(waves):
    """A run is never silently lost, and never silently restarted from nothing.

    Before the fix the pass raised out of ``advance``; the fix must not "solve"
    that by starting the branch afresh either -- the member's commits are its
    work, and the branch outlives the directory. So the worktree must come back
    on the SAME branch (its commits intact), the member must not be marked
    final on its way, and the run must still be in the tick's answer."""
    _plant(waves, "w3", ["m3"], brief="done")
    st = wave.load_state("w3")["agents"]["m3"]
    gone, branch = Path(st["worktree"]), st["branch"]
    head_before = subprocess.run(["git", "rev-parse", branch], cwd=waves["repo"],
                                 capture_output=True, text=True).stdout.strip()
    import shutil
    shutil.rmtree(gone)

    did = guard.tick()

    rd = (did.get("runs") or {}).get("w3") or {}
    assert rd, "the run with no worktree was left out of the tick's answer"
    assert gone.exists(), (
        "the member's worktree was not brought back: its branch and every "
        "commit on it are unreachable from the run from now on")
    head_after = subprocess.run(["git", "rev-parse", branch], cwd=waves["repo"],
                                capture_output=True, text=True).stdout.strip()
    assert head_after == head_before, (
        f"the worktree came back on a different commit ({head_before} -> "
        f"{head_after}): the member's work was thrown away")
    assert not (wave.run_dir("w3") / "m3.final").exists(), (
        "a member whose worktree had to be rebuilt was marked final anyway")

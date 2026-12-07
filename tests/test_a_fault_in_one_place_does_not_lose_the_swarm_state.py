"""A fault in one place cannot silently lose the swarm's own state or work.

One file for the whole fault matrix, one fixture. It was two files with two
near-identical fixtures and one test written twice (measured 2026-12-07: a
rework counted 517 added lines for 8 tests, two of which asserted the same
thing through the same pass).

What it pins, each through the product's own entry point -- ``guard.tick()``
(the pass the systemd unit, the scheduler entry and ``wave tick`` reach),
``guard.loop``, ``guard.clear_stop`` (``swarm wave clear-stop``) and
``wave.held_by_mass_failure`` / ``M.h_start`` (what actually refuses or starts
a model):

* a torn guard state does not read as "no holds" (the 36-members-one-HTTP-400
  field case), and the bytes it held are kept;
* a torn state that no member ever re-earns a hold from does NOT refuse for
  ever: the marker is stamped and lapses after the hold window, and a person
  can lift it with one command;
* a pass that cannot write its state says so to a person (an attention item,
  not only a log line), the loop logs WHY, and an ``OSError`` from anywhere
  else in the pass is still an error rather than a write failure;
* one run's missing worktree neither takes the pass down nor loses the
  member's branch.

The member stand-in is a real process writing the same stream-json the other
suites use; nothing here reads the live waves root, the host's slice or a key.
"""
from __future__ import annotations

import errno
import json
import os
import subprocess
import sys
import time
from pathlib import Path

import pytest

from delfin.agent import state_file as sf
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
    """A waves root, a git repository, stand-in members, and the attention
    channel collected instead of emitted -- the outward half of every "held"
    answer asserted here."""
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
    told: list[dict] = []
    monkeypatch.setattr(guard, "_attention",
                        lambda kind, title, detail="": told.append(
                            {"kind": kind, "title": title, "detail": detail}))
    monkeypatch.setattr(guard, "_systemctl",
                        lambda *a: subprocess.CompletedProcess(a, 0, "", ""))
    monkeypatch.setattr(guard, "_state_file", lambda: root / ".guard.json")
    monkeypatch.setattr(guard, "outside_envelope", lambda: "")
    return {"root": root, "repo": repo, "cfg": cfg, "told": told}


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


def _guard_state(waves) -> Path:
    return waves["root"] / ".guard.json"


def _torn(waves, body='{"model_holds": {}'):
    """The bytes a kill mid-write leaves: a valid prefix, no closing brace."""
    waves["root"].mkdir(parents=True, exist_ok=True)
    _guard_state(waves).write_text(body)


def _clock_forward(monkeypatch, seconds: float) -> None:
    """Move the tick's clock without touching the members' timing
    (``guard._now`` is the seam the product declares for exactly this)."""
    later = guard._now() + seconds
    monkeypatch.setattr(guard, "_now", lambda: later)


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

    assert _guard_state(waves).exists()
    _torn(waves, '{"model_holds": {"modelY": {"kind": "mass-')     # truncated

    assert wave.held_by_mass_failure("modelY") is not None, (
        "a corrupt guard state released a held model: wave.start would launch "
        "a member on the model the last tick held")

    again = guard.tick()
    assert "modelY" in (again.get("model_holds") or {}), (
        f"the restarted tick lost the hold: {again.get('model_holds')}")
    assert wave.held_by_mass_failure("modelY") is not None


def test_a_corrupt_guard_state_holds_and_says_why(waves):
    """Fail closed does not mean fail quietly: the tick that finds its state
    unreadable must say so once, in the attention path, so a person knows the
    holds it is enforcing are rebuilt rather than remembered.

    The clean tick before it must say NOTHING about an unreadable state: a
    notice that fires whichever way the state came out tells a person the same
    thing whether or not anything is wrong, and is not a signal. (Measured
    2026-12-07: the assertion used to accept any note mentioning "state", so a
    guard whose ``torn`` test was inverted still passed it.)
    """
    _plant(waves, "c2", ["m1", "m2"], model="modelZ", spent=True)
    for tid in ("m1", "m2"):
        _age("c2", tid, 30 * 60)
    guard.tick()
    clean = [n for n in waves["told"] if "unreadable" in str(n["title"]).lower()
             or "unreadable" in str(n["detail"]).lower()]
    assert clean == [], (
        f"a readable guard state was reported as unreadable: {clean}")

    del waves["told"][:]
    _torn(waves, "{not json at all")
    guard.tick()
    torn = [n for n in waves["told"]
            if "unreadable" in str(n["title"]).lower()
            or "unreadable" in str(n["detail"]).lower()]
    assert len(torn) == 1, (
        f"a corrupt guard state was repaired without exactly one word to a "
        f"person: {waves['told']}")
    detail = str(torn[0]["detail"])
    assert "{not json at all" not in detail, (
        "the notice should name where the bytes were kept, not them: " + detail)


def test_a_corrupt_guard_state_does_not_reset_the_host_envelope(waves, monkeypatch):
    """The envelope stop needs ``outside >= 2`` CONSECUTIVE ticks. A state file
    rewritten corrupt each pass reset the counter to 0 every time, so a host
    that left the envelope on four ticks in a row was never stopped.

    The counter must survive: the stop must fire."""
    monkeypatch.setattr(guard, "outside_envelope",
                        lambda: "load 40.0 > 1.5 per core")
    stops = []
    for _ in range(4):
        _torn(waves, '{"outside": 9, "model_holds": ')       # torn, each pass
        did = guard.tick()
        stops.append(bool(did.get("stopped")))
    assert any(stops), (
        "the host was outside its envelope on four consecutive ticks and the "
        f"guard never stopped: corrupt state reset the counter each pass {stops}")


def test_the_torn_guard_state_keeps_its_bytes_aside(waves):
    """The torn bytes are kept, so whoever reads the report can see what the
    holds were -- the convention ``agent/state_file.py`` already sets for
    every other state file, and the reason it has ``quarantine``.

    RED on the base: nothing moves the file aside.
    """
    _torn(waves, json.dumps({"model_holds": {"modelX": {
        "kind": "mass-failure", "reason": "HTTP 400 bad request",
        "members": ["r1/m1", "r1/m2"], "since": 1000.0,
        "until": 4102444800.0}}})[:-3])
    before = _guard_state(waves).read_text()
    guard.tick()
    kept = [p for p in waves["root"].iterdir() if "unreadable" in p.name]
    assert kept, ("the torn guard state was replaced without keeping its "
                  f"bytes; root holds {[p.name for p in waves['root'].iterdir()]}")
    assert any(p.read_text() == before for p in kept), \
        "the kept copy is not the bytes that were there (a rewrite, not a rescue)"


# -- MF-1b: a torn state nothing can repair must not refuse for ever ---------


def test_a_torn_state_with_no_holds_gives_the_swarm_back(waves, monkeypatch):
    """A torn state whose members never re-earn a hold must not stop the swarm
    for good.

    The marker ``holds_unknown`` was dropped only once ``_holds`` had put a
    hold back, and holds come from FAILING members -- so while the marker stood
    no member started, no member failed, and no hold was ever re-earned. The
    probe (2026-12-07): torn ``{"model_holds": {}}``, five ticks, ``held()``
    still ``holds-unknown`` every time and not one member running. Nothing in
    the product could leave that state except by hand-deleting a file.

    After the hold window has passed the marker lapses, the models are free
    again, and a queued member actually starts (``M.h_start``, the entry the
    CLI and an orchestrator drive).

    RED on the base: ``held('modelX')`` still answers ``holds-unknown`` after
    the window, and ``h_start`` starts nothing.
    """
    _torn(waves)
    for _ in range(3):                      # the window: still refusing
        guard.tick()
        assert guard.held("modelX") == guard.HOLD_UNKNOWN, (
            "a fresh torn state must refuse every model -- that is the "
            "fail-closed half this test does not remove")

    _clock_forward(monkeypatch, guard.MASS_FAILURE_WINDOW_S + 60)
    did = guard.tick()
    assert guard.held("modelX") is None, (
        "the torn-state marker refused every model for ever: no member can "
        f"start, so no member can re-earn a hold ({did})")
    assert wave.held_by_mass_failure("modelX") is None

    out = json.loads(M.h_start("lv", [_task("m1", "done", "modelX")],
                              str(waves["repo"]), stages_on=False))
    assert out["started"] == ["m1"], (
        "the model is free again but the member still did not start: " + out)


def test_a_lapsed_torn_state_does_not_stop_a_host_inside_its_envelope(waves,
                                                                     monkeypatch):
    """The marker also counted every later ``why`` tick as a SECOND envelope
    strike (``outside = max(outside, 2)``) -- which is right while the history
    is unknown, and was a stop on every tick while the marker never cleared.

    The state written here is the one the deadlock leaves on disk: a marker
    that has stood for longer than the hold window, as the previous pass saved
    it. Control first: the same state with a FRESH stamp must still stop (that
    is the documented fail-closed answer and must not be given up).

    RED on the base: both cases stop the swarm, because the base reads the
    marker as standing whatever its age.
    """
    monkeypatch.setattr(guard, "outside_envelope",
                        lambda: "load 40.0 > 1.5 per core")

    def marker(age_s: float):
        waves["root"].mkdir(parents=True, exist_ok=True)
        _guard_state(waves).write_text(json.dumps({
            "holds_unknown": str(waves["root"] / ".guard.json.unreadable-x"),
            "holds_unknown_since": time.time() - age_s,
            "outside": 0, "model_holds": {}}))

    marker(60)                                   # control: fresh, so refuse
    fresh = guard.tick()
    assert fresh.get("stopped"), (
        "a torn history plus a host that is outside NOW must stop: the "
        f"second-chance rule cannot be weighed ({fresh})")

    marker(guard.MASS_FAILURE_WINDOW_S + 60)     # the deadlocked state
    lapsed = guard.tick()
    assert lapsed.get("state") == "released", lapsed
    assert not lapsed.get("stopped"), (
        "a torn marker that has lapsed still stopped the swarm on its first "
        f"outside reading, as if the last hour were known ({lapsed})")
    assert guard.held("modelX") is None, (
        "the lapsed marker still refuses every model: " + str(lapsed))


def test_clear_stop_lifts_the_torn_state_marker(waves):
    """The notice names one command as the remedy for the marker. That command
    must be the one that ends it: ``swarm wave clear-stop`` (``clear_stop``),
    which is where a person decides the guard's refusals stop.

    RED on the base: ``clear_stop`` unlinks the stop flag and nothing else, so
    the marker survives the command the notice points at.
    """
    _torn(waves)
    guard.tick()
    assert guard.held("modelX") == guard.HOLD_UNKNOWN

    out = guard.clear_stop()
    assert guard.held("modelX") is None, (
        f"clear-stop left the torn-state marker standing: {out}")
    assert wave.held_by_mass_failure("modelX") is None


# -- MF-2: the disk under the state write ------------------------------------


def test_a_full_disk_on_the_state_write_is_told_to_a_person(waves, monkeypatch):
    """A write that cannot happen must fail closed AND be said out loud.

    Injected at the writer the product uses (``state_file.write_json_atomic``),
    not at ``guard._save``: the fault is the filesystem's, and a test that
    stubs the guard's own helper proves the helper was bypassed, not that a
    full disk is handled.

    RED on the base: ``tick`` turned the ``OSError`` into a ``held`` string
    with no attention item, so the only trace was a log line in a file nobody
    reads.
    """
    def full(*a, **k):
        raise OSError(errno.ENOSPC, "No space left on device")

    monkeypatch.setattr(sf, "write_json_atomic", full)
    did = guard.tick()
    assert did.get("held") and "space" in json.dumps(did).lower(), did
    said = [n for n in waves["told"]
            if "record its state" in str(n["title"]).lower()
            or "space left" in str(n["detail"]).lower()]
    assert len(said) == 1, (
        f"a pass that could not write its state told nobody: {waves['told']}")


def test_the_loop_logs_why_a_tick_was_held(waves, monkeypatch):
    """The loop's line is what a person tailing the unit sees. It said
    ``"held": true`` for a full disk and for a lapsed marker alike -- two
    faults that need opposite responses, printed identically.

    RED on the base: the line carries the boolean and no reason.
    """
    def full(*a, **k):
        raise OSError(errno.ENOSPC, "No space left on device")

    monkeypatch.setattr(sf, "write_json_atomic", full)
    lines: list[str] = []
    guard.loop(1, ticks=1, sleep=lambda s: None, log=lines.append)
    assert len(lines) == 1, lines
    row = json.loads(lines[0])
    assert row["held"] is True
    assert "space left" in row.get("why", ""), (
        f"the loop logged that the tick was held and not why: {lines[0]}")


def test_an_oserror_that_is_not_the_state_write_reaches_the_loop(waves, monkeypatch):
    """``tick`` caught EVERY ``OSError`` of the pass and reported it as "the
    pass could not record its state" -- a write that never failed, naming the
    wrong cause. A fault in the read side (a run's state unreadable on a
    failing disk) must reach the loop's ``tick failed:`` line, which keeps its
    own class and message.

    RED on the base: the tick answers ``held`` naming a state write.
    """
    calls = {"n": 0}

    def broken():
        calls["n"] += 1
        if calls["n"] == 1:
            raise OSError(errno.EIO, "Input/output error")
        return []

    monkeypatch.setattr(wave, "live_members", broken)
    lines: list[str] = []
    assert guard.loop(1, ticks=2, sleep=lambda s: None, log=lines.append) == 2
    assert lines[0].startswith("tick failed: OSError"), (
        "a non-write fault of the pass was reported as a state write: "
        + lines[0])
    assert "cannot record" not in lines[0]
    assert json.loads(lines[1])["held"] is False, lines[1]     # the loop went on


# -- MF-3: a tick restarted in the middle of its pass ------------------------


def test_a_second_tick_while_one_runs_refuses_rather_than_doing_half_a_pass(waves):
    """Two passes at once is the restart case: the second must refuse and say
    it was busy, rather than run a second half-pass over the same runs. It is
    the ``_flock`` the product already has, measured through ``guard.tick``.

    GREEN on the base -- a control for this row, recorded so the table has a
    measured answer and so a refactor that drops the lock has a test to fail.
    """
    with wave._flock(wave.root() / ".tick.lock", wait=False) as mine:
        assert mine, "the test could not take the tick's lock"
        did = guard.tick()
    assert did.get("busy") is True, did


# -- MF-4: one run's missing worktree must not take the whole pass down ------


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


# -- the other cells the matrix claims, measured through the same pass --------


def test_a_member_killed_mid_turn_is_named_instead_of_lost(waves):
    """A member killed mid-turn leaves no result line: nothing in its own log
    says it is over. The matrix's answer for that cell is **held** -- the tick
    names it as an ``ended`` stall at ``stall_ended_min`` when the stage does
    nothing with it. Without it the member is simply not there any more,
    silently, which is the outcome the whole matrix exists to rule out.

    Driven through the pass: a real member process is killed, the run's stage
    is off (``stages_on=False``, so the stage really does nothing with it) and
    the tick must raise it in the inbox.

    GREEN on the base too -- a CONTROL for this cell, recorded so the row
    rests on a measurement rather than on a reading of the code.
    """
    out = M.h_start("x1", [_task("m1", "sleep:120")], str(waves["repo"]),
                    stages_on=False)
    assert '"error"' not in out, out
    pid = int(wave.load_state("x1")["agents"]["m1"]["pid"])
    os.kill(pid, 9)                                     # an outside kill
    deadline = time.time() + 20
    while time.time() < deadline and wave.alive(pid):
        time.sleep(0.05)
    assert not wave.alive(pid), "the stand-in member survived SIGKILL"
    old = time.time() - (guard._limits()["stall_ended_min"] + 1) * 60
    os.utime(Path(wave.load_state("x1")["agents"]["m1"]["log"]), (old, old))

    guard.tick()
    said = [n for n in waves["told"] if "x1/m1" in str(n["title"])]
    assert said, (
        "a member killed mid-turn was not named by the pass: it is simply not "
        f"there any more ({waves['told']})")
    assert "ended" in str(said[0]["title"]), said[0]

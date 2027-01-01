"""The tick resumes the members a host reboot killed -- once per boot.

BACKLOG 50, measured 2026-12-08: the host rebooted and seven members (four
integrators, a lander, two arms) stood "ended" with no ``<tid>.final``. Every
stage waiting on one of them waited for ever -- an ``after`` waits on an
ending, and nothing was going to write one -- and each member had to be
resumed by hand.

The tick already resumed members whose session the HOST GUARD's emergency stop
had ended (``guard.clear_stop``). A reboot writes no stop mark at all: the
processes are simply gone, and the only evidence left is the clock. So the tick
asks, once per pass, the one question that separates the two:

    is that member's run one this tick drives, its process gone, its log
    stopped growing BEFORE this machine booted, and no ``<tid>.final``?

and resumes it ONCE through the one resume path (``wave.resume``, ``via_queue``
as ``clear_stop`` uses), with a note naming the reboot and the intact worktree,
recording a ``resumed_after_reboot`` event.

What these cases prove, and how:

  * the boot moment is a SEAM (``guard._boot_epoch``), so each case states the
    boot it is about -- one from this run is "after the boot" and one 100 s
    from now is "before the boot". No case reads this machine's own uptime,
    so it answers the same wherever it runs;
  * the members are the stand-in from ``test_a_wave_is_run_through_delfin.py``
    (real processes, real git worktrees, real stream-json, no model, no
    network), and the tick is the product's own ``guard.tick()``;
  * ``wave.resume`` is NOT stubbed. Stubbing it would measure that the tick
    calls a function, not that a member comes back: every case reads the pid
    in the run's state and the ``resume_queue`` the drain launches from.

Each case names the reason it is RED on the base: the base's tick has no
reboot question at all, so it resumes nothing and reports nothing.
"""
from __future__ import annotations

import os
import subprocess
import sys
import time
from pathlib import Path

import pytest

from delfin.agent import proc_identity
from delfin.agent.swarm import guard, mcp_server as M, wave

_MEMBER = r'''
import json, os, subprocess, sys, time
args = sys.argv[1:]
brief = args[args.index("-p") + 1]
os.chdir(args[args.index("--cwd") + 1])
session = args[args.index("--session") + 1] if "--session" in args else ""
print(json.dumps({"type": "session", "session_id": "s" + str(os.getpid())}), flush=True)
print(json.dumps({"type": "result", "stop_reason": "done", "session_id": "s" + str(os.getpid()),
                  "tool_calls": [{"name": "bash"}], "text": "done",
                  "resumed_from": session}), flush=True)
'''


@pytest.fixture
def waves(tmp_path, monkeypatch):
    """A waves root, a git repo with main, and members that are the stand-in.

    Nothing here reads the machine: the boot moment is the seam the case sets,
    the envelope and the loopback checks are answered "quiet", and the member
    is a Python script instead of a model session.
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
    cfg = dict(wave._DEFAULTS, waves_root=str(root), min_available_gb=0, max_load_per_core=1e9,
               slice=f"delfin-test-{os.getpid()}.slice")
    monkeypatch.setattr(wave, "settings", lambda: dict(cfg))
    systemctl = []
    monkeypatch.setattr(guard, "_systemctl", lambda *a: systemctl.append(list(a))
                        or subprocess.CompletedProcess(a, 0, "", ""))
    monkeypatch.setattr(wave, "_scoped", lambda cmd, cfg: cmd)
    monkeypatch.setattr(wave, "_refuse_on_a_login_node", lambda: None)
    monkeypatch.setattr(wave, "member_argv", lambda run, task, session="", cfg=None, python=None:
                        [sys.executable, str(member), "-p", task["brief"],
                         "--cwd", str(wave.run_dir(run) / task["id"])]
                        + (["--session", session] if session else []))
    monkeypatch.setattr(guard, "_attention", lambda *a, **k: None)
    # The host seams the tick reads, so no case measures THIS machine's load,
    # memory, child tree or sockets.
    monkeypatch.setattr(guard, "outside_envelope", lambda: "")
    monkeypatch.setattr(guard, "_children", lambda pid: {int(pid)})
    monkeypatch.setattr(guard, "listeners_beyond_loopback", lambda pids: [])
    return {"root": root, "repo": repo, "systemctl": systemctl}


def _task(tid, **kw):
    return {"id": tid, "brief": "work", "base": "main", **kw}


def _wait_ended(run, tid, timeout=30):
    deadline = time.time() + timeout
    while time.time() < deadline:
        a = wave.load_state(run)["agents"].get(tid)
        if a and not wave.alive(a["pid"]):
            return a
        time.sleep(0.05)
    raise AssertionError(f"{run}/{tid} did not end")


def _started_and_ended(waves, run, tid="arm", *, stages_on=True):
    """Start ``run`` the way the service does and wait for the member to end.

    The started pid is returned: it is what "resumed" is measured against, and
    it is not a stub.

    ``stages_on=False`` turns the run's STAGE off, which is what the negative
    cases need: the stage has its own "ended from outside" resume
    (``stages.advance``) and it is not the mechanism under test there. Left
    on, that resume would answer for the tick and a negative case would
    measure the stage, not the reboot rule. The case that proves the reboot
    resume keeps the stage ON -- that is the realistic run, and the reboot
    resume is what has to win in it.
    """
    M.h_start(run, [_task(tid)], str(waves["repo"]), stages_on)
    ended = _wait_ended(run, tid)
    return ended["pid"]


def _log_before_boot(waves, run, tid="arm", *, killed=True):
    """Make the member's log look like a log the reboot ended.

    ``killed`` drops the stand-in's closing ``result`` line: a session the
    machine going down cut short never wrote one, while a member that ended
    by itself did (``killed=False`` keeps it).

    The log's mtime and the launch moment are the evidence the tick reads, so
    the case states both: a launch 200 s ago and a last write 100 s ago,
    against a boot moment 10 s ago -- a session that ran in the previous boot.
    Nothing else about the file changes -- its contents are the real
    stream-json the member wrote.
    """
    st = wave.load_state(run)
    log = Path(st["agents"][tid]["log"])
    if killed:
        log.write_text("".join(l for l in log.read_text().splitlines(keepends=True)
                               if not l.startswith('{"type": "result"')))
    ago = time.time() - 100
    os.utime(log, (ago, ago))
    st["agents"][tid]["started"] = time.time() - 200
    wave._save_state(run, st)
    return log


def _booted(monkeypatch, seconds_ago: float) -> float:
    """Pin the boot moment the tick asks about, returning it (epoch seconds).

    Pinned on the PRODUCT's one reader of it (``proc_identity.boot_epoch``),
    not on the tick's thin seam over it: the tick asks
    ``_boot_epoch`` -> ``proc_identity.boot_epoch()``, so patching the reader
    reaches the tick. ``raising=False`` because the base has no such reader
    yet: the case is then red for the BEHAVIOUR (nothing was resumed), not
    for an ``AttributeError`` from the test's own fixture.
    """
    from delfin.agent import proc_identity
    boot = time.time() - seconds_ago
    monkeypatch.setattr(proc_identity, "boot_epoch", lambda: boot, raising=False)
    return boot


def _events(run, kind):
    return [e for e in wave.events(run)["events"] if e.get("kind") == kind]


# -- the case the package exists for ----------------------------------------------

def test_a_member_the_reboot_ended_is_resumed_once(waves, monkeypatch):
    """RED on the base: a member whose log stopped before the boot is simply
    "ended", so the tick resumes nothing, records nothing and its stage waits.

    The member is really gone (its process ended), its log is older than the
    boot by construction, and it has no ``.final``. One tick must resume it --
    a new pid in the run's state -- and record the event. The SECOND tick must
    not resume it again: that is the same case's other half, and it is what
    makes the mechanism safe to run every minute.
    """
    before = _started_and_ended(waves, "rb1")
    _log_before_boot(waves, "rb1")
    _booted(monkeypatch, 10)

    first = guard.tick()
    assert [r for r in first.get("reboot_resumes") or [] if r.get("id") == "arm"], first
    after = wave.load_state("rb1")["agents"]["arm"]
    assert after["pid"] != before, "the member the reboot ended was not resumed"
    # Launch PROOF, not liveness: ``wave.alive`` here asked about a ~25 ms
    # window (a stand-in member's whole life) and answered "started nothing"
    # once in 16 runs on a cold import. The launch itself is what this case
    # is about, and the launcher records it deterministically: ``resumes``
    # is bumped only by ``wave._launch_resume``, and ``proc_start`` is that
    # process's own start fingerprint (None when the launch could not read
    # it). Wave.resume's other paths -- queued for room, still running,
    # stopped by a person -- return without touching either.
    assert int(after.get("resumes") or 0) >= 1, \
        f"the resume recorded a pid and launched nothing: {after.get('resumes')!r}"
    if proc_identity.process_start(after["pid"]) is not None:
        assert after.get("proc_start") is not None, \
            "the launch recorded no process fingerprint for a live pid"
    assert len(_events("rb1", "resumed_after_reboot")) == 1

    # The same boot, a second tick: the resume already happened.
    second = guard.tick()
    assert not [r for r in second.get("reboot_resumes") or [] if r.get("id") == "arm"], second
    assert len(_events("rb1", "resumed_after_reboot")) == 1, \
        "a second tick in the same boot resumed the same member again"


def test_a_second_ending_after_the_same_boot_is_not_resumed_again(waves, monkeypatch):
    """The once is the RECORD, not the file's mtime: the case that proves it.

    Half a minute after the reboot the resumed member ends again -- killed,
    with no result line -- and it writes nothing, so its log STILL looks like a
    log that stopped before the boot. Nothing in the five conditions can tell
    it from the member the first tick resumed. Only ``resumed_after_boot``
    can, and this case is the one that fails when that record is missing (the
    mutant that removes its check leaves every other case green). Otherwise
    the tick would resume it once a minute for ever -- spending every error
    resume the stage has, and starting a member that the machine no longer
    has room for, every sixty seconds.

    The run's STAGE is off (``stages_on=False``), as in the other negative
    cases: left on, its own "ended from outside" resume would move the pid
    and the case would measure the stage instead of this rule's once.
    """
    before = _started_and_ended(waves, "rb8", stages_on=False)
    _log_before_boot(waves, "rb8")
    _booted(monkeypatch, 10)
    first = guard.tick()
    resumed_pid = wave.load_state("rb8")["agents"]["arm"]["pid"]
    assert first.get("reboot_resumes"), "the case's premise: the tick resumed it"
    assert resumed_pid != before, "the case's premise: the member was resumed"

    # Killed again, writing nothing: the log is untouched, so it is still
    # older than the boot, and the member is gone. The stand-in lives ~25 ms,
    # so it may have ended and been reaped before the kill (measured on CI,
    # run 52933911777: ProcessLookupError). Gone either way; the
    # ``_log_before_boot`` below removes whatever it wrote.
    import signal
    try:
        os.kill(int(resumed_pid), signal.SIGKILL)
    except ProcessLookupError:
        pass
    deadline = time.time() + 30
    while time.time() < deadline and wave.alive(resumed_pid):
        time.sleep(0.05)
    assert not wave.alive(resumed_pid)
    _log_before_boot(waves, "rb8")

    second = guard.tick()
    assert not [r for r in second.get("reboot_resumes") or [] if r.get("id") == "arm"], \
        "a member already resumed after this boot was resumed again"
    assert wave.load_state("rb8")["agents"]["arm"]["pid"] == resumed_pid
    assert len(_events("rb8", "resumed_after_reboot")) == 1


def test_a_member_launched_after_the_boot_is_not_resumed(waves, monkeypatch):
    """A session launched in THIS boot was not cut by it, however old its log.

    The host a CI runner is: booted a minute ago, and a member killed in this
    boot whose log last changed before that minute (a backdated mtime, as the
    stall cases write). Every other condition holds -- gone, no ``.final``, no
    hold, no result line, log older than the boot -- and only the launch
    moment tells it apart. Resuming it took the member away from the stall
    check that must name it ``ended`` (measured on a freshly booted runner).
    """
    before = _started_and_ended(waves, "rb10", stages_on=False)
    _log_before_boot(waves, "rb10")
    st = wave.load_state("rb10")
    st["agents"]["arm"]["started"] = time.time()     # launched in this boot
    wave._save_state("rb10", st)
    _booted(monkeypatch, 60)
    did = guard.tick()
    assert not [r for r in did.get("reboot_resumes") or [] if r.get("id") == "arm"], did
    assert wave.load_state("rb10")["agents"]["arm"]["pid"] == before
    assert not _events("rb10", "resumed_after_reboot")


def test_a_member_that_ended_after_the_boot_is_not_resumed(waves, monkeypatch):
    """The control that keeps the rule from swallowing ordinary endings.

    This member's log kept growing past the boot moment, so nothing about the
    reboot explains its ending: it ended on its own, and its stage -- not the
    tick -- owns that. Asserted on the pid, so a resume through any path shows.
    """
    before = _started_and_ended(waves, "rb2", stages_on=False)
    # The log was written NOW, and the machine booted a minute ago.
    _booted(monkeypatch, 60)
    did = guard.tick()
    assert not [r for r in did.get("reboot_resumes") or [] if r.get("id") == "arm"], did
    assert wave.load_state("rb2")["agents"]["arm"]["pid"] == before
    assert not _events("rb2", "resumed_after_reboot")


def test_a_member_a_person_stopped_is_not_resumed_by_a_reboot(waves, monkeypatch):
    """The stop is a person's decision and outlives the pid.

    Same evidence as the reboot case -- dead process, log before the boot, no
    ``.final`` -- and the one thing that differs is the stop mark. The tick
    must leave it alone. The refusal comes from ``wave.resume`` itself and is
    named in the report, which is how this case also proves the tick did not
    restate the rule in a second place.
    """
    before = _started_and_ended(waves, "rb3")
    _log_before_boot(waves, "rb3")
    assert wave.stop("rb3", "arm")["stopped"] == ["arm"]
    _booted(monkeypatch, 10)
    did = guard.tick()
    said = [r for r in did.get("reboot_resumes") or [] if r.get("id") == "arm"]
    assert said and said[0].get("resumed") is False, did
    assert said[0].get("why") == "stopped by a person", said
    assert wave.load_state("rb3")["agents"]["arm"]["pid"] == before
    assert not _events("rb3", "resumed_after_reboot")


def test_a_final_member_is_not_resumed_by_a_reboot(waves, monkeypatch):
    """A member its stage is done with is not the tick's to start again.

    ``.final`` is what a later stage's ``after`` waits on; resuming behind it
    would run a member whose work has already been taken and marked.
    """
    before = _started_and_ended(waves, "rb4")
    _log_before_boot(waves, "rb4")
    (wave.run_dir("rb4") / "arm.final").write_text("done\n")
    _booted(monkeypatch, 10)
    did = guard.tick()
    assert not [r for r in did.get("reboot_resumes") or [] if r.get("id") == "arm"], did
    assert wave.load_state("rb4")["agents"]["arm"]["pid"] == before
    assert not _events("rb4", "resumed_after_reboot")


def test_a_member_whose_log_cannot_be_read_is_not_resumed(waves, monkeypatch):
    """No log to read is NOT the reboot's evidence, and must not resume anyone.

    This is the case that kills the surviving mutant at
    ``guard._log_stopped_before_boot``'s ``except`` line: flipping that
    ``return False`` to True resumes a member on the ABSENCE of a reading,
    and every other case in this file stays green when it does -- measured,
    not assumed: the land stage reported exactly this mutant surviving
    against the eight cases that stood before this one.

    The member is otherwise exactly the reboot case -- really gone, no
    ``.final``, no hold marker, its log last written before the boot -- so
    the boot question is the only thing between it and a resume. Deleting
    the log removes the evidence without changing anything else: the tick
    has nothing to compare against the boot moment, and must leave the
    member where its stage can deal with it.

    ``wave.alive`` is deliberately not asserted: a member that must NOT be
    resumed is only ever asked whether its pid MOVED. Its whole life is
    ~25 ms, so a liveness check races the process instead of the decision.
    """
    before = _started_and_ended(waves, "rb9", stages_on=False)
    log = _log_before_boot(waves, "rb9")
    log.unlink()
    assert not log.exists(), "the case's premise: the log is gone"
    _booted(monkeypatch, 10)
    did = guard.tick()
    assert not [r for r in did.get("reboot_resumes") or [] if r.get("id") == "arm"], did
    assert wave.load_state("rb9")["agents"]["arm"]["pid"] == before, \
        "a member with no readable log was resumed: the boot question answered on nothing"
    assert not _events("rb9", "resumed_after_reboot")


def test_a_held_member_is_left_to_the_person_holding_it(waves, monkeypatch):
    """A hold marker is a person's or a stage's decision, not the tick's.

    An endpoint-failed member ended on the endpoint, and a dirty one carries
    work nobody has committed; both have a marker that says who takes it next.
    The reboot explains why the log stopped, not why the marker may be
    overridden.
    """
    before = _started_and_ended(waves, "rb5")
    _log_before_boot(waves, "rb5")
    (wave.run_dir("rb5") / "arm.endpoint_failed").write_text("endpoint\n")
    _booted(monkeypatch, 10)
    did = guard.tick()
    assert not [r for r in did.get("reboot_resumes") or [] if r.get("id") == "arm"], did
    assert wave.load_state("rb5")["agents"]["arm"]["pid"] == before


def test_a_lander_held_on_its_self_check_is_left_to_the_person_holding_it(
        waves, monkeypatch):
    """The land stage's own hold marker (``<tid>.held``) is a person's hold.

    A lander held past its deadline has been reported to a person
    (``land_hold``); a host reboot must not resume it out from under that
    decision. The marker is in ``wave.HOLD_MARKERS``, so the same reboot gate
    that skips ``endpoint_failed`` skips it -- and the member is not started
    again in this boot.

    RED on origin/main (no such marker in ``HOLD_MARKERS``) and RED on this
    branch before the fix, where the new ``.held`` marker was in neither
    ``HOLD_MARKERS`` nor the stall reader's tuple.
    """
    before = _started_and_ended(waves, "rb7")
    _log_before_boot(waves, "rb7")
    (wave.run_dir("rb7") / "arm.held").write_text(
        '{"since": 1, "kind": "findings", "key": "k", "escalated": null}\n')
    _booted(monkeypatch, 10)
    did = guard.tick()
    assert not [r for r in did.get("reboot_resumes") or [] if r.get("id") == "arm"], did
    assert wave.load_state("rb7")["agents"]["arm"]["pid"] == before
    assert not _events("rb7", "resumed_after_reboot")
    assert "held" in wave.HOLD_MARKERS


def test_the_run_of_another_tool_is_not_this_ticks_to_resume(waves, monkeypatch):
    """Only a run this tick drives (``state["driven"]``) is resumed.

    The waves root may hold runs another tool started; their members are not
    the tick's to start again -- the same gate the start block and its stall
    scan already use.
    """
    before = _started_and_ended(waves, "rb6", stages_on=False)
    _log_before_boot(waves, "rb6")
    st = wave.load_state("rb6")
    st["driven"] = False
    wave._save_state("rb6", st)
    _booted(monkeypatch, 10)
    did = guard.tick()
    assert not [r for r in did.get("reboot_resumes") or [] if r.get("id") == "arm"], did
    assert wave.load_state("rb6")["agents"]["arm"]["pid"] == before


def test_the_resume_note_says_the_host_rebooted_and_the_worktree_is_intact(waves, monkeypatch):
    """The member must be told WHY, or it reads the ending as its own failure.

    Asserted on what the resumed session was started with -- the brief the
    launcher really builds (``wave._launch_resume``), read back out of the
    process's own state record, not on the note constant. The worktree is
    part of it: a member that believes its tree is gone starts over.
    """
    _started_and_ended(waves, "rb7")
    _log_before_boot(waves, "rb7")
    _booted(monkeypatch, 10)
    guard.tick()
    brief = wave.load_state("rb7")["agents"]["arm"]["task"]["brief"]
    assert "reboot" in brief.lower(), brief[:400]
    assert "intact" in brief.lower(), brief[:400]
    # And it does not claim a review, which would send the member to re-read
    # its own work instead of continuing it.
    assert "not by a review" in brief.lower(), brief[:400]


def test_a_member_that_ended_by_itself_before_the_boot_is_not_resumed(waves, monkeypatch):
    """Its log holds the closing ``result`` line: the session ended, it was not
    cut. Resuming it would hand a finished member new work (and a false note
    that the host rebooted under it); the stage owns that ending."""
    before = _started_and_ended(waves, "rb9", stages_on=False)
    _log_before_boot(waves, "rb9", killed=False)
    _booted(monkeypatch, 10)
    did = guard.tick()
    assert not [r for r in did.get("reboot_resumes") or [] if r.get("id") == "arm"], did
    assert wave.load_state("rb9")["agents"]["arm"]["pid"] == before
    assert not _events("rb9", "resumed_after_reboot")

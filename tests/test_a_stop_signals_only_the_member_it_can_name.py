"""``wave.stop`` signals the recorded pid only when it is shown to be the member.

A member record holds a pid, and a pid is a number the system hands out
again. ``member_alive`` answers a look ("is it still running") and says yes
where the process's start cannot be read; the stop used the same answer to
decide whom to signal. A record that carried neither a start fingerprint nor
a launch time, or a launch time later than the process it named had begun,
therefore had SIGTERM and SIGKILL sent to whatever held the number.

Every case here runs the real ``wave.stop`` against a real process this file
started and owns (its own session, ended in the fixture's teardown): the
bystander is never a fabricated number.
"""

from __future__ import annotations

import json
import os
import signal
import subprocess
import sys
import time

import pytest

from delfin.agent import proc_identity
from delfin.agent.swarm import wave


@pytest.fixture
def waves(tmp_path, monkeypatch):
    cfg = dict(wave._DEFAULTS, waves_root=str(tmp_path / "waves"))
    monkeypatch.setattr(wave, "settings", lambda: dict(cfg))
    return tmp_path / "waves"


@pytest.fixture
def bystander():
    """A live process that is nobody's member: its own session, so a stop that
    reached it would end it and nothing else."""
    proc = subprocess.Popen(
        [sys.executable, "-c", "import time; time.sleep(120)"],
        stdin=subprocess.DEVNULL, stdout=subprocess.DEVNULL,
        stderr=subprocess.DEVNULL, start_new_session=True)
    try:
        yield proc
    finally:
        if proc.poll() is None:
            os.killpg(proc.pid, signal.SIGKILL)
        proc.wait(timeout=10)


def _record(run: str, tid: str, pid: int, **fields) -> None:
    wave.run_dir(run).mkdir(parents=True, exist_ok=True)
    st = wave.load_state(run)
    st.setdefault("agents", {})[tid] = {
        "pid": pid, "branch": f"wave/{run}/{tid}", "worktree": "",
        "log": str(wave.run_dir(run) / f"{tid}.log"), "key": "",
        "task": {"id": tid, "brief": "work", "base": "main"}, **fields}
    wave._save_state(run, st)


def _events(run: str, kind: str) -> list[dict]:
    return [e for e in wave.events(run)["events"] if e.get("kind") == kind]


def _still_runs(proc) -> bool:
    # Past the SIGTERM and the SIGKILL of a stop that did signal.
    time.sleep(0.3)
    return proc.poll() is None


def test_a_record_with_no_identity_is_not_signalled(waves, bystander):
    """RED BEFORE: the record names a live pid and nothing that tells whose it
    is. The plain pid check said "alive", and the stop ended the bystander."""
    _record("r1", "a", bystander.pid)
    out = wave.stop("r1")
    assert _still_runs(bystander), "a process nobody verified was signalled"
    # The person's stop is still recorded -- the decision stands -- and the
    # run's events say why no signal went out.
    assert out["stopped"] == ["a"], out
    assert wave.stopped_by_a_person("r1", "a")
    said = _events("r1", "not_signalled")
    assert [e["pid"] for e in said] == [bystander.pid], said
    assert "neither" in said[0]["why"], said
    mark = wave.load_state("r1")["agents"]["a"]["stopped"]
    assert mark["pids"] == [] and mark["was_running"] is False, mark


def test_a_process_older_than_its_record_is_not_signalled(waves, bystander):
    """RED BEFORE: the record says its member was launched an hour from now;
    the process holding the pid was already running. ``began_by`` accepts any
    process that began no later than the record, so the stop signalled it."""
    _record("r1", "a", bystander.pid, started=time.time() + 3600)
    wave.stop("r1")
    assert _still_runs(bystander), "a process older than the record was signalled"
    said = _events("r1", "not_signalled")
    assert said and "before the record's launch" in said[0]["why"], said


def test_a_process_with_another_fingerprint_is_not_signalled(waves, bystander):
    """Control, green before and after: a written fingerprint that is not this
    process's already kept the stop away (``member_alive``)."""
    _record("r1", "a", bystander.pid, started=time.time(), proc_start="1")
    wave.stop("r1")
    assert _still_runs(bystander)


def test_a_process_whose_start_cannot_be_read_is_not_signalled(
        waves, bystander, monkeypatch):
    """RED BEFORE: a launch time is written but the process's own start
    cannot be read (no /proc entry to compare with). The look answers yes
    there; the signal must not."""
    monkeypatch.setattr(proc_identity, "start_epoch", lambda pid: None)
    _record("r1", "a", bystander.pid, started=time.time())
    wave.stop("r1")
    assert _still_runs(bystander), "an unreadable start was taken for the member"
    said = _events("r1", "not_signalled")
    assert said and "cannot be read" in said[0]["why"], said


@pytest.mark.parametrize("identity", ["fingerprint", "launch time"])
def test_the_member_itself_is_still_stopped(waves, bystander, identity):
    """What must not change: the record a launch writes -- the pid with its
    fingerprint, or (a record from before the fingerprint) with the moment of
    its launch -- names the process, and the stop ends it."""
    if identity == "fingerprint":
        fields = {"started": time.time(),
                  "proc_start": proc_identity.process_start(bystander.pid)}
        assert fields["proc_start"], "this host gives no start fingerprint"
    else:
        if proc_identity.start_epoch(bystander.pid) is None:
            pytest.skip("no readable process start time on this host "
                        "(needs /proc): a launch time cannot be compared")
        fields = {"started": time.time()}
    _record("r1", "a", bystander.pid, **fields)
    out = wave.stop("r1")
    assert out["stopped"] == ["a"], out
    bystander.wait(timeout=10)
    assert bystander.returncode == -signal.SIGTERM, bystander.returncode
    assert _events("r1", "not_signalled") == []
    mark = wave.load_state("r1")["agents"]["a"]["stopped"]
    assert mark["pids"] == [bystander.pid] and mark["was_running"] is True, mark


def test_the_reason_is_empty_only_for_a_shown_identity():
    """The decision itself, on this process: every doubt is a reason."""
    me = os.getpid()
    mine = proc_identity.process_start(me)
    assert proc_identity.not_the_process(me, mine) == ""
    assert proc_identity.not_the_process(me, mine + "0") != ""
    assert proc_identity.not_the_process(me) != ""
    assert proc_identity.not_the_process(0, mine) != ""
    assert proc_identity.not_the_process(None, mine) != ""
    assert proc_identity.not_the_process(me, "", True) != ""     # a bool is no time
    assert json.dumps(proc_identity.not_the_process(me))         # plain text

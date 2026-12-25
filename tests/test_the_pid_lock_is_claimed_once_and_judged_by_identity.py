"""The daemon pid lock is claimed in ONE atomic step and judged by IDENTITY.

Two defects lived in ``job_monitor.acquire_pid_lock`` (and in the
byte-identical copy ``bug_watcher`` carried):

* it read the pid file, decided, and then wrote — two simultaneous starts
  both read "no holder", both wrote, both believed they owned the lock;
* the file recorded a bare pid judged with ``kill(pid, 0)`` — after a
  reboot (or whenever the system hands a number out again) a live
  stranger's pid read as "daemon running": the daemon refused to start
  forever, and ``monitor_status`` reported a dead daemon as running.

The fix claims the file with the session lock's temp+``os.link`` primitive
and records ``{pid, proc_start, host}``, judged by ``proc_identity.alive``.

Red-on-main reasons, per test:
* ``test_a_live_unrelated_pid_does_not_hold_the_lock`` — main returns False
  (bare pid, ``kill(pid,0)`` says alive); the identity guard says the
  holder's launch line names no DELFIN daemon, so the lock is broken.
* ``test_a_recycled_pid_after_reboot_does_not_block_the_daemon`` — main
  returns False for the same reason; the guard sees the holder began AFTER
  the file was written, which a daemon that wrote it cannot have done.
* ``test_the_lock_records_which_life_of_the_pid_it_names`` — main writes a
  bare pid, so the JSON record never parses.
* ``test_a_lock_from_another_login_node_is_held_not_broken`` — main judges
  the foreign pid with a local ``kill`` and breaks the lock; the host field
  makes "cannot ask from here" never mean "dead".
* ``test_only_one_of_two_simultaneous_starters_claims_the_lock`` — main's
  read-decide-write window lets several forked starters all return True.
* ``test_monitor_status_does_not_report_a_stranger_as_the_daemon`` — main's
  bare ``kill`` check says running=True for a live unrelated pid.

Controls that pass on BOTH (never-worse guards): a dead bare pid is
reclaimed, a live holder is honoured, release is only the holder's, and
``bug_watcher`` shares the owner's lock (delegation, like
``scheduler_daemon`` already does).
"""
from __future__ import annotations

import argparse
import json
import multiprocessing
import os
import socket
import sys
import time

import pytest

from delfin.agent import job_monitor as jm
from delfin.agent import pid_lock as PL


def _dead_pid() -> int:
    """A pid that is certainly not running: fork a child and reap it."""
    pid = os.fork()
    if pid == 0:                       # pragma: no cover - child
        os._exit(0)
    os.waitpid(pid, 0)
    return pid


# ---------------------------------------------------------------------------
# RED ON MAIN: pid reuse must not hold the lock
# ---------------------------------------------------------------------------

def test_a_live_unrelated_pid_does_not_hold_the_lock(tmp_path):
    """A bare-pid file naming a live process that is NOT a DELFIN daemon is
    a lock the system left behind, not a running daemon.

    RED ON MAIN: main sees a live pid and returns False.
    """
    pp = tmp_path / "job_monitor.pid"
    pp.write_text(str(os.getppid()))   # live, unrelated (the test runner)
    assert jm.acquire_pid_lock(pp) is True
    jm.release_pid_lock(pp)


def test_a_recycled_pid_after_reboot_does_not_block_the_daemon(tmp_path):
    """The reboot case the brief names: the file predates the current life
    of the pid it holds, so its number came round again.

    RED ON MAIN: main sees a live pid and returns False — forever.
    """
    pp = tmp_path / "job_monitor.pid"
    pp.write_text(str(os.getppid()))
    yesterday = time.time() - 86400.0
    os.utime(pp, (yesterday, yesterday))   # the file predates this process
    assert jm.acquire_pid_lock(pp) is True
    jm.release_pid_lock(pp)


def test_monitor_status_does_not_report_a_stranger_as_the_daemon(tmp_path):
    """op03-8: monitor_status must read the same identity, so a bare pid of
    a live, unrelated process reads as NOT running.

    RED ON MAIN: monitor_status returns running=True for it.
    """
    pp = tmp_path / "job_monitor.pid"
    pp.write_text(str(os.getppid()))
    st = jm.monitor_status(pp)
    assert st["running"] is False
    assert st["pid"] == 0


def test_the_lock_records_which_life_of_the_pid_it_names(tmp_path):
    """The file an owner writes must carry the identity the guards judge:
    pid, this life's start fingerprint, this host.

    RED ON MAIN: the file is a bare integer; json.loads raises.
    """
    from delfin.agent import proc_identity
    pp = tmp_path / "job_monitor.pid"
    assert jm.acquire_pid_lock(pp) is True
    try:
        rec = json.loads(pp.read_text(encoding="utf-8"))
        assert rec["pid"] == os.getpid()
        assert rec["proc_start"] == proc_identity.process_start(os.getpid())
        assert rec["host"] == socket.gethostname().strip()
    finally:
        jm.release_pid_lock(pp)
    assert not pp.exists()


def _identity_in_file(pp) -> tuple[str, str]:
    """The ``(proc_start, host)`` the lock file records; empty when the
    file is not an identity record — which is exactly what main writes
    (a bare pid), so the same assertion is red there and green here."""
    text = pp.read_text(encoding="utf-8").strip()
    rec = json.loads(text) if text.startswith("{") else {}
    return (str(rec.get("proc_start") or ""), str(rec.get("host") or ""))


def _spawn_argv(extra: list[str]) -> int:
    """A live child whose command line ends with ``extra`` tokens."""
    pid = os.fork()
    if pid == 0:                       # pragma: no cover - child
        try:
            os.execv(sys.executable,
                     [sys.executable, "-c",
                      "import time\ntime.sleep(60)\n"] + list(extra))
        finally:
            os._exit(127)
    return pid


def _reap(pid: int) -> None:
    """Stop and reap a child THIS test started."""
    for _ in range(50):
        try:
            os.kill(pid, 15)
        except OSError:
            break
        time.sleep(0.1)
        if not os.path.exists(f"/proc/{pid}"):
            break
    try:
        os.waitpid(pid, 0)
    except ChildProcessError:          # pragma: no cover
        pass


def test_a_record_whose_start_ticks_no_longer_match_is_stale(tmp_path):
    """A FULL identity record naming a live pid whose recorded start does
    not match that pid's current life: the number came round again since
    the daemon wrote the record (a reboot after an upgrade). The recorded
    start is the only fact that can see this — kill(pid,0) says alive.

    Kills the mutant that hands proc_identity.alive an empty start.
    RED ON MAIN additionally: the record that replaces a broken one must
    itself carry the identity fields — main writes a bare pid, so
    proc_start/host come back empty.
    """
    pp = tmp_path / "bug_watcher.pid"
    pp.write_text(json.dumps({"pid": os.getppid(), "proc_start": "1",
                              "host": socket.gethostname().strip(),
                              "ts": time.time()}), encoding="utf-8")
    assert jm.acquire_pid_lock(pp) is True
    start, host = _identity_in_file(pp)
    assert start and host          # the replacement names WHICH life it holds
    jm.release_pid_lock(pp)


def test_a_lock_from_another_login_node_is_held_not_broken(tmp_path):
    """A pid written on another host means nothing here — 'cannot ask' is
    never 'dead'. The lock stays held; status says running on its pid.

    RED ON MAIN: there is no host field, main asks kill() locally, the
    foreign pid looks dead, and the lock is broken (two daemons, one
    shared file). Also: job_monitor.pid_lock_running does not exist yet.
    """
    pp = tmp_path / "job_monitor.pid"
    pp.write_text(json.dumps({"pid": _dead_pid(), "proc_start": "",
                              "host": "some-other-login-node",
                              "ts": time.time()}))
    assert jm.acquire_pid_lock(pp) is False
    running, pid = PL.pid_lock_running(pp)
    assert running is True
    assert pid > 0


def test_a_recycled_process_that_looks_like_a_daemon_is_still_broken(tmp_path):
    """The reboot case at its hardest: the stranger that took the number
    runs a command line that NAMES a daemon module (a recycled
    job_monitor, or any process whose argv mentions one). The launch-line
    rule alone would read it as the daemon; the second fact settles it —
    the holder began AFTER the file it supposedly wrote, which the writer
    cannot have done.

    RED ON MAIN: a bare kill(pid,0) on a live pid returns False forever.
    """
    pid = os.fork()
    if pid == 0:                       # pragma: no cover - child
        try:
            # A daemon-SHAPED launch line: argv names the module (arrives
            # as sys.argv); the extra arg is not executed. Sleep until the
            # parent says stop.
            os.execv(sys.executable,
                     [sys.executable, "-c",
                      "import time\ntime.sleep(60)\n",
                      "delfin.agent.job_monitor"])
        finally:
            os._exit(127)
    try:
        # Wait until the child really runs (its start time must postdate
        # the file we write next).
        time.sleep(0.3)
        pp = tmp_path / "job_monitor.pid"
        pp.write_text(str(pid))
        yesterday = time.time() - 86400.0
        os.utime(pp, (yesterday, yesterday))
        assert jm.acquire_pid_lock(pp) is True
        jm.release_pid_lock(pp)
        # Second fact, the other direction: while a daemon-shaped child
        # runs, a FRESH file naming it must be honoured — the name in its
        # launch line is what tells it from a stranger. All three daemon
        # spellings are probed: a table with one spelling dropped breaks
        # that daemon's fresh lock.
        for spell, fname in (("delfin.agent.job_monitor", "a.pid"),
                             ("delfin.agent.bug_watcher", "b.pid"),
                             ("delfin.agent.scheduler_daemon", "c.pid")):
            pid2 = _spawn_argv([spell])
            try:
                time.sleep(0.3)
                pp2 = tmp_path / fname
                pp2.write_text(str(pid2))
                try:
                    assert jm.acquire_pid_lock(pp2) is False, spell
                    running, held = PL.pid_lock_running(pp2)
                    assert running is True and held == pid2, spell
                finally:
                    if pp2.exists():
                        pp2.unlink()
            finally:
                _reap(pid2)
        # The in-process launch form has no module token — ``delfin-agent
        # bug watch`` carries only the watch-word and the delfin binary.
        # The watch rule is the only fact that can honour this holder.
        pid3 = _spawn_argv(["watch", "delfin-agent"])
        try:
            time.sleep(0.3)
            pp3 = tmp_path / "watch.pid"
            pp3.write_text(str(pid3))
            try:
                assert jm.acquire_pid_lock(pp3) is False
            finally:
                if pp3.exists():
                    pp3.unlink()
        finally:
            _reap(pid3)
    finally:
        for _ in range(50):
            try:
                os.kill(pid, 15)       # SIGTERM the test's own child
            except OSError:
                break
            time.sleep(0.1)
            if not os.path.exists(f"/proc/{pid}"):
                break
        try:
            os.waitpid(pid, 0)
        except ChildProcessError:      # pragma: no cover
            pass


# ---------------------------------------------------------------------------
# RED ON MAIN: the claim is atomic
# ---------------------------------------------------------------------------

def _race_worker(path, barrier, results, answered):
    try:
        barrier.wait(timeout=60)
    except RuntimeError:               # barrier broken by a sibling timeout
        results.put(False)
        return
    results.put(jm.acquire_pid_lock(path))
    # Every racer stays alive until all of them have answered. A winner
    # that exited at once would leave a lock whose holder is gone; a racer
    # still on its way (a loaded host delays a forked child by seconds)
    # would then rightly judge it stale, break it and claim too.
    try:
        answered.wait(timeout=60)
    except RuntimeError:               # pragma: no cover - sibling timeout
        pass


def test_only_one_of_two_simultaneous_starters_claims_the_lock(tmp_path):
    """N processes released by one barrier race for an empty path: EXACTLY
    one may own the lock.

    RED ON MAIN: the read-decide-write window lets every starter read "no
    holder" and all return True.
    """
    pp = tmp_path / "job_monitor.pid"
    n = 8
    ctx = multiprocessing.get_context("fork")
    barrier = ctx.Barrier(n)
    answered = ctx.Barrier(n)
    results = ctx.Queue()
    procs = [ctx.Process(target=_race_worker,
                         args=(pp, barrier, results, answered))
             for _ in range(n)]
    for p in procs:
        p.start()
    try:
        got = [results.get(timeout=90) for _ in range(n)]
        for p in procs:
            p.join(timeout=30)
    finally:
        for p in procs:
            if p.is_alive():           # pragma: no cover - defensive
                p.terminate()
    assert got.count(True) == 1, f"lock handed to {got.count(True)} starters: {got}"
    # The winner's claim was never visible half-written: the kept file is a
    # complete record of one of the racing processes.
    rec = json.loads(pp.read_text(encoding="utf-8"))
    assert rec["pid"] > 0 and rec["proc_start"] != ""
    jm.release_pid_lock(pp)


def test_a_breaker_never_removes_the_lock_a_racer_claimed_after_its_judgement(
        tmp_path, monkeypatch):
    """Two starters find the same stale record. The first breaks it and
    claims the file; the second, which judged the OLD record a moment
    earlier, must not remove the first one's fresh lock when it gets to
    its own break -- removing by path after the judgement would, and both
    would then own the lock.

    The interleaving is made deterministic: while this starter judges the
    stale record (its liveness question), the racer's claim lands in the
    file -- a complete identity record of a live process that is not this
    one.

    RED ON MAIN: main overwrites whatever is there and returns True. RED
    on a judge-then-unlink break: the racer's record is unlinked and this
    starter claims too.
    """
    pp = tmp_path / "job_monitor.pid"
    pp.write_text(json.dumps({"pid": _dead_pid(), "proc_start": "x",
                              "host": socket.gethostname(),
                              "ts": time.time()}), encoding="utf-8")
    racer = {"pid": os.getppid(),
             "proc_start": PL._proc_identity.process_start(os.getppid()),
             "host": socket.gethostname(), "ts": time.time()}
    assert racer["proc_start"], "the racer's start must be readable here"
    real_alive = PL._proc_identity.alive
    landed = []

    def alive_while_the_racer_claims(pid, *args, **kwargs):
        verdict = real_alive(pid, *args, **kwargs)
        if not landed:
            landed.append(True)
            tmp = pp.with_name(pp.name + ".racer")
            tmp.write_text(json.dumps(racer), encoding="utf-8")
            os.replace(tmp, pp)           # the racer's own claim, complete
        return verdict

    monkeypatch.setattr(PL._proc_identity, "alive",
                        alive_while_the_racer_claims)
    got = jm.acquire_pid_lock(pp)
    monkeypatch.setattr(PL._proc_identity, "alive", real_alive)
    assert got is False, "two starters own the lock"
    assert json.loads(pp.read_text(encoding="utf-8")) == racer, (
        "the racer's lock was removed or replaced")
    assert not list(tmp_path.glob("*.broken-*")), "the aside copy was left"


# ---------------------------------------------------------------------------
# CONTROLS — pass on main AND on the branch (never-worse guards)
# ---------------------------------------------------------------------------

def test_a_dead_bare_pid_is_still_reclaimed(tmp_path):
    """The pre-identity reclaim keeps working WITHOUT faking liveness —
    and what it lands is an IDENTITY record, not the bare pid main writes
    (that bare pid is what makes the NEXT recycle invisible again).

    RED ON MAIN: main reclaims too, but the file it writes carries no
    proc_start/host — the assertion names that difference."""
    pp = tmp_path / "monitor.pid"
    pp.write_text(str(_dead_pid()))
    assert jm.acquire_pid_lock(pp) is True
    start, host = _identity_in_file(pp)
    assert start and host
    jm.release_pid_lock(pp)
    assert not pp.exists()


def test_a_live_holder_is_honoured_and_release_is_ours_only(tmp_path):
    """Own live record blocks a second acquire; release drops only our own
    lock, never another holder's record. Our own held record must be
    readable as an identity record (non-empty start + host).

    RED ON MAIN: main's own record is a bare pid — no start, no host."""
    pp = tmp_path / "monitor.pid"
    assert jm.acquire_pid_lock(pp) is True
    assert jm.acquire_pid_lock(pp) is False       # same process: already held
    start, host = _identity_in_file(pp)
    assert start and host
    st = jm.monitor_status(pp)
    assert st["running"] is True and st["pid"] == os.getpid()
    # somebody else's record is not ours to unlink
    other = tmp_path / "other.pid"
    other.write_text(json.dumps({"pid": _dead_pid(), "proc_start": "",
                                 "host": "other-host", "ts": time.time()}))
    jm.release_pid_lock(other)
    assert other.exists()
    jm.release_pid_lock(pp)
    assert not pp.exists()


def test_release_drops_only_the_record_of_this_life(tmp_path):
    """``release_pid_lock`` drops OUR record only when the recorded life is
    still ours: a record naming our pid with ANOTHER life's start ticks
    (the system handed the pid to a different process since the record was
    written) is not ours to drop — unlinking it would let a second daemon
    start on a number it only inherited.

    RED ON MAIN: main's release compares bare pid strings, so a record
    whose life no longer matches is unlinked by whoever now holds the
    number — the same reuse hole the lock record exists to close.

    MUTANT KILL: dropping the ``start != process_start`` compare in
    ``release_pid_lock`` makes this test unlink the stranger's record and
    fail.
    """
    pp = tmp_path / "monitor.pid"
    # OUR pid, but recorded against ANOTHER life: the start ticks name a
    # different process than the one calling release now.
    pp.write_text(json.dumps({"pid": os.getpid(),
                              "proc_start": "1111-1",
                              "host": "other-host",
                              "ts": time.time()}), encoding="utf-8")
    jm.release_pid_lock(pp)
    assert pp.exists(), ("a record of another life was unlinked — the "
                         "start-ticks compare is not being honoured")


def test_bug_watcher_lock_is_the_owners_lock(tmp_path):
    """Delegation, not a copy: whoever takes the path through EITHER module
    blocks the other (same guard, same file — as scheduler_daemon already
    does). Green on both arms: it pins the moved call's behaviour."""
    from delfin.agent import bug_watcher as bw
    pp = tmp_path / "bug_watcher.pid"
    assert jm.acquire_pid_lock(pp) is True
    try:
        assert bw.acquire_pid_lock(pp) is False
    finally:
        jm.release_pid_lock(pp)
    assert bw.acquire_pid_lock(pp) is True
    start, host = _identity_in_file(pp)
    assert start and host          # RED ON MAIN: main's own copy writes a
                                   # bare pid — a delegated owner must no
                                   # longer ever land one
    bw.release_pid_lock(pp)
    assert not pp.exists()


def test_scheduler_stop_reads_the_json_lock(capsys, monkeypatch, tmp_path):
    """The product entry point (``delfin-agent scheduler stop``) finds the
    daemon whose record is an identity JSON now: it must report the
    SIGTERM, not "No scheduler daemon running" — the failure mode a bare
    ``int()`` read of the new record silently causes. Uses a fake kill so
    no signal is really sent; the pid read is real.

    RED ON MAIN: main reads the lock with ``int()``; the identity record
    does not parse, the running daemon is reported absent, and the stop is
    a silent no-op (rc 0, no SIGTERM)."""
    import signal
    from delfin.agent import cli
    from delfin.agent import scheduler_daemon as sd
    from delfin.agent import session_store as _ss
    pid_path = tmp_path / "scheduler_daemon.pid"
    pid_path.write_text(json.dumps({
        "pid": os.getpid(),
        "proc_start": PL._proc_identity.process_start(os.getpid()),
        "host": _ss._this_host(),
        "ts": time.time()}), encoding="utf-8")
    monkeypatch.setattr(sd, "_PID_PATH", pid_path)
    killed: list[tuple[int, int]] = []
    monkeypatch.setattr(os, "kill",
                        lambda pid, sig: killed.append((pid, sig)))
    rc = cli.cmd_scheduler(argparse.Namespace(scheduler_action="stop"))
    assert rc == 0
    # sig 0 (the liveness probe inside the judge) also passes through the
    # fake; the stop itself must SIGTERM the pid the JSON record names.
    assert (os.getpid(), signal.SIGTERM) in killed
    assert "SIGTERM sent" in capsys.readouterr().out


# ---------------------------------------------------------------------------
# The judge's two remaining branches, pinned for what they decide
# ---------------------------------------------------------------------------

def test_a_foreign_lock_past_its_age_bound_is_broken(tmp_path):
    """A lock from another login node is honoured while young (the test
    above) — but after the age bound it is evidence of an abandoned lock,
    not of a running daemon, and the daemon starts. Kills any flip of the
    age comparison that turns "old" into "held" (or "young" into "stale").

    RED ON MAIN additionally: the replacement record must be an identity
    record, not main's bare pid."""
    pp = tmp_path / "job_monitor.pid"
    pp.write_text(json.dumps({"pid": _dead_pid(), "proc_start": "",
                              "host": "some-other-login-node",
                              "ts": time.time() - 2 * PL._PID_LOCK_MAX_AGE_S}),
                  encoding="utf-8")
    assert jm.acquire_pid_lock(pp) is True
    start, host = _identity_in_file(pp)
    assert start and host
    jm.release_pid_lock(pp)


def test_acquire_fails_closed_when_every_claim_loses(tmp_path):
    """The retry loop is finite and its exit is False. If the atomic claim
    keeps losing to a racer (here forced: every claim reports the file was
    already there) and nothing demonstrably stale can be broken, the daemon
    does NOT start on a lock it never claimed — the loop cannot fall
    through to True.

    RED ON MAIN: main never consults the claim primitive at all — it
    writes its pid over whatever is there and returns True."""
    from delfin.agent import session_store as _ss
    pp = tmp_path / "job_monitor.pid"
    monkey = _ss  # the owner imports the primitive from here at call time
    old = monkey._claim_lock_file
    monkey._claim_lock_file = lambda path, payload: False
    try:
        assert jm.acquire_pid_lock(pp) is False
    finally:
        monkey._claim_lock_file = old
    assert not pp.exists()          # no lock was written by a loser


# ---------------------------------------------------------------------------
# A corrupt or crafted pid file never makes a reader raise
# ---------------------------------------------------------------------------

@pytest.mark.parametrize("content", [
    b"\xff\xfe12",                              # not UTF-8
    "\u00b2".encode(),                          # a digit int() refuses
    b'{"pid": 1e400}',                          # inf
    b'{"pid": 99999999999999999999999}',        # beyond any pid
    b'{"pid": 4194305}',                        # just past pid_max (2**22)
    b'{"pid": -5}',
    b"",
], ids=["non-utf8", "superscript", "inf", "huge", "past-pid-max",
        "negative", "empty"])
def test_a_corrupt_pid_file_reads_as_stale_everywhere(tmp_path, content):
    """Every reader degrades as main did: the daemon starts on the lock,
    status says not running, release and the recorded pid do not raise.
    Red on the previous head: UnicodeDecodeError, ValueError and
    OverflowError escaped acquire, status and release."""
    from delfin.agent import scheduler_daemon as sd
    pp = tmp_path / "job_monitor.pid"
    pp.write_bytes(content)
    assert jm.monitor_status(pp)["running"] is False
    assert sd.daemon_status(pp, cron_path=tmp_path / "cron.json")["running"] is False
    assert PL.pid_lock_pid(pp) == 0
    jm.release_pid_lock(pp)                    # not ours: left alone
    assert pp.read_bytes() == content
    assert jm.acquire_pid_lock(pp) is True
    assert json.loads(pp.read_text(encoding="utf-8"))["pid"] == os.getpid()
    jm.release_pid_lock(pp)


def test_a_breaker_that_judged_an_old_record_leaves_the_new_owner_alone(
        tmp_path, monkeypatch):
    """B judged a stale record; A broke it and claimed first. When B then
    breaks, A's record must stay at its path, and a third starter C must
    find the lock held -- not an empty path left by B's rename.

    Red on the previous head: B renamed A's record aside, C claimed in
    the gap, the put-back failed and A's record was deleted."""
    from delfin.agent import lock_break
    from delfin.agent import session_store as _ss
    pp = tmp_path / "d.pid"
    pp.write_text(json.dumps({"pid": _dead_pid(), "proc_start": "1",
                              "host": socket.gethostname(),
                              "ts": time.time()}), encoding="utf-8")
    judged_by_b = pp.read_text(encoding="utf-8")
    assert jm.acquire_pid_lock(pp) is True      # A
    a_record = pp.read_text(encoding="utf-8")
    real_link = os.link
    c_won = []

    def link_with_c_in_the_gap(src, dst, *a, **k):
        if str(dst) == str(pp) and ".broken-" in str(src) and not c_won:
            c_won.append(_ss._claim_lock_file(pp, '{"pid": 1, "who": "C"}'))
        return real_link(src, dst, *a, **k)

    monkeypatch.setattr(lock_break.os, "link", link_with_c_in_the_gap)
    outcome = lock_break.break_stale_lock(pp, judged_by_b,
                                          lambda text, _path: text)
    monkeypatch.setattr(lock_break.os, "link", real_link)
    assert outcome == "reclaimed", outcome
    assert c_won in ([], [False]), "C claimed the path B emptied"
    assert pp.read_text(encoding="utf-8") == a_record, "A's lock was lost"
    jm.release_pid_lock(pp)


def test_breakers_take_turns_so_a_checked_record_cannot_change_under_one(
        tmp_path, monkeypatch):
    """B has checked the stale record and is about to move it. A, a second
    starter, arrives in exactly that moment. Without turns A breaks and
    claims first, B then moves A's fresh record aside, a third starter C
    claims the emptied path, and A and C both own the lock. With turns A
    waits for B's turn and finds the lock B is breaking still there.

    Red on the head before the turns: A and C both owned the lock.
    """
    from delfin.agent import lock_break
    from delfin.agent import session_store as _ss
    monkeypatch.setattr(lock_break, "_SIDECAR_WAIT_S", 0.3, raising=False)
    pp = tmp_path / "d.pid"
    stale = json.dumps({"pid": _dead_pid(), "proc_start": "1",
                        "host": socket.gethostname(), "ts": time.time()})
    pp.write_text(stale, encoding="utf-8")
    owners = []

    def token(text, path):
        if path == pp and not owners:
            owners.append(("A", jm.acquire_pid_lock(pp)))   # A arrives now
        return text

    real_link = os.link

    def link_with_c_in_the_gap(src, dst, *a, **k):
        if str(dst) == str(pp) and ".broken-" in str(src):
            owners.append(("C", _ss._claim_lock_file(pp, '{"pid": 1}')))
        return real_link(src, dst, *a, **k)

    monkeypatch.setattr(lock_break.os, "link", link_with_c_in_the_gap)
    lock_break.break_stale_lock(pp, stale, token)
    monkeypatch.setattr(lock_break.os, "link", real_link)
    winners = [who for who, won in owners if won]
    assert len(winners) <= 1, f"two owners of one lock: {owners}"
    assert not list(tmp_path.glob("*.breaking")), "the turn was not released"


def test_a_turn_left_by_a_dead_breaker_is_taken_over(tmp_path):
    from delfin.agent import lock_break
    lock = tmp_path / "x.lock"
    lock.write_text("old", encoding="utf-8")
    side = tmp_path / "x.lock.breaking"
    side.write_text("")
    then = time.time() - 2 * lock_break._SIDECAR_STALE_S
    os.utime(side, (then, then))
    assert lock_break.break_stale_lock(lock, "old",
                                       lambda text, _p: text) == "broken"
    assert not lock.exists() and not side.exists()

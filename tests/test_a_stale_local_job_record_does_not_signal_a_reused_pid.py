"""A stored pid is a number the system hands out again.

``LocalJobBackend`` keeps RUNNING jobs in ``jobs.json`` across dashboard
restarts. On origin/main (3d5d8a2c6) two paths trusted the stored number
alone:

* ``_update_job_status`` (:194-207) — after ``waitpid`` answered
  ``ChildProcessError`` (the dashboard is not the job's parent any more),
  a plain ``os.kill(pid, 0)`` success said "still RUNNING". A reboot that
  handed the number to an unrelated process keeps that job RUNNING for
  ever;
* ``cancel_job`` (:585-611) — ``os.killpg(stored pgid, SIGTERM)`` or
  ``os.kill(pid, SIGTERM)`` straight from the record, with no check that
  the number still names the job. After a restart this SIGTERMs an
  unrelated process group of the same user.

The fix records ``proc_identity.process_start`` beside pid/pgid at launch,
asks ``proc_identity.not_the_process`` (the signal-grade check the owner's
own docstring assigns to acts that cannot be taken back) before status or
cancel believes the record, and sends a genuinely-owned group SIGTERM, as
main did; the job's local_runner forwards it and escalates on its own. The
precedent for exactly this guard already runs in ``swarm/wave.py`` (:2007,
member stop).

Every test spawns REAL processes and signals nothing it did not vouch for.
The restart is simulated where the component asks its own parentage
(``os.waitpid`` raising ``ChildProcessError`` is exactly the state a
restarted dashboard is in); cancel never asks parentage, so the cancel
tests are end-to-end.

Red-on-main map (each test names its reason in its docstring):
* cancel-of-stranger tests: main's blind killpg kills the stranger;
* the status test: main keeps every stale record RUNNING on the probe,
  and its positive half (our own vouched process stays RUNNING) is the
  mutation hook for the vouch branch;
* the fingerprint test: main records no ``proc_start`` at all;
* the vouched-cancel test: its record needs the launch hook's
  fingerprint, and its no-pgid form pins the ``elif pid`` signal;
* the two holder tests: main ends nothing in the job directory and
  answers 'already finished, marked cancelled';
* the ladder test: main sends one bare SIGTERM and stops;
* the bookkeeping test: its stale witness record takes main's blind
  ``killpg``.
"""

from __future__ import annotations

import os
import signal
import subprocess
import sys
import time
from datetime import datetime, timedelta
from pathlib import Path

import pytest

from delfin.agent import proc_identity
from delfin.dashboard.backend_local import LocalJobBackend


@pytest.fixture
def backend(monkeypatch, tmp_path):
    # The queue worker thread would rewrite the job file every 30 s and
    # race the test's monkeypatched loaders; the dashboard path under test
    # is the direct call, so the thread stays unstarted (as every other
    # suite in test_backend_local.py does).
    import delfin.dashboard.backend_local as bl
    monkeypatch.setattr(bl.threading.Thread, "start", lambda self: None)
    b = LocalJobBackend(jobs_file=tmp_path / "jobs.json")
    b._root = tmp_path
    return b


def _spawn_sleep(tmp_path, cwd=None):
    """A REAL unrelated process leading its own group, like whatever a
    reboot may hand the job's old number to. Returns (proc, pgid)."""
    proc = subprocess.Popen(
        ["sleep", "60"],
        cwd=str(cwd if cwd is not None else tmp_path),
        start_new_session=True,
        stdout=subprocess.DEVNULL,
        stderr=subprocess.DEVNULL,
    )
    return proc, os.getpgid(proc.pid)


def _reap(proc):
    try:
        proc.send_signal(signal.SIGKILL)
    except ProcessLookupError:
        pass
    try:
        proc.wait(timeout=5)
    except Exception:
        pass


def _alive(proc):
    return proc.poll() is None


def _one_hour_ago():
    return (datetime.now() - timedelta(hours=1)).isoformat()


def _kill_and_wait(proc):
    """Kill our own child and reap it: the number goes fully away, which
    is what a stale record looks like when the wrapper is gone."""
    try:
        proc.send_signal(signal.SIGKILL)
    except ProcessLookupError:
        pass
    try:
        os.waitpid(proc.pid, 0)
    except ChildProcessError:
        pass


# ---------------------------------------------------------------------------
# The real bug: cancel must not signal a number the record can no longer vouch
# ---------------------------------------------------------------------------

def test_cancel_of_a_reused_pid_never_signals_the_stranger(backend, monkeypatch, tmp_path):
    """jobs.json says a job is RUNNING under pid/pgid X; the dashboard was
    restarted and X now belongs to an unrelated process (here a fresh
    sleep that began an hour AFTER the record's launch). cancel_job must
    not signal it and must say the record was ended without a signal.

    Red on origin/main: ``killpg(stored pgid, SIGTERM)`` went out blind —
    the stranger died and the answer was 'Job 7001 cancelled'.
    """
    stranger, stranger_pgid = _spawn_sleep(tmp_path)
    try:
        job_dir = tmp_path / "calc_job"
        job_dir.mkdir()
        job = {
            "job_id": 7001, "name": "stale", "mode": "delfin",
            "status": "RUNNING",
            "pid": stranger.pid, "pgid": stranger_pgid,
            "proc_start": "1",           # fingerprint of some other life
            "start_time": _one_hour_ago(),
            "job_dir": str(job_dir),     # empty dir: no directory witness
            "pal": 1, "maxcore": 100,
        }
        data = {"jobs": [job]}
        monkeypatch.setattr(backend, "_load_jobs", lambda: data)
        monkeypatch.setattr(backend, "_save_jobs", lambda d: None)

        ok, msg = backend.cancel_job(7001)

        assert ok is True
        assert job["status"] == "CANCELLED"
        time.sleep(0.3)
        assert _alive(stranger), \
            f"cancel_job SIGTERMed a process the record cannot vouch: {msg}"
        assert "without a signal" in msg.lower(), \
            f"a doubted record was ended in the signalled voice: {msg}"
    finally:
        _reap(stranger)


def test_cancel_of_a_reused_pid_without_a_fingerprint_is_also_refused(
        backend, monkeypatch, tmp_path):
    """Records written before the fingerprint existed carry no proc_start.
    The wall-clock witness in the owner (a process that began after the
    record's launch cannot be the record's process) must refuse the
    signal for those too — the upgrade path cannot be left unprotected.

    Red on origin/main: there is no owner check at all, so this record
    took the blind group SIGTERM as always.
    """
    stranger, stranger_pgid = _spawn_sleep(tmp_path)
    try:
        job_dir = tmp_path / "calc_job"
        job_dir.mkdir()
        job = {
            "job_id": 7002, "name": "old", "mode": "delfin",
            "status": "RUNNING",
            "pid": stranger.pid, "pgid": stranger_pgid,
            "start_time": _one_hour_ago(),
            "job_dir": str(job_dir), "pal": 1, "maxcore": 100,
        }
        data = {"jobs": [job]}
        monkeypatch.setattr(backend, "_load_jobs", lambda: data)
        monkeypatch.setattr(backend, "_save_jobs", lambda d: None)

        ok, msg = backend.cancel_job(7002)

        assert ok is True
        assert job["status"] == "CANCELLED"
        time.sleep(0.3)
        assert _alive(stranger), \
            f"a fingerprint-less record was signalled: {msg}"
        assert "without a signal" in msg.lower(), \
            f"a wall-clock-doubted record was signalled anyway: {msg}"
    finally:
        _reap(stranger)


def test_status_doubts_a_reused_number_and_trusts_our_own(
        backend, monkeypatch, tmp_path):
    """_update_job_status after a restart (waitpid -> ChildProcessError)
    must ask the owner about the stored number — both directions:

    a) a stranger holds the number (fresh sleep, record an hour older):
       neither the ``kill(pid, 0)`` probe nor a process-TABLE match on
       the doubted number may keep the job RUNNING (main trusts both:
       probe at :205, table at :184-187) — FAILED;
    b) an EMPTY job_dir record: no directory may vouch for it, and an
       empty string must not match every command line — FAILED. (main's
       guard keeps this witness False, but its probe answers RUNNING
       before any witness is consulted.)
    c) our own live process, fingerprint matching: the vouched answer
       KEEPS it RUNNING (this half is the mutation hook for the vouch
       branch — without it a stale record, and with a broken vouch our
       own survivor, both fall to FAILED);
    d) the upgrade path: a fingerprint-less record whose launch moment
       encloses the process's own start is vouched by the owner's
       wall-clock witness and likewise kept RUNNING;
    e) the directory witness behind the doubt: number doubted, but a
       process of the job lives INSIDE the job directory — the witness
       that does not depend on the number keeps it RUNNING (dropping
       that witness, or gating it away for every real job_dir, drops
       this half to FAILED).

    Red on origin/main: (a) and (b) stay RUNNING on the blind probe.
    """
    stranger, stranger_pgid = _spawn_sleep(tmp_path)
    ours = subprocess.Popen(["sleep", "60"], start_new_session=True,
                            stdout=subprocess.DEVNULL,
                            stderr=subprocess.DEVNULL)
    old_record_proc = subprocess.Popen(["sleep", "60"],
                                       start_new_session=True,
                                       stdout=subprocess.DEVNULL,
                                       stderr=subprocess.DEVNULL)
    evidenced_dir = tmp_path / "evidenced_job"
    evidenced_dir.mkdir()
    witness = subprocess.Popen(["sleep", "60"], cwd=str(evidenced_dir),
                               start_new_session=True,
                               stdout=subprocess.DEVNULL,
                               stderr=subprocess.DEVNULL)
    try:
        monkeypatch.setattr(
            os, "waitpid",
            lambda *a, **k: (_ for _ in ()).throw(ChildProcessError()))
        table = [(stranger.pid, stranger_pgid, "sleep 60", str(tmp_path))]

        job_a = {
            "job_id": 7003, "status": "RUNNING",
            "pid": stranger.pid, "pgid": stranger_pgid,
            "start_time": _one_hour_ago(),
            "job_dir": str(tmp_path / "gone_job"),   # missing: no evidence
            "pal": 1, "maxcore": 100,
        }
        updated = backend._update_job_status(job_a, process_table=table)
        assert updated["status"] == "FAILED", \
            "a reused number kept the stale record RUNNING via the table"

        job_b = {
            "job_id": 7005, "status": "RUNNING",
            "pid": stranger.pid, "pgid": stranger_pgid,
            "start_time": _one_hour_ago(),
            "job_dir": "",                           # nothing can vouch
            "pal": 1, "maxcore": 100,
        }
        updated = backend._update_job_status(job_b, process_table=table)
        assert updated["status"] == "FAILED", \
            "an empty job_dir matched every process: stale record RUNNING"

        job_c = {
            "job_id": 7103, "status": "RUNNING",
            "pid": ours.pid, "pgid": os.getpgid(ours.pid),
            "proc_start": proc_identity.process_start(ours.pid),
            "start_time": datetime.now().isoformat(),
            "job_dir": str(tmp_path / "no_such_dir"),
            "pal": 1, "maxcore": 100,
        }
        updated = backend._update_job_status(job_c, process_table=[])
        assert updated["status"] == "RUNNING", \
            "the fingerprint vouch did not keep our own survivor RUNNING"

        job_d = {
            "job_id": 7004, "status": "RUNNING",
            "pid": old_record_proc.pid,
            "pgid": os.getpgid(old_record_proc.pid),
            # no proc_start: written before it existed
            "start_time": datetime.now().isoformat(),
            "job_dir": str(tmp_path / "no_such_dir_either"),
            "pal": 1, "maxcore": 100,
        }
        updated = backend._update_job_status(job_d, process_table=[])
        assert updated["status"] == "RUNNING", (
            "the wall-clock witness failed closed on a record whose own "
            "launch time vouches for the process")

        job_e = {
            "job_id": 7006, "status": "RUNNING",
            "pid": stranger.pid, "pgid": stranger_pgid,   # doubted number
            "proc_start": "1",
            "start_time": _one_hour_ago(),
            "job_dir": str(evidenced_dir),                # holder lives here
            "pal": 1, "maxcore": 100,
        }
        updated = backend._update_job_status(job_e)       # real process table
        assert updated["status"] == "RUNNING", (
            "the directory witness did not keep the job RUNNING behind a "
            "doubted number")

        assert _alive(stranger)
    finally:
        _reap(stranger)
        _reap(ours)
        _reap(old_record_proc)
        _reap(witness)


# ---------------------------------------------------------------------------
# The vouch path's own preconditions and duties.
# ---------------------------------------------------------------------------

def test_launch_records_the_process_fingerprint(backend, monkeypatch):
    """_start_job must write the owner's fingerprint beside pid/pgid —
    without it every later check has nothing to compare against.

    Red on origin/main: the key does not exist there.
    """
    monkeypatch.setattr(backend, "_build_launch_command",
                        lambda timeout_secs: ["sleep", "60"])
    job = {"job_id": 7101, "job_dir": str(backend._root),
           "name": "fp", "mode": "delfin", "time_limit": "0:05:00"}
    assert backend._start_job(job, {}) is True
    try:
        assert job.get("proc_start"), (
            "_start_job recorded no process fingerprint beside pid/pgid")
        assert job["proc_start"] == proc_identity.process_start(job["pid"])
    finally:
        from delfin.agent.contained_run import end_group
        end_group(job["pgid"])
        try:
            os.waitpid(job["pid"], 0)
        except ChildProcessError:
            pass


def test_cancel_of_a_vouched_job_still_ends_its_group(backend, monkeypatch):
    """The ordinary cancel — same dashboard, live job, matching
    fingerprint — keeps its exact result: True, 'Job N cancelled', and
    the process really ends — even when the record carries no pgid, so
    the signal must go to the recorded PID. This is what must not
    regress.

    Red on origin/main: the fingerprint the vouch reads is written by the
    fix at launch; main records none, so the first assertion already
    fails there. The no-pgid form below is the mutation hook for the
    vouch path's ``elif pid`` signal: drop or invert it and the sleep
    survives its own cancel.
    """
    monkeypatch.setattr(backend, "_build_launch_command",
                        lambda timeout_secs: ["sleep", "60"])
    job = {"job_id": 7102, "job_dir": str(backend._root),
           "name": "own", "mode": "delfin", "time_limit": "0:05:00"}
    assert backend._start_job(job, {}) is True
    assert job.get("proc_start") == proc_identity.process_start(job["pid"]), \
        "no fingerprint at launch: the vouch path has no precondition"
    job.pop("pgid", None)          # a record from before process groups
    data = {"jobs": [job]}
    monkeypatch.setattr(backend, "_load_jobs", lambda: data)
    monkeypatch.setattr(backend, "_save_jobs", lambda d: None)

    ok, msg = backend.cancel_job(7102)
    assert ok is True, msg
    assert msg == f"Job {7102} cancelled"
    assert "without a signal" not in msg.lower(), \
        f"our own live job was NOT signalled: {msg}"
    assert job["status"] == "CANCELLED"
    deadline = time.monotonic() + 5
    # proc_identity.alive, not kill(pid,0): an unreaped zombie of OURS
    # still answers kill(0), but the owner names it ended (state Z).
    while time.monotonic() < deadline and proc_identity.alive(
            job["pid"], job.get("proc_start") or ""):
        time.sleep(0.05)
    assert not proc_identity.alive(
        job["pid"], job.get("proc_start") or ""), \
        "the job process survived its own cancel (pid signal missing?)"
    try:
        os.waitpid(job["pid"], 0)
    except ChildProcessError:
        pass


# ---------------------------------------------------------------------------
# The doubt path's own duties: end what the DIRECTORY vouches for, at the
# scope the directory vouches for, and nothing else.
# ---------------------------------------------------------------------------

def _wait_gone(pid, s=8.0):
    end = time.monotonic() + s
    while time.monotonic() < end:
        try:
            os.kill(pid, 0)
        except ProcessLookupError:
            return True
        try:
            with open(f"/proc/{pid}/stat") as fh:
                if fh.read().split(")")[-1].split()[0] == "Z":
                    return True
        except OSError:
            return True
        time.sleep(0.05)
    return False


def test_a_doubted_record_still_ends_its_group_when_the_job_runs_in_it(
        backend, monkeypatch, tmp_path):
    """The wrapper (the group's leader) is gone, so no number can vouch for
    the record -- but a process of that very group still runs in the job
    directory with this job's DELFIN_JOB_ID. Witnesses a reused number does
    not bring: the group gets its SIGTERM, as main sent it.
    """
    job_dir = tmp_path / "calc_job"
    job_dir.mkdir()
    child_pid_file = tmp_path / "child.pid"
    wrapper = subprocess.Popen(
        ["bash", "-c", f"(exec sleep 60) & echo $! > '{child_pid_file}'; "
                       "while :; do sleep 0.5; done"],
        cwd=str(job_dir), start_new_session=True,
        env=dict(os.environ, DELFIN_JOB_ID="7104"),
        stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
    deadline = time.monotonic() + 5
    while not child_pid_file.exists() and time.monotonic() < deadline:
        time.sleep(0.05)
    child = int(child_pid_file.read_text().strip())
    wrapper_pid, wrapper_pgid = wrapper.pid, os.getpgid(wrapper.pid)
    os.kill(wrapper_pid, signal.SIGKILL)  # the leader alone dies
    wrapper.wait(timeout=10)
    try:
        job = {
            "job_id": 7104, "status": "RUNNING",
            "pid": wrapper_pid, "pgid": wrapper_pgid,
            "proc_start": "1",            # the leader is gone: no match
            "start_time": _one_hour_ago(),
            "job_dir": str(job_dir), "pal": 1, "maxcore": 100,
        }
        data = {"jobs": [job]}
        monkeypatch.setattr(backend, "_load_jobs", lambda: data)
        monkeypatch.setattr(backend, "_save_jobs", lambda d: None)

        ok, msg = backend.cancel_job(7104)
        assert ok is True and msg == "Job 7104 cancelled", msg
        assert job["status"] == "CANCELLED"
        assert _wait_gone(child), "the job's process survived its cancel"
    finally:
        try:
            os.killpg(wrapper_pgid, signal.SIGKILL)
        except (ProcessLookupError, PermissionError):
            pass


def test_a_doubted_record_never_signals_a_process_that_only_sits_in_its_folder(
        backend, monkeypatch, tmp_path):
    """A process whose only link to the job is the job directory -- a
    person's shell or editor in the calc folder -- is not the job's to
    end, and neither is the stranger that now holds the recorded number.
    With the record doubted and no process of the recorded group in the
    folder, the cancel signals nobody.
    """
    job_dir = tmp_path / "calc_job"
    job_dir.mkdir()
    bystander = subprocess.Popen(["sleep", "60"], cwd=str(job_dir),
                                 start_new_session=True,
                                 stdout=subprocess.DEVNULL,
                                 stderr=subprocess.DEVNULL)
    stranger = subprocess.Popen(["sleep", "60"], cwd="/",
                                start_new_session=True,
                                stdout=subprocess.DEVNULL,
                                stderr=subprocess.DEVNULL)
    try:
        job = {
            "job_id": 7107, "status": "RUNNING",
            "pid": stranger.pid, "pgid": os.getpgid(stranger.pid),
            "proc_start": "1",            # not the stranger's life
            "start_time": _one_hour_ago(),
            "job_dir": str(job_dir), "pal": 1, "maxcore": 100,
        }
        data = {"jobs": [job]}
        monkeypatch.setattr(backend, "_load_jobs", lambda: data)
        monkeypatch.setattr(backend, "_save_jobs", lambda d: None)

        ok, msg = backend.cancel_job(7107)
        assert ok is True and job["status"] == "CANCELLED", msg
        time.sleep(0.5)
        assert _alive(bystander), "a process in the job folder was signalled"
        assert _alive(stranger), "the stranger holding the number was signalled"
    finally:
        _reap(bystander)
        _reap(stranger)


# ---------------------------------------------------------------------------
# The vouched path must use the END owner, not one bare SIGTERM:
# contained_run.end_group's ladder is what a job that ignores TERM runs into.
# ---------------------------------------------------------------------------

_RUNNER = """
import signal, sys
from delfin.dashboard import local_runner as lr
signal.signal(signal.SIGTERM, lr._handle_termination)
child = ("import signal, time, os, sys; "
         "signal.signal(signal.SIGTERM, signal.SIG_IGN); "
         "open(sys.argv[1], 'w').write(str(os.getpid())); time.sleep(120)")
lr._run_command([sys.executable, "-c", child, sys.argv[1]])
"""


def test_cancel_leaves_the_escalation_to_the_job_runner(backend, monkeypatch,
                                                        tmp_path):
    """The job wrapper is ``local_runner``; it starts the real calculation
    in a session of its own and, on SIGTERM, forwards it there and
    escalates to SIGKILL after its own grace (10 s). Cancel must send the
    wrapper's group SIGTERM and nothing harsher: a SIGKILL two seconds
    later ended the runner mid-handler and left a calculation that ignores
    TERM running while the job read CANCELLED. Cancel also returns at
    once, without waiting under the backend's lock.
    """
    job_dir = tmp_path / "job"
    job_dir.mkdir()
    child_file = tmp_path / "child.pid"
    from conftest import child_env
    env = child_env(tmp_path)              # a private HOME for the runner
    env["DELFIN_JOB_ID"] = "7110"
    env["PYTHONPATH"] = os.pathsep.join(
        [str(Path(__file__).resolve().parents[1])]
        + [p for p in env.get("PYTHONPATH", "").split(os.pathsep) if p])
    wrapper = subprocess.Popen([sys.executable, "-c", _RUNNER, str(child_file)],
                               cwd=str(job_dir), start_new_session=True,
                               env=env, stdout=subprocess.DEVNULL,
                               stderr=subprocess.DEVNULL)
    child = None
    try:
        deadline = time.monotonic() + 30
        while not child_file.exists() and time.monotonic() < deadline:
            time.sleep(0.05)
        assert child_file.exists(), "fixture: the runner never started its child"
        child = int(child_file.read_text().strip())
        job = {"job_id": 7110, "status": "RUNNING", "pid": wrapper.pid,
               "pgid": os.getpgid(wrapper.pid),
               "proc_start": proc_identity.process_start(wrapper.pid),
               "start_time": datetime.now().isoformat(),
               "job_dir": str(job_dir), "pal": 1, "maxcore": 100}
        data = {"jobs": [job]}
        monkeypatch.setattr(backend, "_load_jobs", lambda: data)
        monkeypatch.setattr(backend, "_save_jobs", lambda d: None)
        ok, msg = backend.cancel_job(7110)
        assert ok is True and msg == "Job 7110 cancelled", msg
        # Cancel returned while the runner is still inside its own TERM
        # grace (the child ignores TERM), and the backend lock is free:
        # cancel neither waited for the job's end nor kept the lock.
        assert wrapper.poll() is None, "cancel waited for the runner's end"
        assert backend._lock.acquire(blocking=False), "cancel kept the lock"
        backend._lock.release()
        assert _wait_gone(child, s=20.0), (
            "the calculation outlived its cancel: the runner was killed "
            "before its own escalation ran")
    finally:
        if child is not None:
            try:
                os.kill(child, signal.SIGKILL)
            except ProcessLookupError:
                pass
        _reap(wrapper)


def test_a_reused_pgid_in_the_job_folder_is_not_signalled_without_the_job_id(
        backend, monkeypatch, tmp_path):
    """After a reboot a person's shell gets the job's old number as its pid
    and pgid, and sits in the job folder. Number and folder both point at
    it, but it does not carry the job's DELFIN_JOB_ID: no signal.
    Red on the previous head: the group was ended.
    """
    job_dir = tmp_path / "job"
    job_dir.mkdir()
    shell = subprocess.Popen(["sleep", "60"], cwd=str(job_dir),
                             start_new_session=True,
                             stdout=subprocess.DEVNULL,
                             stderr=subprocess.DEVNULL)
    try:
        job = {"job_id": 7111, "status": "RUNNING", "pid": shell.pid,
               "pgid": shell.pid, "proc_start": "1",
               "start_time": (datetime.now() - timedelta(days=3)).isoformat(),
               "job_dir": str(job_dir), "pal": 1, "maxcore": 100}
        data = {"jobs": [job]}
        monkeypatch.setattr(backend, "_load_jobs", lambda: data)
        monkeypatch.setattr(backend, "_save_jobs", lambda d: None)
        ok, msg = backend.cancel_job(7111)
        assert ok is True and job["status"] == "CANCELLED", msg
        assert "without a signal" in msg, msg
        time.sleep(0.5)
        assert _alive(shell), "a stranger holding the reused number was signalled"
    finally:
        _reap(shell)


def test_pending_cancel_and_not_found_keep_their_results(backend, monkeypatch, tmp_path):
    """Bookkeeping paths keep their exact text, and the guard does not
    touch them: a PENDING cancel answers 'Pending job N cancelled', a
    COMPLETED cancel answers 'is not running', an unknown id answers
    'not found'. A stale RUNNING record sits in the same table as the
    witness that these paths stay separate from the live-signal path.

    Red on origin/main: that stale record (a fingerprint-less number now
    held by a fresh sleep) takes main's blind ``killpg`` — the stranger
    dies; on the branch it is ended without a signal and stays alive.
    """
    stranger, stranger_pgid = _spawn_sleep(tmp_path)
    job_dir = tmp_path / "calc_job"
    job_dir.mkdir()
    stale = {"job_id": 7105, "status": "RUNNING", "name": "stale",
             "mode": "delfin",
             "pid": stranger.pid, "pgid": stranger_pgid,
             "start_time": _one_hour_ago(), "job_dir": str(job_dir),
             "pal": 1, "maxcore": 100}
    pending = {"job_id": 7106, "status": "PENDING"}
    data = {"jobs": [stale, pending]}
    monkeypatch.setattr(backend, "_load_jobs", lambda: data)
    monkeypatch.setattr(backend, "_save_jobs", lambda d: None)

    ok, msg = backend.cancel_job(7106)
    assert ok is True and msg == "Pending job 7106 cancelled"
    assert pending["status"] == "CANCELLED"

    ok, msg = backend.cancel_job(9999)
    assert ok is False and msg == "Job 9999 not found"

    done = {"job_id": 7108, "status": "COMPLETED"}
    monkeypatch.setattr(backend, "_load_jobs", lambda: {"jobs": [done]})
    ok, msg = backend.cancel_job(7108)
    assert ok is False
    assert msg == "Job 7108 is not running (status: COMPLETED)"

    monkeypatch.setattr(backend, "_load_jobs", lambda: data)
    ok, msg = backend.cancel_job(7105)
    assert ok is True and stale["status"] == "CANCELLED"
    time.sleep(0.3)
    assert _alive(stranger), \
        f"the bookkeeping table's stale record got signalled: {msg}"
    assert "without a signal" in msg.lower(), msg
    _reap(stranger)

"""A test run starts only when the host admits it: a free slot, a green light.

2026-12-26: a host's home filesystem stalled for 16 minutes with its
metadata cache full, while 70-100 pytest runs (swarm members' prechecks, the
lander's test duty) walked the tree at once. ``delfin.agent.swarm.
run_admission.admitted_test_run`` is the one admission both launch sites
pass: at most ``DELFIN_TEST_SLOTS_MAX`` runs hold a slot file's ``flock`` in
``DELFIN_TEST_SLOTS_DIR``, and ``DELFIN_LOAD_LIGHT`` (GRUEN/GELB/ROT, written
by a host monitor) decides whether a new run may start.

Fake clocks throughout: a ``sleep`` that advances a counter, never the wall.
"""
from __future__ import annotations

import contextlib
import fcntl
import os
import subprocess
import sys
import time
from pathlib import Path

import pytest
from conftest import child_env

from delfin import dev_precheck
from delfin.agent.swarm import land, run_admission
from delfin.agent.swarm.run_admission import (
    ENV_ADMITTED, ENV_DIR, ENV_LIGHT, ENV_MAX, INFRA_WAIT_EXIT, LIGHT_POLL_S,
    ROT_WAIT_MAX_S, SLOT_WAIT_MAX_S, STALE_AFTER_S, WAIT_BOUND_S,
    AdmissionTimeout, acquire_slot, admitted_test_run, wait_for_light)


class _Clock:
    """A monotonic and a wall clock that move only when ``sleep`` is called."""

    def __init__(self, wall: float) -> None:
        self.t = 0.0
        self.wall0 = wall
        self.sleeps: list[float] = []
        self.on_sleep = None

    def clock(self) -> float:
        return self.t

    def wall(self) -> float:
        return self.wall0 + self.t

    def sleep(self, s: float) -> None:
        self.sleeps.append(s)
        self.t += s
        if self.on_sleep:
            self.on_sleep(self)


def _light(tmp_path: Path, word: str, *, age: float = 0.0) -> Path:
    path = tmp_path / "load.light"
    path.write_text(f"{word} 2026-12-26T10:00:00Z arc=0.91 iowait=3\n")
    then = time.time() - age
    os.utime(path, (then, then))
    return path


def test_a_31st_concurrent_run_waits_and_gets_the_slot_one_frees(tmp_path):
    env = {ENV_DIR: str(tmp_path / "slots")}
    lines: list[str] = []
    held = [acquire_slot(env, sleep=lambda s: None, say=lines.append)
            for _ in range(30)]
    assert all(fd is not None for fd in held)
    assert len(set(os.listdir(tmp_path / "slots"))) == 30

    clock = _Clock(time.time())
    freed = []

    def free_one_on_the_second_wait(c: _Clock) -> None:
        if len(c.sleeps) == 2:
            fd = held.pop()
            os.close(fd)
            freed.append(fd)

    clock.on_sleep = free_one_on_the_second_wait
    fd = acquire_slot(env, sleep=clock.sleep, say=lines.append)
    try:
        assert fd is not None
        assert freed, "the 31st got a slot while all 30 were held"
        assert len(clock.sleeps) == 2
        assert all(10 <= s <= 30 for s in clock.sleeps), clock.sleeps
        waiting = [ln for ln in lines if "waiting" in ln]
        assert len(waiting) == 1, lines
    finally:
        for h in [*held, fd]:
            os.close(h)


def test_a_killed_holder_frees_its_slot(tmp_path):
    slots = tmp_path / "slots"
    slots.mkdir()
    holder = ("import fcntl, os, sys, time\n"
              "fd = os.open(sys.argv[1], os.O_RDWR | os.O_CREAT)\n"
              "fcntl.flock(fd, fcntl.LOCK_EX)\n"
              "print('held', flush=True)\n"
              "time.sleep(60)\n")
    proc = subprocess.Popen([sys.executable, "-c", holder, str(slots / "slot-000")],
                            stdout=subprocess.PIPE, text=True, env=child_env(tmp_path))
    try:
        assert proc.stdout.readline().strip() == "held"
        env = {ENV_DIR: str(slots), ENV_MAX: "1"}

        def must_not_wait(s):
            raise AssertionError("waited while the holder was already dead")

        probe = os.open(slots / "slot-000", os.O_RDWR)
        try:
            with contextlib.suppress(BlockingIOError):
                fcntl.flock(probe, fcntl.LOCK_EX | fcntl.LOCK_NB)
                raise AssertionError("the live holder's slot was free")
        finally:
            os.close(probe)
        proc.kill()
        proc.wait(timeout=10)
        fd = acquire_slot(env, sleep=must_not_wait, say=lambda ln: None)
        assert fd is not None
        os.close(fd)
    finally:
        if proc.poll() is None:
            proc.kill()
            proc.wait(timeout=10)
        proc.stdout.close()


def test_a_slot_file_is_created_private_to_its_user(tmp_path):
    """A slot file holds no data and every contender runs as the same user:
    it is created 0600 whatever the umask, not readable by other users."""
    import stat
    slots = tmp_path / "slots"
    old = os.umask(0)
    try:
        fd = acquire_slot({ENV_DIR: str(slots), ENV_MAX: "2"},
                          sleep=lambda s: None, say=lambda ln: None)
    finally:
        os.umask(old)
    assert fd is not None
    os.close(fd)
    made = sorted(slots.iterdir())
    assert made
    for f in made:
        assert stat.S_IMODE(f.stat().st_mode) == 0o600, f


def test_a_read_only_slot_file_still_takes_the_lock(tmp_path):
    """The O_RDONLY fallback: a 0400 slot file (a view the run cannot
    write) still yields a descriptor that holds the exclusive lock, and a
    second taker sees it held."""
    slots = tmp_path / "slots"
    slots.mkdir()
    slot = slots / "slot-000"
    slot.write_text("")
    os.chmod(slot, 0o400)
    if os.access(slot, os.W_OK):
        pytest.skip("this user can write a 0400 file (root); no read-only view")
    fd = acquire_slot({ENV_DIR: str(slots), ENV_MAX: "1"},
                      sleep=lambda s: None, say=lambda ln: None)
    assert fd is not None
    try:
        probe = os.open(slot, os.O_RDONLY)
        try:
            with pytest.raises(BlockingIOError):
                fcntl.flock(probe, fcntl.LOCK_EX | fcntl.LOCK_NB)
        finally:
            os.close(probe)
    finally:
        os.close(fd)


def test_a_green_light_starts_at_once(tmp_path):
    clock = _Clock(time.time())
    env = {ENV_LIGHT: str(_light(tmp_path, "GRUEN"))}
    assert wait_for_light(env, clock=clock.clock, wall=clock.wall,
                          sleep=clock.sleep, say=lambda ln: None) == "GRUEN"
    assert clock.sleeps == []


def test_a_yellow_stale_or_missing_light_waits_and_starts_when_green(tmp_path):
    for case in ("GELB", "stale", "missing"):
        light = tmp_path / case
        light.mkdir()
        path = (_light(light, "GRUEN", age=STALE_AFTER_S + 60) if case == "stale"
                else light / "load.light" if case == "missing"
                else _light(light, "GELB"))
        clock = _Clock(time.time())

        def turn_green_after_three(c: _Clock, light=light) -> None:
            if len(c.sleeps) == 3:
                _light(light, "GRUEN")

        clock.on_sleep = turn_green_after_three
        state = wait_for_light({ENV_LIGHT: str(path)}, clock=clock.clock,
                               wall=lambda: time.time(), sleep=clock.sleep,
                               say=lambda ln: None)
        assert state == "GRUEN", case
        assert len(clock.sleeps) == 3, case
        assert all(120 <= s <= 300 for s in clock.sleeps), (case, clock.sleeps)


def test_a_yellow_light_held_past_the_bound_starts_with_a_loud_line(tmp_path):
    clock = _Clock(time.time())
    lines: list[str] = []
    path = _light(tmp_path, "GELB")

    def keep_fresh(c: _Clock) -> None:
        _light(tmp_path, "GELB")

    clock.on_sleep = keep_fresh
    state = wait_for_light({ENV_LIGHT: str(path)}, clock=clock.clock,
                           wall=lambda: time.time(), sleep=clock.sleep,
                           say=lines.append)
    assert state == "GELB"
    assert clock.t >= WAIT_BOUND_S
    assert clock.t < WAIT_BOUND_S + LIGHT_POLL_S + 1
    assert "ANYWAY" in lines[-1], lines


def test_a_red_light_never_starts_and_ends_unrun_as_an_infra_wait(tmp_path):
    """ROT never lets the run start, long past the GELB bound; it logs at
    every recheck, and at ``ROT_WAIT_MAX_S`` it ENDS the run unrun with
    ``AdmissionTimeout`` -- it never returns, so nothing runs."""
    path = _light(tmp_path, "ROT")
    clock = _Clock(time.time())
    clock.on_sleep = lambda c: _light(tmp_path, "ROT")
    lines: list[str] = []
    with pytest.raises(AdmissionTimeout, match="NOT started"):
        wait_for_light({ENV_LIGHT: str(path)}, clock=clock.clock,
                       wall=lambda: time.time(), sleep=clock.sleep,
                       say=lines.append)
    assert ROT_WAIT_MAX_S > WAIT_BOUND_S
    assert ROT_WAIT_MAX_S <= clock.t < ROT_WAIT_MAX_S + LIGHT_POLL_S + 1
    assert len(lines) == len(clock.sleeps)
    assert all("ROT" in ln for ln in lines)
    assert not any("ANYWAY" in ln for ln in lines)


def test_a_host_whose_slots_stay_full_ends_the_run_unrun(tmp_path):
    env = {ENV_DIR: str(tmp_path / "slots"), ENV_MAX: "1"}
    held = acquire_slot(env, sleep=lambda s: None)
    clock = _Clock(time.time())
    try:
        with pytest.raises(AdmissionTimeout, match="NOT started"):
            acquire_slot(env, sleep=clock.sleep, clock=clock.clock,
                         say=lambda ln: None)
        assert SLOT_WAIT_MAX_S <= clock.t < SLOT_WAIT_MAX_S + 31
    finally:
        os.close(held)


def test_a_precheck_the_host_never_admits_exits_as_an_infra_wait(monkeypatch, capsys):
    """Not 1 (a failure), not 0 (a pass): the infra-wait status, and no
    check ran."""
    @contextlib.contextmanager
    def never(label="test run", **kw):
        raise AdmissionTimeout("load light ROT for 21600 s: the test run was "
                               "NOT started (infra wait, not a test result)")
        yield 0.0

    monkeypatch.setattr(run_admission, "admitted_test_run", never)
    monkeypatch.setattr(dev_precheck, "_precheck_checks",
                        lambda args: pytest.fail("a check ran unadmitted"))
    assert dev_precheck.precheck(["--skip-ruff"]) == INFRA_WAIT_EXIT != 1
    assert "precheck NOT RUN" in capsys.readouterr().err


def test_unset_variables_make_the_admission_a_no_op(tmp_path):
    def no_wait(s):
        raise AssertionError("waited with nothing configured")

    lines: list[str] = []
    with admitted_test_run("probe", env={}, sleep=no_wait, say=lines.append):
        pass
    assert lines == []
    assert acquire_slot({}, sleep=no_wait) is None
    assert wait_for_light({}, clock=time.monotonic, wall=time.time,
                          sleep=no_wait) == "NONE"


def test_an_admitted_process_does_not_queue_its_own_children(tmp_path):
    """The precheck's pytest children, and a test inside them that drives a
    launch site, must not wait for a second slot behind their own parent."""
    def no_wait(s):
        raise AssertionError("an admitted run queued again")

    full = {ENV_DIR: str(tmp_path / "slots"), ENV_MAX: "1",
            ENV_LIGHT: str(tmp_path / "missing.light")}
    for marker in ({ENV_ADMITTED: "1"}, {"PYTEST_CURRENT_TEST": "t (call)"}):
        with admitted_test_run("child", env={**full, **marker}, sleep=no_wait):
            pass


def _recording_admission(monkeypatch, events: list[str]):
    @contextlib.contextmanager
    def admission(label="test run", **kw):
        events.append(f"enter {label}")
        try:
            yield 0.0
        finally:
            events.append(f"exit {label}")

    monkeypatch.setattr(run_admission, "admitted_test_run", admission)


def test_the_precheck_runs_its_pytest_inside_the_admission(monkeypatch, tmp_path):
    events: list[str] = []
    _recording_admission(monkeypatch, events)
    monkeypatch.setattr(dev_precheck, "changed_files", lambda diff: [])
    monkeypatch.setattr(dev_precheck, "interpreter_refusal", lambda exe: "")
    monkeypatch.setattr(dev_precheck, "derived_invariant_tests",
                        lambda: ["tests/test_x.py"])
    monkeypatch.setattr(dev_precheck, "_ci_jobs_not_run_here", lambda: [])
    monkeypatch.setattr(dev_precheck, "uncovered_ci_jobs", lambda changed: [])
    monkeypatch.setattr(dev_precheck, "clear_text_logging_warnings", lambda: [])

    def run(cmd, **kw):
        events.append("pytest" if "pytest" in cmd else "other")
        return subprocess.CompletedProcess(cmd, 0, "", "")

    monkeypatch.setattr(dev_precheck.subprocess, "run", run)
    assert dev_precheck.precheck(["--skip-collection", "--skip-ruff"]) == 0
    assert events == ["enter delfin-dev precheck", "pytest",
                      "exit delfin-dev precheck"], events


def test_the_lander_test_duty_runs_its_pytest_inside_the_admission(monkeypatch, tmp_path):
    events: list[str] = []
    _recording_admission(monkeypatch, events)
    tree = tmp_path / "tree"
    tree.mkdir()
    git_env = child_env(tmp_path)
    for args in (["init", "-q", "-b", "main"],
                 ["-c", "user.email=person@example.org", "-c", "user.name=person",
                  "commit", "-q", "--allow-empty", "-m", "base"],
                 ["update-ref", "refs/remotes/origin/main", "HEAD"]):
        subprocess.run(["git", *args], cwd=tree, check=True, env=git_env,
                       capture_output=True)
    monkeypatch.setattr(land, "consuming_tests",
                        lambda wt, base: (["tests/test_x.py"], ""))

    class _Stop(Exception):
        pass

    def run_branch_code(cmd, tree, **kw):
        events.append("pytest" if "pytest" in [str(c) for c in cmd] else "other")
        raise _Stop

    monkeypatch.setattr(land, "run_branch_code", run_branch_code)
    try:
        land.test_duty(tree, "origin/main")
    except _Stop:
        pass
    assert events == ["enter land test duty", "pytest",
                      "exit land test duty"], events


def test_a_targeted_precheck_of_a_few_files_takes_no_slot(monkeypatch, tmp_path):
    """Pins only (no invariant suites, no collection, no shard): a run of a
    few files is not what fills the cache, so it never queues."""
    events: list[str] = []
    _recording_admission(monkeypatch, events)
    monkeypatch.setattr(dev_precheck, "changed_files", lambda diff: [])
    monkeypatch.setattr(dev_precheck, "interpreter_refusal", lambda exe: "")
    monkeypatch.setattr(dev_precheck, "_ci_jobs_not_run_here", lambda: [])
    monkeypatch.setattr(dev_precheck, "uncovered_ci_jobs", lambda changed: [])
    monkeypatch.setattr(dev_precheck, "clear_text_logging_warnings", lambda: [])
    assert dev_precheck.precheck(["--skip-collection", "--skip-ruff",
                                  "--skip-invariants"]) == 0
    assert events == [], events


def test_a_wait_past_the_bound_lets_the_run_start_and_raises_nothing(tmp_path):
    """The one timeout an admission has ends in the run STARTING: nothing
    leaves the block that a caller could file as the run's own failure."""
    path = _light(tmp_path, "GELB")
    clock = _Clock(time.time())
    clock.on_sleep = lambda c: _light(tmp_path, "GELB")
    ran = []
    with admitted_test_run("probe", env={ENV_LIGHT: str(path)}, clock=clock.clock,
                           sleep=clock.sleep, say=lambda ln: None) as waited:
        ran.append(waited)
    assert ran and ran[0] >= WAIT_BOUND_S


def test_an_admission_wait_is_not_spent_from_the_self_checks_budget(monkeypatch, tmp_path):
    """The lander's self-check (merged-tree runs, the mutation proof) reads
    its budget as ``cap - (now - started)``. Two hours in the admission queue
    must leave that budget whole and be reported as the host's wait, or the
    host's load reads as the bundle's "not started, not green"."""
    sys.path.insert(0, str(Path(__file__).resolve().parent))
    from test_the_harness_runs_the_landers_self_check import Repo

    from delfin.agent.swarm import landcheck

    repo = Repo(tmp_path, monkeypatch)
    repo.change("delfin/safe.py", "LIMIT = 2\n")
    repo.change("tests/test_safe.py",
                "from delfin.safe import LIMIT\n\n\n"
                "def test_limit_is_two():\n    assert LIMIT == 2\n")
    repo.commit()

    offset = [0.0]

    class _Time:
        @staticmethod
        def monotonic() -> float:
            return time.monotonic() + offset[0]

        def __getattr__(self, name):
            return getattr(time, name)

    monkeypatch.setattr(landcheck, "time", _Time())

    @contextlib.contextmanager
    def two_hours_in_the_queue(label="test run", **kw):
        offset[0] += 7200.0
        yield 7200.0

    monkeypatch.setattr(run_admission, "admitted_test_run", two_hours_in_the_queue)
    seen = []

    def measure(wt, base_sha, result, *, timeout, cap, started, run, caged_pytest=None):
        seen.append(cap - (landcheck.time.monotonic() - started))
        seen.append(cap)

    monkeypatch.setattr(landcheck, "_measure", measure)
    result = landcheck.run(repo.wt, repo.base, cage=(True, ""), budget_s=600)
    assert seen, result
    left, cap = seen
    assert cap - 60 < left <= cap, (left, cap)
    assert result["admission_wait_s"] == 7200.0
    assert "not_measured" not in result, result.get("not_measured")


def test_the_admission_variables_reach_a_members_caged_commands():
    """A member starts from the tick's environment minus a drop list
    (``wave._MEMBER_ENV_DROPPED``), and every command it runs from the
    scrubbed child environment (``scrub.child_env_admits``). Both must carry
    the three names, or a member's precheck never sees the host's limits."""
    from delfin.agent import scrub
    from delfin.agent.swarm import wave

    for name in (ENV_DIR, ENV_MAX, ENV_LIGHT, ENV_ADMITTED):
        assert name not in wave._MEMBER_ENV_DROPPED, name
        assert scrub.child_env_admits(name), name


@contextlib.contextmanager
def _never_admitted(label="test run", **kw):
    raise AdmissionTimeout("all 30 test slots held for 21600 s: the test run "
                           "was NOT started (infra wait, not a test result)")
    yield 0.0


def test_a_land_test_duty_the_host_never_admits_is_an_infra_wait_not_a_failure(
        monkeypatch, tmp_path):
    tree = tmp_path / "tree"
    tree.mkdir()
    for args in (["init", "-q", "-b", "main"],
                 ["-c", "user.email=person@example.org", "-c", "user.name=person",
                  "commit", "-q", "--allow-empty", "-m", "base"],
                 ["update-ref", "refs/remotes/origin/main", "HEAD"]):
        subprocess.run(["git", *args], cwd=tree, check=True,
                       env=child_env(tmp_path), capture_output=True)
    monkeypatch.setattr(land, "consuming_tests",
                        lambda wt, base: (["tests/test_x.py"], ""))
    monkeypatch.setattr(run_admission, "admitted_test_run", _never_admitted)
    monkeypatch.setattr(land, "run_branch_code",
                        lambda *a, **k: pytest.fail("a test ran unadmitted"))
    duty = land.test_duty(tree, "origin/main")
    assert "infra wait" in duty["infra_wait"], duty
    assert duty["own"] == [] and duty["pre_existing"] == [], duty
    assert duty["why"].startswith("not run:"), duty


def test_a_self_check_the_host_never_admits_leaves_no_verdict_and_runs_again(
        monkeypatch, tmp_path):
    """No record (a record is what a final mark and a rework round read), a
    marker the stage consumes as "infra wait, runs again", and no count
    toward the failed-duty hold."""
    sys.path.insert(0, str(Path(__file__).resolve().parent))
    from test_the_harness_runs_the_landers_self_check import Repo

    from delfin.agent.swarm import landcheck, stages, wave

    repo = Repo(tmp_path, monkeypatch)
    repo.change("delfin/safe.py", "LIMIT = 2\n")
    repo.change("tests/test_safe.py",
                "from delfin.safe import LIMIT\n\n\n"
                "def test_limit_is_two():\n    assert LIMIT == 2\n")
    repo.commit()
    monkeypatch.setattr(wave, "root", lambda: tmp_path / "waves")
    run, tid = "w-infra", "zz-land"
    wave.run_dir(run).mkdir(parents=True)
    monkeypatch.setattr(run_admission, "admitted_test_run", _never_admitted)
    monkeypatch.setattr(landcheck, "_measure",
                        lambda *a, **k: pytest.fail("measured unadmitted"))

    result = landcheck.run(repo.wt, repo.base, run=run, tid=tid, cage=(True, ""))
    assert "infra wait" in result["infra_wait"], result
    assert landcheck.read_record(run, tid) is None

    # The stage's next tick finds the duty process gone without a record.
    d = wave.run_dir(run)
    (d / f"{tid}.landtest_running").write_text("999999999")
    monkeypatch.setattr(stages, "_in_flight_pid", lambda path: False)
    monkeypatch.setattr(stages.landline, "landing",
                        lambda wt, run, tid: (wt, "f" * 40, tid, ""))
    row = stages._land_test_gate(run, tid, repo.wt, {})
    assert row["did"] == "land-test infra wait", row
    assert not (d / f"{tid}.landtest_failed").exists()
    assert not (d / f"{tid}.landtest_infra_wait").exists()
    events = (d / "events.jsonl").read_text() if (d / "events.jsonl").exists() else ""
    assert "land_selfcheck_failed" not in events

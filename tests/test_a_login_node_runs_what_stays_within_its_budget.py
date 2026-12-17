"""On a login node DELFIN runs what stays small and stops what draws a lot.

The person (16.12.): not everything forbidden or ended, only what draws a lot
of the node; legitimate load goes ahead. Issue #640 (an account suspended for
the load DELFIN put on a login node) stays the reason for the budget:

* a test run is small when it names at most LOGIN_TEST_FILES test files and
  starts no parallel workers; it then runs niced, on one thread, with a time
  cap and the watcher;
* the watcher (4 cores, 12 GB) counts DELFIN's processes together with everything they
  started (an xtb, a make, a pip) and stops, over the core budget, the
  busiest one -- with its process group when an agent or a build started it
  in one, never the person's editor or shell;
* over the memory budget it ends what grows (a build's process group), since
  a stop frees no memory; it never touches the dashboard kernel or the agent
  service, skips what is already stopped and acts on one thing once.

A login node is simulated; nothing here signals a real process.
"""
from __future__ import annotations

import pytest

from delfin import hpc_guard
from delfin.agent import calc_policy

P = hpc_guard.Proc
AGENT = "/venv/bin/python -m delfin.agent.service"
EDITOR = "/home/u/.vscode-server/cli/servers/Stable/server/node --start-server"


@pytest.fixture()
def login(monkeypatch):
    monkeypatch.setattr(calc_policy, "host_kind",
                        lambda env=None: "slurm_job" if (env or {}).get("SLURM_JOB_ID")
                        else "login_node")


def _watch(rounds, **kw):
    it = iter(rounds)
    stopped, groups, notes = [], [], []
    kw.setdefault("end_group", lambda pgid: pytest.fail(f"group {pgid} ended"))
    kw.setdefault("record", lambda ids, verb, why: None)   # nothing under the real HOME
    hpc_guard.watch(interval=30, strikes=2, rounds=len(rounds) - 1,
                    sample=lambda: next(it), stop=stopped.append,
                    stop_group=groups.append, note=notes.append,
                    sleep=lambda s: None, env={}, **kw)
    return stopped, groups, notes


@pytest.mark.parametrize("args", [
    ["tests/test_a.py"],
    ["-q", "-p", "no:cacheprovider", "-m", "not slow", "--timeout=300",
     "tests/test_a.py", "tests/test_b.py::test_case"],
    ["-k", "drawing", "-n", "0", "tests/test_a.py"],
    [f"tests/test_{i}.py" for i in range(hpc_guard.LOGIN_TEST_FILES)],
])
def test_a_small_named_test_run_is_let_through(args):
    assert hpc_guard.login_test_refusal(args) == ""


@pytest.mark.parametrize("args, said", [
    ([], "whole test suite"),
    (["-q", "tests"], "whole test suite"),
    (["tests/test_a.py", "tests/"], "whole test suite"),
    (["-n", "4", "tests/test_a.py"], "parallel test workers"),
    (["-nauto", "tests/test_a.py"], "parallel test workers"),
    (["--numprocesses=2", "tests/test_a.py"], "parallel test workers"),
    ([f"tests/test_{i}.py" for i in range(hpc_guard.LOGIN_TEST_FILES + 1)], "at most"),
])
def test_a_large_test_run_is_sent_to_a_compute_node(args, said):
    why = hpc_guard.login_test_refusal(args)
    assert said in why and "test-on-slurm" in why and "#640" in why


def test_a_small_run_is_niced_held_to_one_thread_and_watched(monkeypatch):
    niced, watched = [], []
    monkeypatch.setattr(hpc_guard.os, "nice", lambda n: niced.append(n) or 0)
    monkeypatch.setattr(hpc_guard, "ensure_watcher", lambda **kw: watched.append(1))
    for name in hpc_guard.LOGIN_BUILD_ENV:
        # setenv first: delenv on a variable that is not set records nothing,
        # and the run below would leave all of them set for every later test.
        monkeypatch.setenv(name, "unset")
        monkeypatch.delenv(name)
    hpc_guard.keep_a_test_run_small(start_timer=False)
    assert 19 in niced and watched
    assert all(hpc_guard.os.environ[k] == "1" for k in hpc_guard.LOGIN_BUILD_ENV)


def test_what_delfin_started_counts_and_the_editor_does_not():
    procs = [P(10, 0, AGENT, 1, 10), P(20, 0, "bash -c make -j4", 10, 20),
             P(21, 0, "cc a.c", 20, 20), P(30, 0, EDITOR, 1, 30),
             P(31, 0, "node extension-host", 30, 30),
             P(40, 0, "python -m delfin.hpc_guard watch", 1, 40)]
    assert hpc_guard.delfin_pids(procs) == {10, 20, 21}


def test_a_parallel_build_an_agent_started_is_stopped_as_a_group(login):
    def at(t):
        return [P(10, 0, AGENT, 1, 10), P(20, 0, "bash -c make -j4", 10, 20),
                P(21, 45 * t, "cc a.c", 20, 20), P(22, 45 * t, "cc b.c", 20, 20),
                P(23, 45 * t, "cc c.c", 20, 20), P(30, 120 * t, EDITOR, 1, 30)]
    stopped, groups, notes = _watch([at(0), at(1), at(2)])
    assert stopped == [] and groups == [20]
    assert "stopped process group 20" in notes[-1]


def test_a_child_of_a_delfin_process_is_stopped_alone(login):
    kernel = "/venv/bin/python -m ipykernel_launcher delfin"
    def at(t):
        return [P(10, 0, kernel, 1, 10), P(11, 150 * t, "xtb in.xyz --opt", 10, 10)]
    stopped, groups, _ = _watch([at(0), at(1), at(2)])
    assert stopped == [11] and groups == []


def test_a_make_j4_beside_a_busy_editor_goes_ahead(login):
    def at(t):
        return [P(10, 120 * t, "/venv/bin/python -m delfin.cli", 1, 10),
                P(30, 120 * t, EDITOR, 1, 30)]
    stopped, groups, _ = _watch([at(0), at(1), at(2)])
    assert stopped == [] and groups == []


def test_delfin_over_its_memory_budget_is_stopped(login):
    big = 14 * 1024 ** 3
    def at(t):
        return [P(10, t, "/venv/bin/python -m delfin.cli", 1, 10, big),
                P(30, t, EDITOR, 1, 30, big)]
    stopped, _, notes = _watch([at(0), at(1), at(2)])
    assert stopped == [10] and "GB held by DELFIN" in notes[-1]


def test_memory_under_the_budget_is_left_alone(login):
    def at(t):
        return [P(10, t, "/venv/bin/python -m delfin.cli", 1, 10, 2 * 1024 ** 3)]
    stopped, groups, _ = _watch([at(0), at(1), at(2)])
    assert stopped == [] and groups == []


GB = 1024 ** 3
KERNEL = "/home/u/delfin/bin/python -m ipykernel_launcher -f kernel-1.json"
MANTA = ("/home/u/delfin/bin/python -c import json, sys\n"
         "from delfin.smiles_converter import smiles_to_xyz_isomers")


def test_over_memory_the_growing_build_is_ended_and_the_idle_kernel_left_alone(login):
    """A stop frees no memory: the kernel idle at 9 GB is never touched, the
    build growing 2 -> 8 GB is ended with its group, and only once."""
    def at(t, build_gb):
        return [P(10, 0, KERNEL, 1, 10, 9 * GB),
                P(200, 30 * t, MANTA, 10, 200, build_gb * GB),
                P(201, 0, "xtb in.xyz", 200, 200, GB // 2)]
    ended = []
    rounds = [at(0, 2), at(1, 5), at(2, 8), at(3, 8), at(4, 8), at(5, 8), at(6, 8)]
    stopped, groups, notes = _watch(rounds, end_group=ended.append)
    assert ended == [200], "the build's group, once"
    assert stopped == [] and groups == [], "nothing stopped: the kernel is left alone"
    assert "ended process group 200" in notes[0]
    assert len(notes) == 2 and "nothing DELFIN may end" in notes[1]


def test_over_memory_a_process_already_stopped_is_not_picked_again(login):
    """The build the core rule stopped (state T) holds 10 GB; the one growing
    is the other build, and it is the one ended."""
    def at(t):
        return [P(10, 0, KERNEL, 1, 10, GB),
                P(200, 0, MANTA, 10, 200, 10 * GB, "T"),
                P(300, 30 * t, MANTA, 10, 300, (1 + t) * GB)]
    ended = []
    stopped, groups, _ = _watch([at(0), at(1), at(2), at(3), at(4)],
                                end_group=ended.append)
    assert ended == [300] and stopped == [] and groups == []


def _fake_proc_tree(root, rows):
    for pid, state, ppid, pgid in rows:
        (root / str(pid)).mkdir(parents=True)
        (root / str(pid) / "stat").write_text(
            f"{pid} (x y) {state} {ppid} {pgid} {pgid} 0 -1 0\n")
    return root


def test_a_build_with_a_busy_grandchild_is_stopped_whole_and_the_waiter_sees_it(
        login, monkeypatch, tmp_path):
    """The busiest pid is the build's xtb; the build is DELFIN code a kernel
    started in a session of its own, so its whole group is stopped, and the
    dashboard's wait for it ends with the stop message."""
    def at(t):
        return [P(10, 0, KERNEL, 1, 10), P(50, 0, AGENT, 1, 50),
                P(200, 0, MANTA, 10, 200), P(201, 60 * t, "xtb in.xyz --opt", 200, 200),
                *[P(60 + i, 30 * t, "python -m pytest tests/test_x.py", 50, 60 + i)
                  for i in range(3)]]
    stopped, groups, notes = _watch([at(0), at(1), at(2)])
    assert groups == [200] and stopped == []
    assert "stopped process group 200" in notes[-1]

    # The waiter, when only the xtb is stopped (an older watcher did that).
    import functools
    import subprocess

    from delfin.common import manta_build

    fake = _fake_proc_tree(tmp_path / "proc", [(10, "S", 1, 10), (200, "S", 10, 200),
                                               (201, "T", 200, 200)])
    assert hpc_guard.is_stopped(200, proc=fake)
    assert not hpc_guard.is_stopped(10, proc=fake)
    monkeypatch.setattr(hpc_guard, "is_stopped",
                        functools.partial(hpc_guard.is_stopped, proc=fake))

    class _Waiting:
        pid = 200

        def communicate(self, input=None, timeout=None):
            raise subprocess.TimeoutExpired("build", timeout)

    killed = []
    monkeypatch.setattr(manta_build, "kill_process_group", killed.append)
    _out, _err, why = manta_build._communicate_watching(_Waiting(), "", None)
    assert "login-node guard" in why and len(killed) == 1


def test_a_test_after_the_one_thread_run_sees_the_environment_it_had(monkeypatch):
    """The small-run test sets the one-thread variables through the product;
    once it is over, the environment is what it was before."""
    import os

    for name in hpc_guard.LOGIN_BUILD_ENV:
        monkeypatch.setenv(name, "unset")
        monkeypatch.delenv(name)
    before = dict(os.environ)
    inner = pytest.MonkeyPatch()
    try:
        test_a_small_run_is_niced_held_to_one_thread_and_watched(inner)
    finally:
        inner.undo()
    assert dict(os.environ) == before


def test_workers_from_pytest_addopts_are_refused_too():
    """PYTEST_ADDOPTS="-n 8" is not in the invocation args; pytest's resolved
    numprocesses is, and the conftest hands it on."""
    from pathlib import Path

    assert "parallel test workers" in hpc_guard.login_test_refusal(["tests/test_a.py"], 8)
    assert hpc_guard.login_test_refusal(["tests/test_a.py"], 0) == ""
    assert hpc_guard.login_test_refusal(["tests/test_a.py"], None) == ""
    conftest = Path(__file__).with_name("conftest.py").read_text(encoding="utf-8")
    assert 'getattr(config.option, "numprocesses", None)' in conftest


def _an_exited_build(pid, returncode, stderr="", *, while_waited=lambda: None):
    """A build that exits while it is waited for (communicate for MANTA, wait
    for the builders); *while_waited* is what happens meanwhile -- the
    watcher's note, which always comes after the build started."""
    import types

    def _the_build_exits(*_a, **_k):
        while_waited()
        return returncode

    return types.SimpleNamespace(
        pid=pid, returncode=returncode,
        communicate=lambda input=None, timeout=None: ("", stderr, _the_build_exits())[:2],
        wait=_the_build_exits)


def test_a_build_the_memory_rule_ended_says_so_and_why(login, monkeypatch, tmp_path):
    """Ended by the memory rule, a build exits on SIGTERM; its waiter says the
    login-node guard ended it, and why -- not only "Subprocess failed (exit -15)"."""
    from delfin.common import external_builders, manta_build

    monkeypatch.setattr(hpc_guard, "_notes_dir", lambda: tmp_path / "acted")

    def at(t, build_gb):
        return [P(10, 0, KERNEL, 1, 10, GB), P(200, 30 * t, MANTA, 10, 200, build_gb * GB)]
    recorded, ended = [], []
    _watch([at(0, 2), at(1, 13), at(2, 14)], end_group=ended.append,
           record=lambda ids, verb, why: recorded.append((set(ids), verb, why)))
    assert ended == [200]
    assert [r[:2] for r in recorded] == [({200}, "ended")]
    assert "memory budget of 12 GB" in recorded[0][2]

    def noted():
        hpc_guard.record_guard_action(*recorded[0])
    _out, _err, why = manta_build._communicate_watching(
        _an_exited_build(200, -15, "Terminated", while_waited=noted), "", None)
    assert "ended by DELFIN's login-node guard" in why and "memory budget of 12 GB" in why
    assert hpc_guard.guard_note(200) == ("", ""), "a note is read once"

    with pytest.raises(external_builders._Stopped) as stop:
        external_builders._wait_watching(_an_exited_build(200, -15, while_waited=noted), 60)
    said = hpc_guard.stopped_message("rxembed", stop.value.noted)
    assert said.startswith("rxembed was ended by DELFIN's login-node guard")
    assert "memory budget of 12 GB" in said


def test_a_note_of_the_guard_belongs_to_one_build(monkeypatch, tmp_path):
    """A note older than the build (an earlier process with the same pid) is
    not its; a build that failed by itself keeps its own error."""
    import time

    from delfin.common import manta_build

    monkeypatch.setattr(hpc_guard, "_notes_dir", lambda: tmp_path / "acted")
    hpc_guard.record_guard_action({200}, "ended", "an earlier build")
    assert hpc_guard.guard_note(200, since=time.time() + 60) == ("", "")
    assert hpc_guard.guard_note(200)[1] == "an earlier build"
    assert manta_build._communicate_watching(
        _an_exited_build(300, 1, "boom"), "", None) == ("", "boom", "")


def test_the_core_rule_stops_the_build_and_never_the_busier_kernel(login):
    """The kernel keeps 3 cores busy, a MANTA build 1.5: over the budget the
    build's group is stopped, the kernel never."""
    def at(t):
        return [P(10, 90 * t, KERNEL, 1, 10), P(200, 45 * t, MANTA, 10, 200)]
    stopped, groups, notes = _watch([at(t) for t in range(5)])
    assert 10 not in stopped and groups and set(groups) == {200}
    assert not any("pid 10" in n for n in notes)


def test_when_only_the_kernel_keeps_the_cores_busy_it_is_said_once(login):
    def at(t):
        return [P(10, 180 * t, KERNEL, 1, 10), P(50, 0, AGENT, 1, 50)]
    stopped, groups, notes = _watch([at(t) for t in range(7)])
    assert stopped == [] and groups == []
    assert len(notes) == 1 and "never stops" in notes[0]

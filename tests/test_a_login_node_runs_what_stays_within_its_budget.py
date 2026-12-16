"""On a login node DELFIN runs what stays small and stops what draws a lot.

The person (16.12.): not everything forbidden or ended, only what draws a lot
of the node; legitimate load goes ahead. Issue #640 (an account suspended for
the load DELFIN put on a login node) stays the reason for the budget:

* a test run is small when it names at most LOGIN_TEST_FILES test files and
  starts no parallel workers; it then runs niced, on one thread, with a time
  cap and the watcher;
* the watcher (4 cores, 12 GB) counts DELFIN's processes together with everything they
  started (an xtb, a make, a pip) and stops, over the core or the memory
  budget, the busiest one -- with its process group when an agent or a build
  started it in one, never the person's editor or shell.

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
        monkeypatch.delenv(name, raising=False)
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

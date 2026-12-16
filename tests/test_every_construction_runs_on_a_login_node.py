"""Every construction runs on a login node again, inside DELFIN's own budget.

The login-node guard (delfin.hpc_guard) stopped every dashboard build: it
added up all of the person's processes, an editor server already kept two
cores busy, and so any one-core MANTA or rxembed build put the person over
the budget and was stopped (SIGSTOP) -- after which the dashboard waited for
it forever. Now only DELFIN's own processes count, an idle process is never
the one stopped, an ssh connection whose path contains "delfin" is not DELFIN,
every build on a login node keeps to one core, and a stopped build says so.
"""

from __future__ import annotations

import os
import signal
import subprocess
import sys
import time

import pytest

from conftest import child_env

from delfin import hpc_guard
from delfin.agent import calc_policy

LOGIN = {"PATH": "/usr/bin"}
WORKSTATION = {"PATH": "/usr/bin"}


@pytest.fixture()
def cluster(monkeypatch):
    monkeypatch.setattr(calc_policy, "host_kind",
                        lambda env=None: "slurm_job" if (env or {}).get("SLURM_JOB_ID") else "login_node")


def _samples(*rounds):
    it = iter([[hpc_guard.Proc(p, c, cmd) for p, c, cmd in r] for r in rounds])
    return lambda: next(it)


EDITOR = "/home/u/.vscode-server/cli/servers/Stable/server/node --start-server"
BUILD = "/venv/bin/python -c import json, sys\nfrom delfin.smiles_converter import smiles_to_xyz_isomers"
RXEMBED = "/home/u/.delfin/ai_tools/.mamba_env/rxembed/bin/python -m delfin.common.external_builders rxembed"
SSH = "ssh: /home/u/.ssh/cm-delfin-example@192.0.2.10:22 [mux]"


def _watch(sample, **kw):
    stopped, notes = [], []
    hpc_guard.watch(interval=30, strikes=2, rounds=kw.pop("rounds", 2), sample=sample,
                    stop=stopped.append, note=notes.append, sleep=lambda s: None,
                    env=LOGIN)
    return stopped, notes


def test_a_one_core_build_beside_a_busy_editor_is_left_alone(cluster):
    sample = _samples(
        [(1, 0, EDITOR), (2, 0, BUILD), (3, 0, RXEMBED)],
        [(1, 90, EDITOR), (2, 30, BUILD), (3, 0, RXEMBED)],     # editor 3 cores, build 1
        [(1, 180, EDITOR), (2, 60, BUILD), (3, 0, RXEMBED)],
    )
    stopped, notes = _watch(sample)
    assert stopped == []
    assert "1.0 of them DELFIN (within its budget)" in notes[-1]


def test_delfin_over_its_own_budget_is_still_stopped(cluster):
    sample = _samples(
        [(2, 0, BUILD), (3, 0, RXEMBED)],
        [(2, 60, BUILD), (3, 45, RXEMBED)],                     # 2 + 1.5 cores
        [(2, 120, BUILD), (3, 90, RXEMBED)],
    )
    stopped, notes = _watch(sample)
    assert stopped == [2] and "busy with DELFIN" in notes[-1]


def test_an_ssh_connection_and_an_idle_process_are_never_stopped(cluster):
    assert not hpc_guard.is_delfin(SSH)
    assert hpc_guard.is_delfin(BUILD) and hpc_guard.is_delfin(RXEMBED)
    idle = "/venv/bin/python -m delfin.ops_server"
    sample = _samples(
        [(2, 0, BUILD), (4, 0, idle)],
        [(2, 75, BUILD), (4, 3, idle)],                         # 2.5 + 0.1
        [(2, 150, BUILD), (4, 6, idle)],
    )
    stopped, _notes = _watch(sample)
    assert stopped == [2]


def test_a_build_on_a_login_node_keeps_to_one_core(cluster, monkeypatch):
    env = hpc_guard.login_build_env(LOGIN)
    assert env["DELFIN_MAX_PROCESS_WORKERS"] == "1" and env["OMP_NUM_THREADS"] == "1"
    assert hpc_guard.login_build_env({"SLURM_JOB_ID": "1", "PATH": "/usr/bin"}) == {}


def test_both_kinds_of_build_take_the_login_limits():
    import inspect

    from delfin.common import external_builders, manta_build

    assert "hpc_guard.login_build_env()" in inspect.getsource(manta_build.run_isomers_isolated)
    assert "hpc_guard.login_build_env()" in inspect.getsource(external_builders.build_frames)


@pytest.mark.skipif(not os.path.isdir("/proc"), reason="reads /proc")
def test_a_stopped_build_says_so_instead_of_waiting_forever(tmp_path):
    from delfin.common import manta_build

    proc = subprocess.Popen([sys.executable, "-c", "import sys,time; sys.stdin.read(); time.sleep(120)"], env=child_env(tmp_path),
                            stdin=subprocess.PIPE, stdout=subprocess.PIPE,
                            stderr=subprocess.PIPE, text=True, start_new_session=True)
    try:
        time.sleep(0.5)
        os.kill(proc.pid, signal.SIGSTOP)
        started = time.monotonic()
        out, err, why = manta_build._communicate_watching(proc, "", None)
        assert "login-node guard" in why and "The build" in why
        assert time.monotonic() - started < 30
    finally:
        try:
            os.killpg(proc.pid, signal.SIGKILL)
        except OSError:
            pass


@pytest.mark.skipif(not os.path.isdir("/proc"), reason="reads /proc")
def test_a_stopped_builder_says_so_too(tmp_path):
    from delfin.common import external_builders

    proc = subprocess.Popen([sys.executable, "-c", "import time; time.sleep(120)"], env=child_env(tmp_path),
                            start_new_session=True)
    try:
        time.sleep(0.5)
        os.kill(proc.pid, signal.SIGSTOP)
        with pytest.raises(external_builders._Stopped):
            external_builders._wait_watching(proc, 60)
    finally:
        try:
            os.killpg(proc.pid, signal.SIGKILL)
        except OSError:
            pass


def test_a_new_build_ends_the_one_before_it(tmp_path):
    from delfin.common import build_registry

    first = subprocess.Popen([sys.executable, "-c", "import time; time.sleep(120)"], env=child_env(tmp_path),
                             start_new_session=True)
    try:
        with build_registry.owned_by("editor-a"):
            build_registry.started(first)
        with build_registry.owned_by("editor-b"):
            pass
        assert build_registry.cancel("editor-b") == 0          # another editor's build stays
        assert first.poll() is None
        assert build_registry.cancel("editor-a") == 1
        first.wait(timeout=10)
        assert first.returncode is not None
    finally:
        if first.poll() is None:
            first.kill()


def test_a_finished_build_is_not_ended_twice(tmp_path):
    from delfin.common import build_registry

    done = subprocess.Popen([sys.executable, "-c", "pass"], env=child_env(tmp_path),
                            start_new_session=True)
    done.wait(timeout=10)
    with build_registry.owned_by("editor-c"):
        build_registry.started(done)
    build_registry.finished(done)
    assert build_registry.cancel("editor-c") == 0


def test_the_editor_ends_its_previous_build_before_a_new_one():
    from pathlib import Path

    source = Path(__file__).resolve().parents[1].joinpath(
        "delfin", "dashboard", "structure_editor.py").read_text(encoding="utf-8")
    assert source.count("_build_registry.cancel(submit_scope_id)") == 2
    assert source.count("_build_registry.owned_by(submit_scope_id)") == 2


def test_on_a_login_node_rxembed_builds_its_default_polyhedron(cluster, monkeypatch):
    from delfin.dashboard import structure_editor

    monkeypatch.setattr(hpc_guard, "on_login_node", lambda env=None: True)
    assert structure_editor.login_node_shapes("rxembed") == {"geometries": "default"}
    assert structure_editor.login_node_shapes("molassembler") == {"shapes": "default"}
    assert structure_editor.login_node_shapes("mecobi") is None
    seen = {}
    from delfin.common import external_builders
    monkeypatch.setattr(external_builders, "build_frames",
                        lambda tool, smiles, options=None: seen.update(options=options) or ([], None))
    structure_editor._run_external_build("C", "rxembed")
    assert seen["options"] == {"geometries": "default"}
    monkeypatch.setattr(hpc_guard, "on_login_node", lambda env=None: False)
    assert structure_editor.login_node_shapes("rxembed") is None

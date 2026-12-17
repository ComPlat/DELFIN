"""A MANTA build on a login node gives the same bytes as anywhere else.

MANTA's determinism is a claim of the paper: one SMILES, one manifold, byte
for byte. Since the login-node builds (delfin.hpc_guard.login_build_env) a
build started on a login node runs with one core: one process worker, one
thread worker, one BLAS / OpenMP thread. The limits may change how long a
build takes, never what it builds. This file builds one small complex
through the one entry point every caller uses
(delfin.common.manta_build.run_isomers_isolated) once as on a workstation
and once as on a login node, and compares every frame byte for byte. Off a
login node login_build_env() adds nothing to the build's environment.
"""

from __future__ import annotations

import os
import subprocess
from pathlib import Path

import pytest

from conftest import child_env

from delfin import hpc_guard
from delfin.agent import calc_policy
from delfin.common import manta_build

_ROOT = Path(__file__).resolve().parents[1]

#: Small and fast (about 8 s): a square-planar Ni complex, its two isomers
#: and their conformers, 16 frames.
_SMILES = "Cl[Ni](Cl)(N)N"


def _pretend_host_kind(monkeypatch, kind):
    monkeypatch.setattr(calc_policy, "host_kind", lambda env=None: kind)


def _only_child_env(monkeypatch, tmp_path):
    """The build sees child_env and no construction switch of the shell, and
    none of the login limits unless the build itself adds them."""
    env = {k: v for k, v in child_env(tmp_path).items()
           if not k.startswith("DELFIN_") or k == "DELFIN_SCRATCH_STATE"}
    for name in hpc_guard.LOGIN_BUILD_ENV:
        env.pop(name, None)
    env["PYTHONPATH"] = str(_ROOT) + (os.pathsep + env["PYTHONPATH"]
                                      if env.get("PYTHONPATH") else "")
    for name in list(os.environ):
        if name not in env:
            monkeypatch.delenv(name)
    for name, value in env.items():
        monkeypatch.setenv(name, value)


def _frames_and_child_env(monkeypatch):
    """Build _SMILES; the frames and the environment the build child got."""
    seen = {}
    real = subprocess.Popen

    def spy(*args, env=None, **kw):
        seen.update(env or {})
        return real(*args, env=env, **kw)

    with monkeypatch.context() as m:
        m.setattr(manta_build.subprocess, "Popen", spy)
        results, error = manta_build.run_isomers_isolated(_SMILES, {}, timeout=600)
    assert error is None, error
    assert results, "the build gave no frame"
    return results, seen


def test_off_a_login_node_the_build_env_gains_nothing(monkeypatch):
    for kind in ("workstation", "slurm_job"):
        _pretend_host_kind(monkeypatch, kind)
        assert hpc_guard.login_build_env() == {}
    _pretend_host_kind(monkeypatch, "login_node")
    assert hpc_guard.login_build_env() == hpc_guard.LOGIN_BUILD_ENV


def test_a_manta_build_is_byte_identical_on_a_login_node(monkeypatch, tmp_path):
    _only_child_env(monkeypatch, tmp_path)
    # Fewer UFF worker processes than inputs, as on a 4-core CI runner: a
    # worker then minimises several inputs in turn, and Open Babel's per-process
    # set-up shortcut made the bytes depend on which input came first.
    monkeypatch.setenv("DELFIN_MAX_PROCESS_WORKERS", "2")
    expected = dict(os.environ, PYTHONHASHSEED=manta_build.HASH_SEED)

    _pretend_host_kind(monkeypatch, "workstation")
    off, off_env = _frames_and_child_env(monkeypatch)
    assert off_env == expected, "off a login node the build env must be the caller's"

    _pretend_host_kind(monkeypatch, "login_node")
    on, on_env = _frames_and_child_env(monkeypatch)
    assert on_env == dict(expected, **hpc_guard.LOGIN_BUILD_ENV)

    assert [label for _xyz, label in on] == [label for _xyz, label in off]
    for i, (a, b) in enumerate(zip(off, on)):
        assert a[0] == b[0], f"frame {i} ({a[1]}) differs on a login node"
    assert on == off


@pytest.mark.parametrize("kind", ["workstation", "login_node"])
def test_a_build_that_times_out_says_so(monkeypatch, kind):
    """The timeout path of run_isomers_isolated, on either host."""
    _pretend_host_kind(monkeypatch, kind)

    class _Hung:
        pid = 0
        args = ()
        returncode = None

        def __init__(self, *a, **k):
            pass

        def communicate(self, input=None, timeout=None):
            raise subprocess.TimeoutExpired("build", timeout)

    killed = []
    monkeypatch.setattr(manta_build.subprocess, "Popen", _Hung)
    monkeypatch.setattr(manta_build, "kill_process_group", killed.append)
    monkeypatch.setattr(hpc_guard, "is_stopped", lambda pid, *a, **k: False)
    results, error = manta_build.run_isomers_isolated("C", {}, timeout=0.01)
    assert results == [] and error == "Subprocess timed out after 0.01s"
    assert len(killed) == 1

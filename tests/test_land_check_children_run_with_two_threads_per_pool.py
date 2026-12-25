"""Every process the land check starts runs with its thread pools pinned.

Measured 2026-12-21: a land-check test child inherited no thread limit, and an
optimiser in it sized its OpenMP/BLAS pools to the host -- 384 threads on a
384-core shared server, beside other duties doing the same. The one way the
land check executes branch code, ``land.run_branch_code``, now hands the cage
``OMP_NUM_THREADS``, ``OPENBLAS_NUM_THREADS``, ``MKL_NUM_THREADS`` and
``NUMEXPR_NUM_THREADS`` of 2; a value the caller passes on purpose wins.
"""

from __future__ import annotations

import subprocess

import pytest

from delfin.agent.swarm import branch_cage, land

PINS = ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS",
        "NUMEXPR_NUM_THREADS")


@pytest.fixture
def child_env(monkeypatch):
    """The environment the cage would give the command: ``branch_cage.run``'s
    own ``scrub_env`` over the variables ``run_branch_code`` hands it."""
    for name in PINS:
        monkeypatch.delenv(name, raising=False)
    seen: list[dict] = []

    def fake_run(cmd, *, env=None, **kw):
        seen.append(branch_cage.scrub_env(env))
        return subprocess.CompletedProcess(cmd, 0, "", "")
    monkeypatch.setattr(branch_cage, "run", fake_run)
    return seen


def test_a_land_check_child_gets_two_threads_per_pool(child_env, tmp_path):
    """Red on main: the child's environment held no thread limit at all."""
    land.run_branch_code(["python", "-c", "pass"], tmp_path)
    [env] = child_env
    assert {n: env.get(n) for n in PINS} == {n: "2" for n in PINS}


def test_the_callers_own_value_wins(child_env, tmp_path):
    land.run_branch_code(["python", "-c", "pass"], tmp_path,
                         env={"OMP_NUM_THREADS": "1", "DELFIN_OPI_REQUIRED": "1"})
    [env] = child_env
    assert env["OMP_NUM_THREADS"] == "1"
    assert env["MKL_NUM_THREADS"] == "2"
    assert env["DELFIN_OPI_REQUIRED"] == "1"


def test_the_pins_reach_a_real_caged_child(tmp_path, monkeypatch):
    """Through the real cage, where this host can build one."""
    ok, why = branch_cage.available()
    if not ok:
        pytest.skip(f"no cage on this host: {why}")
    for name in PINS:
        monkeypatch.delenv(name, raising=False)
    import sys
    done = land.run_branch_code(
        [sys.executable, "-c",
         "import os; print(','.join(os.environ.get(n, '-') for n in "
         f"{PINS!r}))"], tmp_path, timeout=120)
    assert done.stdout.strip() == "2,2,2,2", (done.returncode, done.stderr[-400:])

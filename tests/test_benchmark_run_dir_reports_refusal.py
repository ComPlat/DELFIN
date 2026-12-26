"""The benchmark's run dir creation keeps its step-over contract.

RED ON MAIN (origin/main): ``benchmark.write_run`` calls
``state_paths.ensure_dir_strict`` there; this pin is on the strict
variant's role in the step-over, and on origin/main the call is a bare
``mkdir`` + ``chmod``, so the sentinel the test installs never fires and
the refusal never reaches the caller — the test fails there with
``refused`` empty (scratch/red_m4.log).

Control on both trees: an ordinary run writes owner-only and no refusal.
"""
from __future__ import annotations

import os
import stat
from pathlib import Path

import pytest

from delfin.agent import benchmark as B


def _mode(path) -> int:
    return stat.S_IMODE(os.stat(str(path)).st_mode)


@pytest.fixture()
def group_umask():
    old = os.umask(0o002)
    try:
        yield
    finally:
        os.umask(old)


@pytest.fixture()
def fresh_home(tmp_path, monkeypatch):
    home = tmp_path / "home"
    home.mkdir()
    monkeypatch.setattr(Path, "home", classmethod(lambda cls: home))
    monkeypatch.setenv("HOME", str(home))
    (home / ".delfin").mkdir()
    return home


def test_a_refused_run_dir_is_reported_not_swallowed(
        group_umask, fresh_home, monkeypatch, capsys):
    """write_run must step over a refused directory THROUGH the raising
    variant: the sentinel stands in for ensure_dir_strict and proves the
    call is the one the except-block depends on. With the never-raising
    wrapper in that line instead, the sentinel is bypassed, the refusal is
    swallowed, and this test fails: the run 'succeeds' where the contract
    says it must be reported."""
    runs = fresh_home / ".delfin" / "benchmark_runs"
    monkeypatch.delenv("DELFIN_SCRATCH_STATE", raising=False)
    monkeypatch.setattr(B, "_DEFAULT_RUNS_DIR", runs)

    def _refused(path, *a, **kw):
        raise OSError(13, "Permission denied")

    monkeypatch.setattr(B._state_paths, "ensure_dir_strict", _refused)
    with pytest.raises(OSError, match="could not be written anywhere") as exc:
        B.write_run([], model="m")
    # The refusal names the directory: it is said, not swallowed.
    assert "benchmark_runs" in str(exc.value)


def test_an_ordinary_run_still_writes_owner_only(
        group_umask, fresh_home, monkeypatch):
    """Control on the move, red on origin/main.

    Green here: write_run reaches the owner's strict variant, so the
    sentinel fires and the run dir plus ~/.delfin read back 0o700.
    Red on origin/main: write_run's mkdir is a bare mkdir + chmod, the
    sentinel never fires, and ~/.delfin keeps the fixture's group umask
    (0o775) — the assertions below fail there for that reason.
    """
    runs = fresh_home / ".delfin" / "benchmark_runs"
    monkeypatch.delenv("DELFIN_SCRATCH_STATE", raising=False)
    monkeypatch.setattr(B, "_DEFAULT_RUNS_DIR", runs)
    fired = []

    real_strict = B._state_paths.ensure_dir_strict

    def _sentinel(path, *args, **kwargs):
        fired.append(Path(path))
        return real_strict(path, *args, **kwargs)

    monkeypatch.setattr(B._state_paths, "ensure_dir_strict", _sentinel)
    out = B.write_run([], model="m")
    assert out.exists()
    assert fired, "write_run never reached the owner's strict variant"
    assert _mode(runs) == 0o700
    assert _mode(fresh_home / ".delfin") == 0o700

"""The metrics rollup must see what the scheduler says, like every other read.

``_runtime.py``'s module docstring promises: "Every non-terminal slurm-backed
record is therefore reconciled against ``sacct`` when it is read."  The read
path that keeps that promise is ``Runtime.get`` / ``Runtime.list_runs``.
``aggregate_runs`` read ``RunStore.list()`` directly, so a slurm-backed run
whose job died — unknown to the scheduler past the absent-grace, or COMPLETED
without ever writing a result, both of which ``_reconcile_slurm_record`` turns
into FAILED — was counted as ``running`` in the metrics forever, and its
elapsed time kept being added to the totals.

No real queue is touched here; the scheduler probe is the same injection seam
(``_runtime._slurm_query``) the runtime's own tests use.
"""

from __future__ import annotations

import time

import pytest

from delfin.tools import _runtime as rt
from delfin.tools._metrics import aggregate_runs


@pytest.fixture
def store(tmp_path) -> rt.RunStore:
    return rt.RunStore(tmp_path / "runs")


def _slurm_record_gone_past_grace(store: rt.RunStore, rid: str = "deadrun") -> rt.RunRecord:
    """A slurm-backed RUNNING record whose job the scheduler no longer knows,
    absent since well past the grace window, with 10 s of elapsed time."""
    rec = rt.RunRecord(
        id=rid, kind="application", name="opt", created_at=rt._now(),
        status=rt.RunStatus.RUNNING.value, work_dir="/tmp/wd",
        metrics={"cores": 4, "backend": "slurm", "slurm_job_id": "9" + rid[-1] * 3,
                 "elapsed_s": 10.0,
                 "slurm_absent_since": time.time() - rt._SLURM_ABSENT_GRACE_S - 60},
    )
    store.save(rec)
    return rec


def _answer(state, monkeypatch):
    monkeypatch.setattr(rt, "_slurm_query", lambda job_id: state)


def test_the_rollup_counts_a_dead_slurm_run_as_failed(store, monkeypatch):
    """Red on the base: store.list() bypasses the reconciliation the read
    path promises, so these records were counted 'running' for ever."""
    _slurm_record_gone_past_grace(store, "deadrun")
    _slurm_record_gone_past_grace(store, "deadtwo")
    _answer("", monkeypatch)          # scheduler does not know the ids

    m = aggregate_runs(store)

    assert m["by_status"].get("running", 0) == 0, (
        "a run the scheduler forgot past the grace is not running; "
        f"rollup said {m['by_status']}"
    )
    assert m["by_status"].get("failed", 0) == 2
    assert m["by_application"]["opt"]["success_rate"] == 0.0


def test_the_rollup_persists_the_reconciled_status(store, monkeypatch):
    """The rollup goes through the same reader as Runtime.list_runs, so the
    reconciled FAILED is written back — the next reader sees it too."""
    _slurm_record_gone_past_grace(store)
    _answer("", monkeypatch)

    aggregate_runs(store)

    rec = store.get("deadrun")
    assert rec.status == rt.RunStatus.FAILED.value
    # The reconciled record must also carry WHY it failed — the fold writes
    # the scheduler's verdict into error only when there is one.
    assert rec.error and "unknown to the scheduler" in rec.error, (
        f"reconcile lost the failure reason: error={rec.error!r}")


# --- control: passes on base AND branch (no scheduler involved) -----------


def test_a_finished_local_run_counts_without_the_scheduler(store, monkeypatch):
    """A local (no job id) record must count identically on both sides —
    this guards that the fix did not start *requiring* a scheduler."""
    def _boom(job_id):
        raise AssertionError("local runs must not query the scheduler")
    monkeypatch.setattr(rt, "_slurm_query", _boom)
    store.save(rt.RunRecord(
        id="okrun", kind="application", name="sp", created_at=rt._now(),
        status=rt.RunStatus.SUCCESS.value, work_dir="/tmp/wd",
        metrics={"cores": 1, "backend": "local", "elapsed_s": 2.5},
    ))

    m = aggregate_runs(store)

    assert m["total_runs"] == 1
    assert m["by_status"] == {"success": 1}
    assert m["total_elapsed_s"] == 2.5
    assert m["by_application"]["sp"]["success_rate"] == 1.0

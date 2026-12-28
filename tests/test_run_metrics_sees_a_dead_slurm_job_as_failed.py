"""Run metrics count a dead slurm job as failed, not as running forever.

``_runtime`` reconciles a non-terminal slurm-backed record against ``sacct``
"when it is read".  ``aggregate_runs`` read the store through
``RunStore.list()`` directly, which returns the raw JSON: the reconciling
verdict never reached the rollup, so a job whose scheduler entry vanished
past the 900 s grace stayed in ``by_status['running']`` for good.

No queue is touched: the scheduler probe is replaced with a fixed answer.
"""

from __future__ import annotations

import time

from delfin.tools import _runtime as rt
from delfin.tools._metrics import aggregate_runs


def _slurm_store(tmp_path, *, status=rt.RunStatus.RUNNING.value,
                 absent_since=None):
    store = rt.RunStore(tmp_path / "runs")
    metrics = {"backend": "slurm", "slurm_job_id": "4711", "elapsed_s": 12.0}
    if absent_since is not None:
        metrics["slurm_absent_since"] = absent_since
    store.save(rt.RunRecord(
        id="dead1", kind="application", name="opt", created_at="t0",
        work_dir="w", status=status, metrics=metrics,
    ))
    return store


def test_a_slurm_job_unknown_past_the_grace_is_counted_failed(tmp_path,
                                                              monkeypatch):
    monkeypatch.setattr(rt, "_slurm_query", lambda job_id: "")
    store = _slurm_store(tmp_path, absent_since=time.time() - 10_000)

    summary = aggregate_runs(store)

    assert summary["by_status"].get("failed") == 1, (
        "a job absent from sacct past the grace window is judged gone by "
        f"the reconciling reader; the rollup saw {summary['by_status']}")
    assert summary["by_status"].get("running", 0) == 0


def test_a_completed_job_without_a_result_is_counted_failed(tmp_path,
                                                             monkeypatch):
    monkeypatch.setattr(rt, "_slurm_query", lambda job_id: "COMPLETED")
    store = _slurm_store(tmp_path, status=rt.RunStatus.RUNNING.value)

    summary = aggregate_runs(store)

    assert summary["by_status"].get("failed") == 1
    assert summary["by_status"].get("running", 0) == 0


def test_a_live_slurm_job_is_still_counted_running(tmp_path, monkeypatch):
    """Control: a job the scheduler still reports as RUNNING stays running."""
    monkeypatch.setattr(rt, "_slurm_query", lambda job_id: "RUNNING")
    store = _slurm_store(tmp_path, status=rt.RunStatus.RUNNING.value)

    summary = aggregate_runs(store)

    assert summary["by_status"].get("running") == 1
    assert summary["total_runs"] == 1
    app = summary["by_application"]["opt"]
    assert app["count"] == 1 and app["elapsed_s"] == 12.0

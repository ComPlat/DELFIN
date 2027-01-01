"""Two writers on one run record both keep their update.

``RunStore`` persisted a whole ``RunRecord`` per run with a read-modify-write
cycle whose lock covered only the write: ``get`` decoded a fresh copy,
``save`` took a ``threading.Lock`` around the atomic write, and everything in
between ran unlocked.  Writers reach one record concurrently -- the payload
thread's ``_append_event`` (called by the pipeline's step callback), a
reconciling read (``_reconcile_slurm_record``), and the compute node's
``execute_run`` -- so two of them interleaved lost whichever update saved
first.

These tests drive the product's own writer (``Runtime._append_event``, reached
from the pipeline callback) and its reconciling reader from two real
processes, and count the events that survive.
"""

from __future__ import annotations

import subprocess
import sys
from pathlib import Path

from conftest import child_env

from delfin.tools import _runtime as rt

PROCS, WRITES = 2, 25

_CHILD_APPEND = """
import sys
sys.path.insert(0, {root!r})
from delfin.tools._runtime import RunStore, Runtime

store = RunStore(sys.argv[1])
runtime = Runtime(store)
tag = sys.argv[2]
n = int(sys.argv[3])
run_id = sys.argv[4]
for i in range(n):
    runtime._append_event(run_id, "step_finished",
                          {{"step": f"{{tag}}-{{i:03d}}", "ok": True,
                            "elapsed_s": 0.0}})
"""

_CHILD_APPEND_ONLY = """
import sys
sys.path.insert(0, {root!r})
from delfin.tools._runtime import RunStore, Runtime

store = RunStore(sys.argv[1])
runtime = Runtime(store)
n = int(sys.argv[2])
run_id = sys.argv[3]
for i in range(n):
    runtime._append_event(run_id, "step_finished",
                          {{"step": f"solo-{{i:03d}}", "ok": True,
                            "elapsed_s": 0.0}})
"""


def _seed(store: rt.RunStore, run_id: str = "run1") -> None:
    store.save(rt.RunRecord(id=run_id, kind="application", name="app",
                            created_at="t0", work_dir="w"))


def _run_two_writers(store: rt.RunStore, run_id: str, root: Path,
                     home: Path) -> None:
    code = _CHILD_APPEND.format(root=str(root))
    children = [
        subprocess.Popen([sys.executable, "-c", code, str(store.base),
                          f"p{k}", str(WRITES), run_id], env=child_env(home))
        for k in range(PROCS)
    ]
    for child in children:
        assert child.wait(timeout=120) == 0


def test_two_processes_appending_events_keep_every_event(tmp_path):
    store = rt.RunStore(tmp_path / "runs")
    _seed(store)
    root = Path(__file__).resolve().parent.parent

    _run_two_writers(store, "run1", root, tmp_path)

    rec = store.get("run1")
    assert rec is not None
    steps = [e.get("step") for e in rec.events if e.get("event") == "step_finished"]
    assert len(steps) == PROCS * WRITES, (
        f"{PROCS * WRITES} events were appended by two processes; "
        f"{len(steps)} survived")
    assert len(set(steps)) == PROCS * WRITES


def test_one_process_appending_events_keeps_every_event(tmp_path):
    """Control: the single-writer path this change must not alter."""
    store = rt.RunStore(tmp_path / "runs")
    _seed(store, "run2")
    root = Path(__file__).resolve().parent.parent
    code = _CHILD_APPEND_ONLY.format(root=str(root))
    child = subprocess.run(
        [sys.executable, "-c", code, str(store.base), str(WRITES), "run2"],
        env=child_env(tmp_path),
    )
    assert child.returncode == 0

    rec = store.get("run2")
    steps = [e.get("step") for e in rec.events if e.get("event") == "step_finished"]
    assert len(steps) == WRITES
    assert all(e["ok"] for e in rec.events if e.get("event") == "step_finished")


def test_a_reconciling_read_does_not_drop_an_appended_event(tmp_path,
                                                            monkeypatch):
    """The named reachable collision: an event landing inside a reconcile.

    A slurm-backed record is reconciled on every read.  The older code let
    the payload thread append a step event while the reconcile held a copy
    taken earlier and then wrote that copy back -- the append was gone.
    Here the scheduler probe itself fires an append, which is exactly the
    window the reconcile's stale copy covered.
    """
    store = rt.RunStore(tmp_path / "runs")
    store.save(rt.RunRecord(
        id="run3", kind="application", name="app", created_at="t0",
        work_dir="w", status=rt.RunStatus.PENDING.value,
        metrics={"backend": "slurm", "slurm_job_id": "4711"},
    ))
    runtime = rt.Runtime(store)

    def probe_fires_an_append(job_id):
        runtime._append_event("run3", "step_finished",
                              {"step": "landed-mid-reconcile", "ok": True})
        return "RUNNING"

    monkeypatch.setattr(rt, "_slurm_query", probe_fires_an_append)

    rec = runtime.get("run3")

    steps = [e.get("step") for e in rec.events if e.get("event") == "step_finished"]
    assert "landed-mid-reconcile" in steps, (
        "the reconciling read rewrote the record and lost the event that "
        "landed while it was deciding")
    assert rec.metrics.get("slurm_state") == "RUNNING"

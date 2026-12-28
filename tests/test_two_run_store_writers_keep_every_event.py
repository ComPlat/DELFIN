"""Two writers must not lose each other's events.

``RunStore`` persisted a record as a read-modify-write of the WHOLE JSON file
while its lock covered only the write.  Several independent writers exist —
the payload thread appending per-step events (``Runtime._append_event``),
``_reconcile_slurm_record`` rewriting the record on any read,
``Runtime.cancel`` appending the cancel-requested event, ``execute_run`` on
the compute node — and whichever read stale state before the other's save
overwrote it wholesale: the loser's event vanished without a trace.

The fix is ``RunStore.update(run_id, mutate)``, which holds the thread lock
AND the repository's cross-process file lock (``delfin.agent.file_lock``)
across the whole get→mutate→save cycle, with every writer routed through it.

The test spawns two real processes appending to one record through the
writer the finding names.  To make the lost update reproducible rather than
incidental, each child widens the read-modify-write window with a delay
AFTER the read — a delay that exists on both sides of the fix: on the base
the read is outside the lock, so the two writers interleave and events are
lost; on the branch the whole cycle is inside the lock, so the delay merely
serialises them and every event survives.
"""

from __future__ import annotations

import subprocess
import sys
import time

import pytest

from delfin.tools import _runtime as rt

N_EVENTS = 15
SLOW_GET_S = 0.05

_CHILD = """
import sys, time
from delfin.tools._runtime import RunStore, Runtime

store_dir, run_id, worker = sys.argv[1], sys.argv[2], sys.argv[3]
runtime = Runtime(store=RunStore(store_dir))

orig_get = RunStore.get
def slow_get(self, rid):
    rec = orig_get(self, rid)
    time.sleep({sleep})          # widen the read-modify-write window
    return rec
RunStore.get = slow_get

print("ready", flush=True)
for i in range({n}):
    runtime._append_event(run_id, "step_finished", {{"w": worker, "i": i}})
print("done", flush=True)
"""


@pytest.fixture
def seeded(tmp_path):
    store = rt.RunStore(tmp_path / "runs")
    store.save(rt.RunRecord(id="race", kind="application", name="x",
                            created_at=rt._now()))
    return store


def _spawn(store_dir, worker, tmp_path):
    import os
    from pathlib import Path as _P

    script = tmp_path / f"child_{worker}.py"
    script.write_text(_CHILD.format(n=N_EVENTS, sleep=SLOW_GET_S))
    env = dict(os.environ)
    root = str(_P(rt.__file__).resolve().parents[2])   # repo root of this delfin
    env["PYTHONPATH"] = root + os.pathsep + env.get("PYTHONPATH", "")
    return subprocess.Popen(
        [sys.executable, str(script), str(store_dir), "race", worker],
        stdout=subprocess.PIPE, text=True, cwd=str(tmp_path), env=env,
    )


def test_two_processes_appending_keep_every_event(seeded, tmp_path):
    """Red on base: the second writer's save drops the first's events."""
    a = _spawn(seeded.base, "A", tmp_path)
    b = _spawn(seeded.base, "B", tmp_path)
    try:
        for p in (a, b):                      # start together, after seeding
            line = p.stdout.readline()
            assert line.strip() == "ready", line
        deadline = time.monotonic() + 120
        for p in (a, b):
            p.wait(timeout=max(1, int(deadline - time.monotonic())))
            assert p.returncode == 0
    finally:
        for p in (a, b):
            if p.poll() is None:
                p.kill()

    events = seeded.get("race").events
    got = [(e.get("w"), e.get("i")) for e in events if e.get("event") == "step_finished"]
    missing = [(w, i) for w in ("A", "B") for i in range(N_EVENTS) if (w, i) not in got]
    assert not missing, (
        f"{len(missing)} of {2 * N_EVENTS} events were lost to the "
        f"unlocked read-modify-write; missing: {missing[:8]}"
    )


def test_sequential_appends_all_survive(seeded):
    """Control (passes on base AND branch): one writer, no race, nothing lost
    — the fix must not break the plain path."""
    runtime = rt.Runtime(store=seeded)
    for i in range(10):
        runtime._append_event("race", "tick", {"i": i})
    assert seeded.get("race").events[-1]["i"] == 9
    assert len([e for e in seeded.get("race").events if e["event"] == "tick"]) == 10


def test_a_cancel_request_is_written_as_an_event_by_the_shared_writer(
        seeded, monkeypatch):
    """Runtime.cancel is one of the record writers the finding names: after a
    successful scancel it must append the cancel-requested event through the
    same critical section — even though the run is NOT done yet (the event
    guard fires on the open record, not on a finished one)."""
    seeded.save(rt.RunRecord(id="race", kind="application", name="x",
                             created_at=rt._now(),
                             metrics={"backend": "slurm",
                                      "slurm_job_id": "4242"}))
    monkeypatch.setattr("shutil.which", lambda name: "/usr/bin/scancel")

    class _Proc:
        returncode = 0
        stdout = ""
        stderr = ""

    monkeypatch.setattr("subprocess.run", lambda *a, **kw: _Proc())
    # Scheduler still says RUNNING: the record stays open — the event must
    # still have been written.
    monkeypatch.setattr(rt, "_slurm_query", lambda job_id: "RUNNING")

    ok = rt.Runtime(store=seeded).cancel("race")

    assert ok is True
    events = [e.get("event") for e in seeded.get("race").events]
    assert "slurm_cancel_requested" in events, (
        f"cancel did not persist its event; events={events}")


def test_a_busy_record_lock_leaves_a_read_unreconciled(tmp_path, monkeypatch):
    """A plain read whose reconcile cannot take the record lock answers with
    the record it has instead of raising out of list/get."""
    from delfin.tools import _runtime as rt
    store = rt.RunStore(tmp_path)
    rec = rt.RunRecord(id="r1", kind="application", name="n",
                       status=rt.RunStatus.RUNNING.value,
                       metrics={"backend": "slurm", "slurm_job_id": "42"})
    store.save(rec)

    def busy(*a, **k):
        raise TimeoutError("state lock busy")

    monkeypatch.setattr(store, "update", busy)
    monkeypatch.setattr(rt, "_slurm_query", lambda job_id: "COMPLETED")
    got = rt._reconcile_slurm_record(store.get("r1"), store)
    assert got.id == "r1" and got.status == rt.RunStatus.RUNNING.value


def test_a_relative_geometry_path_travels_absolute(tmp_path, monkeypatch):
    from pathlib import Path
    from delfin.tools import _runtime as rt
    (tmp_path / "start.xyz").write_text("1\n\nH 0 0 0\n")
    monkeypatch.chdir(tmp_path)
    assert rt._portable_geometry("start.xyz") == str(tmp_path.resolve() / "start.xyz")
    assert rt._portable_geometry(Path("start.xyz")) == str(tmp_path.resolve() / "start.xyz")
    inline = "1\n\nH 0 0 0\n"
    assert rt._portable_geometry(inline) == inline
    assert rt._portable_geometry("missing.xyz") == "missing.xyz"

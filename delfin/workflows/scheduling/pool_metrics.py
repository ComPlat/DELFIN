"""What the core pool did, written down while it happens.

One JSON line per event in ``pool_events_<stamp>.jsonl`` in the run
directory: a job submitted, started (with its wait), ended (with its CPU
time), cancelled, and a heartbeat every minute with the pool's load and the
CPU efficiency of the cores it holds. A stalled run -- /home hanging, a
SIGSTOP, an overbooked node -- shows afterwards as heartbeats with cores
held and an efficiency near zero, which the run log alone cannot tell from
slow computing.

The lines are written by a writer thread of their own: a job thread or the
scheduler never waits for the disk.
"""

from __future__ import annotations

import json
import os
import queue
import threading
import time
from pathlib import Path
from typing import Any, Dict, Iterable, Optional, Tuple

from delfin.common.logging import get_logger

logger = get_logger(__name__)

_STOP = object()


class PoolEventLog:
    """Appends pool events as JSON lines to one file, from a writer thread."""

    def __init__(self, path: Path) -> None:
        self.path = Path(path)
        self._queue: "queue.SimpleQueue[Any]" = queue.SimpleQueue()
        self._thread: Optional[threading.Thread] = None
        self._start_lock = threading.Lock()
        self._stopped = False
        #: True once an event was queued (the file exists or is about to).
        self.started = False

    def record_event(self, kind: str, **fields: Any) -> None:
        """Queue one event; never blocks on the disk."""
        if self._stopped:
            return
        entry = {"event": kind, "t": round(time.time(), 3)}
        entry.update(fields)
        self._queue.put(entry)
        self.started = True
        if self._thread is None:
            with self._start_lock:
                if self._thread is None:
                    self._thread = threading.Thread(
                        target=self._writer_loop, name="delfin-pool-events", daemon=True)
                    self._thread.start()

    def stop_writer(self, timeout: float = 5.0) -> None:
        """Write what is queued and stop the writer thread."""
        if self._stopped:
            return
        self._stopped = True
        if self._thread is not None:
            self._queue.put(_STOP)
            self._thread.join(timeout=timeout)

    def _writer_loop(self) -> None:
        try:
            self.path.parent.mkdir(parents=True, exist_ok=True)
        except OSError:
            pass
        while True:
            entry = self._queue.get()
            if entry is _STOP:
                return
            batch = [entry]
            while True:  # write what has piled up in one go
                try:
                    more = self._queue.get_nowait()
                except queue.Empty:
                    break
                if more is _STOP:
                    self._append_lines(batch)
                    return
                batch.append(more)
            self._append_lines(batch)

    def _append_lines(self, batch) -> None:
        try:
            with open(self.path, "a", encoding="utf-8") as fh:
                for entry in batch:
                    fh.write(json.dumps(entry, default=str) + "\n")
        except OSError as exc:
            logger.debug("Could not write pool events to %s: %s", self.path, exc)


def tree_cpu_seconds(pid: Optional[int] = None, proc_root: str = "/proc") -> Optional[float]:
    """CPU seconds (user + system) of a process and everything it started.

    The process's own ``utime + stime`` plus ``cutime + cstime`` (children it
    has reaped), plus the same for every live descendant found through
    ``/proc/<pid>/task/<tid>/children``. A process counts once: a descendant's
    time moves into its parent's ``cutime`` only when it is reaped, and then
    it is no longer in the tree. ``None`` where ``/proc`` cannot say.
    """
    root = os.getpid() if pid is None else int(pid)
    tick = os.sysconf("SC_CLK_TCK") if hasattr(os, "sysconf") else 100
    total, seen, todo = 0, set(), [root]
    while todo:
        p = todo.pop()
        if p in seen:
            continue
        seen.add(p)
        try:
            with open(f"{proc_root}/{p}/stat", encoding="ascii", errors="replace") as fh:
                fields = fh.read().rsplit(")", 1)[1].split()
            total += int(fields[11]) + int(fields[12]) + int(fields[13]) + int(fields[14])
        except (OSError, IndexError, ValueError):
            if p == root:
                return None
            continue
        try:
            tasks = os.listdir(f"{proc_root}/{p}/task")
        except OSError:
            tasks = []
        for tid in tasks:
            try:
                with open(f"{proc_root}/{p}/task/{tid}/children", encoding="ascii") as fh:
                    todo.extend(int(x) for x in fh.read().split())
            except (OSError, ValueError):
                continue
    return total / float(tick)


def process_start_ticks(pid: int, proc_root: str = "/proc") -> Optional[int]:
    """When a process started (clock ticks after boot): with the pid, its identity.

    A pid is reused once its process is gone; (pid, start) is not.
    """
    try:
        with open(f"{proc_root}/{int(pid)}/stat", encoding="ascii", errors="replace") as fh:
            return int(fh.read().rsplit(")", 1)[1].split()[19])
    except (OSError, IndexError, ValueError):
        return None


def loadavg1() -> Optional[float]:
    """The 1-minute load average, or None."""
    try:
        return round(os.getloadavg()[0], 2)
    except (OSError, AttributeError):
        return None


def wait_percentiles(waits: Iterable[float]) -> Tuple[Optional[float], Optional[float]]:
    """Median and 95th percentile of the waits (seconds), or (None, None)."""
    values = sorted(float(w) for w in waits)
    if not values:
        return None, None
    mid = len(values) // 2
    median = values[mid] if len(values) % 2 else 0.5 * (values[mid - 1] + values[mid])
    p95 = values[min(len(values) - 1, int(round(0.95 * (len(values) - 1))))]
    return median, p95


def core_efficiency(cpu_delta_s: Optional[float], interval_s: float, cores_held: int) -> Optional[float]:
    """CPU seconds used per core-second held over an interval (1.0 = busy)."""
    if cpu_delta_s is None or interval_s <= 0 or cores_held <= 0:
        return None
    return round(max(0.0, cpu_delta_s) / (interval_s * cores_held), 3)


def submit_fields(job: Any) -> Dict[str, Any]:
    """The request of a job, as written in its submit event."""
    return {
        "job_id": job.job_id,
        "cores_min": job.cores_min,
        "cores_optimal": job.cores_optimal,
        "cores_max": job.cores_max,
        "memory_mb": job.memory_mb,
    }

"""Dynamic Core Pool Management for optimal resource utilization."""

import logging
import math
import sys
import threading
import time
import queue
from contextlib import contextmanager
from concurrent.futures import ThreadPoolExecutor, Future
from pathlib import Path
from typing import Dict, Iterable, List, Optional, Any, Callable
from dataclasses import dataclass, field
from enum import Enum
from itertools import count

from delfin.common.logging import get_logger
from delfin.cleanup import _collect_orca_processes, _terminate_process_groups
from delfin.workflows.scheduling import pool_metrics as _pm

logger = get_logger(__name__)

# Thread-local storage for tracking current job context
_job_context = threading.local()

# Log records made while a thread holds the pool lock wait here and are
# written when it releases the lock. A log write can block -- a stalled
# /home, a full pipe -- and under the lock it stopped the whole scheduler,
# completion callbacks included, and widened every race window.
_deferred_logs = threading.local()


def _pool_log(level: int, msg: str, *args: Any, **kwargs: Any) -> None:
    """Log for the pool: written now, or after the pool lock if a thread holds it."""
    buffer = getattr(_deferred_logs, "records", None)
    if buffer is None:
        kwargs.setdefault("stacklevel", 2)  # funcName/lineno of the caller
        logger.log(level, msg, *args, **kwargs)
        return
    if not logger.isEnabledFor(level):
        return
    # The record is made now -- caller, line, time and thread are this
    # call's -- and only handed to the handlers after the lock.
    exc_info = kwargs.get("exc_info")
    if exc_info is True:
        exc_info = sys.exc_info()
    elif isinstance(exc_info, BaseException):
        exc_info = (type(exc_info), exc_info, exc_info.__traceback__)
    caller = sys._getframe(1)
    buffer.append(logger.makeRecord(
        logger.name, level, caller.f_code.co_filename, caller.f_lineno, msg, args,
        exc_info or None, caller.f_code.co_name, kwargs.get("extra")))


@contextmanager
def _deferring_logs():
    """Collect _pool_log records in this block; write them when the outermost one ends."""
    outermost = getattr(_deferred_logs, "records", None) is None
    if outermost:
        _deferred_logs.records = []
    try:
        yield
    finally:
        if outermost:
            records, _deferred_logs.records = _deferred_logs.records, None
            for record in records:
                try:
                    logger.handle(record)
                except Exception:  # noqa: BLE001 -- logging must not break scheduling
                    pass


def get_current_job_id() -> Optional[str]:
    """Get the ID of the currently executing pool job (if any).

    Returns None if not currently executing within a pool job.
    """
    return getattr(_job_context, 'current_job_id', None)


def get_current_job_cores() -> Optional[int]:
    """Get the currently allocated core count for the executing pool job."""
    return getattr(_job_context, 'current_job_cores', None)


def _set_current_job_id(job_id: Optional[str]) -> None:
    """Set the current job ID in thread-local context (internal use only)."""
    _job_context.current_job_id = job_id


def _set_current_job_cores(cores: Optional[int]) -> None:
    """Set the current job core allocation in thread-local context (internal use only)."""
    _job_context.current_job_cores = cores


class JobPriority(Enum):
    HIGH = 1
    NORMAL = 2
    LOW = 3


@dataclass
class PoolJob:
    """Represents a job in the dynamic pool."""
    job_id: str
    cores_min: int          # Minimum cores needed
    cores_optimal: int      # Optimal cores for best performance
    cores_max: int          # Maximum cores that can be used
    memory_mb: int          # Memory requirement
    priority: JobPriority
    execute_func: Callable
    args: tuple
    kwargs: dict
    estimated_duration: float = 3600.0  # Default 1 hour
    max_duration: Optional[float] = None  # Max allowed duration (None = 3× estimated)
    actual_start_time: Optional[float] = None
    allocated_cores: int = 0
    retry_count: int = 0
    next_retry_time: float = 0.0
    suppress_pool_logs: bool = False
    working_dir: Optional[Path] = None  # Working directory for job-specific process tracking

    # Parent-Child Job Tracking for nested jobs
    parent_job_id: Optional[str] = None  # ID of parent job if this is a child
    child_jobs: List[str] = field(default_factory=list)  # IDs of child jobs spawned by this job
    borrowed_cores: int = 0  # Cores borrowed from parent job
    lent_cores: int = 0  # Cores lent to child jobs
    # What the job reserved from the pool itself (0 for a child running on
    # borrowed cores); released exactly once, when the job ends.
    pool_cores_reserved: int = 0
    pool_memory_reserved: int = 0
    # What the job is, declared by its submitter: 'opt', 'freq', 'sp' or None.
    # Chooses its timeout (*_timeout_hours); never guessed from job_id.
    kind: Optional[str] = None
    # When the job started on its worker thread (the timeout clock starts here).
    exec_start_time: Optional[float] = None
    # Subprocesses the job started, as (pid, start ticks), and the largest CPU
    # reading of each; cpu_clock_s is their sum (None: no reading yet).
    process_ids: List[tuple] = field(default_factory=list)
    cpu_readings: Dict[tuple, float] = field(default_factory=dict)
    cpu_clock_s: Optional[float] = None
    last_progress_time: Optional[float] = None  # Last time job showed progress

    # Starvation Prevention
    queue_time: Optional[float] = None  # When job was queued
    priority_boost: int = 0  # Number of priority levels boosted to prevent starvation


class DynamicCorePool:
    """Dynamic core pool with intelligent resource allocation."""

    #: Seconds between two heartbeat events in the metrics event log.
    HEARTBEAT_S = 60.0
    #: CPU efficiency of the held cores below which a heartbeat warns of a stall.
    STALL_EFFICIENCY = 0.05
    #: A job that uses no CPU is stopped after this many times its timeout in
    #: wall-clock seconds (blocked for good); a /home stall or SIGSTOP of
    #: hours does not reach it.
    WALL_BACKSTOP_FACTOR = 10.0

    def __init__(self, total_cores: int, total_memory_mb: int, max_jobs: int = 4, config: Optional[Dict[str, Any]] = None,
                 metrics_dir: Optional[Path] = None):
        self.total_cores = total_cores
        self.total_memory_mb = total_memory_mb
        # One executor thread for every job the pool may count as running.
        # Every job holds at least one core, so no more than total_cores jobs
        # can run at once; workflows raise max_concurrent_jobs above pal_jobs
        # (determine_effective_slots). With an executor only pal_jobs wide,
        # the pool reserved cores for jobs that sat in the executor's queue
        # with no thread to run them. Threads are created on demand.
        self._executor_width = max(1, int(total_cores), int(max_jobs))
        self.max_concurrent_jobs = max_jobs
        self._original_max_jobs = max_jobs  # Store original for adaptive parallelism

        # Configuration
        self.config = config or {}

        # Configurable timeouts (in seconds); a missing key takes its default.
        self.apply_timeout_settings(self.config)

        # Feature flags
        self.enable_adaptive_parallelism = self._parse_bool(self.config.get('enable_adaptive_parallelism', 'yes'))
        self.enable_performance_metrics = self._parse_bool(self.config.get('enable_performance_metrics', 'yes'))

        # Core allocation tracking
        self._allocated_cores = 0
        self._allocated_memory = 0
        self._lock = threading.RLock()
        self._condition = threading.Condition(self._lock)

        # Job management
        self._running_jobs: Dict[str, PoolJob] = {}
        self._job_queue = queue.PriorityQueue()
        self._completed_jobs: List[str] = []
        self._failed_jobs: List[str] = []
        # Latest outcome per job id ('completed' / 'failed'), for waiting on
        # one's own jobs (wait_for_completion(job_ids=...)).
        self._job_outcomes: Dict[str, str] = {}
        # Jobs that never ran because the pool shut down first.
        self._cancelled_jobs: List[str] = []
        self._job_counter = count()

        # Performance metrics tracking
        from collections import defaultdict
        self._job_metrics = defaultdict(list) if self.enable_performance_metrics else None
        # One metrics file per run, in the run directory (metrics_dir; the
        # global job manager passes the directory the run was started in):
        # the performance summary, rewritten as the run goes, and the event
        # log of every job and a heartbeat (pool_metrics).
        self._metrics_dir = Path(metrics_dir) if metrics_dir is not None else None
        self._wait_times: List[float] = []
        self._peak_allocated_cores = 0
        self._events: Optional[_pm.PoolEventLog] = None
        self._open_metrics_run()
        self._heartbeat_mono = time.monotonic()
        self._heartbeat_cpu = _pm.tree_cpu_seconds() if self._events is not None else None

        # Execution
        self._executor = ThreadPoolExecutor(max_workers=self._executor_width)
        self._futures: Dict[str, Future] = {}
        self._shutdown = False
        self._resource_event = threading.Event()

        # Track warnings for stuck jobs: job_id -> {warned_near_shutdown}
        self._stuck_job_warnings: Dict[str, Dict[str, bool]] = {}

        # Track accounting mismatch warnings to avoid spam: job_id -> last_warning_time
        self._accounting_warnings: Dict[str, float] = {}

        # Track jobs whose request had to be clamped to the pool capacity, and
        # jobs that kept waiting while the pool sat idle. Both are logged once
        # per job_id so the scheduler loop does not spam the run log.
        self._capacity_clamp_warnings: Dict[str, bool] = {}
        self._idle_stall_warnings: Dict[str, bool] = {}

        # Track termination attempts: job_id -> {soft_kill_time, warned_before_hard_kill}
        self._termination_state: Dict[str, Dict] = {}

        # Start resource monitor
        self._monitor_thread = threading.Thread(target=self._resource_monitor, daemon=True)
        self._monitor_thread.start()

        # Scheduler thread to react immediately to new work
        self._scheduler_thread = threading.Thread(target=self._scheduler_loop, daemon=True)
        self._scheduler_thread.start()

        _pool_log(logging.INFO, f"Dynamic Core Pool initialized: {total_cores} cores, {total_memory_mb}MB memory")

    @property
    def max_concurrent_jobs(self) -> int:
        """How many jobs the pool runs at once."""
        return self._max_concurrent_jobs

    @max_concurrent_jobs.setter
    def max_concurrent_jobs(self, value: int) -> None:
        """Set a deliberate slot limit (a workflow's choice).

        Never above the executor width: a job counted as running must have a
        thread to run on. Adaptive parallelism may lower the limit after
        failures, but it recovers only up to this deliberate value -- a
        workflow's 1 stays 1.
        """
        # A pool assembled without __init__ (tests) has no executor to bound it.
        width = getattr(self, "_executor_width", None)
        slots = max(1, int(value) if width is None else min(int(value), width))
        self._slot_target = slots
        self._max_concurrent_jobs = slots

    @contextmanager
    def _under_lock(self):
        """Hold the pool lock; log records made meanwhile are written after its release."""
        with _deferring_logs(), self._lock:
            yield

    def begin_run(self, metrics_dir: Optional[Path] = None) -> bool:
        """Start a new run on an idle pool: its own failure count and slot limit.

        Completed/failed counters, job outcomes and an adaptive slot back-off
        belonged to the process before; a second run in the same process
        (notebook, dashboard kernel, run_scheduled chain) was reported failed
        for the first run's failures. Nothing happens while jobs run or wait:
        a nested initialize must not erase the running run's failures.
        Returns True when the counters were reset.
        """
        with self._under_lock():
            if self._running_jobs or not self._job_queue.empty():
                return False
            self._completed_jobs.clear()
            self._failed_jobs.clear()
            self._cancelled_jobs.clear()
            self._job_outcomes.clear()
            self._max_concurrent_jobs = self._slot_target
            if self._job_metrics is not None:
                self._job_metrics.clear()
            self._wait_times.clear()
            self._peak_allocated_cores = 0
        # The new run gets its own metrics files, in its own run directory.
        if metrics_dir is not None:
            self._metrics_dir = Path(metrics_dir)
        self._open_metrics_run()
        return True

    def _open_metrics_run(self) -> None:
        """Start the metrics files of a run (stamp, event log)."""
        from datetime import datetime
        old = getattr(self, "_events", None)
        if old is not None:
            old.stop_writer()
        self._metrics_stamp = datetime.now().strftime('%Y%m%d_%H%M%S')
        self._events = None
        if self.enable_performance_metrics and self._metrics_dir is not None:
            self._events = _pm.PoolEventLog(
                self._metrics_dir / f"pool_events_{self._metrics_stamp}.jsonl")

    def _record_event(self, kind: str, **fields: Any) -> None:
        """Queue a pool event (never blocks; nothing without an event log)."""
        events = getattr(self, "_events", None)
        if events is not None:
            events.record_event(kind, **fields)

    def _heartbeat(self) -> None:
        """Write the pool's load and the CPU efficiency of the cores it holds.

        Called by the resource monitor outside the pool lock. Efficiency is
        the CPU time of this process and every process it started, per
        core-second held: near zero with cores held is a stall (I/O, SIGSTOP,
        a job waiting on something), not slow computing.
        """
        events = getattr(self, "_events", None)
        if events is None or not events.started:  # nothing submitted yet: no file
            return
        now_mono = time.monotonic()
        interval = now_mono - self._heartbeat_mono
        if interval < self.HEARTBEAT_S:
            return
        with self._under_lock():
            held = self._allocated_cores
            running = len(self._running_jobs)
            queued_jobs = [item[3] for item in list(self._job_queue.queue)]
        now = time.time()
        waits = [now - j.queue_time for j in queued_jobs if j.queue_time is not None]
        cpu = _pm.tree_cpu_seconds()
        delta = None if cpu is None or self._heartbeat_cpu is None else cpu - self._heartbeat_cpu
        eff = _pm.core_efficiency(delta, interval, held)
        self._heartbeat_mono, self._heartbeat_cpu = now_mono, cpu
        self._record_event(
            "heartbeat", cores_held=held, total_cores=self.total_cores, running=running,
            queued=len(queued_jobs), oldest_wait_s=round(max(waits), 1) if waits else 0.0,
            loadavg1=_pm.loadavg1(), cpu_s=None if delta is None else round(delta, 2),
            interval_s=round(interval, 1), efficiency=eff)
        if eff is not None and held > 0 and eff < self.STALL_EFFICIENCY:
            _pool_log(logging.WARNING,
                      "Pool holds %d core(s) for %d job(s), but they used %.0f%% of that CPU "
                      "in the last %.0f s -- a stall (I/O, stopped process, waiting job), not "
                      "computing.", held, running, 100.0 * eff, interval)

    def _book_cancelled(self, job: PoolJob, why: str) -> None:
        """Book a job that will never run (caller holds the lock); say so."""
        cancelled = getattr(self, "_cancelled_jobs", None)
        if cancelled is not None:
            cancelled.append(job.job_id)
        outcomes = getattr(self, "_job_outcomes", None)
        if outcomes is not None:
            outcomes[job.job_id] = "cancelled"
        if job.borrowed_cores > 0:
            self.return_borrowed_cores(job)
        _pool_log(logging.WARNING, "Job %s cancelled, never started: %s", job.job_id, why)

    @staticmethod
    def _parse_bool(value: Any) -> bool:
        """Parse boolean value from config."""
        if isinstance(value, bool):
            return value
        if isinstance(value, str):
            return value.lower() in ('yes', 'true', '1', 'on')
        return bool(value)

    def _clamp_to_pool_capacity(self, job: PoolJob, context: str) -> None:
        """Clamp a job's request to what this pool can ever provide.

        A job asking for more memory or cores than the pool owns can never be
        scheduled — not even into a completely empty pool — because
        `_calculate_optimal_allocation` rejects it on every pass. It is then
        re-queued forever and the run burns its entire walltime at 0% CPU
        (job 4646143: PAL=40 × maxcore=4000 = 160000 MB against a 136000 MB
        budget, 59h idle before the walltime kill).

        Clamping keeps the workflow alive; the ERROR points at the upstream
        config that should already have been derated by
        GlobalJobManager._sanitize_resource_config. Note that `memory_mb` is
        pool bookkeeping only — the ORCA `%maxcore` written into the input
        comes from the sanitized config, so lowering it here cannot make a
        job exceed its own memory declaration.
        """
        with self._under_lock():
            reasons = []

            if job.memory_mb > self.total_memory_mb:
                reasons.append(
                    f"memory {job.memory_mb} MB > pool budget {self.total_memory_mb} MB"
                )
                job.memory_mb = self.total_memory_mb

            if job.cores_min > self.total_cores:
                reasons.append(
                    f"cores_min {job.cores_min} > pool size {self.total_cores} cores"
                )
                job.cores_min = self.total_cores

            if not reasons:
                return

            # Restore cores_min <= cores_optimal <= cores_max after clamping.
            job.cores_max = max(job.cores_min, min(job.cores_max, self.total_cores))
            job.cores_optimal = max(job.cores_min, min(job.cores_optimal, job.cores_max))

            if self._capacity_clamp_warnings.get(job.job_id):
                return
            self._capacity_clamp_warnings[job.job_id] = True
            clamped_cores = job.cores_min
            clamped_memory = job.memory_mb

        _pool_log(logging.ERROR,
            "Job %s requests more than the pool can ever provide (%s) [%s]. "
            "Clamped to %d cores / %d MB so the scheduler stays live — without "
            "this the job would never start and the run would idle until "
            "walltime. This indicates the resource config was not derated "
            "before the pool was built.",
            job.job_id,
            "; ".join(reasons),
            context,
            clamped_cores,
            clamped_memory,
        )

    def submit_job(self, job: PoolJob) -> str:
        """Submit a job to the dynamic pool.

        Automatically detects if being called from within another pool job
        and sets up parent-child relationship for core borrowing.
        """
        # Single choke point for every job entering the pool: never queue a
        # request that cannot fit, or it will be re-queued forever.
        self._clamp_to_pool_capacity(job, "submit")

        # Auto-detect parent job if not explicitly set
        if job.parent_job_id is None:
            current_job_id = get_current_job_id()
            if current_job_id is not None:
                job.parent_job_id = current_job_id
                # Register this job as a child of the parent
                with self._under_lock():
                    if current_job_id in self._running_jobs:
                        parent_job = self._running_jobs[current_job_id]
                        parent_job.child_jobs.append(job.job_id)
                        _pool_log(logging.DEBUG,
                            f"Job {job.job_id} registered as child of {current_job_id}"
                        )

        job.retry_count = 0
        outcomes = getattr(self, "_job_outcomes", None)  # None: pool built without __init__
        # Check and put are one critical section (pool lock, then the queue's
        # mutex): shutdown() sets _shutdown before it drains under this lock,
        # so a job either is refused here or is in the queue for that drain --
        # never put after the last drain, neither queued nor booked.
        with self._under_lock():
            if self._shutdown:
                _pool_log(logging.WARNING, f"Pool is shutting down, cannot accept job {job.job_id}")
                raise RuntimeError("Cannot submit job: pool is shutting down")
            if outcomes is not None:
                # A resubmitted id starts without the outcome of its last run.
                outcomes.pop(job.job_id, None)
            now = time.time()
            job.next_retry_time = now
            if job.queue_time is None:
                job.queue_time = now  # Track when job was first queued
            # Apply priority boost for starvation prevention
            priority_value = job.priority.value - job.priority_boost
            self._job_queue.put((priority_value, job.next_retry_time, next(self._job_counter), job))
        if not job.suppress_pool_logs:
            parent_info = f", parent={job.parent_job_id}" if job.parent_job_id else ""
            _pool_log(logging.INFO,
                f"Job {job.job_id} queued (cores: {job.cores_min}-{job.cores_optimal}-{job.cores_max}{parent_info})"
            )
        self._record_event("submit", queue_len=self._job_queue.qsize(), **_pm.submit_fields(job))
        self._signal_state_change()
        return job.job_id

    def try_borrow_cores_from_parent(self, child_job: PoolJob, requested_cores: int) -> int:
        """Try to borrow cores from parent job for a child job.

        Includes circular borrowing prevention and validation.

        Args:
            child_job: The child job requesting cores
            requested_cores: Number of cores requested

        Returns:
            Number of cores actually borrowed (may be less than requested or 0)
        """
        with self._under_lock():
            if child_job.parent_job_id is None:
                return 0

            parent_job_id = child_job.parent_job_id
            if parent_job_id not in self._running_jobs:
                _pool_log(logging.DEBUG,
                    f"Cannot borrow cores: parent job {parent_job_id} not found or not running"
                )
                return 0

            parent_job = self._running_jobs[parent_job_id]

            # ROBUSTNESS: Prevent circular borrowing (A borrows from B, B borrows from C, C borrows from A)
            if parent_job.borrowed_cores > 0:
                _pool_log(logging.WARNING,
                    f"Circular borrowing prevented: Parent {parent_job_id} itself has borrowed cores. "
                    f"Child {child_job.job_id} cannot borrow from a borrower."
                )
                return 0

            # ROBUSTNESS: Validate parent state
            if parent_job.allocated_cores <= 0:
                _pool_log(logging.ERROR,
                    f"Invalid parent state: {parent_job_id} has {parent_job.allocated_cores} allocated cores"
                )
                return 0

            # Calculate how many cores the parent can lend
            # Parent must keep at least cores_min for itself
            available_to_lend = parent_job.allocated_cores - parent_job.lent_cores - parent_job.cores_min
            cores_to_lend = min(requested_cores, max(0, available_to_lend))

            # ROBUSTNESS: Validate lending won't cause negative cores
            if cores_to_lend > 0:
                if parent_job.lent_cores + cores_to_lend > parent_job.allocated_cores - parent_job.cores_min:
                    _pool_log(logging.ERROR,
                        f"Lending validation failed: Would lend too many cores. "
                        f"Parent {parent_job_id} allocated={parent_job.allocated_cores}, "
                        f"lent={parent_job.lent_cores}, trying to lend={cores_to_lend}"
                    )
                    return 0

                parent_job.lent_cores += cores_to_lend
                child_job.borrowed_cores = cores_to_lend
                _pool_log(logging.DEBUG,
                    f"Job {child_job.job_id} borrowed {cores_to_lend} cores from parent {parent_job_id} "
                    f"(parent has {parent_job.allocated_cores - parent_job.lent_cores} cores remaining)"
                )

                # ROBUSTNESS: Validate accounting after lending
                self._validate_resource_accounting()

            return cores_to_lend

    def return_borrowed_cores(self, child_job: PoolJob) -> None:
        """Return borrowed cores from child back to parent.

        Args:
            child_job: The child job returning cores
        """
        with self._under_lock():
            if child_job.borrowed_cores == 0 or child_job.parent_job_id is None:
                return

            parent_job_id = child_job.parent_job_id
            cores_to_return = child_job.borrowed_cores

            if parent_job_id in self._running_jobs:
                parent_job = self._running_jobs[parent_job_id]

                # ROBUSTNESS: Validate parent has enough lent cores
                if parent_job.lent_cores < cores_to_return:
                    # This can happen transiently if validation thread corrected parent but child not yet synced
                    if parent_job.lent_cores == 0:
                        # Parent already corrected to 0 - child should skip return (no-op)
                        _pool_log(logging.DEBUG,
                            f"Child {child_job.job_id} skipping core return: parent {parent_job_id} already corrected to 0 lent"
                        )
                        child_job.borrowed_cores = 0
                        return
                    _pool_log(logging.WARNING,
                        f"Accounting mismatch: Child {child_job.job_id} returning {cores_to_return} cores, "
                        f"but parent {parent_job_id} only has {parent_job.lent_cores} lent. Auto-correcting."
                    )
                    cores_to_return = parent_job.lent_cores

                parent_job.lent_cores -= cores_to_return
                _pool_log(logging.DEBUG,
                    f"Job {child_job.job_id} returned {cores_to_return} cores to parent {parent_job_id}"
                )

                # ROBUSTNESS: Validate lent_cores doesn't go negative
                if parent_job.lent_cores < 0:
                    _pool_log(logging.ERROR, f"BUG: Parent {parent_job_id} lent_cores went negative! Forcing to 0.")
                    parent_job.lent_cores = 0
            else:
                # Parent no longer running - child was orphaned
                _pool_log(logging.DEBUG,
                    f"Child {child_job.job_id} returning cores but parent {parent_job_id} no longer running (orphaned)"
                )

            child_job.borrowed_cores = 0

    def _validate_resource_accounting(self):
        """Validate resource accounting consistency (debug/robustness check).

        Checks:
        - allocated_cores matches sum of running job allocations
        - parent lent_cores matches sum of children borrowed_cores
        - no negative values
        - pool capacity not exceeded

        Auto-corrects accounting errors when safe to do so.
        """
        try:
            # Count pool-allocated cores (what each job reserved from the pool)
            total_allocated = sum(
                job.pool_cores_reserved
                for job in self._running_jobs.values()
            )

            # CRITICAL: Pool accounting mismatch check
            if total_allocated != self._allocated_cores:
                job_details = [
                    f"{job.job_id}={job.allocated_cores}c"
                    + (f" (borrowed={job.borrowed_cores})" if job.borrowed_cores > 0 else "")
                    + (f" (lent={job.lent_cores})" if job.lent_cores > 0 else "")
                    for job in self._running_jobs.values()
                ]
                _pool_log(logging.ERROR,
                    f"CRITICAL RESOURCE ACCOUNTING MISMATCH:\n"
                    f"  Pool allocated:  {self._allocated_cores} cores\n"
                    f"  Jobs sum:        {total_allocated} cores\n"
                    f"  Leak/Deficit:    {self._allocated_cores - total_allocated} cores\n"
                    f"  Running jobs:    {', '.join(job_details)}\n"
                    f"  Pool capacity:   {self.total_cores} cores"
                )

            # CRITICAL: Pool overflow check
            if self._allocated_cores > self.total_cores:
                _pool_log(logging.ERROR,
                    f"CRITICAL: Pool overflow detected! "
                    f"{self._allocated_cores} cores allocated exceeds capacity of {self.total_cores} cores. "
                    f"This should never happen!"
                )

            # Validate parent-child accounting
            for job_id, job in self._running_jobs.items():
                if job.lent_cores > 0:
                    # Calculate actual borrowed by children
                    actual_borrowed = sum(
                        child.borrowed_cores
                        for child_id in job.child_jobs
                        if child_id in self._running_jobs
                        for child in [self._running_jobs[child_id]]
                    )
                    if actual_borrowed != job.lent_cores:
                        # Only log warning once every 10 seconds to avoid spam
                        now = time.time()
                        last_warned = self._accounting_warnings.get(job_id, 0)
                        if now - last_warned > 10.0:
                            _pool_log(logging.WARNING,
                                f"Parent-child accounting mismatch: {job_id} shows {job.lent_cores} lent, "
                                f"but children have {actual_borrowed} borrowed. Auto-correcting."
                            )
                            self._accounting_warnings[job_id] = now
                        # ROBUSTNESS: Auto-correct stale lending counters to avoid repeated noise and
                        # overly conservative scheduling when children already returned cores.
                        job.lent_cores = actual_borrowed

                # ROBUSTNESS: Check for negative values
                if job.lent_cores < 0:
                    _pool_log(logging.ERROR, f"BUG: Job {job_id} has negative lent_cores={job.lent_cores}! Forcing to 0.")
                    job.lent_cores = 0
                if job.borrowed_cores < 0:
                    _pool_log(logging.ERROR, f"BUG: Job {job_id} has negative borrowed_cores={job.borrowed_cores}! Forcing to 0.")
                    job.borrowed_cores = 0

        except Exception as e:
            _pool_log(logging.ERROR, f"Resource validation failed (this is a bug): {e}", exc_info=True)

    def _calculate_optimal_allocation(self, job: PoolJob) -> Optional[int]:
        """Calculate optimal core allocation for a job.

        For child jobs, tries to borrow cores from parent if pool resources are insufficient.
        """
        with self._under_lock():
            # Catches jobs whose fields were mutated after submit_job (forced
            # cores, nested OCCUPIER re-init, enforce_sequential_allocation).
            self._clamp_to_pool_capacity(job, "allocation")

            available_cores = self.total_cores - self._allocated_cores
            available_memory = self.total_memory_mb - self._allocated_memory

            # If this is a child job and pool doesn't have enough cores,
            # try to borrow from parent
            if job.parent_job_id is not None and available_cores < job.cores_min:
                borrowed = self.try_borrow_cores_from_parent(job, job.cores_optimal)
                if borrowed >= job.cores_min:
                    # Successfully borrowed enough cores from parent
                    # Child job doesn't allocate from pool, uses borrowed cores
                    _pool_log(logging.DEBUG,
                        f"Job {job.job_id} will run with {borrowed} borrowed cores from parent"
                    )
                    return borrowed
                elif borrowed > 0:
                    # Partially borrowed, return them and try normal allocation
                    self.return_borrowed_cores(job)

            # Check if job can run at all from pool resources
            if (available_cores < job.cores_min or
                available_memory < job.memory_mb or
                len(self._running_jobs) >= self.max_concurrent_jobs):
                return None

            # Calculate allocation based on current load and job requirements
            effective_available = max(job.cores_min, available_cores)

            if len(self._running_jobs) == 0:
                # No other jobs running, give optimal cores while keeping reserved capacity if required
                cores = min(job.cores_optimal, effective_available)
            else:
                # Balance between current jobs and new job
                cores = self._calculate_balanced_allocation(job, effective_available)

            # Ensure we stay within job constraints
            cores = max(job.cores_min, min(cores, job.cores_max, effective_available))

            return cores

    def _calculate_balanced_allocation(self, new_job: PoolJob, available_cores: int) -> int:
        """
        Allocate cores intelligently based on available resources and pending jobs.

        If no other jobs are waiting, give more than cores_optimal (up to cores_max).
        If jobs are waiting BUT can't start (max_concurrent_jobs reached), use more cores.
        Otherwise, stick to cores_optimal to leave room for other jobs.
        """
        # Check if other jobs are waiting AND can actually start
        has_pending = not self._job_queue.empty()
        can_start_more = len(self._running_jobs) < self.max_concurrent_jobs

        if has_pending and can_start_more:
            # Jobs waiting AND can start - use cores_optimal to leave resources
            return max(
                new_job.cores_min,
                min(new_job.cores_optimal, new_job.cores_max, available_cores)
            )
        else:
            # No jobs waiting OR max_concurrent_jobs reached - use all available cores
            return max(
                new_job.cores_min,
                min(new_job.cores_max, available_cores)
            )

    def _try_start_best_fitting_job(self) -> bool:
        """Scan the entire queue and start the best fitting job.

        Instead of only checking the top job (head-of-line blocking),
        this drains the queue, iterates in priority order, and starts
        the first job that fits the currently available resources.
        Jobs that don't fit are returned to the queue without penalty.

        Drain, allocation and start happen under one hold of the pool lock.
        Taken separately, two scheduling threads (scheduler, monitor,
        completion callbacks) both saw the same free cores and started both
        jobs -- more cores than the pool owns -- and a drained job sat in
        neither the queue nor the running set, so wait_for_completion could
        return while it was on its way. executor.submit does not block.
        """
        with self._under_lock():
            return self._start_best_fitting_job_locked()

    def _start_best_fitting_job_locked(self) -> bool:
        """Body of _try_start_best_fitting_job; the caller holds the pool lock."""
        # Drain all jobs from the queue into a temporary list
        candidates = []
        try:
            while True:
                item = self._job_queue.get_nowait()
                candidates.append(item)
        except queue.Empty:
            pass

        if not candidates:
            return False

        # candidates are already (priority_value, scheduled_time, counter, job) tuples
        # PriorityQueue guarantees they come out sorted, but we sort explicitly
        # to be safe after draining
        candidates.sort()

        now = time.time()
        started_job = False
        remaining = []

        try:
            started_job = self._start_one_candidate(candidates, now, remaining)
        finally:
            # Put all non-started jobs back into the queue, whatever a start
            # raised (executor shut down under us): a drained job is never lost.
            for item in remaining:
                self._job_queue.put(item)

        return started_job

    def _start_one_candidate(self, candidates, now, remaining) -> bool:
        """Start the first candidate that fits; every other one goes to ``remaining``.

        Returns whether a job was started. If starting raises, the candidates
        not yet looked at are added to ``remaining`` before the error goes on.
        """
        started_job = False
        for index, (priority_value, scheduled_time, counter, job) in enumerate(candidates):
            # Already started a job this round — keep remaining jobs as-is
            if started_job:
                remaining.append((priority_value, scheduled_time, counter, job))
                continue

            # Respect retry backoff schedule
            if scheduled_time > now:
                remaining.append((priority_value, scheduled_time, counter, job))
                continue

            # Try to allocate resources for this job
            cores = self._calculate_optimal_allocation(job)
            if cores is not None:
                # This job fits — start it
                job.retry_count = 0
                job.next_retry_time = 0.0
                try:
                    # False: it no longer fit or the pool is closing; then
                    # _start_job has already put it back or booked it.
                    started_job = self._start_job(job, cores)
                except BaseException:
                    remaining.extend(candidates[index + 1:])
                    raise
                # Don't add to remaining — it's running (or _start_job kept it)
            else:
                # Job doesn't fit right now — re-queue without backoff penalty
                # (it's not the job's fault resources are occupied)
                remaining.append((priority_value, scheduled_time, counter, job))
        return started_job

    def _start_job(self, job: PoolJob, allocated_cores: int) -> bool:
        """Start a job with allocated resources (either from pool or borrowed from parent).

        Returns True when the job runs. False when the pool is shutting down
        (the job is booked as cancelled) or the job no longer fits (it is back
        in the queue then).
        """
        with self._under_lock():
            # Check if pool is shutting down
            if self._shutdown:
                # Not silently: the job is booked as cancelled, waiters are
                # woken, and borrowed cores go back to the parent.
                self._book_cancelled(job, "pool is shutting down")
                self._signal_state_change()
                return False

            # Reserve resources only if not using borrowed cores
            if job.borrowed_cores == 0:
                if (allocated_cores > self.total_cores - self._allocated_cores
                        or job.memory_mb > self.total_memory_mb - self._allocated_memory):
                    # The allocation was computed against an older state
                    # (a caller outside _try_start_best_fitting_job): never
                    # book more than the pool owns; the job waits its turn.
                    _pool_log(logging.DEBUG, f"Job {job.job_id} no longer fits; back to the queue")
                    self._job_queue.put((job.priority.value - job.priority_boost,
                                         time.time(), next(self._job_counter), job))
                    return False
                self._allocated_cores += allocated_cores
                self._allocated_memory += job.memory_mb
                # What this job took from the pool -- and all it gives back.
                job.pool_cores_reserved = allocated_cores
                job.pool_memory_reserved = job.memory_mb
                self._peak_allocated_cores = max(
                    getattr(self, "_peak_allocated_cores", 0), self._allocated_cores)

            job.allocated_cores = allocated_cores
            job.actual_start_time = time.time()
            self._running_jobs[job.job_id] = job

            if not job.suppress_pool_logs:
                source = "borrowed from parent" if job.borrowed_cores > 0 else "from pool"
                _pool_log(logging.INFO,
                    f"Starting job {job.job_id} with {allocated_cores} cores {source} "
                    f"({self._allocated_cores}/{self.total_cores} pool cores used)"
                )

            # Create modified execution function with allocated cores and job context
            def execute_with_cores():
                # Set job context so child jobs can detect their parent
                _set_current_job_id(job.job_id)
                _set_current_job_cores(allocated_cores)
                job.exec_start_time = time.time()
                measured = getattr(self, "_events", None) is not None
                if getattr(self, "enable_performance_metrics", False) or measured:
                    # Metrics only: when the job really starts on its thread,
                    # how long it waited, and the CPU it then uses.
                    exec_start = time.time()
                    wait_s = exec_start - job.queue_time if job.queue_time else 0.0
                    getattr(self, "_wait_times", []).append(wait_s)
                if measured:
                    # Only cheap clocks per job: hundreds of short xtb jobs must
                    # not each walk /proc. The process tree's CPU is read once
                    # per heartbeat.
                    thread_cpu0 = time.thread_time()
                    self._record_event(
                        "start", job_id=job.job_id, cores=allocated_cores,
                        wait_s=round(wait_s, 3), allocated_cores=self._allocated_cores,
                        total_cores=self.total_cores, running=len(self._running_jobs),
                        queue_len=self._job_queue.qsize(), loadavg1=_pm.loadavg1())
                status, error = "completed", None
                try:
                    # Add allocated cores and pool usage snapshot to kwargs
                    modified_kwargs = job.kwargs.copy()
                    modified_kwargs['cores'] = allocated_cores
                    modified_kwargs['pool_snapshot'] = (
                        self._allocated_cores,
                        self.total_cores,
                    )

                    return job.execute_func(*job.args, **modified_kwargs)
                except BaseException as exc:
                    status, error = "failed", exc.__class__.__name__
                    raise
                finally:
                    # Clear job context when done
                    _set_current_job_cores(None)
                    _set_current_job_id(None)
                    if measured:
                        end = time.time()
                        self._record_event(
                            "end", job_id=job.job_id, status=status, error=error,
                            cores=allocated_cores, run_s=round(end - exec_start, 3),
                            thread_cpu_s=round(time.thread_time() - thread_cpu0, 3))

            # Submit to executor. If it refuses (shut down, interpreter
            # exiting), nothing stays booked for a job that never runs.
            try:
                future = self._executor.submit(execute_with_cores)
            except BaseException:
                self._running_jobs.pop(job.job_id, None)
                if job.pool_cores_reserved or job.pool_memory_reserved:
                    self._allocated_cores -= job.pool_cores_reserved
                    self._allocated_memory -= job.pool_memory_reserved
                    job.pool_cores_reserved = 0
                    job.pool_memory_reserved = 0
                job.allocated_cores = 0
                job.actual_start_time = None
                self._job_queue.put((job.priority.value - job.priority_boost,
                                     time.time(), next(self._job_counter), job))
                raise
            self._futures[job.job_id] = future

            # Set completion callback
            future.add_done_callback(lambda f: self._job_completed(job.job_id, f))
            return True

    def _job_completed(self, job_id: str, future: Future):
        """Handle job completion and resource release.

        Includes orphaned child handling and resource cleanup validation.
        Waiters are woken and waiting jobs scheduled whatever the booking
        raised: otherwise wait_for_completion sleeps until the next event.
        """
        try:
            self._book_job_completion(job_id, future)
        finally:
            # Try to start waiting jobs now that resources are free
            self._try_rebalance_resources()
            self._signal_state_change()

    def _book_job_completion(self, job_id: str, future: Future):
        """Release the job's resources and book it as completed or failed."""
        with self._under_lock():
            if job_id not in self._running_jobs:
                return

            job = self._running_jobs.pop(job_id)
            self._futures.pop(job_id, None)

            # Cleanup warning and termination trackers for this job
            self._stuck_job_warnings.pop(job_id, None)
            self._termination_state.pop(job_id, None)
            self._accounting_warnings.pop(job_id, None)

            # Handle orphaned children if parent is completing
            if job.child_jobs:
                self._handle_orphaned_children(job)

            # Return borrowed cores to parent if applicable
            if job.borrowed_cores > 0:
                self.return_borrowed_cores(job)

            # CRITICAL: Validate that all lent cores have been returned
            if job.lent_cores > 0:
                # Calculate actual borrowed cores by children
                actual_borrowed = sum(
                    child.borrowed_cores
                    for child_id in job.child_jobs
                    if child_id in self._running_jobs
                    for child in [self._running_jobs[child_id]]
                )

                _pool_log(logging.ERROR,
                    f"CRITICAL: Job {job_id} completing with {job.lent_cores} cores still lent "
                    f"(actual borrowed by children: {actual_borrowed}). "
                    f"This indicates a resource accounting leak. Auto-recovering."
                )

                # Auto-recovery: If children still have borrowed cores, they were orphaned
                # This should have been handled by _handle_orphaned_children, but double-check
                if actual_borrowed > 0:
                    _pool_log(logging.ERROR,
                        f"BUG: Orphaned children still have {actual_borrowed} borrowed cores! "
                        f"Force-converting to pool allocation to prevent leak."
                    )
                    for child_id in job.child_jobs:
                        if child_id in self._running_jobs:
                            child = self._running_jobs[child_id]
                            if child.borrowed_cores > 0:
                                self._allocated_cores += child.borrowed_cores
                                self._allocated_memory += child.memory_mb
                                child.pool_cores_reserved += child.borrowed_cores
                                child.pool_memory_reserved += child.memory_mb
                                _pool_log(logging.ERROR,
                                    f"Auto-recovery: Child {child_id} converted {child.borrowed_cores} "
                                    f"borrowed cores → pool allocation"
                                )
                                child.borrowed_cores = 0
                                child.parent_job_id = None

                # Force cleanup to prevent core leak
                job.lent_cores = 0

            # Release exactly what the job reserved from the pool. A child on
            # borrowed cores reserved nothing: return_borrowed_cores above has
            # just set its borrowed_cores to 0, and testing that released pool
            # cores and memory the child never took while the parent still
            # held them.
            self._allocated_cores -= job.pool_cores_reserved
            self._allocated_memory -= job.pool_memory_reserved
            job.pool_cores_reserved = 0
            job.pool_memory_reserved = 0

            duration = time.time() - job.actual_start_time if job.actual_start_time else 0

            try:
                result = future.result()
                self._completed_jobs.append(job_id)
                self._job_outcomes[job_id] = "completed"

                # PERFORMANCE METRICS: Track job completion
                if self._job_metrics is not None:
                    self._record_job_metrics(job_id, duration, job.allocated_cores, success=True)

                if not job.suppress_pool_logs:
                    source = "borrowed" if job.borrowed_cores > 0 else "pool"
                    _pool_log(logging.INFO,
                        f"Job {job_id} completed in {duration:.1f}s, "
                        f"freed {job.allocated_cores} {source} cores"
                    )
            except BaseException as e:  # noqa: BLE001
                # SystemExit/KeyboardInterrupt raised inside a job (sys.exit
                # in a library call) is a failed job, not a job that vanishes
                # from the books. The job thread is gone; nothing to re-raise.
                self._failed_jobs.append(job_id)
                self._job_outcomes[job_id] = "failed"

                # PERFORMANCE METRICS: Track job failure
                if self._job_metrics is not None:
                    self._record_job_metrics(job_id, duration, job.allocated_cores, success=False)

                reason = e if isinstance(e, Exception) else f"{e.__class__.__name__}: {e}"
                _pool_log(logging.ERROR, f"Job {job_id} failed after {duration:.1f}s: {reason}")

    def _handle_orphaned_children(self, parent_job: PoolJob):
        """Handle children whose parent is completing/dying.

        Converts borrowed cores to pool-allocated cores for orphaned children
        to prevent resource accounting errors.

        This is a critical auto-recovery mechanism that prevents resource leaks
        when parent jobs complete before their children.
        """
        orphaned_count = 0
        total_cores_converted = 0

        for child_id in parent_job.child_jobs:
            if child_id in self._running_jobs:
                child = self._running_jobs[child_id]
                if child.borrowed_cores > 0:
                    # Child is orphaned with borrowed cores
                    # Convert borrowed cores to pool allocation
                    cores_to_convert = child.borrowed_cores

                    # ROBUSTNESS: Validate pool won't overflow
                    new_allocation = self._allocated_cores + cores_to_convert
                    if new_allocation > self.total_cores:
                        _pool_log(logging.ERROR,
                            f"CRITICAL: Converting {cores_to_convert} borrowed cores from orphaned child {child_id} "
                            f"would exceed pool capacity ({new_allocation} > {self.total_cores}). "
                            f"This indicates a serious accounting bug!"
                        )
                        # Continue anyway to prevent worse corruption

                    _pool_log(logging.ERROR,
                        f"AUTO-RECOVERY: Child job {child_id} orphaned by parent {parent_job.job_id}. "
                        f"Converting {cores_to_convert} borrowed cores → pool allocation. "
                        f"Pool: {self._allocated_cores} → {self._allocated_cores + cores_to_convert}/{self.total_cores}"
                    )

                    # Allocate from pool to replace borrowed cores (and the
                    # memory, which the borrowing child never booked)
                    self._allocated_cores += cores_to_convert
                    self._allocated_memory += child.memory_mb
                    child.pool_cores_reserved += cores_to_convert
                    child.pool_memory_reserved += child.memory_mb
                    child.borrowed_cores = 0
                    child.parent_job_id = None  # Orphan the child
                    orphaned_count += 1
                    total_cores_converted += cores_to_convert

        if orphaned_count > 0:
            _pool_log(logging.WARNING,
                f"Handled {orphaned_count} orphaned child(ren) from parent {parent_job.job_id}. "
                f"Converted {total_cores_converted} cores: borrowed → pool allocation."
            )
            # Validate accounting after orphan handling
            self._validate_resource_accounting()

    def drain_completed_jobs(self) -> List[str]:
        """Return and clear list of recently completed job ids."""
        with self._under_lock():
            done = list(self._completed_jobs)
            self._completed_jobs.clear()
            return done

    def _try_rebalance_resources(self):
        """Attempt to rebalance resources and start new jobs."""
        if self._shutdown:
            return
        self._schedule_pending_jobs()

    def _resource_monitor(self):
        """Background thread to monitor and optimize resource usage.

        Also detects stuck jobs and handles timeouts.
        """
        last_validation_time = 0
        validation_interval = 60  # Validate accounting every 60 seconds
        last_starvation_check = 0
        starvation_check_interval = 30  # Check for starving jobs every 30 seconds

        while not self._shutdown:
            try:
                # Wake periodically or when state changes
                self._resource_event.wait(timeout=5)
                self._resource_event.clear()

                # CPU clocks of the running jobs (reads /proc; outside the lock).
                self._sample_job_cpu_clocks()

                with self._under_lock():
                    utilization = (self._allocated_cores / self.total_cores) * 100

                    if len(self._running_jobs) > 0:
                        avg_cores = self._allocated_cores / len(self._running_jobs)
                        _pool_log(logging.DEBUG, f"Pool status: {utilization:.1f}% cores used, "
                                   f"{len(self._running_jobs)} jobs, avg {avg_cores:.1f} cores/job")

                    # ROBUSTNESS: Detect stuck/timeout jobs
                    self._detect_stuck_jobs()

                    # ROBUSTNESS: Periodically validate resource accounting
                    now = time.time()
                    if now - last_validation_time >= validation_interval:
                        self._validate_resource_accounting()
                        last_validation_time = now

                    # ROBUSTNESS: Prevent job starvation
                    if now - last_starvation_check >= starvation_check_interval:
                        self._prevent_starvation()
                        last_starvation_check = now

                    # ADAPTIVE PARALLELISM: Adjust parallelism based on failure rate
                    if self.enable_adaptive_parallelism:
                        self._check_failure_rate_and_adapt()

                # Try to optimize resource allocation
                self._try_rebalance_resources()

                # Metrics: a heartbeat every HEARTBEAT_S, outside the lock.
                self._heartbeat()

            except Exception as e:
                _pool_log(logging.ERROR, f"Resource monitor error: {e}")

    #: (config key, attribute, default hours) of the job-timeout limits.
    #: The defaults are the CONTROL template's (delfin/define.py), so a config
    #: built without the keys (GUPPY, dashboard, tests) runs with the values
    #: the manual and the CONTROL key help name.
    _TIMEOUT_KEYS = (('job_timeout_hours', 'job_timeout_default', 36.0),
                     ('opt_timeout_hours', 'opt_timeout', 14.0),
                     ('frequency_timeout_hours', 'frequency_timeout', 36.0),
                     ('sp_timeout_hours', 'sp_timeout', 3.0))

    def apply_timeout_settings(self, config: Dict[str, Any]) -> None:
        """Set the kill policy from a run's config; a missing key takes its default.

        The pool is kept across runs with the same resources. Each run's
        initialize() states the whole policy: without this the first
        initialize in a process (a GUPPY minimal config, say) fixed it for
        every later run, and a later run without the keys kept an earlier
        run's "yes". Missing enable_job_timeouts means off. Hours may be
        fractional (1.5); a value that is not a finite number above zero (nan,
        inf, 0, -2) is ignored with a warning and the default is used -- nan
        would compare false everywhere and silently switch the limit off.
        """
        self.enable_job_timeouts = self._parse_bool(config.get('enable_job_timeouts', 'no'))
        for key, attr, default_hours in self._TIMEOUT_KEYS:
            hours = default_hours
            if key in config:
                try:
                    given = float(config[key])
                except (TypeError, ValueError):
                    given = None
                if given is not None and math.isfinite(given) and given > 0:
                    hours = given
                else:
                    _pool_log(logging.WARNING,
                              "Ignoring %s=%r: not a finite number of hours above zero; using %g",
                              key, config[key], default_hours)
            setattr(self, attr, hours * 3600.0)

    def _get_job_timeout(self, job: Any) -> Optional[float]:
        """The computing-time limit of a job in seconds; None when timeouts are off.

        Chosen by the kind the submitter declared on the job ('freq', 'opt',
        'sp'), never guessed from its id: 'sp' is in 'esd_phosp_T1_S0' and
        'opt' in every pipeline stage 'trunk_NN_opt...'. A job without a kind
        gets the LARGEST configured limit (job_timeout_hours and the opt, freq
        and sp limits): whatever the job is, it is never stopped earlier than
        under any limit that could apply to it. The kind-specific lines are
        therefore only upper bounds until submitters declare kinds.
        """
        # If timeouts are globally disabled, return None (no timeout)
        if not self.enable_job_timeouts:
            return None

        kind = str(getattr(job, "kind", None) or "").strip().lower()
        if kind in ("freq", "frequency"):
            return self.frequency_timeout
        if kind in ("opt", "optimization", "optimisation"):
            return self.opt_timeout
        if kind in ("sp", "single_point"):
            return self.sp_timeout
        return max(self.job_timeout_default, self.opt_timeout,
                   self.frequency_timeout, self.sp_timeout)

    def note_job_process(self, job_id: Optional[str], pid: int) -> None:
        """Count a subprocess (ORCA, xtb, ...) toward a running job's CPU clock.

        Called when the job's thread starts the process (the global job
        manager does it for every registered subprocess). The job is the one
        running on the calling thread, never guessed from directories or ids.
        """
        if not job_id:
            return
        start = _pm.process_start_ticks(pid)
        with self._under_lock():
            job = self._running_jobs.get(job_id)
            if job is not None:
                job.process_ids.append((int(pid), start))

    def _sample_job_cpu_clocks(self) -> None:
        """Read the CPU time of every running job's processes (outside the lock).

        A job's clock is the CPU seconds of the subprocesses its thread
        started (note_job_process) and everything they started. The largest
        reading of each process over the job's life is kept, so a process
        that ended still counts with its last reading. A job that started no
        subprocess has no CPU clock; only the wall-clock backstop applies.
        """
        if not self.enable_job_timeouts:
            return
        with self._under_lock():
            jobs = [(job, list(job.process_ids)) for job in self._running_jobs.values()
                    if job.process_ids]
        for job, procs in jobs:
            seen = job.cpu_readings
            for pid, start in procs:
                if start is None or _pm.process_start_ticks(pid) != start:
                    continue  # gone (its last reading stays) or the pid was reused
                cpu = _pm.tree_cpu_seconds(pid)
                if cpu is not None:
                    seen[(pid, start)] = max(seen.get((pid, start), 0.0), cpu)
            job.cpu_clock_s = sum(seen.values())

    def _detect_stuck_jobs(self):
        """Detect and handle stuck or timed-out jobs.

        Called by resource monitor (expects lock is held).
        Automatically terminates jobs that are severely stuck.
        Uses configurable timeouts based on job type.

        The clock is computing time, not the wall clock: the CPU seconds of
        the job's processes (``_sample_job_cpu_clocks``) per allocated core,
        counted from the job's start on its thread. A job that waits -- for
        a stalled /home, for a core on a loaded node, stopped by SIGSTOP --
        uses no CPU and cannot run out of it, so whether a job is killed no
        longer depends on the machine's load. Any job still running after
        WALL_BACKSTOP_FACTOR times its limit in wall-clock seconds is stopped
        too (blocked for good); it is the only clock for a job without a CPU
        reading (it started no subprocess, or /proc cannot say).

        Warns only twice per job:
        1. When job first exceeds max_duration (3× estimated)
        2. One hour before auto-terminate threshold
        """
        now = time.time()
        jobs_to_kill = []

        for job_id, job in self._running_jobs.items():
            started = job.exec_start_time or job.actual_start_time
            if started is None:
                continue

            # Get job-type-specific timeout
            stuck_kill_threshold = self._get_job_timeout(job)

            # Skip timeout checks if timeouts are disabled
            if stuck_kill_threshold is None:
                continue

            wall = now - started
            backstop = stuck_kill_threshold * self.WALL_BACKSTOP_FACTOR
            if job.cpu_clock_s is not None:
                runtime = job.cpu_clock_s / max(1, job.allocated_cores)
                over_cpu = runtime > stuck_kill_threshold
                time_left = min(stuck_kill_threshold - runtime, backstop - wall)
            else:
                runtime = wall
                over_cpu = False
                time_left = backstop - wall
            over = over_cpu or wall > backstop
            # The limit the job is measured against right now, for the messages.
            shown_limit = stuck_kill_threshold if job.cpu_clock_s is not None else backstop

            # Calculate max allowed duration
            max_duration = job.max_duration if job.max_duration is not None else (job.estimated_duration * 3)

            # Initialize warning tracker for this job
            if job_id not in self._stuck_job_warnings:
                self._stuck_job_warnings[job_id] = {'warned_near_shutdown': False}

            warnings = self._stuck_job_warnings[job_id]

            # Warning: One hour before auto-terminate (first time only)
            time_until_shutdown = time_left
            if time_until_shutdown <= 3600 and time_until_shutdown > 0 and not warnings['warned_near_shutdown']:
                _pool_log(logging.WARNING,
                    f"Job {job_id} will be auto-terminated in about {time_until_shutdown/60:.0f} minutes "
                    f"(computing {runtime/3600:.1f}h / max {shown_limit/3600:.1f}h)"
                )
                warnings['warned_near_shutdown'] = True

            # Check if job exceeded timeout → Start staged termination
            if over:
                # Initialize termination state if not exists
                if job_id not in self._termination_state:
                    self._termination_state[job_id] = {
                        'soft_kill_time': now,
                        'warned_before_hard_kill': False
                    }
                    clock = ("CPU time per core" if over_cpu else
                             f"wall clock (backstop {self.WALL_BACKSTOP_FACTOR:g}x the limit)")
                    _pool_log(logging.ERROR,
                        f"Job {job_id} exceeded timeout by {clock}: "
                        f"{(runtime if over_cpu else wall)/3600:.1f}h, "
                        f"max allowed {(stuck_kill_threshold if over_cpu else backstop)/3600:.1f}h. "
                        f"Sending SIGTERM (soft kill), will hard-kill after 1h grace period."
                    )
                    jobs_to_kill.append((job_id, job, 'soft'))
                else:
                    # Check grace period (1 hour = 3600 seconds)
                    term_state = self._termination_state[job_id]
                    time_since_soft_kill = now - term_state['soft_kill_time']
                    grace_period = 3600  # 1 hour

                    if time_since_soft_kill >= grace_period:
                        # Grace period expired → HARD KILL
                        _pool_log(logging.ERROR,
                            f"Job {job_id} did not terminate after 1h grace period. "
                            f"Sending SIGKILL (hard kill) to force termination."
                        )
                        jobs_to_kill.append((job_id, job, 'hard'))
                    elif time_since_soft_kill >= grace_period - 600 and not term_state['warned_before_hard_kill']:
                        # Warn 10 minutes before hard kill
                        _pool_log(logging.WARNING,
                            f"Job {job_id} will be force-killed in {(grace_period - time_since_soft_kill)/60:.0f} minutes "
                            f"if it does not terminate gracefully."
                        )
                        term_state['warned_before_hard_kill'] = True

        # Terminate stuck jobs (soft or hard)
        if jobs_to_kill:
            for job_id, job, kill_type in jobs_to_kill:
                self._terminate_stuck_job(job_id, job, force=kill_type == 'hard')

    def _terminate_stuck_job(self, job_id: str, job: PoolJob, force: bool = False):
        """Terminate a stuck job and cleanup its resources.

        Called when job exceeds the stuck kill threshold.

        Args:
            job_id: Job identifier
            job: PoolJob instance
            force: If True, use SIGKILL (hard kill). If False, use SIGTERM (soft kill).

        Soft kill (force=False): Sends SIGTERM, allows graceful shutdown
        Hard kill (force=True): Sends SIGKILL, forceful termination
        """
        # Get the future for this job
        future = self._futures.get(job_id)
        if future is None:
            _pool_log(logging.WARNING, f"Cannot terminate {job_id}: future not found")
            return

        try:
            # Attempt to cancel the future
            # Note: This may not work if the job is already running
            cancelled = future.cancel()
            if cancelled:
                _pool_log(logging.INFO, f"Successfully cancelled stuck job {job_id}")
            else:
                # Job is already running and can't be cancelled
                kill_type = "SIGKILL (hard)" if force else "SIGTERM (soft)"
                _pool_log(logging.WARNING,
                    f"Could not cancel stuck job {job_id} (already running). "
                    f"Attempting {kill_type} on ORCA processes."
                )

        except Exception as e:
            _pool_log(logging.ERROR, f"Error attempting to terminate stuck job {job_id}: {e}")
            return

        # If we could not cancel, terminate ORCA processes
        # Soft kill (force=False): SIGTERM only (graceful, allows 1h grace period)
        # Hard kill (force=True): SIGTERM → wait → SIGKILL (forceful after grace period)
        if not cancelled:
            try:
                if job.working_dir is None:
                    # Without a job-owned directory the kill scope cannot be
                    # bounded to this job: the current directory is shared by
                    # sibling jobs, and every ORCA group under it would be hit.
                    _pool_log(logging.ERROR,
                        "Job %s has no working_dir; refusing to signal ORCA processes "
                        "because the kill scope cannot be limited to this job",
                        job_id,
                    )
                    return
                roots: List[Path] = [Path(job.working_dir).resolve()]

                procs = _collect_orca_processes(roots)
                if not procs:
                    _pool_log(logging.DEBUG, "No ORCA processes found to terminate for %s", job_id)
                    return

                if force:
                    # Hard kill: Full termination sequence (SIGTERM → SIGKILL)
                    summaries = _terminate_process_groups(procs)
                    _pool_log(logging.INFO, "Force-terminated (SIGKILL) ORCA processes for %s: %s", job_id, summaries)
                else:
                    # Soft kill: Only SIGTERM, no escalation
                    # This allows the job to gracefully shutdown during the 1h grace period
                    import signal
                    import os
                    for proc in procs:
                        try:
                            # ProcessInfo is a NamedTuple, not a Process object
                            # Send SIGTERM directly to the process group
                            os.killpg(proc.pgid, signal.SIGTERM)
                            _pool_log(logging.INFO, f"Sent SIGTERM to process group {proc.pgid} (PID {proc.pid}) for job {job_id}")
                        except ProcessLookupError:
                            _pool_log(logging.DEBUG, f"Process group {proc.pgid} already exited")
                        except Exception as exc:
                            _pool_log(logging.WARNING, f"Failed to send SIGTERM to PGID {proc.pgid}: {exc}")

            except Exception as exc:  # noqa: BLE001
                _pool_log(logging.WARNING, "Failed to terminate processes for %s: %s", job_id, exc)

    def _prevent_starvation(self):
        """Boost priority of jobs waiting too long in queue to prevent starvation.

        Called periodically by resource monitor (expects lock is held).
        Jobs waiting > 2 hours get priority boost.
        """
        # Based on real data: typical jobs run 0.9h, max 2.9h
        # Jobs waiting > 2× max observed (5.8h) definitely need a boost
        # But we'll be more aggressive and boost after 2 hours of waiting
        starvation_threshold = 2 * 3600  # 2 hours

        now = time.time()

        # Get all queued jobs
        try:
            pending = [item[3] for item in list(self._job_queue.queue)]
        except Exception as e:
            _pool_log(logging.DEBUG, f"Could not inspect queue for starvation prevention: {e}")
            return

        boosted_count = 0
        for job in pending:
            if job.queue_time is None:
                continue

            wait_time = now - job.queue_time

            # Boost priority if waiting too long and not already boosted
            if wait_time > starvation_threshold and job.priority_boost == 0:
                job.priority_boost = 1  # Boost by 1 priority level
                boosted_count += 1
                _pool_log(logging.WARNING,
                    f"Job {job.job_id} has been waiting {wait_time/3600:.1f}h "
                    f"(priority={job.priority.name}). "
                    f"Boosting priority to prevent starvation."
                )

            # A long wait while nothing runs AND the job would still be
            # rejected is a wedged pool, not ordinary queueing: either the
            # request exceeds the totals, or the allocation accounting drifted
            # and never released. Say so instead of leaving the run log silent
            # until the walltime kill. Jobs that merely wait their turn — and
            # jobs about to start on the next scheduler pass — stay quiet.
            if wait_time > starvation_threshold and not self._running_jobs:
                free_cores = self.total_cores - self._allocated_cores
                free_memory = self.total_memory_mb - self._allocated_memory
                fits = (
                    free_cores >= job.cores_min
                    and free_memory >= job.memory_mb
                    and self.max_concurrent_jobs > 0
                )
                if not fits and not self._idle_stall_warnings.get(job.job_id):
                    self._idle_stall_warnings[job.job_id] = True
                    _pool_log(logging.ERROR,
                        "Job %s has waited %.1fh while no job is running, and "
                        "still does not fit: needs %d cores / %d MB, free are "
                        "%d cores / %d MB of %d / %d (max_concurrent_jobs=%d). "
                        "Priority is not the bottleneck — the run cannot make "
                        "progress in this state.",
                        job.job_id,
                        wait_time / 3600,
                        job.cores_min,
                        job.memory_mb,
                        free_cores,
                        free_memory,
                        self.total_cores,
                        self.total_memory_mb,
                        self.max_concurrent_jobs,
                    )

        if boosted_count > 0:
            _pool_log(logging.INFO,
                f"Starvation prevention: Boosted priority for {boosted_count} job(s). "
                f"Re-queuing to apply new priorities."
            )
            # Note: The priority boost will take effect on the next scheduling pass
            # when the queue is scanned in _try_start_best_fitting_job()

    def _check_failure_rate_and_adapt(self):
        """Adapt parallelism based on failure rate (graceful degradation).

        Called periodically by resource monitor (expects lock is held).
        Reduces parallelism if high failure rate detected (resource exhaustion).
        Gradually increases back when failure rate improves.
        """
        total_jobs = len(self._completed_jobs) + len(self._failed_jobs)

        # Need enough data for statistical significance
        if total_jobs < 10:
            return

        failure_rate = len(self._failed_jobs) / total_jobs

        # Determine action based on failure rate
        if failure_rate > 0.50:  # >50% failures - CRITICAL
            new_max = 1
            reason = f"CRITICAL failure rate ({failure_rate:.0%})"

        elif failure_rate > 0.30:  # >30% failures - HIGH
            new_max = max(1, self.max_concurrent_jobs // 2)
            reason = f"HIGH failure rate ({failure_rate:.0%})"

        elif failure_rate > 0.15:  # >15% failures - MODERATE
            new_max = max(1, int(self.max_concurrent_jobs * 0.75))
            reason = f"MODERATE failure rate ({failure_rate:.0%})"

        else:
            # Success rate OK - try to restore parallelism gradually, up to
            # the deliberate limit (configured, or set by a workflow) -- never
            # above it: a workflow that chose 1 slot keeps 1.
            target = getattr(self, "_slot_target", self._original_max_jobs)
            if self.max_concurrent_jobs < target:
                new_max = min(
                    target,
                    self.max_concurrent_jobs + 1
                )
                reason = f"recovering from previous failures ({failure_rate:.0%})"
            else:
                return  # All good, no action needed

        # Apply changes if different from current. Only the current limit
        # moves; the deliberate limit stays what the workflow chose.
        if new_max != self.max_concurrent_jobs:
            old_max = self.max_concurrent_jobs
            width = getattr(self, "_executor_width", new_max)
            self._max_concurrent_jobs = max(1, min(new_max, width))

            _pool_log(logging.WARNING,
                f"⚠️  ADAPTIVE PARALLELISM: {reason}\n"
                f"   Adjusting max concurrent jobs: {old_max} → {new_max}\n"
                f"   Stats: {len(self._completed_jobs)} completed, {len(self._failed_jobs)} failed"
            )

    def wait_for_completion(self, timeout: Optional[float] = None,
                            job_ids: Optional[Iterable[str]] = None) -> bool:
        """Wait for jobs to complete.

        Args:
            timeout: Seconds to wait at most (None: no limit).
            job_ids: Wait for these jobs only -- the caller's own. Without
                it, waits until the whole pool is idle, including the jobs of
                every other workflow sharing it.

        Returns:
            True when none of the awaited jobs failed (for ``job_ids``: none
            of those; otherwise: no failed job in the pool), False on failure
            or timeout.

        Raises:
            RuntimeError: when called from inside a job of this pool in a way
                that would wait for that job itself (the pool can never be
                idle while the caller runs) -- a deadlock until the walltime.
        """
        deadline = time.time() + timeout if timeout else None
        wanted = None if job_ids is None else set(job_ids)

        current = get_current_job_id()
        if current is not None and (wanted is None or current in wanted):
            with self._under_lock():
                inside = current in self._running_jobs
            if inside:
                raise RuntimeError(
                    f"wait_for_completion() called from inside pool job {current} would wait "
                    f"for that job itself; wait for the jobs it submitted (job_ids=...) or use "
                    f"a local pool"
                )

        def _all_done() -> bool:
            # Holds the pool lock (condition): a job being moved from the
            # queue to the running set is never in neither.
            if wanted is not None:
                if any(jid in self._running_jobs for jid in wanted):
                    return False
                with self._job_queue.mutex:
                    queued = {item[3].job_id for item in self._job_queue.queue}
                return not (queued & wanted)
            return (not self._running_jobs and
                    self._job_queue.empty() and
                    not any(f.running() for f in self._futures.values()))

        with _deferring_logs(), self._condition:
            while not _all_done():
                remaining = None if deadline is None else max(0.0, deadline - time.time())
                if deadline is not None and remaining <= 0:
                    _pool_log(logging.WARNING, "Timeout waiting for job completion")
                    return False
                self._condition.wait(timeout=remaining)

        # Auto-print performance metrics if enabled
        if self.enable_performance_metrics and self._job_metrics:
            self.print_performance_metrics()

        if wanted is not None:
            with self._under_lock():
                lost = sorted(jid for jid in wanted
                              if self._job_outcomes.get(jid) in ("failed", "cancelled"))
            if lost:
                # The caller gets only part of what it waited for: say so,
                # by id, so a ranking over the rest is never silent.
                _pool_log(logging.WARNING, "%d of %d awaited job(s) did not complete: %s",
                          len(lost), len(wanted), ", ".join(lost[:20]))
            return not lost
        return len(self._failed_jobs) == 0

    def get_status(self) -> Dict[str, Any]:
        """Get current pool status."""
        with self._under_lock():
            return {
                'total_cores': self.total_cores,
                'allocated_cores': self._allocated_cores,
                'utilization_percent': (self._allocated_cores / self.total_cores) * 100,
                'running_jobs': len(self._running_jobs),
                'queued_jobs': self._job_queue.qsize(),
                'completed_jobs': len(self._completed_jobs),
                'failed_jobs': len(self._failed_jobs),
                'job_details': {
                    job_id: {
                        'cores': job.allocated_cores,
                        'priority': job.priority.name,
                        'duration': time.time() - job.actual_start_time if job.actual_start_time else 0
                    }
                    for job_id, job in self._running_jobs.items()
                }
            }

    def _cancel_queued_jobs(self, why: str) -> List[str]:
        """Take every job out of the queue and book it as cancelled.

        Drain and booking happen under one hold of the pool lock (order: pool
        lock, then the queue's mutex, as everywhere): a waiter checks under
        the same lock and never sees a job that is neither queued nor booked.
        """
        drained = []
        with self._under_lock():
            while True:
                try:
                    drained.append(self._job_queue.get_nowait()[3])
                except queue.Empty:
                    break
            for job in drained:
                self._book_cancelled(job, why)
        if drained:
            for job in drained:
                self._record_event("cancelled", job_id=job.job_id, reason=why)
            self._signal_state_change()
        return [job.job_id for job in drained]

    def shutdown(self, wait: bool = True, cancel_pending: bool = False):
        """Shutdown the pool gracefully.

        Args:
            wait: If True, wait for running jobs to complete
            cancel_pending: If True, cancel all pending jobs (not running)
        """
        _pool_log(logging.INFO, "Shutting down dynamic core pool...")
        self._shutdown = True

        if cancel_pending:
            # Clear pending queue (get_nowait only: no empty(), which takes the
            # queue mutex a second time per job)
            self._cancel_queued_jobs("pending jobs cancelled at shutdown")
            _pool_log(logging.INFO, "Cancelled all pending jobs")

        self._signal_state_change()
        self._resource_event.set()
        if self._scheduler_thread.is_alive():
            self._scheduler_thread.join(timeout=2)
        self._executor.shutdown(wait=wait, cancel_futures=not wait)
        if self._monitor_thread.is_alive():
            self._monitor_thread.join(timeout=2)

        # Whatever still waits in the queue will never run: say which jobs.
        self._cancel_queued_jobs("still queued when the pool shut down")

        # Print performance metrics before final shutdown
        if self.enable_performance_metrics and self._job_metrics:
            self.print_performance_metrics()
        events = getattr(self, "_events", None)
        if events is not None:
            if events.started:  # a pool that ran no job leaves no file behind
                events.record_event("shutdown", completed=len(self._completed_jobs),
                                    failed=len(self._failed_jobs),
                                    cancelled=len(getattr(self, "_cancelled_jobs", [])))
            events.stop_writer()

    def _classify_job_type(self, job_id: str) -> str:
        """Classify job by type for metrics tracking.

        Args:
            job_id: Job identifier

        Returns:
            Job type string (e.g., 'initial', 'ox_step_1', 'frequency')
        """
        job_id_lower = job_id.lower()

        if 'initial' in job_id_lower:
            return 'initial'
        elif 'frequency' in job_id_lower or 'freq' in job_id_lower:
            return 'frequency'
        elif 'ox' in job_id_lower:
            # Extract step number if present
            import re
            match = re.search(r'ox.*?(\d+)', job_id_lower)
            if match:
                return f'ox_step_{match.group(1)}'
            return 'oxidation'
        elif 'red' in job_id_lower:
            # Extract step number if present
            import re
            match = re.search(r'red.*?(\d+)', job_id_lower)
            if match:
                return f'red_step_{match.group(1)}'
            return 'reduction'
        elif 'occupier' in job_id_lower:
            return 'occupier'
        elif 'sp' in job_id_lower:
            return 'single_point'
        elif 'opt' in job_id_lower:
            return 'optimization'
        else:
            return 'other'

    def _record_job_metrics(self, job_id: str, duration: float, cores: int, success: bool):
        """Record performance metrics for a completed/failed job.

        Args:
            job_id: Job identifier
            duration: Job runtime in seconds
            cores: Number of cores used
            success: Whether job completed successfully
        """
        job_type = self._classify_job_type(job_id)
        self._job_metrics[job_type].append({
            'job_id': job_id,
            'duration': duration,
            'cores': cores,
            'success': success,
        })

    def print_performance_metrics(self, output_file: Optional[str] = None):
        """Print performance metrics report to logger and optionally to file.

        Args:
            output_file: Optional path to write metrics to. If None, uses
                         'performance_metrics_<timestamp>.txt' in current directory.
        """
        if self._job_metrics is None or not self._job_metrics:
            return

        import statistics
        from datetime import datetime

        # Build metrics report as string
        lines = []
        lines.append("="*70)
        lines.append("📊 JOB PERFORMANCE METRICS")
        lines.append("="*70)
        lines.append(f"Generated: {datetime.now().strftime('%Y-%m-%d %H:%M:%S')}")
        lines.append("")

        total_jobs = 0
        total_successes = 0
        total_failures = 0
        total_runtime = 0.0

        for job_type in sorted(self._job_metrics.keys()):
            metrics = self._job_metrics[job_type]
            if not metrics:
                continue

            runtimes = [m['duration'] for m in metrics]
            cores_used = [m['cores'] for m in metrics]
            successes = sum(1 for m in metrics if m['success'])
            failures = len(metrics) - successes

            avg_time = statistics.mean(runtimes)
            std_time = statistics.stdev(runtimes) if len(runtimes) > 1 else 0
            min_time = min(runtimes)
            max_time = max(runtimes)
            avg_cores = statistics.mean(cores_used)
            total_time = sum(runtimes)

            # Accumulate totals
            total_jobs += len(metrics)
            total_successes += successes
            total_failures += failures
            total_runtime += total_time

            lines.append(f"{job_type}:")
            lines.append(f"  Jobs:         {len(metrics)} ({successes} ✓, {failures} ✗)")
            lines.append(f"  Avg time:     {avg_time/60:.1f} min ±{std_time/60:.1f} min")
            lines.append(f"  Range:        {min_time/60:.1f} - {max_time/60:.1f} min")
            lines.append(f"  Avg cores:    {avg_cores:.1f}")
            lines.append(f"  Total time:   {total_time/60:.1f} min")
            lines.append("")

        # Add summary
        lines.append("="*70)
        lines.append("SUMMARY:")
        lines.append(f"  Total jobs:       {total_jobs} ({total_successes} ✓, {total_failures} ✗)")
        lines.append(f"  Success rate:     {(total_successes/total_jobs*100):.1f}%" if total_jobs > 0 else "  Success rate:     N/A")
        lines.append(f"  Total runtime:    {total_runtime/60:.1f} min ({total_runtime/3600:.1f} hours)")
        median_wait, p95_wait = _pm.wait_percentiles(getattr(self, "_wait_times", []))
        if median_wait is not None:
            lines.append(f"  Wait for cores:   median {median_wait/60:.1f} min, p95 {p95_wait/60:.1f} min")
        lines.append(f"  Peak cores held:  {getattr(self, '_peak_allocated_cores', 0)}/{self.total_cores}")
        lines.append("="*70)

        # Write to file (no terminal output)
        if output_file is None:
            # One file per run, rewritten as the run goes: in the run
            # directory when the pool knows it, else the current directory.
            stamp = getattr(self, "_metrics_stamp", None) or datetime.now().strftime('%Y%m%d_%H%M%S')
            folder = getattr(self, "_metrics_dir", None)
            name = f"performance_metrics_{stamp}.txt"
            output_file = str(folder / name) if folder is not None else name

        try:
            from pathlib import Path
            output_path = Path(output_file)
            output_path.write_text('\n'.join(lines), encoding='utf-8')
            _pool_log(logging.INFO, f"📁 Performance metrics written to: {output_path.absolute()}")
        except Exception as e:
            _pool_log(logging.ERROR, f"Failed to write metrics to file {output_file}: {e}")

    def _schedule_pending_jobs(self):
        """Start as many queued jobs as resources allow."""
        if self._shutdown:
            return
        while True:
            with self._under_lock():
                if self._job_queue.empty() or len(self._running_jobs) >= self.max_concurrent_jobs:
                    break
            if self._try_start_best_fitting_job():
                continue  # Started a job — try to pack more
            else:
                break  # Nothing fits — done for now

    def _scheduler_loop(self):
        """Reactively schedule jobs when resources or queue state changes."""
        while not self._shutdown:
            with _deferring_logs(), self._condition:
                self._condition.wait_for(lambda: self._shutdown or self._should_attempt_schedule(), timeout=1.0)
                if self._shutdown:
                    return
            self._schedule_pending_jobs()

    def _should_attempt_schedule(self) -> bool:
        return (not self._job_queue.empty() and
                len(self._running_jobs) < self.max_concurrent_jobs and
                self._allocated_cores < self.total_cores)

    def _signal_state_change(self):
        with _deferring_logs(), self._condition:
            self._condition.notify_all()
        self._resource_event.set()

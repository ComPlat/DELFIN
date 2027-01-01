"""Global singleton job manager for coordinating all DELFIN workflows.

This module provides a centralized job manager that ensures:
1. All workflows share the same resource pool
2. PAL (core count) is never exceeded globally
3. No double allocation of cores when ox/red workflows run in parallel
"""

from __future__ import annotations
from typing import Any, Dict, Optional, Tuple, Callable, List
import atexit
import math
import threading
import os
import json
import signal
import time
from dataclasses import dataclass
import subprocess

from delfin.common.logging import get_logger
from delfin.workflows.scheduling.pool import DynamicCorePool

logger = get_logger(__name__)


@dataclass
class _TrackedProcess:
    token: str
    pid: int
    pgid: Optional[int]
    label: str
    process: Any
    start_time: float
    cwd: Optional[str]


class _InterruptFlag(threading.Event):
    """The manager's shutdown flag; a signal handler can raise it without a lock.

    ``threading.Event.set`` takes the event's condition lock. A handler runs
    in the main thread between two bytecodes, possibly while that thread
    holds the very lock, so it calls ``raise_from_signal`` instead: a plain
    attribute write that ``is_set`` sees at once. The interrupt worker then
    calls ``set`` for anyone who waits on the flag; ``lower`` resets both.
    """

    def __init__(self) -> None:
        super().__init__()
        self._raised_by_signal = False

    def raise_from_signal(self) -> None:
        self._raised_by_signal = True

    def is_set(self) -> bool:
        return self._raised_by_signal or super().is_set()

    def lower(self) -> None:
        self._raised_by_signal = False
        super().clear()


#: Default of _perform_interrupt_shutdown(pool=...): the manager's pool now.
_CURRENT_POOL = object()


def _run_directory() -> Optional[str]:
    """The directory this run works in (where its CONTROL.txt is), or None."""
    try:
        return os.getcwd()
    except OSError:
        return None


def _signal_safe_write(message: bytes) -> None:
    """Write to stderr from a signal handler: one syscall, no buffer, no lock."""
    try:
        os.write(2, message)
    except OSError:
        pass


def _safe_int(value: Any, default: int) -> int:
    try:
        text = str(value).strip()
    except (TypeError, AttributeError):
        return default
    if text == "":
        return default
    try:
        return int(text)
    except (TypeError, ValueError):
        return default


def _normalize_parallel_token(value: Any, default: str = "auto") -> str:
    token = str(value).strip().lower() if value not in (None, "") else default
    if token in {"no", "false", "off", "0", "disable", "disabled"}:
        return "disable"
    if token in {"yes", "true", "on", "1", "enable", "enabled"}:
        return "enable"
    return "auto"


def _default_pal_jobs_for_makespan(pal: int) -> int:
    """Choose a concurrency cap that keeps medium-sized slots available."""
    if pal <= 1:
        return 1
    return max(1, min(8, int(math.ceil(pal / 12.0))))


_SLURM_MEM_HEADROOM_DEFAULT = 0.90
_SLURM_MEM_HEADROOM_MIN = 0.50
_SLURM_MEM_HEADROOM_MAX = 0.99


def _resolve_slurm_mem_headroom() -> float:
    """Return the active SLURM memory-headroom fraction.

    Resolution order (first match wins):
      1. Env var DELFIN_SLURM_MEM_HEADROOM — power-user override per-shell.
      2. Dashboard Settings tab → scheduling.slurm_mem_headroom (persisted
         in ~/.delfin_settings.json).
      3. Default 0.90 (10 % reserve under SLURM_MEM_PER_NODE).

    Values outside [0.50, 0.99] are clamped — anything ≥ 1.0 risks OOM-
    SIGKILL because Linux cgroup is unforgiving.

    History:
      * 5edfb89 (2026-05-05) introduced the cap at 0.85 after JEW-R465
        OOM-kill (312 GB / 351 GB SLURM, two parallel OCCUPIER jobs
        SIGKILL after 48 h walltime).
      * 2026-05-12 raised default to 0.90 after a user-archive analysis
        showed DFT-OPT real RSS = 80 % of `%maxcore × cores`. Correlation
        methods (DLPNO-CC, MP2) can still trip at 0.90 — set lower for
        those workflows.
      * 2026-05-12 also exposed as user-editable Dashboard Settings entry
        so users can tune per-cluster / per-method without code changes.
    """
    raw = os.environ.get("DELFIN_SLURM_MEM_HEADROOM", "").strip()
    if raw:
        try:
            value = float(raw)
        except (TypeError, ValueError):
            logger.warning(
                "Invalid DELFIN_SLURM_MEM_HEADROOM=%r — falling back to settings/default",
                raw,
            )
            value = None
    else:
        value = None

    if value is None:
        try:
            from delfin.user_settings import load_settings
            settings = load_settings()
            value = float(
                settings.get("scheduling", {}).get(
                    "slurm_mem_headroom", _SLURM_MEM_HEADROOM_DEFAULT
                )
            )
        except Exception as exc:  # noqa: BLE001
            logger.debug(f"Could not load scheduling.slurm_mem_headroom from settings: {exc}")
            value = _SLURM_MEM_HEADROOM_DEFAULT

    if value < _SLURM_MEM_HEADROOM_MIN:
        logger.warning(
            "SLURM_MEM_HEADROOM %.2f below minimum %.2f — clamping",
            value, _SLURM_MEM_HEADROOM_MIN,
        )
        return _SLURM_MEM_HEADROOM_MIN
    if value > _SLURM_MEM_HEADROOM_MAX:
        logger.warning(
            "SLURM_MEM_HEADROOM %.2f above maximum %.2f — clamping "
            "(values >= 1.0 risk OOM-SIGKILL)",
            value, _SLURM_MEM_HEADROOM_MAX,
        )
        return _SLURM_MEM_HEADROOM_MAX
    return value


# Backwards-compatible alias. Existing tests, banner, and log messages
# import this name. We keep it tied to the default so test code that
# patches DEFAULT or asserts against a fixed value still works; live
# scheduling uses _resolve_slurm_mem_headroom() to pick up overrides.
_SLURM_MEM_HEADROOM = _SLURM_MEM_HEADROOM_DEFAULT


def _slurm_node_memory_mb() -> Optional[int]:
    """Return SLURM-allocated memory for this job in MB, or None outside SLURM.

    Reads SLURM_MEM_PER_NODE first, then falls back to SLURM_MEM_PER_CPU × CPU count.
    Used to cap the pool memory budget so PAL × MaxCore cannot overcommit beyond
    what the node actually has — prevents OOM-kills when multiple ORCA jobs run
    in parallel on the same allocation.
    """
    per_node = os.environ.get("SLURM_MEM_PER_NODE", "").strip()
    if per_node:
        try:
            return int(per_node)
        except (TypeError, ValueError):
            pass
    per_cpu = os.environ.get("SLURM_MEM_PER_CPU", "").strip()
    cpus = os.environ.get("SLURM_CPUS_ON_NODE", "").strip() or os.environ.get("SLURM_NTASKS", "").strip()
    if per_cpu and cpus:
        try:
            return int(per_cpu) * int(cpus)
        except (TypeError, ValueError):
            pass
    return None


def _budgeted_memory_mb(pal: int, maxcore_mb: int) -> Tuple[int, Optional[int]]:
    """Compute pool memory budget, capped to actual SLURM allocation if available.

    Returns (effective_total_mb, slurm_node_mb_or_None).
    """
    requested = pal * maxcore_mb
    slurm_mem = _slurm_node_memory_mb()
    if slurm_mem is None or slurm_mem <= 0:
        return requested, None
    cap = int(slurm_mem * _resolve_slurm_mem_headroom())
    return min(requested, cap), slurm_mem


class GlobalJobManager:
    """Singleton manager for all DELFIN computational jobs.

    This manager ensures that all workflows (classic, manually, OCCUPIER)
    share the same resource pool and never exceed configured PAL limits.
    """

    _instance: Optional[GlobalJobManager] = None
    _lock = threading.Lock()

    def __new__(cls):
        """Ensure only one instance exists (Singleton pattern)."""
        if cls._instance is None:
            with cls._lock:
                if cls._instance is None:
                    cls._instance = super().__new__(cls)
                    cls._instance._initialized = False
                    cls._instance._signal_handler_installed = False
                    cls._instance._sigterm_handler_installed = False
        return cls._instance

    def __init__(self):
        """Initialize the global manager (only once)."""
        if self._initialized:
            # Late-install handlers if the first construction happened in a worker thread
            if not self._signal_handler_installed:
                self._install_signal_handler()
            if not self._sigterm_handler_installed:
                self._install_sigterm_handler()
            return

        self._initialized = True
        self.pool: Optional[DynamicCorePool] = None
        self.total_cores: int = 1
        self.max_jobs: int = 1
        self.total_memory: int = 1000
        self.config: Dict[str, Any] = {}
        self.parallel_mode: str = "auto"
        self.maxcore_per_job: int = 1000
        self._config_signature: Optional[Tuple[int, int, int, str]] = None
        self._atexit_registered: bool = False
        self._signal_handler_installed: bool = False
        self._sigterm_handler_installed: bool = False
        self._previous_sigint_handler: Optional[Callable] = None
        self._previous_sigterm_handler: Optional[Callable] = None
        self._previous_wakeup_fd: Optional[int] = None
        self._wakeup_fd: Optional[int] = None
        self._shutdown_requested = _InterruptFlag()
        # Set by reset() and never cleared: this instance is no longer the
        # process's manager. Not _shutdown_requested, which shutdown() clears.
        self._retired = threading.Event()
        self._stdin_monitor_started = False
        self._sig_watchdog_started = False
        self._tracked_lock = threading.RLock()
        self._tracked_processes: Dict[str, "_TrackedProcess"] = {}
        self._tracked_counter = 0

        if not self._atexit_registered:
            atexit.register(self.shutdown)
            self._atexit_registered = True

        self._install_signal_handler()
        self._install_sigterm_handler()
        self._start_stdin_interrupt_monitor()
        logger.info("Global job manager singleton created")

    def initialize(self, config: Dict[str, Any]) -> None:
        """Initialize the manager with configuration.

        Args:
            config: DELFIN configuration dictionary containing PAL, maxcore, etc.

        Mutates `config` in place with the sanitized values (PAL, maxcore,
        pal_jobs, parallel_mode). Required so that all downstream consumers
        — _WorkflowManager → ClassicEngine.maxcore_mb, occupier.py / esd_input_
        generator.py ORCA `%maxcore` writers, PipelineContext etc. — see the
        same derated value when SLURM headroom forces a maxcore cap. Without
        this propagation, Engine.maxcore_mb stayed at the original value, the
        single PAL-wide ORCA job's memory_mb exceeded the pool budget, and
        esd_S0 deadlocked until walltime (jobs 4233067 / 4649394 / 4649447,
        2026-05-08…11).

        Covers all entry points: initial submit (cli.py), --recalc /
        --smart-recalc (cli.py path), IMAG (cli_imag.py), nested OCCUPIER
        (occupier.py).
        """
        # Ensure previous shutdown/interrupt state doesn't leak into a new run
        self._shutdown_requested.lower()

        sanitized = self._sanitize_resource_config(config)
        requested_signature = self._config_signature_value(sanitized)

        # Propagate sanitized values back to the caller's dict so all downstream
        # readers see the derated maxcore, not the original CONTROL.txt value.
        if isinstance(config, dict):
            config.update({
                'PAL': sanitized['PAL'],
                'maxcore': sanitized['maxcore'],
                'pal_jobs': sanitized['pal_jobs'],
                'parallel_mode': sanitized['parallel_mode'],
            })

        if self.pool is not None and getattr(self.pool, "_shutdown", False):
            # A pool shut down by an interrupt or by hand never takes a job
            # again; "reusing" it made every submit_job raise.
            logger.info("Previous core pool was shut down – building a new one")
            self.pool = None
            self._config_signature = None

        if self.pool is not None:
            if self._config_signature == requested_signature:
                logger.info("Global job manager already initialized with matching configuration – reusing existing pool")
                self.config = sanitized
                # The kill policy is this run's CONTROL, not the first
                # initialize's in this process (a GUPPY minimal config, say).
                apply_timeouts = getattr(self.pool, "apply_timeout_settings", None)
                if callable(apply_timeouts):
                    apply_timeouts(sanitized)
                # A new run on an idle pool starts with its own failure count
                # (wait_for_completion, adaptive parallelism); a nested
                # initialize while jobs run keeps the running count.
                begin_run = getattr(self.pool, "begin_run", None)
                if callable(begin_run):
                    begin_run(metrics_dir=_run_directory())
                return

            running_jobs = 0
            try:
                status = self.pool.get_status()
                running_jobs = status.get('running_jobs', 0) if isinstance(status, dict) else 0
            except Exception as exc:  # noqa: BLE001
                logger.debug("Could not inspect active pool status prior to reinitialization: %s", exc)

            if running_jobs > 0:
                logger.warning(
                    "Requested global manager reconfiguration while %d job(s) are still running – keeping existing pool",
                    running_jobs,
                )
                return

            logger.info("Reinitializing global job pool with updated configuration")
            self.pool.shutdown()
            self.pool = None

        self.config = sanitized
        self.total_cores = sanitized['PAL']
        budgeted_mem, slurm_mem = _budgeted_memory_mb(sanitized['PAL'], sanitized['maxcore'])
        self.total_memory = budgeted_mem
        self._slurm_node_memory_mb = slurm_mem
        self.maxcore_per_job = sanitized['maxcore']
        self.max_jobs = sanitized['pal_jobs']
        self.parallel_mode = sanitized['parallel_mode']

        self.pool = DynamicCorePool(
            total_cores=self.total_cores,
            total_memory_mb=self.total_memory,
            max_jobs=self.max_jobs,
            config=self.config,
            # The run directory: DELFIN runs in the folder of its CONTROL.txt.
            # The pool writes its metrics (one file per run) there.
            metrics_dir=_run_directory(),
        )

        pool_id = id(self.pool)
        banner_width = 63

        def _banner_line(text: str = "", *, align: str = "left") -> str:
            trimmed = (text or "")[:banner_width]
            if align == "center":
                inner = trimmed.center(banner_width)
            elif align == "right":
                inner = trimmed.rjust(banner_width)
            else:
                inner = trimmed.ljust(banner_width)
            return f"║{inner}║"

        banner_lines = [
            f"╔{'═' * banner_width}╗",
            _banner_line("GLOBAL JOB MANAGER INITIALIZED", align="center"),
            _banner_line(),
            _banner_line(f"• Pool ID: {pool_id}", align="left"),
            _banner_line(f"• Total cores: {self.total_cores}", align="left"),
            _banner_line(f"• Max concurrent jobs: {self.max_jobs}", align="left"),
            _banner_line(f"• Parallel mode: {self.parallel_mode.upper()}", align="left"),
            _banner_line(f"• Total memory: {self.total_memory} MB", align="left"),
        ]
        if self._slurm_node_memory_mb is not None:
            banner_lines.append(
                _banner_line(
                    f"• SLURM mem cap: {self._slurm_node_memory_mb} MB ({_resolve_slurm_mem_headroom():.0%} headroom)",
                    align="left",
                )
            )
        banner_lines += [
            f"╚{'═' * banner_width}╝",
        ]
        print("\n".join(banner_lines))
        self._config_signature = requested_signature

    def get_pool(self) -> DynamicCorePool:
        """Get the shared dynamic core pool.

        Returns:
            The shared DynamicCorePool instance.

        Raises:
            RuntimeError: If manager hasn't been initialized yet.
        """
        if self.pool is None:
            logger.warning(
                "Global job manager not initialized - this may be a subprocess. "
                "Returning None to allow fallback to local pool."
            )
            raise RuntimeError(
                "Global job manager not initialized. Call initialize(config) first."
            )
        return self.pool

    def is_initialized(self) -> bool:
        """Check if the global manager has been initialized.

        Returns:
            True if initialized, False otherwise.
        """
        return self.pool is not None

    def get_effective_cores_for_workflow(self, workflow_context: str = "") -> int:
        """Calculate effective cores available for a workflow.

        This method accounts for parallel workflows that might be running.
        For example, if ox and red workflows run in parallel, each gets
        half the total cores.

        Args:
            workflow_context: Optional context info for logging

        Returns:
            Number of cores this workflow can use
        """
        # For now, return total cores
        # This will be enhanced to track active workflows
        return self.total_cores

    def resolve_job_resources(
        self,
        *,
        requested_cores: Optional[int] = None,
        requested_maxcore: Optional[int] = None,
    ) -> Tuple[int, int]:
        """Clamp a job's resource request to the active DELFIN ceiling."""
        core_limit = max(1, int(self.total_cores or 1))
        maxcore_limit = max(256, int(self.maxcore_per_job or 1000))

        if requested_cores is None:
            resolved_cores = core_limit
        else:
            resolved_cores = max(1, min(int(requested_cores), core_limit))

        if requested_maxcore is None:
            resolved_maxcore = maxcore_limit
        else:
            resolved_maxcore = max(256, min(int(requested_maxcore), maxcore_limit))

        return resolved_cores, resolved_maxcore

    def shutdown(self) -> None:
        """Shutdown the global manager and clean up resources."""
        self._terminate_all_processes(reason="shutdown")
        pool = self.pool
        if pool is not None:
            logger.info("Shutting down global job manager")
            pool.shutdown()
            if self.pool is pool:
                self.pool = None
        self._config_signature = None
        self.config = {}
        self.parallel_mode = "auto"
        self.total_cores = 1
        self.max_jobs = 1
        self.total_memory = 1000
        self.maxcore_per_job = 1000
        self._shutdown_requested.lower()

    def get_status(self) -> Dict[str, Any]:
        """Get current status of the global manager.

        Returns:
            Dictionary with manager status information
        """
        if self.pool is None:
            return {
                'initialized': False,
                'total_cores': self.total_cores,
                'max_jobs': self.max_jobs,
            }

        pool_status = self.pool.get_status()
        return {
            'initialized': True,
            'total_cores': self.total_cores,
            'max_jobs': self.max_jobs,
            'total_memory': self.total_memory,
            'parallel_mode': self.parallel_mode,
            'pool_status': pool_status,
        }

    def ensure_initialized(self, config: Dict[str, Any]) -> None:
        """Initialize the manager if required, otherwise keep the existing pool."""
        sanitized = self._sanitize_resource_config(config)
        requested_sig = self._config_signature_value(sanitized)

        if not self.is_initialized():
            self.initialize(sanitized)
            return

        if self._config_signature != requested_sig:
            logger.info(
                "Global manager already active (current %s, requested %s) – reusing existing pool",
                self._signature_str(self._config_signature),
                self._signature_str(requested_sig),
            )
            return

        # Update cached config to reflect any new auxiliary keys
        self.config.update(sanitized)
        self.parallel_mode = sanitized['parallel_mode']

    @classmethod
    def reset(cls) -> None:
        """Reset the singleton instance (mainly for testing).

        The instance's pool is shut down, its SIGINT watchdog ends, and the
        SIGINT/SIGTERM handlers it replaced are put back.

        WARNING: This should only be used in tests or when reinitializing
        the entire application.
        """
        with cls._lock:
            instance, cls._instance = cls._instance, None
        if instance is None or not instance._initialized:
            return  # made by __new__ alone: __init__ set nothing up
        instance._retired.set()
        instance._restore_signal_handlers()
        if instance.pool is not None:
            instance.pool.shutdown()

    def _restore_signal_handlers(self) -> None:
        """Put back the handlers this instance replaced, where still its own."""
        if threading.current_thread() is not threading.main_thread():
            return
        for signum, own, previous in (
            (signal.SIGINT, self._handle_sigint, self._previous_sigint_handler),
            (signal.SIGTERM, self._handle_sigterm, self._previous_sigterm_handler),
        ):
            if signal.getsignal(signum) == own:
                # None: the previous handler was not installed from Python.
                signal.signal(signum, signal.SIG_DFL if previous is None else previous)
        self._signal_handler_installed = False
        self._sigterm_handler_installed = False

    @staticmethod
    def _config_signature_value(config: Dict[str, Any]) -> Tuple[int, int, int, str]:
        return (
            int(config.get('PAL', 1)),
            int(config.get('maxcore', 1000)),
            int(config.get('pal_jobs', 1)),
            str(config.get('parallel_mode', 'auto')),
        )

    def _sanitize_resource_config(self, config: Dict[str, Any]) -> Dict[str, Any]:
        cfg: Dict[str, Any] = dict(config or {})

        pal = max(1, _safe_int(cfg.get('PAL'), self.total_cores or 1))
        maxcore = max(256, _safe_int(cfg.get('maxcore'), self.maxcore_per_job or 1000))

        slurm_mem = _slurm_node_memory_mb()
        if slurm_mem is not None and slurm_mem > 0:
            headroom = _resolve_slurm_mem_headroom()
            cap = int(slurm_mem * headroom)
            if pal * maxcore > cap:
                derated = max(256, cap // pal)
                if derated < maxcore:
                    logger.warning(
                        "Derating maxcore %d MB → %d MB per core: PAL=%d × original "
                        "maxcore would request %d MB, but SLURM allocation %d MB × "
                        "%.0f%% headroom caps the pool at %d MB. Without this derate, "
                        "a single PAL-wide ORCA job would never fit and the scheduler "
                        "would deadlock until walltime.",
                        maxcore, derated, pal,
                        pal * maxcore, slurm_mem,
                        headroom * 100, cap,
                    )
                    maxcore = derated

        pal_jobs_raw = cfg.get('pal_jobs')
        pal_jobs = _safe_int(pal_jobs_raw, 0)

        parallel_token = _normalize_parallel_token(cfg.get('parallel_workflows', 'auto'))
        if parallel_token == "disable":
            pal_jobs = 1
        if pal_jobs <= 0:
            pal_jobs = _default_pal_jobs_for_makespan(pal)
        pal_jobs = max(1, min(pal_jobs, pal))

        cfg.update({
            'PAL': pal,
            'maxcore': maxcore,
            'pal_jobs': pal_jobs,
            'parallel_mode': parallel_token,
        })
        return cfg

    @staticmethod
    def _signature_str(signature: Optional[Tuple[int, int, int, str]]) -> str:
        if signature is None:
            return "PAL=?, maxcore=?, pal_jobs=?, parallel=?"
        pal, maxcore, pal_jobs, parallel = signature
        return f"PAL={pal}, maxcore={maxcore}, pal_jobs={pal_jobs}, parallel={parallel}"

    # ------------------------------------------------------------------
    # Signal handling and subprocess tracking
    # ------------------------------------------------------------------

    def _install_signal_handler(self) -> None:
        if self._signal_handler_installed:
            return
        if threading.current_thread() is not threading.main_thread():
            logger.debug("Skipping SIGINT handler installation (not main thread)")
            return
        try:
            if os.environ.get("DELFIN_DISABLE_WAKEUP_FD"):
                logger.info("DELFIN_DISABLE_WAKEUP_FD set – skipping wakeup_fd installation")
            else:
                try:
                    # Ensure signals wake up Python even if blocked in syscalls
                    import fcntl
                    if self._wakeup_fd is None:
                        rd, wr = os.pipe()
                        for fd in (rd, wr):
                            flags = fcntl.fcntl(fd, fcntl.F_GETFL)
                            fcntl.fcntl(fd, fcntl.F_SETFL, flags | os.O_NONBLOCK)
                        self._wakeup_fd = wr
                        # warn_on_full_buffer=False to avoid errors when signal comes during shutdown
                        self._previous_wakeup_fd = signal.set_wakeup_fd(wr, warn_on_full_buffer=False)
                except Exception:
                    logger.debug("Could not install signal wakeup fd", exc_info=True)

            self._ensure_interrupt_worker()
            self._previous_sigint_handler = signal.getsignal(signal.SIGINT)
            signal.signal(signal.SIGINT, self._handle_sigint)
            self._signal_handler_installed = True
            logger.info("Registered GlobalJobManager SIGINT handler (previous=%s)", self._previous_sigint_handler)
        except Exception as exc:  # noqa: BLE001
            logger.debug("Failed to install SIGINT handler: %s", exc)

    def _install_sigterm_handler(self) -> None:
        """Install SIGTERM handler for tmux/screen compatibility."""
        if self._sigterm_handler_installed:
            return
        if threading.current_thread() is not threading.main_thread():
            return
        try:
            self._ensure_interrupt_worker()
            self._previous_sigterm_handler = signal.getsignal(signal.SIGTERM)
            signal.signal(signal.SIGTERM, self._handle_sigterm)
            self._sigterm_handler_installed = True
            logger.info("Registered SIGTERM handler for tmux/screen Ctrl+C compatibility")
        except Exception as exc:  # noqa: BLE001
            logger.debug("Failed to install SIGTERM handler: %s", exc)

    def _start_stdin_interrupt_monitor(self) -> None:
        """Start a background watcher that converts raw Ctrl+C characters to SIGINT.

        In some tmux/screen setups the terminal may pass through ^C bytes instead
        of delivering SIGINT. This lightweight monitor catches those bytes and
        triggers SIGINT for the main process so cleanup still runs.
        """
        if self._stdin_monitor_started:
            return
        if os.environ.get("DELFIN_DISABLE_STDIN_MONITOR"):
            logger.debug("DELFIN_DISABLE_STDIN_MONITOR set – skipping stdin interrupt monitor")
            return
        try:
            import sys
            import select
        except Exception:
            return

        # Only a terminal can send a raw Ctrl+C byte. Without one -- sbatch
        # (stdin /dev/null, no controlling tty), nohup, a dashboard start in
        # its own session, a pipe -- select() reports stdin readable at once,
        # read() returns b'' at EOF, and the loop below would spin one CPU at
        # 100 % for the whole run, competing for the GIL with the main thread.
        try:
            stdin_fd = sys.stdin.fileno() if hasattr(sys.stdin, "fileno") else None
        except Exception:
            stdin_fd = None
        try:
            stdin_is_tty = stdin_fd is not None and os.isatty(stdin_fd)
        except Exception:
            stdin_is_tty = False
        if not stdin_is_tty:
            logger.debug("stdin is not a terminal – skipping stdin interrupt monitor")
            return

        manager_self = self

        def _monitor() -> None:
            logger.info("stdin interrupt monitor thread started")
            fds = [stdin_fd]
            # Fallback: read from controlling TTY directly (nested tmux/screen)
            try:
                tty = os.open("/dev/tty", os.O_RDONLY | os.O_NONBLOCK)
                fds.append(tty)
            except Exception:
                tty = None

            # Ends with the manager: reset() retires it, and a retired
            # manager's monitor must not keep reading stdin for the next one.
            # It also ends when every descriptor has reached EOF.
            while fds and not manager_self._retired.is_set():
                try:
                    rlist, _, _ = select.select(fds, [], [], 1.0)
                    if not rlist:
                        continue
                    for ready_fd in rlist:
                        try:
                            data = os.read(ready_fd, 1)
                        except BlockingIOError:
                            continue
                        except Exception:
                            data = b""
                        if not data:
                            # EOF (terminal hung up, stdin closed): this
                            # descriptor stays readable forever -- drop it
                            # instead of selecting on it in a tight loop.
                            fds.remove(ready_fd)
                            continue
                        if data == b"\x03":  # Ctrl+C character
                            logger.info("stdin monitor: detected raw Ctrl+C byte")
                            # Deliver a real SIGINT to this process: the handler
                            # then runs in the main thread and interrupts it.
                            # Calling the handler here ran it in this thread --
                            # the main thread went on, and every later Ctrl+C
                            # was swallowed as "cleanup already in progress".
                            try:
                                os.kill(os.getpid(), signal.SIGINT)
                            except OSError:
                                logger.debug("stdin monitor: could not raise SIGINT", exc_info=True)
                except Exception as exc:
                    logger.debug("stdin monitor error: %s", exc, exc_info=True)
                    break
            logger.debug("stdin interrupt monitor thread exiting")
            if tty is not None:
                try:
                    os.close(tty)
                except Exception:
                    pass

        t = threading.Thread(target=_monitor, name="delfin-stdin-monitor", daemon=True)
        t.start()
        self._stdin_monitor_started = True

    def ensure_signal_handlers(self) -> None:
        """Ensure SIGINT/SIGTERM handlers and stdin monitor are active."""
        try:
            self._install_signal_handler()
        except Exception:
            logger.debug("ensure_signal_handlers: SIGINT install failed", exc_info=True)

        try:
            self._install_sigterm_handler()
        except Exception:
            logger.debug("ensure_signal_handlers: SIGTERM install failed", exc_info=True)

        try:
            self._start_stdin_interrupt_monitor()
        except Exception:
            logger.debug("ensure_signal_handlers: stdin monitor failed", exc_info=True)

        try:
            self._start_signal_watchdog()
        except Exception:
            logger.debug("ensure_signal_handlers: watchdog failed", exc_info=True)

    def _start_signal_watchdog(self) -> None:
        """Background thread that re-applies SIGINT handler if another module resets it."""
        if self._sig_watchdog_started:
            return
        if threading.current_thread() is not threading.main_thread():
            return

        manager_self = self

        def _same_handler(current, desired) -> bool:
            if current is desired:
                return True
            try:
                import types
                if isinstance(current, types.MethodType) and isinstance(desired, types.MethodType):
                    return current.__func__ is desired.__func__ and current.__self__ is desired.__self__
            except Exception:
                pass
            return False

        def _watch() -> None:
            import sys
            desired = manager_self._handle_sigint
            last_reported = None
            # Waits on the event, not in time.sleep: reset() ends the thread at
            # once, and code that replaces time.sleep cannot turn it into a
            # busy loop.
            while not (manager_self._shutdown_requested.is_set()
                       or manager_self._retired.is_set()):
                try:
                    current = signal.getsignal(signal.SIGINT)
                    if not _same_handler(current, desired):
                        current_repr = repr(current)
                        if current_repr != last_reported:
                            logger.warning(
                                "SIGINT handler changed externally (%s) – reinstalling DELFIN handler",
                                current,
                            )
                            last_reported = current_repr
                        try:
                            signal.signal(signal.SIGINT, desired)
                        except Exception:
                            logger.debug("Signal watchdog failed to reinstall SIGINT", exc_info=True)
                        else:
                            try:
                                sys.stderr.write("⇢ Reinstalled SIGINT handler\n")
                                sys.stderr.flush()
                            except Exception:
                                pass
                    manager_self._retired.wait(1.0)
                except Exception:
                    logger.debug("Signal watchdog loop error", exc_info=True)
                    manager_self._retired.wait(2.0)

        if os.environ.get("DELFIN_DISABLE_SIGINT_WATCHDOG"):
            logger.debug("DELFIN_DISABLE_SIGINT_WATCHDOG set – skipping SIGINT handler watchdog")
            return

        t = threading.Thread(target=_watch, name="delfin-sigint-watchdog", daemon=True)
        t.start()
        self._sig_watchdog_started = True

    # The signal handlers below run in the main thread between two bytecodes
    # -- possibly while that thread holds a lock (queue.Queue.mutex inside a
    # submit loop, the logging lock, the pool lock). They therefore take no
    # lock and do no logging: they raise the interrupt flag, SIGKILL the
    # tracked ORCA process groups (plain syscalls over a lock-free snapshot),
    # wake the interrupt worker thread and raise KeyboardInterrupt. The worker
    # does the rest -- logging, the straggler scan, the pool shutdown -- in
    # ordinary thread context.

    def _ensure_interrupt_worker(self) -> None:
        """Start the thread that finishes an interrupt outside the handler."""
        if getattr(self, "_interrupt_wake_fd", None) is not None:
            return
        try:
            import fcntl
            rd, wr = os.pipe()
            for fd in (rd, wr):
                flags = fcntl.fcntl(fd, fcntl.F_GETFL)
                fcntl.fcntl(fd, fcntl.F_SETFL, flags | os.O_NONBLOCK)
        except Exception:  # noqa: BLE001
            logger.debug("Could not create the interrupt wake pipe", exc_info=True)
            return
        self._interrupt_wake_fd = wr
        manager_self = self

        def _run_interrupt_worker() -> None:
            import select
            try:
                while not manager_self._retired.is_set():
                    try:
                        ready, _, _ = select.select([rd], [], [], 1.0)
                    except (OSError, ValueError):
                        break
                    if not ready:
                        continue
                    try:
                        data = os.read(rd, 64)
                    except BlockingIOError:
                        continue
                    except OSError:
                        break
                    for signum in data:
                        manager_self._finish_interrupt(signum)
            finally:
                manager_self._interrupt_wake_fd = None
                for fd in (rd, wr):
                    try:
                        os.close(fd)
                    except OSError:
                        pass

        threading.Thread(
            target=_run_interrupt_worker, name="delfin-interrupt-worker", daemon=True
        ).start()

    def _finish_interrupt(self, signum: int) -> None:
        """The part of an interrupt that needs locks and logging (worker thread)."""
        name = "SIGTERM" if signum == signal.SIGTERM else "SIGINT"
        self._shutdown_requested.set()
        logger.warning("%s received – aborting active DELFIN jobs and ORCA processes.", name)
        try:
            self._perform_interrupt_shutdown(
                signum, pool=getattr(self, "_interrupted_pool", None))
        except Exception:  # noqa: BLE001
            logger.warning("Error while shutting down after %s", name, exc_info=True)
        _signal_safe_write(b"\xe2\x87\xa2 Cleanup complete, exiting...\n")

    def _kill_tracked_groups_from_signal(self) -> None:
        """SIGKILL every tracked ORCA process group; safe inside a signal handler."""
        try:
            records = list(self._tracked_processes.values())  # C-level copy, no lock
        except RuntimeError:
            return
        if records:
            _signal_safe_write(
                f"\u21e2 Terminating {len(records)} tracked ORCA process(es)...\n".encode()
            )
        for record in records:
            # Ended already (returncode set by an earlier wait): its pid or
            # group may belong to someone else now. Read only -- no poll()
            # in a signal handler.
            if getattr(record.process, "returncode", None) is not None:
                continue
            try:
                if record.pgid is not None and hasattr(os, "killpg"):
                    os.killpg(record.pgid, signal.SIGKILL)
                else:
                    os.kill(record.pid, signal.SIGKILL)
            except OSError:
                pass

    def _signal_interrupt(self, signum: int, marker: bytes) -> None:
        """Handler body shared by SIGINT and SIGTERM (no lock, no logging)."""
        _signal_safe_write(marker)
        self._shutdown_requested.raise_from_signal()
        # The pool this signal interrupts, fixed now: plain attribute writes,
        # no lock. Marked shut down at once, so neither a submit nor an
        # initialize() that runs before the worker reuses it; the worker
        # shuts down exactly this one, never a pool built after the signal.
        pool = self.pool
        if pool is not None:
            pool._shutdown = True
        self._interrupted_pool = pool
        self._kill_tracked_groups_from_signal()
        wake_fd = getattr(self, "_interrupt_wake_fd", None)
        if wake_fd is not None:
            try:
                os.write(wake_fd, bytes([int(signum) & 0xFF]))
            except OSError:
                pass

    def _handle_sigterm(self, signum, frame) -> None:  # noqa: ANN001
        """Handle SIGTERM (e.g., tmux/screen sending SIGTERM on Ctrl+C)."""
        if self._shutdown_requested.is_set():
            # Cleanup is under way; a repeated request is not swallowed, and
            # kills what was registered since the first one.
            self._kill_tracked_groups_from_signal()
            raise KeyboardInterrupt
        self._signal_interrupt(signum, "\n🛑 SIGTERM received – terminating DELFIN/ORCA...\n".encode())
        # Emulate default behavior: raise KeyboardInterrupt for higher-level handlers
        raise KeyboardInterrupt

    def _handle_sigint(self, signum, frame) -> None:  # noqa: ANN001
        if self._shutdown_requested.is_set():
            # A second Ctrl+C while cleanup runs interrupts again instead of
            # being swallowed: the user can always get out. ORCA groups
            # registered since the first Ctrl+C are killed first.
            self._kill_tracked_groups_from_signal()
            raise KeyboardInterrupt

        self._signal_interrupt(signum, b"\n\xf0\x9f\x9b\x91 SIGINT received - terminating DELFIN/ORCA...\n")

        previous = self._previous_sigint_handler
        if previous in (None, signal.SIG_IGN):
            raise KeyboardInterrupt
        if previous is signal.SIG_DFL:
            raise KeyboardInterrupt
        try:
            previous(signum, frame)
        except KeyboardInterrupt:
            raise
        except Exception:  # noqa: BLE001
            raise KeyboardInterrupt
        else:
            raise KeyboardInterrupt

    def _perform_interrupt_shutdown(self, signum: int, pool: Any = _CURRENT_POOL) -> None:
        """Kill the processes and shut down *pool* (default: the current one).

        The interrupt worker passes the pool the signal handler captured: a
        pool that initialize() built after the signal is never shut down.
        """
        reason = f"signal {signum}"
        self._terminate_all_processes(reason=reason)

        # Also kill any ORCA processes that might not be registered yet
        # (race condition: ORCA starts in thread but not yet registered)
        self._kill_straggler_orca_processes()

        if pool is _CURRENT_POOL:
            pool = self.pool
        if pool is not None:
            try:
                # On interrupt: don't wait for jobs, cancel pending
                pool.shutdown(wait=False, cancel_pending=True)
            except Exception as exc:  # noqa: BLE001
                logger.warning("Error while shutting down core pool after SIGINT: %s", exc)
            # self.pool stays: the main thread's shutdown() still waits for
            # the job threads through it (dropping it here raced with that).
            # A shut-down pool never takes a job again; the next initialize()
            # in this process sees _shutdown and builds a live one.

    def _kill_straggler_orca_processes(self) -> None:
        """Kill any ORCA processes that might not have been registered yet.

        This handles the race condition where Ctrl+C is pressed right after
        ORCA processes are started but before they're registered with the manager.
        """
        try:
            import psutil
        except ImportError:
            return

        try:
            current_pid = os.getpid()
            my_process = psutil.Process(current_pid)

            # Get all child processes (includes grandchildren)
            children = my_process.children(recursive=True)
            killed_count = 0

            for child in children:
                try:
                    name = child.name().lower()
                    # Kill if it's an ORCA process
                    if 'orca' in name:
                        try:
                            child.kill()  # SIGKILL immediately
                            killed_count += 1
                            logger.debug("Killed straggler ORCA process: PID %s (%s)", child.pid, name)
                        except (psutil.NoSuchProcess, psutil.AccessDenied):
                            pass
                except (psutil.NoSuchProcess, psutil.AccessDenied):
                    continue

            if killed_count > 0:
                logger.warning("Killed %d straggler ORCA process(es)", killed_count)

        except Exception as exc:  # noqa: BLE001
            logger.debug("Error while killing straggler ORCA processes: %s", exc)

    def register_subprocess(self, process: Any, *, label: str = "", cwd: Optional[str] = None) -> Optional[str]:
        """Register a subprocess for signal-triggered cleanup."""
        if process is None:
            return None
        try:
            pid = process.pid
        except Exception:  # noqa: BLE001
            return None

        try:
            pgid = os.getpgid(pid) if hasattr(os, "getpgid") else None
        except Exception:  # noqa: BLE001
            pgid = None

        with self._tracked_lock:
            self._tracked_counter += 1
            token = f"{pid}:{self._tracked_counter}"
            record = _TrackedProcess(
                token=token,
                pid=pid,
                pgid=pgid,
                label=label or f"pid {pid}",
                process=process,
                start_time=time.time(),
                cwd=str(cwd) if cwd else None,
            )
            self._tracked_processes[token] = record

        # The job running on this thread started it: its CPU time is that
        # job's computing time (timeouts count CPU time, not wall clock).
        pool = self.pool
        if pool is not None and hasattr(pool, "note_job_process"):
            try:
                from delfin.workflows.scheduling.pool import get_current_job_id
                pool.note_job_process(get_current_job_id(), pid)
            except Exception:  # noqa: BLE001
                logger.debug("Could not attach pid %s to its pool job", pid, exc_info=True)

        logger.debug(
            "Registered subprocess %s (pid=%s, pgid=%s, label=%s)",
            token,
            pid,
            pgid,
            label or "<unnamed>",
        )
        return token

    def unregister_subprocess(self, token: Optional[str]) -> None:
        if not token:
            return
        with self._tracked_lock:
            record = self._tracked_processes.pop(token, None)
        if record:
            logger.debug("Unregistered subprocess %s (pid=%s)", token, record.pid)

    def _terminate_all_processes(self, *, reason: str) -> None:
        with self._tracked_lock:
            records: List[_TrackedProcess] = list(self._tracked_processes.values())
        if not records:
            return

        logger.debug("Terminating %d tracked ORCA process group(s) (%s)", len(records), reason)
        for record in records:
            self._terminate_tracked_process(record)

    def _terminate_tracked_process(self, record: _TrackedProcess) -> None:
        process = record.process
        if process.poll() is not None:
            self.unregister_subprocess(record.token)
            return

        pgid = record.pgid
        label = record.label or f"pid {record.pid}"

        # On interrupt: be aggressive - use SIGKILL immediately for process groups
        # ORCA MPI processes often don't respond to SIGTERM in a timely manner
        if pgid is not None and hasattr(os, "killpg"):
            try:
                # Send SIGKILL directly to entire process group (including all MPI workers)
                os.killpg(pgid, signal.SIGKILL)
                logger.warning("Sent SIGKILL to process group %s (%s)", pgid, label)
            except ProcessLookupError:
                logger.debug("Process group %s already exited", pgid)
                self.unregister_subprocess(record.token)
                return
            except Exception as exc:  # noqa: BLE001
                logger.warning("Failed to SIGKILL process group %s: %s", pgid, exc)
                # Fallback: try to kill the main process
                try:
                    process.kill()
                except Exception:  # noqa: BLE001
                    pass
        else:
            # No process group support - kill main process only
            try:
                process.kill()
                logger.warning("Sent SIGKILL to %s", label)
            except ProcessLookupError:
                logger.debug("Process %s already exited", label)
                self.unregister_subprocess(record.token)
                return
            except Exception as exc:  # noqa: BLE001
                logger.warning("Failed to kill %s: %s", label, exc)

        # Wait very briefly for process to exit (non-blocking)
        try:
            process.wait(timeout=0.1)  # Very short timeout
        except subprocess.TimeoutExpired:
            # Process didn't exit yet, but we don't care - we sent SIGKILL
            logger.debug("Process %s did not exit immediately after SIGKILL (will become zombie)", label)
        except Exception as exc:  # noqa: BLE001
            logger.debug("Error while waiting for %s termination: %s", label, exc)

        # Always unregister, even if process is zombie
        self.unregister_subprocess(record.token)


# Convenience function for getting the global manager
def get_global_manager() -> GlobalJobManager:
    """Get the global job manager instance.

    Returns:
        The GlobalJobManager singleton instance
    """
    return GlobalJobManager()


def bootstrap_global_manager_from_env(env_var: str = "DELFIN_CHILD_GLOBAL_MANAGER") -> None:
    """Initialize the global manager from serialized config in the environment.

    Child OCCUPIER processes spawned by DELFIN use this hook to ensure they
    attach to a properly configured global dynamic pool instead of creating
    ad-hoc local managers.

    Args:
        env_var: Environment variable containing a JSON config snippet.
    """
    payload = os.environ.get(env_var)
    if not payload:
        return

    try:
        config = json.loads(payload)
    except json.JSONDecodeError as exc:  # noqa: BLE001
        logger.warning("Failed to decode %s payload for global manager bootstrap: %s", env_var, exc)
        return

    try:
        manager = get_global_manager()
        manager.ensure_initialized(config)
    except Exception as exc:  # noqa: BLE001
        logger.warning("Failed to initialize global manager from %s: %s", env_var, exc)

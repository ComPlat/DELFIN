"""Run the numerical process tree under DELFIN's existing budget guard."""

import os
import signal
import subprocess

from delfin.agent.process_budget import BudgetGuard, BudgetLimits


class ResourceExceeded(RuntimeError):
    pass


def _kill_group(pid):
    try:
        os.killpg(pid, signal.SIGKILL)
    except ProcessLookupError:
        pass


def run_child(command, *, timeout, memory_mb, workers, threads, **kwargs):
    if os.name != "posix" or not os.path.isdir("/proc"):
        raise ValueError("Bounded XC worker execution currently requires Linux /proc")
    kwargs.pop("check", None)
    with subprocess.Popen(command, start_new_session=True, **kwargs) as child:
        guard = BudgetGuard(
            child.pid,
            limits=BudgetLimits(
                max_processes=workers + 8,
                max_rss_mb=memory_mb,
                max_cpu_seconds=timeout * workers * threads * 1.1,
            ),
            poll_s=0.1,
            term_grace_s=0.2,
        ).start()
        try:
            code = child.wait(timeout=timeout)
            if guard.breach:
                raise ResourceExceeded(guard.breach.message)
            return subprocess.CompletedProcess(command, code)
        finally:
            # Always clean descendants, including on timeout, cancellation,
            # pool crash or normal parent exit. Children share this session.
            _kill_group(child.pid)
            child.wait()
            guard.stop()

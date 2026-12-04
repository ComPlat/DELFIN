"""Run a command so that nothing it starts outlives it -- on every host.

The process cage (bubblewrap with a PID namespace) gives this where
unprivileged user namespaces work. Many hosts have no such thing: a CI
runner without bubblewrap, an HPC login node with user namespaces turned
off, macOS. There ``subprocess.run`` killed only the direct child at a
timeout, so a pipeline member, an ``&`` job or a ``nohup`` survived the
command and the stop, and the command shared the agent's terminal, where
a TIOCSTI ioctl can type into the user's shell on older kernels.

This is the floor that holds everywhere POSIX process groups exist:

* the command leads a session of its own -- no controlling terminal, so
  nothing can be typed into the agent's or the user's terminal;
* stdin is ``/dev/null`` unless input is given;
* when the command exits, or its time is up, or the caller is interrupted,
  its whole process group is ended (SIGTERM, then SIGKILL).

A process that starts a session of its own escapes the group; the cage,
where it works, catches that too. Never used for the background shells,
which are meant to outlive the call that started them.
"""
from __future__ import annotations

import logging
import os
import signal
import subprocess
import threading
import time
from typing import Any, Callable, Optional, Sequence, Union

_GRACE_S = 2.0
_DRAIN_S = 2.0


def end_group(pgid: int, grace_s: float = _GRACE_S) -> None:
    """End every process in group ``pgid``: SIGTERM, then SIGKILL. Never raises."""
    if not pgid or pgid <= 1 or not hasattr(os, "killpg"):
        return
    if pgid == os.getpgrp():
        return              # never the caller's own group
    for sig in (signal.SIGTERM, signal.SIGKILL):
        try:
            os.killpg(pgid, sig)
        except (ProcessLookupError, PermissionError):
            return
        except OSError:
            return
        deadline = time.monotonic() + (grace_s if sig == signal.SIGTERM else 0.5)
        while time.monotonic() < deadline:
            try:
                os.killpg(pgid, 0)
            except (ProcessLookupError, PermissionError, OSError):
                return
            time.sleep(0.02)


class _Sink(list):
    """Where a reader puts what a pipe delivers: kept in memory, until a
    demoted command's caller redirects it to a file (BG2). The switch is
    one locked step -- what arrived so far is handed over first, then
    every later chunk goes straight there -- so nothing is lost, doubled
    or reordered, and no second reader ever touches the pipe."""

    def __init__(self) -> None:
        super().__init__()
        self._lock = threading.Lock()
        self._to: Optional[Callable[[bytes], None]] = None

    def append(self, chunk: bytes) -> None:  # type: ignore[override]
        with self._lock:
            if self._to is None:
                super().append(chunk)
                return
            to = self._to
        to(chunk)

    def redirect(self, to: Callable[[bytes], None]) -> None:
        with self._lock:
            so_far = b"".join(self)
            self.clear()
            if so_far:
                to(so_far)
            self._to = to


def _reader(stream, sink: list) -> None:
    # read1: what the pipe has now. read(n) waits for n bytes or the end,
    # so a quiet command's output arrived only when it ended -- and a
    # command handed back alive (BG2) had none to hand over.
    read = getattr(stream, "read1", None) or stream.read
    try:
        while True:
            chunk = read(65536)
            if not chunk:
                break
            sink.append(chunk)
    except (OSError, ValueError):
        pass


#: Returned when the caller asked for the command to stop. 130 is what a
#: shell reports for an interrupted command, which is what this is.
STOPPED_RETURNCODE = 130


def python_unbuffered(env: dict) -> dict:
    """``env`` in place, with a child Python writing as it prints.

    A redirected stdout is block-buffered, so `python script.py > out.txt`
    showed an empty file until the script ENDED. Measured 2026-11-30: a
    lab user's background job looked hung to the agent that started it,
    and the agent reported a stall that was never there.

    SET, not defaulted: the variable's presence is not the promise.
    CPython treats an empty value and "0" as OFF -- measured on 3.11,
    ``sys.stdout.write_through`` is False for both and True for "1" and
    for any other non-empty text -- so a parent that exported
    ``PYTHONUNBUFFERED=0`` would keep every child buffered while looking
    like it had asked for the opposite. Nothing DELFIN runs wants a
    buffered child: a job's output is read WHILE it runs (bash_output)
    and an agent reads the file it just started filling.

    One definition for the three paths that reach a child here: the
    foreground shell tool, the command demoted to the background at its
    timeout (which keeps the env it started with), and a background job
    (``bash_jobs.start`` calls this too, for a caller that built its own
    env). ``env=None`` is left alone -- Popen's ``None`` means the
    parent's own environment, which is DELFIN's process, not the user's
    command, and is not this function's to rewrite.
    """
    if env is not None:
        env["PYTHONUNBUFFERED"] = "1"
    return env


#: How often the wait looks at ``should_stop``. Short enough that Stop
#: feels immediate, long enough to cost nothing on a quiet wait.
_POLL_S = 0.25


def run(
    args: Sequence[str],
    *,
    cwd: Optional[str] = None,
    env: Optional[dict] = None,
    timeout: Optional[float] = None,
    shell: bool = False,
    input: Optional[str] = None,
    text: bool = True,
    should_stop: Optional[Callable[[], bool]] = None,
    budget: bool = False,
    budget_profile: str | None = None,
    demote_on_timeout: bool = False,
    pass_fds: Sequence[int] = (),
) -> subprocess.CompletedProcess:
    """Like ``subprocess.run(argv, capture_output=True)``, contained.

    ``pass_fds`` are file descriptors the command inherits besides the
    standard three (``subprocess.Popen``'s): a status pipe a cage builder
    reads after the run (``branch_cage``).

    ``args`` is an argv list and is executed as given, never through a
    shell: a command line goes to :func:`run_shell`. ``shell`` is kept
    only to refuse ``True``, which with a list made ``/bin/sh -c`` run
    ``args[0]`` alone and turned every later element into a positional
    parameter of that script. ``/bin/bash -c <command>`` in ``args`` is
    the agent's own, already gated shell command, run deliberately.

    Returns when the command's own process exits; whatever it left running
    in its group is ended then. Raises ``subprocess.TimeoutExpired`` (with
    the output so far) when ``timeout`` passes, after ending the group.

    ``should_stop`` is asked every quarter second while waiting. When it
    says yes the group is ended and the result comes back with
    ``STOPPED_RETURNCODE`` and the output so far. Without it a command
    could only be waited out: a session that pressed Stop during a
    half-hour test run went on looking frozen until the run finished,
    because the worker was inside this wait and nothing in it ever
    looked (2026-09-17).

    ``budget`` watches the command's process tree against
    ``process_budget`` (processes, summed memory, summed CPU) and ends
    the group on a breach, saying so at the end of stderr. A timeout
    bounds a command that waits; this bounds one that multiplies -- a
    single gate run once fanned out into ~75 nested login shells on a
    shared login node (2026-09-25), and only an outside watcher saw it.

    ``demote_on_timeout`` (BG2): when the timeout passes, the command is
    NOT ended -- its process, pipes and reader threads are handed back in
    a :class:`Demoted` so the caller can move a foreground command to the
    background instead of killing it (the JC3 live run 6, 2026-11-15:
    the timeout ended an ORCA optimisation minutes in). The demote path
    changes nothing else: containment, budget, stop and the end-of-run
    group cleanup are those of the normal path. Everything it returns or
    raises on -- a normal exit, a stop, a budget breach, an error -- is
    the normal path's.
    """
    if shell:
        raise TypeError("contained_run.run executes an argv list; a shell "
                        "command line goes to contained_run.run_shell")
    if isinstance(args, (str, bytes)):
        raise TypeError("contained_run.run takes an argv list, not a "
                        "command line; use contained_run.run_shell for one")
    args = list(args)
    if args and os.path.basename(args[0]) == "bwrap":
        # BW1: bind targets must exist at the moment bwrap starts -- the
        # one boundary that observes the state bwrap actually sees. An
        # argv built earlier can name a target that vanished since (the
        # measured EROFS failure: bwrap's mkdir-parents under a read-only
        # bind of /). Createable targets are made to exist here, with the
        # owner's mode; a mask is never degraded to a -try form.
        from . import cage_binds as _cb
        _cb.ensure_argv_bind_targets(args)
    proc = subprocess.Popen(
        args, cwd=cwd, env=python_unbuffered(env), shell=False,
        stdin=subprocess.PIPE if input is not None else subprocess.DEVNULL,
        stdout=subprocess.PIPE, stderr=subprocess.PIPE,
        start_new_session=True, pass_fds=tuple(pass_fds),
    )
    return _supervise(proc, args, timeout=timeout, input=input, text=text,
                      should_stop=should_stop, budget=budget,
                      budget_profile=budget_profile,
                      demote_on_timeout=demote_on_timeout)


def run_shell(
    command: str,
    *,
    cwd: Optional[str] = None,
    env: Optional[dict] = None,
    timeout: Optional[float] = None,
    input: Optional[str] = None,
    text: bool = True,
    should_stop: Optional[Callable[[], bool]] = None,
    budget: bool = False,
    budget_profile: str | None = None,
) -> subprocess.CompletedProcess:
    """:func:`run` for one command line interpreted by ``/bin/sh``.

    For text that is a shell command by construction: a hook command
    the user configured, whose substituted values ``hooks._expand`` has
    quoted. Containment, budget, stop and timeout are those of
    :func:`run`. A list is refused: Popen would run its first element
    as the script and pass the rest as positional parameters.
    """
    if not isinstance(command, str):
        raise TypeError("contained_run.run_shell takes one command line "
                        "(str); an argv list goes to contained_run.run")
    proc = subprocess.Popen(
        command, cwd=cwd, env=python_unbuffered(env), shell=True,
        stdin=subprocess.PIPE if input is not None else subprocess.DEVNULL,
        stdout=subprocess.PIPE, stderr=subprocess.PIPE,
        start_new_session=True,
    )
    return _supervise(proc, command, timeout=timeout, input=input, text=text,
                      should_stop=should_stop, budget=budget,
                      budget_profile=budget_profile)


def _supervise(
    proc: subprocess.Popen,
    args: Union[str, Sequence[str]],
    *,
    timeout: Optional[float],
    input: Optional[str],
    text: bool,
    should_stop: Optional[Callable[[], bool]],
    budget: bool,
    budget_profile: str | None,
    demote_on_timeout: bool = False,
) -> subprocess.CompletedProcess:
    """The wait of :func:`run` and :func:`run_shell` on a started ``proc``
    that leads its own session: input, budget, stop, timeout, and the end
    of its whole process group."""
    pgid = proc.pid
    guard = None
    if budget or budget_profile is not None:
        try:
            from .process_budget import BudgetGuard
            if budget_profile is not None:
                # A named profile: the caller picked it, and it carries its
                # own limits (hooks and tests are not foreground calls).
                guard = BudgetGuard(proc.pid, profile=budget_profile).start()
            else:
                guard = BudgetGuard(proc.pid).start()
        except Exception:
            guard = None
    out: list[bytes] = _Sink()
    err: list[bytes] = _Sink()
    readers = [threading.Thread(target=_reader, args=(proc.stdout, out), daemon=True),
               threading.Thread(target=_reader, args=(proc.stderr, err), daemon=True)]
    for t in readers:
        t.start()
    timed_out = False
    stopped = False
    demoted: Optional[Demoted] = None
    try:
        if input is not None:
            try:
                proc.stdin.write(input.encode("utf-8") if isinstance(input, str) else input)
                proc.stdin.close()
            except (BrokenPipeError, OSError):
                pass
        try:
            probe = should_stop
            if probe is None:
                proc.wait(timeout=timeout)
            else:
                deadline = (None if timeout is None
                            else time.monotonic() + float(timeout))
                while True:
                    slice_s = _POLL_S
                    if deadline is not None:
                        left = deadline - time.monotonic()
                        if left <= 0:
                            raise subprocess.TimeoutExpired(args, timeout)
                        slice_s = min(_POLL_S, left)
                    try:
                        proc.wait(timeout=slice_s)
                        break
                    except subprocess.TimeoutExpired:
                        pass
                    if probe is None:
                        # The probe is gone (it raised); wait the rest out.
                        continue
                    try:
                        asked = bool(probe())
                    except Exception as exc:
                        # A probe that raises answered "never stop" at
                        # every poll, silently: the one failure a STOP
                        # mechanism must not have is the quiet kind.
                        # Found by a session testing the mechanism from
                        # outside, whose probe defined __bool__ and not
                        # __call__ (2026-09-17). It is not turned into a
                        # stop -- a flaky probe would then end every
                        # command -- but it is said once and not asked
                        # again, so the command runs unstoppable rather
                        # than unstoppable AND unremarked.
                        logging.getLogger(__name__).warning(
                            "stop probe raised %s: %s — this command can no "
                            "longer be stopped on request",
                            type(exc).__name__, exc)
                        probe = None
                        asked = False
                    if asked:
                        stopped = True
                        break
        except subprocess.TimeoutExpired:
            if demote_on_timeout:
                # BG2: the caller asked to move, not to end. Leave the
                # process, its group, its pipes and its reader threads
                # alive and hand them back at the bottom (the drain and
                # the closes below must not run on this path). The
                # budget guard is NOT stopped either: a demoted command
                # keeps the same limits it was admitted under.
                demoted = Demoted(
                    proc=proc, pgid=pgid, guard=guard,
                    out_so_far=b"".join(out), err_so_far=b"".join(err),
                    readers=readers, out_sink=out, err_sink=err)
            else:
                timed_out = True
    except BaseException:
        end_group(pgid)
        try:
            proc.kill()
            proc.wait(timeout=5)
        except Exception:
            pass
        raise
    finally:
        if demoted is not None:
            # The demote path: the group, the guard and the readers stay
            # with the caller -- touching them here would be the old
            # kill this flag exists to prevent.
            pass
        else:
            if guard is not None:
                guard.stop()
            # Whatever the command left behind in its group ends with it.
            end_group(pgid, grace_s=_GRACE_S if timed_out else 0.3)
            if timed_out:
                try:
                    proc.kill()
                    proc.wait(timeout=5)
                except Exception:
                    pass
    # A process that left the group may still hold the pipes open; take
    # what arrived and stop waiting for the rest. On the demote path the
    # wait is over but the run is not: the so-far output goes out with
    # the TimeoutExpired, and the Demoted carries the live handover.
    if demoted is not None:
        demoted.stopped = stopped
        demoted.out_so_far = b"".join(out)
        demoted.err_so_far = b"".join(err)
        stdout = demoted.out_so_far.decode("utf-8", errors="replace") if text \
            else demoted.out_so_far
        stderr = demoted.err_so_far.decode("utf-8", errors="replace") if text \
            else demoted.err_so_far
        exc = subprocess.TimeoutExpired(args, timeout, output=stdout,
                                        stderr=stderr)
        exc.demoted = demoted
        raise exc
    for t in readers:
        t.join(timeout=_DRAIN_S)
    for stream in (proc.stdout, proc.stderr):
        try:
            stream.close()
        except Exception:
            pass

    def _join(parts: list[bytes]) -> Any:
        data = b"".join(parts)
        return data.decode("utf-8", errors="replace") if text else data

    stdout, stderr = _join(out), _join(err)
    breach = getattr(guard, "breach", None)
    if breach is not None and text:
        stderr = f"{stderr}\n[process budget] {breach.message}".lstrip("\n")
    if timed_out:
        raise subprocess.TimeoutExpired(args, timeout, output=stdout, stderr=stderr)
    code = proc.returncode
    if stopped:
        # The command was ended on request, not by its own choice: say so
        # in the one place every caller already looks.
        code = STOPPED_RETURNCODE
    return subprocess.CompletedProcess(args, code, stdout, stderr)


class Demoted:
    """A timed-out command handed back alive instead of ended (BG2).

    The caller (the shell tool) adopts the process as a background job:
    it gets the live Popen, its process group, the still-running budget
    guard, the so-far output, and the two reader threads -- which keep
    draining the pipes into the caller's hands until they are reattached
    to the job's output files.
    """

    def __init__(self, *, proc, pgid: int, guard, out_so_far: bytes,
                 err_so_far: bytes, readers: list, out_sink=None, err_sink=None):
        self.proc = proc
        #: The readers' sinks: ``redirect(fn)`` sends what arrived so far
        #: and everything after it to ``fn`` (the job's output files).
        self.out_sink = out_sink
        self.err_sink = err_sink
        self.pgid = pgid
        self.guard = guard
        self.out_so_far = out_so_far
        self.err_so_far = err_so_far
        self.readers = readers
        #: Whether the run also asked to stop between the timeout and the
        #: handover. Not used yet; pinned for the caller's contract.
        self.stopped = False

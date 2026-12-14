"""A child the process started is waited on: nothing it launched stays a zombie.

A member that exits stays in the process table -- state ``Z``, holding its
pid -- until its parent calls ``wait()`` on it. The launch path
(``swarm/wave.py``) drops its ``Popen`` handle right after starting the
member, and a long-lived parent (the MCP server, the tick's process) never
waits: the field case (2026-12-11, the zz-land wave) had two members
started through ``wave_resume`` sit as zombies with the server as their
parent for its whole life, and the launch path on the base tree holds no
``waitpid`` at all. A zombie answers no question correctly forever --
``os.kill(pid, 0)`` succeeds on it and ``/proc/<pid>/stat`` keeps naming
it -- so anything holding "is that member still running?" in its own words
can keep a dead member "alive" after the real one has ended. The durable
fix is not another wording of the question but the wait nobody performed:
reap it, and the entry is gone and every reader agrees.

This module is that wait. It keeps the children a caller started by hand
(the Popen objects the caller never waits on itself) and offers one
non-blocking pass over them. It reaps exactly those pids, never a bare
``wait()`` that could take a child belonging to someone else in the same
process, and a child some other path already waited on answers ECHILD and
is simply forgotten.
"""

from __future__ import annotations

import os
import subprocess

#: The children this process started and has not waited on yet. Only ever
#: read and written through the functions here; a pid leaves the moment
#: ``os.waitpid`` confirms it is gone.
_children: set[int] = set()


def remember(proc: subprocess.Popen) -> subprocess.Popen:
    """Register ``proc`` as ours to wait on, and hand it back unchanged."""
    _children.add(proc.pid)
    return proc


def reap() -> list[int]:
    """Wait on every registered child that has ended; return their pids.

    Non-blocking (``WNOHANG``): a child still running is left, and the
    caller's next pass finds it when it ends. A pid ``waitpid`` cannot find
    (ECHILD: reaped by another path, or never ours) is dropped. Off Linux
    the set is still consulted, so the behaviour is the same wherever
    /proc is.
    """
    gone = []
    for pid in sorted(_children):
        try:
            done, _status = os.waitpid(pid, os.WNOHANG)
        except ChildProcessError:               # ECHILD: nobody to wait on
            done = pid
        except OSError:                         # EINTR: try again next pass
            continue
        if done:
            gone.append(pid)
    for pid in gone:
        _children.discard(pid)
    return gone


def pending() -> tuple[int, ...]:
    """The registered pids not yet reaped (for reporting and tests)."""
    return tuple(sorted(_children))

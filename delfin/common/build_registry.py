"""One running construction per editor: a new build ends the one before it.

A structure build (MANTA, rxembed, Molassembler, ...) runs in a process of
its own. Pressing a build button again used to start a second process while
the first one went on to the end; its answer was thrown away (the editor only
shows the latest), but its cores were not given back -- two rxembed builds of
1.2 cores each put the login node over DELFIN's budget and the guard stopped
one. Now the editor names itself as the owner of the build it starts
(:func:`owned_by`), the build processes say when they start and end
(:func:`started`, :func:`finished`), and a new build ends the owner's
previous ones first (:func:`cancel`).
"""

from __future__ import annotations

import threading
from contextlib import contextmanager
from typing import Dict, Iterator, Set

_local = threading.local()
_lock = threading.Lock()
_running: Dict[str, Set[object]] = {}


@contextmanager
def owned_by(owner: str) -> Iterator[None]:
    """Builds started on this thread inside the block belong to *owner*."""
    before = getattr(_local, "owner", None)
    _local.owner = owner
    try:
        yield
    finally:
        _local.owner = before


def started(proc) -> None:
    owner = getattr(_local, "owner", None)
    if owner is None:
        return
    with _lock:
        _running.setdefault(owner, set()).add(proc)


def finished(proc) -> None:
    with _lock:
        for procs in _running.values():
            procs.discard(proc)


class InProcessBuild:
    """A build that runs in this process (ETKDG): it registers like a build
    process, and :func:`cancel` sets its flag instead of killing a process
    group; the build asks :meth:`cancelled` between its steps."""

    def __init__(self) -> None:
        self._stop = threading.Event()

    def poll(self):
        return 0 if self._stop.is_set() else None

    def cancel_in_process(self) -> None:
        self._stop.set()

    def cancelled(self) -> bool:
        return self._stop.is_set()


def cancel(owner: str) -> int:
    """End every build *owner* still has running; the number ended."""
    from delfin.common.manta_build import kill_process_group

    with _lock:
        procs = list(_running.pop(owner, ()))
    ended = 0
    for proc in procs:
        if proc.poll() is None:
            if isinstance(proc, InProcessBuild):
                proc.cancel_in_process()
            else:
                kill_process_group(proc)
            ended += 1
    return ended

"""A program run that a Stop can end.

The editor's presses are ended by Stop and Undo through a *should_stop*
callable.  A blocking ``subprocess.run`` cannot be asked it: a Hessian on
fifty atoms is 11.8 s of xtb (measured, see :meth:`climb.Climb._hessian_from_xtb`)
that the press then waits out after the user has pressed Stop.  Here the
program is started rather than run, *should_stop* is asked between short
waits, and a stopped program is terminated (killed after five seconds).
"""
from __future__ import annotations

import subprocess
import time
from typing import Callable, Dict, Optional, Sequence

#: Seconds between two questions to *should_stop* while the program runs.
POLL = 0.05


def run(command: Sequence[str], *, cwd: str, env: Dict[str, str],
        should_stop: Optional[Callable[[], bool]] = None,
        poll: float = POLL) -> bool:
    """Run *command* in *cwd* to its end; False when *should_stop* ended it.

    Its output is discarded: the callers read the files it writes.  Asked
    once before the start too, so a Stop pressed before the program is
    reached starts nothing.
    """
    if should_stop is not None and should_stop():
        return False
    running = subprocess.Popen(list(command), cwd=cwd, env=env,
                               stdout=subprocess.DEVNULL,
                               stderr=subprocess.DEVNULL)
    while running.poll() is None:
        if should_stop is not None and should_stop():
            running.terminate()
            try:
                running.wait(timeout=5)
            except subprocess.TimeoutExpired:
                running.kill()
                running.wait()
            return False
        time.sleep(poll)
    return True

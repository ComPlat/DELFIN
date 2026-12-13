"""A child the swarm starts outlives the caller -- and is collected when it ends.

``wave._launch`` starts a member session that must outlive the call that
started it: a resume's caller is a tick, and the MCP server's tool call
returns while the member still runs. The ``Popen`` object was therefore
dropped and only the pid written into the run's state.

Dropping the object does not make the process not-a-child. The kernel keeps
the exit status until somebody collects it, and until then the pid stays
allocated AND its process group keeps answering ``killpg(pgid, 0)``.
Measured 2026-12-11 in a starter that lives as long as a wave (the swarm MCP
server): every member session it had started and that ended stayed in state
``Z`` with ``ppid`` = the server, one per resumed session, its pid slot and
its process group held. A liveness check that reads state ``Z`` calls such a
member ended (``wave.alive`` does), but ``killpg`` on the number still
answers, so the group looks occupied to everything that asks the kernel
rather than the state file.

``start`` is the one place the swarm starts such a child: it keeps the
``Popen`` alive in a daemon thread that calls ``wait()``, so the exit is
collected the moment it happens and nothing accumulates. What the member
runs in is untouched -- ``start_new_session`` (its own session and process
group, which the stop signals), the environment, and the scope
``wave._scoped`` wraps the command in. Only the exit status is collected now
instead of never.

Two alternatives were rejected on recorded grounds rather than taste:

* a ``SIGCHLD`` handler -- ``service/subreaper.py`` records why: Python runs
  handlers on the main thread, which the server's event loop occupies, and a
  handler would also take the exit status of children the engine's own
  ``Popen`` objects wait for;
* a double fork or ``setsid`` so init reaps the member -- that changes the
  pid recorded in the run's state to the intermediate child's, and with it
  every stop, worktree walk and liveness re-check that reads it.
"""
from __future__ import annotations

import subprocess
import threading
from pathlib import Path
from typing import Any, Optional


def start(argv: list[str], *, cwd: Any, env: Optional[dict], log: Any) -> int:
    """Start *argv* in its own session and collect its exit when it ends.

    *log* is the opened file the child's stdout and stderr both go to (the
    member's ``<tid>.log``); *cwd*, *env* and the command itself are exactly
    what the caller would have passed to ``subprocess.Popen``.

    Returns the pid, which here is also the child's process-group id -- the
    two facts ``wave._launch`` writes into the run's state and every stop,
    walk and liveness check reads back.
    """
    proc = subprocess.Popen(argv, cwd=str(Path(cwd)), env=env,
                            stdin=subprocess.DEVNULL, stdout=log,
                            stderr=subprocess.STDOUT, start_new_session=True)
    # The thread holds the only reference to ``proc``: it lives exactly as
    # long as the child, and its ``wait()`` is what turns the child from a
    # zombie into a collected exit. A daemon thread, so a starter that exits
    # first is not held open by it -- the child is reparented and init reaps.
    threading.Thread(target=proc.wait, name=f"swarm-child-{proc.pid}",
                     daemon=True).start()
    return proc.pid

"""Public benchmark suites: task formats that come from outside DELFIN.

``terminal_task_suite`` reads a root of terminal-format task directories
(instruction file, ``environment.json``, ``tests/``) and turns them into the
benchmark's own ``Task`` records. The attempt itself — container, wheel
install, credential, agent run, verdict — lives in ``setup`` and ``accept``
beside this package, because a terminal task is scored by ITS tests running
inside ITS container, not by a workspace-side script.

Nothing here imports the agent runtime at module level: the bench runner
and `delfin-agent bench` must be able to list such a suite on a host with no
container runtime at all.
"""

from __future__ import annotations

TASK_CLASS = "public_terminal"

__all__ = ["TASK_CLASS"]

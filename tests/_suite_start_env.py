"""The suite started from an agent's shell starts once more, without the
agent-session marker in the environment it was STARTED with.

conftest removes ``DELFIN_AGENT_SESSION`` from ``os.environ``; the kernel
keeps the start environment (``/proc/<pid>/environ``) as it was. The agent
service's peer check reads exactly that (``supervisor._from_an_agent``), so
with the marker in the shell that started the suite, 96 of the 207
agent-service tests failed on origin/main 0436d6b0f, and agents ran
``env -u DELFIN_AGENT_SESSION`` to get past it (the audit log of
2026-12-11..18: 403 commands removed the marker, 235 of them pytest runs),
which the gate now refuses.

The parent shell keeps its marker. A child of the suite that acts as the
person (``delfin-agent service stop``, a schedule's confirmation, a cluster
login) is still refused there (``approval_guard.started_by_an_agent``): the
product is right, and those tests run where no agent started the suite.

Only the suite's own command-line process restarts: not an xdist worker
(its controller restarted before it started it), not a ``pytest.main``
called by another program, and only when the start environment can be read
and carries the marker, so the restart happens once.
"""
from __future__ import annotations

import os
import sys

MARKER = "DELFIN_AGENT_SESSION"


def _started_marked() -> bool:
    try:
        from delfin.agent.approval_guard import _MARKER_IN_ENVIRON_RE
        from delfin.agent.service.supervisor import _environ_of
    except Exception:  # noqa: BLE001 -- nothing to read it with: no restart
        return False
    return bool(_MARKER_IN_ENVIRON_RE.search(_environ_of(os.getpid()) or b""))


def _is_the_command_line_run() -> bool:
    spec = getattr(sys.modules.get("__main__"), "__spec__", None)
    if spec is not None and spec.name in ("pytest", "pytest.__main__"):
        return True
    return os.path.basename(sys.argv[0] if sys.argv else "") in ("pytest",
                                                                  "py.test")


def restart_without_the_marker(config) -> None:
    """``os.execve`` the same command line with the marker left out of the
    environment, when this is the command-line run and it started marked.
    Returns (does nothing) otherwise."""
    if hasattr(config, "workerinput") or not _is_the_command_line_run():
        return
    if not _started_marked():
        return
    capture = config.pluginmanager.getplugin("capturemanager")
    if capture is not None:
        capture.stop_global_capturing()
    sys.stdout.flush()
    sys.stderr.flush()
    env = {k: v for k, v in os.environ.items() if k != MARKER}
    os.execve(sys.executable, [sys.executable, *sys.orig_argv[1:]], env)

"""Two readers of another process of this user: its parent and the
environment it was started with.

Standard library only, so that the checks that rely on them
(``approval_guard.started_by_an_agent``, the agent service's peer check)
cannot lose them to an import failure elsewhere. Linux reads ``/proc``;
macOS asks ``ps``, which shows the start environment of the user's own
processes (``-E``) on the same line as its command line.
"""

from __future__ import annotations

import subprocess
import sys
from pathlib import Path

LINUX = sys.platform.startswith("linux")


def ppid_of(pid: int) -> int:
    """The parent of ``pid``, or 0 when it cannot be told."""
    if not LINUX:
        try:
            out = subprocess.run(["ps", "-o", "ppid=", "-p", str(pid)],
                                 capture_output=True, text=True, timeout=2)
            return int(out.stdout.strip() or 0)
        except (OSError, ValueError, subprocess.SubprocessError):
            return 0
    try:
        stat = Path(f"/proc/{pid}/stat").read_text()
    except OSError:
        return 0
    # The command name is in parentheses and may contain spaces.
    try:
        return int(stat.rsplit(")", 1)[1].split()[1])
    except (IndexError, ValueError):
        return 0


def environ_of(pid: int) -> bytes | None:
    """The start environment of ``pid`` (one of the user's own processes),
    or None when it cannot be read."""
    if LINUX:
        try:
            return Path(f"/proc/{pid}/environ").read_bytes()
        except OSError:
            return None
    try:
        out = subprocess.run(["ps", "-wwE", "-o", "command=", "-p", str(pid)],
                             capture_output=True, timeout=2)
    except (OSError, subprocess.SubprocessError):
        return None
    if out.returncode != 0 or not out.stdout.strip():
        return None
    return out.stdout

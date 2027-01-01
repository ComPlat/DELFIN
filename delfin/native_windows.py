"""What DELFIN does when it is started by Windows itself, not in WSL.

The calculation commands run there. The agent and the dashboard do not: they
are built on POSIX file handles, file locks and process groups, and no layer
confines a shell command on Windows. They used to end in a traceback
(``module 'os' has no attribute 'O_DIRECTORY'``); this module is the answer
they give instead. It refuses, it does not make anything run unconfined.
"""

from __future__ import annotations

import os
import sys

#: Exit code of a command that does not run on this system.
REFUSED = 2

_POSIX_MODULES = frozenset({
    "fcntl", "grp", "pty", "pwd", "resource", "syslog", "termios", "tty"})


def is_native() -> bool:
    """Started by Windows itself. WSL is Linux and answers False."""
    return os.name == "nt"


def refusal(what: str) -> str:
    """Why ``what`` does not start here, and the two ways that work."""
    return (
        f"{what} does not run directly on Windows: it needs Linux or macOS, "
        "and Windows has no layer that confines the commands it runs.\n"
        "  Use one of these instead:\n"
        "  - the DELFIN app for Windows, which opens DELFIN on your server: "
        "tools/windows-launcher/README.md\n"
        "  - WSL: run `wsl --install` once, then install and start DELFIN in "
        "the Linux window")


def refuse(what: str) -> int:
    """Say why ``what`` does not start here; the exit code to return."""
    print(refusal(what), file=sys.stderr)
    return REFUSED


def is_posix_only(exc: BaseException) -> bool:
    """Did this fail on something only POSIX has? Anything else is a bug."""
    if isinstance(exc, ModuleNotFoundError):
        return (exc.name or "") in _POSIX_MODULES
    return (isinstance(exc, AttributeError)
            and str(exc).startswith("module 'os' has no attribute "))


def refuses_agent(args, starts) -> bool:
    """Refuse an agent command that starts a session; True when refused.

    Input: the parsed arguments and the command functions that start the
    agent. On Windows such a command is answered before anything starts.
    """
    if not (is_native() and getattr(args, "func", None) in starts):
        return False
    refuse("The DELFIN agent")
    return True


def answered(func, args):
    """Run ``func(args)``; on Windows a POSIX-only failure is answered.

    Output: what ``func`` returns, or ``REFUSED`` when it failed on
    something only POSIX has. Any other failure keeps its traceback.
    """
    try:
        return func(args)
    except (AttributeError, ModuleNotFoundError) as exc:
        if not (is_native() and is_posix_only(exc)):
            raise
        return refuse("This command of the DELFIN agent")


def printable_output() -> None:
    """Let output go to a pipe or file in a Windows code page.

    Python writes redirected output there in the ANSI code page, which has no
    arrow or superscript, so ``delfin --help > help.txt`` ended in a
    UnicodeEncodeError. Such a character becomes ``?``. A stream that can
    hold every character is left alone.
    """
    if not is_native():
        return
    for stream in (sys.stdout, sys.stderr):
        encoding = (getattr(stream, "encoding", None) or "").lower()
        if encoding.replace("-", "").startswith("utf"):
            continue
        reconfigure = getattr(stream, "reconfigure", None)
        if reconfigure is not None:
            reconfigure(errors="replace")

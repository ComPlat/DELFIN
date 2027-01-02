"""Which deployed build this process started with, and which is installed now.

A deploy (scripts/pi/delfin_deploy.sh, pi_install.sh) swaps the source tree
under running processes and writes ``DEPLOYED_VERSION`` beside the package:
one line, ``<version> deployed <time>``. A dashboard or an agent service that
was running before goes on with the modules it had loaded. ``__version__``
cannot tell: it is the same for every deploy between two releases.

Input: that file. Output: :data:`STARTED`, the line as it was when this
process first imported this module (import it early), and
:func:`installed`, the line now. Where there is no such file (a checkout, a
pip install) both are "" and nothing here ever says "outdated".
"""

from __future__ import annotations

import os
import re

MARKER = "DEPLOYED_VERSION"
_MAX = 200


def root() -> str:
    """The folder the ``delfin`` package lies in. Not resolved through
    links: after a swap the same path names the new tree."""
    return os.path.dirname(os.path.dirname(os.path.abspath(__file__)))


def clean(line: object) -> str:
    """A marker line as plain text (it is shown in a page and a terminal)."""
    text = "".join(ch for ch in str(line or "") if ch.isprintable())
    return text.strip()[:_MAX]


def installed(folder: str = "") -> str:
    """The installed build's line, or "" (no marker, or mid-swap)."""
    try:
        with open(os.path.join(folder or root(), MARKER), encoding="utf-8",
                  errors="replace") as handle:
            return clean(handle.readline(4 * _MAX))
    except OSError:
        return ""


#: The build this process started with.
STARTED = installed()


def outdated(started: object, now: str | None = None) -> bool:
    """Whether a process that started with ``started`` runs other code than
    the installed one. ``None``/"" there means it started before processes
    recorded their build; without an installed marker nothing is outdated."""
    now = installed() if now is None else now
    return bool(now) and clean(started) != now


def words(line: object) -> str:
    """``c3741987e, deployed 2026-12-21 13:01`` for a marker line."""
    text = clean(line)
    if not text:
        return "an earlier build"
    match = re.fullmatch(r"(\S+) deployed (\d{4}-\d\d-\d\d)T(\d\d:\d\d)\S*", text)
    return f"{match[1]}, deployed {match[2]} {match[3]}" if match else text

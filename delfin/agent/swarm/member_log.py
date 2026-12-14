"""What a member's log says about how its session ended.

Extracted from ``swarm/wave.py`` unchanged (the size ratchet: the wave module
may not grow). The two questions live together because both are asked of one
file -- the member's own log -- and both fail OPEN the same way: an unreadable
log answers "nothing was written", never "it crashed".

``never_started`` classifies an ending as the START's failure (an import that
hung, a Python that could not start) rather than the member's, so the stage
restarts it fresh instead of spending an error resume on infrastructure.
"""
from __future__ import annotations

from pathlib import Path

#: The agent's first event of a turn, ``cli.py``, right after the session id
#: is settled. A log without it holds no turn. Pinned by
#: tests/test_the_session_marker_is_the_products_own_line.py against the
#: product's own emitted line.
_SESSION_EVENT = '"type": "session"'


def log_is_empty(log) -> bool:
    """Whether a member has written anything at all yet.

    A member that has written nothing is still starting: the agent's first
    output (a start-up notice, then its session line) comes before any turn.
    A log that cannot be read counts as empty -- the member wrote nothing
    visible, which is the same reading.
    """
    try:
        return not Path(log).read_text(errors="replace").strip()
    except OSError:
        return True


def never_started(log) -> str:
    """Why a member's ending is a START failure rather than the member's: "" if
    the start got as far as a turn, else the start's own last line.

    Two things are needed, and both are read from the member's log, which is
    what the state has: the log carries NO ``{"type": "session"}`` line (the
    agent's first event of a turn, ``cli.py``, right after the session id is
    settled), and it DOES carry a start-up failure -- a Python traceback. That
    combination is what an interrupt inside an import leaves: the process died
    between ``Popen`` and its first turn, with its stack in the log (measured
    2026-12-04: ``import numpy`` inside ``importlib._bootstrap``,
    ``KeyboardInterrupt``).

    Only the traceback, not the missing session line alone: a member killed
    from outside by SIGKILL writes nothing at all, and that is an outside kill
    the stage already resumes -- it must keep doing so, which is the case
    ``test_a_member_killed_from_outside_is_resumed_not_finished`` pins.

    The reason is the traceback's last line, so the report names what happened
    (``KeyboardInterrupt``) instead of a generic "killed from outside".
    """
    try:
        text = Path(log).read_text(errors="replace")
    except OSError:
        return ""
    if _SESSION_EVENT in text:
        return ""                    # a turn began: the member's ending is its own
    lines = [x.strip() for x in text.splitlines() if x.strip()]
    if not any(x.startswith("Traceback (most recent call last)") or
               x.startswith("Traceback (most recent call last), ") for x in lines):
        return ""                    # no start-up failure was written: not this case
    if not lines:
        return "exit before its first output line"
    for line in reversed(lines):
        if line.startswith('{"type": '):
            continue                 # a stray event line, not the reason
        return line[:200]
    return "no reason in its log"

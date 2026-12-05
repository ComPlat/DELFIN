"""The session marker `never_started` searches for is the product's own line.

`wave.never_started` decides that a member died before its first turn by
looking for the session event the agent writes as its first output. That
marker was a copy of the JSON text, and nothing tied the copy to the line
the product actually writes: renaming or reformatting the session event
would have left the marker matching nothing, and every member that HAD
reached a turn would have read as a start failure -- the defect the
classification exists to end, inverted and silent.

The production code first carried a helper that rebuilt the marker from
`cli._json_line` and a docstring naming this test; the helper was never
called and the test did not exist. The marker is kept as the constant the
reader uses, and this test pins it to the writer instead.

RED on origin/main: `wave.never_started` and the marker do not exist there,
so there is nothing to pin (the module attribute is absent). GREEN on the
branch.
"""
from __future__ import annotations

import io
import json
from contextlib import redirect_stdout

from delfin.agent import cli
from delfin.agent.swarm import wave


def _session_line() -> str:
    """The session event exactly as the product writes it to a member's log."""
    buf = io.StringIO()
    with redirect_stdout(buf):
        cli._json_line({"type": "session", "session_id": "pinned"})
    return buf.getvalue()


def test_the_marker_never_started_searches_for_is_the_products_own_session_line():
    line = _session_line()
    assert wave._SESSION_EVENT in line, (
        f"wave._SESSION_EVENT {wave._SESSION_EVENT!r} does not occur in the "
        f"product's session line {line.strip()!r}; never_started would read "
        "every member that reached a turn as a start failure")
    # The decoded event, not only the text, so a reformat that reordered the
    # keys still passes and a rename of the event does not.
    assert json.loads(line)["type"] == "session"


def test_a_log_that_reached_a_turn_is_not_a_start_failure():
    """The control: the marker matches a real session line, and never_started
    says so. A member that reached a turn must never be reclassified."""
    import tempfile
    from pathlib import Path
    with tempfile.TemporaryDirectory() as d:
        log = Path(d) / "member.log"
        log.write_text(_session_line() + '{"type": "result"}\n')
        assert wave.never_started(log) == ""


def test_a_log_that_only_carries_a_start_traceback_is_a_start_failure():
    """The other side: the same reader must still catch the case it exists
    for, so the pin above cannot pass by the reader accepting everything."""
    import tempfile
    from pathlib import Path
    with tempfile.TemporaryDirectory() as d:
        log = Path(d) / "member.log"
        log.write_text("Traceback (most recent call last):\n"
                       "  File \"<stdin>\", line 1\n"
                       "KeyboardInterrupt\n")
        why = wave.never_started(log)
        assert why, "a log with only a start traceback must read as a start failure"
        assert "KeyboardInterrupt" in why

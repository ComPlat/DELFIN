"""HSR: a failed audit-log write is noted ONCE PER KIND, not once per process.

Input:  ``audit_log.append`` into two logs that both fail to write, with the
        same exception type, in one process -- and the once-flag the module
        kept for that.
Output: the ``audit_write_failed`` events raised, and whether the module
        still carries a once-flag of its own.
Semantics: ``security_events.record_once(key, kind, tool, detail)`` exists for
        exactly this ("a failure that repeats on every call"), and its key
        names WHAT failed. ``audit_log._WRITE_FAILURE_NOTED`` was a second
        implementation beside it: a process-global boolean with no key, so the
        first failed write of a process suppressed every different one after
        it -- a second, different log that could not be written was never
        named at all. Measured on the base in ``scratch/PR.md``.

Run: python -m pytest tests/test_hsr_a_failed_write_is_noted_per_kind.py -q
"""

from __future__ import annotations

import pytest

from delfin.agent import audit_log as AL
from delfin.agent import security_events as SE


@pytest.fixture(autouse=True)
def _fresh(monkeypatch):
    """A clean event ring, and no once-state carried over from another test.

    ``SE.clear()`` resets the once-keys ``record_once`` keeps. The base ALSO
    carries the process-global flag this package removes, and a fixture that
    left it set would make the control below measure the test before it
    instead of the control -- measured: the control read zero events on the
    base for that reason alone. Reset it where it exists; on the branch there
    is nothing to reset, which is the point of the third test.
    """
    SE.clear()
    if hasattr(AL, "_WRITE_FAILURE_NOTED"):
        monkeypatch.setattr(AL, "_WRITE_FAILURE_NOTED", False)
    yield
    SE.clear()


def _unwritable(path):
    """A path whose PARENT is a regular file, so every write to it fails.

    The failure happens on append, after the record is built, which is the
    failed-write path -- not an early refusal.
    """
    blocker = path.parent / "not-a-dir"
    blocker.parent.mkdir(parents=True, exist_ok=True)
    blocker.write_text("x", encoding="utf-8")
    return blocker / "audit.log"


def test_two_different_failed_writes_are_named_apart(tmp_path):
    """Two logs, both unwritable, one process: two events, one per log.

    Base: ``_WRITE_FAILURE_NOTED`` is set by the first and never cleared, so
    the second log's failure raised no event at all and a person reading the
    panel saw one broken destination where there were two.
    """
    first = _unwritable(tmp_path / "a" / "audit.log")
    second = _unwritable(tmp_path / "b" / "audit.log")
    AL.append({"tool": "bash", "decision": "allowed"}, log_path=first)
    AL.append({"tool": "bash", "decision": "allowed"}, log_path=second)
    notes = [e.detail for e in SE.recent(50) if e.kind == "audit_write_failed"]
    assert len(notes) == 2, (
        "a second, different log that could not be written was not named: "
        f"{notes}")
    assert any("a" in n for n in notes) and any("b" in n for n in notes), notes


def test_the_same_failed_write_is_still_named_once(tmp_path):
    """CONTROL: one broken log, five appends, one event.

    This passes on the base and on the branch -- without it the test above
    would be satisfied by naming every failure every time, which floods the
    panel the note exists for.
    """
    path = _unwritable(tmp_path / "a" / "audit.log")
    for i in range(5):
        AL.append({"tool": "bash", "decision": "allowed"}, log_path=path)
    notes = [e for e in SE.recent(50) if e.kind == "audit_write_failed"]
    assert len(notes) == 1, [e.detail for e in notes]
    assert notes[0].blocked is True


def test_audit_log_keeps_no_once_flag_of_its_own():
    """One solution in one place: the once-flag is ``security_events``'.

    A boolean beside ``record_once`` is a second implementation of it, and
    the two drift -- the flag's reason for existing was that "a full disk
    would flush the panel", which is what ``record_once``'s key already says.
    """
    assert not hasattr(AL, "_WRITE_FAILURE_NOTED"), (
        "audit_log kept its own once-flag beside security_events.record_once")

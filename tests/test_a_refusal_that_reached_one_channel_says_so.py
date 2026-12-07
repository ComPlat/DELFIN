"""A refusal that reached only one channel says so.

``security_events.record`` reports one containment decision twice: into the
panel ring, and into ``turn_outcome`` (the headless result and the
stream-json a supervisor reads). Both sat inside one ``except Exception:
pass``, so a failure of the SECOND -- the machine-readable one -- was
swallowed by the handler that guards the first, and a supervisor was told
the turn had no refusals while the panel showed one.

``audit_log.append`` had the same shape for the administrator's destination:
``managed_policy.append_audit_line`` is where an administrator asked for the
records to go, and it was the one write with no failure path at all.
"""
from __future__ import annotations

import pytest

from delfin.agent import audit_log
from delfin.agent import security_events as SE
from delfin.agent import turn_outcome


@pytest.fixture(autouse=True)
def clean_panel():
    """A clean ring per test. getattr, so a build without the dedup set fails
    on the assertion that names the defect rather than on this fixture."""
    def _reset():
        SE.clear()
        got = getattr(SE, "_CHANNEL_FAILURES", None)
        if got is not None:
            got.clear()
    _reset()
    yield
    _reset()


def test_a_denial_report_that_failed_is_named_in_the_panel(monkeypatch):
    """The defect: the failure was indistinguishable from no refusal."""

    def boom(*a, **k):
        raise RuntimeError("the observer is broken")

    monkeypatch.setattr(turn_outcome, "denied", boom)
    SE.record("egress_blocked", "web_fetch", "a host off the list", blocked=True)

    kinds = [e.kind for e in SE.recent(20)]
    assert "egress_blocked" in kinds, "the refusal itself is still recorded"
    assert "audit_write_failed" in kinds, (
        "the refusal reached no second channel and nothing said so")
    note = next(e for e in SE.recent(20) if e.kind == "audit_write_failed")
    assert "RuntimeError" in note.detail


def test_the_failure_is_named_once_per_kind_and_error(monkeypatch):
    """A broken channel must not flood the panel it reports into."""

    def boom(*a, **k):
        raise RuntimeError("the observer is broken")

    monkeypatch.setattr(turn_outcome, "denied", boom)
    for _ in range(5):
        SE.record("egress_blocked", "web_fetch", "x", blocked=True)
    notes = [e for e in SE.recent(50) if e.kind == "audit_write_failed"]
    assert len(notes) == 1, [e.detail for e in notes]


def test_a_working_denial_report_records_no_failure(monkeypatch):
    """The control: the real path, and nothing about a failed channel."""
    seen = []
    monkeypatch.setattr(turn_outcome, "denied",
                        lambda *a, **k: seen.append(a))
    SE.record("egress_blocked", "web_fetch", "x", blocked=True)
    assert seen, "the denial was reported"
    assert not [e for e in SE.recent(20) if e.kind == "audit_write_failed"]


# ---------------------------------------------------------------------------
# The administrator's audit destination
# ---------------------------------------------------------------------------

def test_a_managed_audit_write_that_failed_is_recorded(tmp_path, monkeypatch):
    """The defect: under a managed policy this destination is the control,
    and its failure was the one write with no record at all."""
    import delfin.agent.managed_policy as mp

    def boom(line):
        raise RuntimeError("the managed destination is not writable")

    monkeypatch.setattr(mp, "append_audit_line", boom)
    path = tmp_path / "audit.log"
    audit_log.append({"tool": "bash", "decision": "allowed"}, log_path=path)

    assert path.exists(), "the user's own log is still written"
    kinds = [e.kind for e in SE.recent(20)]
    assert "audit_write_failed" in kinds
    note = next(e for e in SE.recent(20) if e.kind == "audit_write_failed")
    assert "RuntimeError" in note.detail


def test_a_working_managed_destination_records_no_failure(tmp_path, monkeypatch):
    """The control: the managed line is written and nothing is reported."""
    import delfin.agent.managed_policy as mp

    written = []
    monkeypatch.setattr(mp, "append_audit_line", written.append)
    path = tmp_path / "audit.log"
    audit_log.append({"tool": "bash", "decision": "allowed"}, log_path=path)
    assert written, "the managed destination received the record"
    assert not [e for e in SE.recent(20) if e.kind == "audit_write_failed"]


# The cases above replace ``append_audit_line`` with a raising fake. The
# real one caught every destination's failure itself ("Never raises";
# ``except Exception: continue``), so the warning in ``audit_log.append``
# fired for none of them -- measured 2026-12-06 with a destination under a
# missing directory: no event. These use real files.

def _no_write_dir(tmp_path):
    import os
    locked = tmp_path / "locked"
    locked.mkdir()
    os.chmod(locked, 0o500)
    return locked


_ROOT = pytest.mark.skipif(
    hasattr(__import__("os"), "geteuid") and __import__("os").geteuid() == 0,
    reason="root writes into a read-only directory")


@_ROOT
def test_an_unwritable_managed_destination_is_named_once(tmp_path,
                                                         monkeypatch):
    import os
    import delfin.agent.managed_policy as mp

    locked = _no_write_dir(tmp_path)
    dest = locked / "admin-audit.log"
    monkeypatch.setattr(mp, "audit_destinations", lambda: [dest])
    path = tmp_path / "audit.log"
    try:
        for i in range(5):
            audit_log.append({"tool": "bash", "decision": "allowed",
                              "command": f"ls {i}"}, log_path=path)
    finally:
        os.chmod(locked, 0o700)
    assert not dest.exists()
    assert len(path.read_text().splitlines()) == 5, "own log still written"
    notes = [e for e in SE.recent(50) if e.kind == "audit_write_failed"]
    assert len(notes) == 1, [e.detail for e in notes]
    assert "PermissionError" in notes[0].detail
    assert "admin-audit.log" in notes[0].detail


@_ROOT
def test_each_failing_destination_is_named(tmp_path, monkeypatch):
    """One note per (destination, error type), so a second broken
    destination is not hidden behind the first."""
    import os
    import delfin.agent.managed_policy as mp

    locked = _no_write_dir(tmp_path)
    good = tmp_path / "good.log"
    bad = [locked / "a.log", locked / "b.log"]
    monkeypatch.setattr(mp, "audit_destinations", lambda: [bad[0], good,
                                                           bad[1]])
    try:
        for _ in range(3):
            audit_log.append({"tool": "bash", "decision": "allowed"},
                             log_path=tmp_path / "audit.log")
    finally:
        os.chmod(locked, 0o700)
    assert len(good.read_text().splitlines()) == 3
    notes = [e.detail for e in SE.recent(50) if e.kind == "audit_write_failed"]
    assert len(notes) == 2, notes
    assert any("a.log" in n for n in notes)
    assert any("b.log" in n for n in notes)


def test_an_unreadable_destination_list_is_named_once(tmp_path, monkeypatch):
    """The policy itself raising: five appends, one note."""
    import delfin.agent.managed_policy as mp

    def boom():
        raise RuntimeError("the policy could not be parsed")

    monkeypatch.setattr(mp, "audit_destinations", boom)
    for _ in range(5):
        audit_log.append({"tool": "bash", "decision": "allowed"},
                         log_path=tmp_path / "audit.log")
    notes = [e for e in SE.recent(50) if e.kind == "audit_write_failed"]
    assert len(notes) == 1, [e.detail for e in notes]
    assert "RuntimeError" in notes[0].detail


def test_a_writable_managed_destination_receives_every_line(tmp_path,
                                                            monkeypatch):
    """The control, with a real file."""
    import delfin.agent.managed_policy as mp

    dest = tmp_path / "admin" / "audit.log"
    dest.parent.mkdir()
    monkeypatch.setattr(mp, "audit_destinations", lambda: [dest])
    for _ in range(3):
        audit_log.append({"tool": "bash", "decision": "allowed"},
                         log_path=tmp_path / "audit.log")
    assert len(dest.read_text().splitlines()) == 3
    assert not [e for e in SE.recent(20) if e.kind == "audit_write_failed"]

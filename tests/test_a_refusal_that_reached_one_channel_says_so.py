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

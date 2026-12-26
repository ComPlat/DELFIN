"""A bounded check that cannot read a big log names the person's route.

The start gate's posture check reads the audit chain the BOUNDED way (the
bytes since the last trustworthy checkpoint), which is what a start can
afford. When the active log is large and carries no checkpoint it can
verify, the chain reads UNVERIFIED-in-bounded-time -- DEGRADED, never a
refusal, because the check's own limit is not a finding about the bytes.

The 2026-12-19 log's point is the row's ADVICE: until now it named only
``audit verify`` (a full read a start cannot pay). The fix for a log too
big to read bounded is to CLOSE it: ``delfin-agent audit restart`` moves
the log aside -- sealed, verified, every finding it had stated in the
signed record -- and starts a fresh chain a bounded start can read. The
row must name that route, with the intact-log ``--force`` caveat, so a
person reading the panel has the command, not just the diagnosis.

Driven through ``cli.main(["security", "posture"])`` like the existing
posture suite, on the checkpoint problem the real bounded verify reports
(``audit_log._checkpoint_start``'s "no checkpoint" shape).
"""
from __future__ import annotations

import io

import pytest

from delfin.agent import cli as agent_cli


@pytest.fixture()
def host(tmp_path, monkeypatch):
    """A quiet host; the chain layer answers from chain_problems, the way
    the existing posture suite drives it."""
    home = tmp_path / "home"
    (home / ".delfin").mkdir(parents=True)
    monkeypatch.setenv("HOME", str(home))
    monkeypatch.delenv("DELFIN_SWARM_RUN", raising=False)
    monkeypatch.delenv("DELFIN_REMOTE_CLIENT", raising=False)
    monkeypatch.setattr("delfin.user_settings.load_settings",
                        lambda *a, **k: {"agent": {}})
    state = {"chain_problems": []}

    from delfin.agent import audit_log
    log = home / ".delfin" / "audit.log"
    monkeypatch.setattr(audit_log, "_default_log_path", lambda: log)
    real_access = audit_log.os.access
    monkeypatch.setattr(
        audit_log.os, "access",
        lambda path, mode: bool(str(path).startswith(str(home)))
        if str(path).startswith(str(home)) else real_access(path, mode))
    monkeypatch.setattr(audit_log, "verify", lambda path=None, **kw: {
        "path": str(log), "ok": not state["chain_problems"],
        "records": 90000, "chained": 90000, "legacy": 0,
        "problems": list(state["chain_problems"]), "notes": [],
        "verified_from": 0})
    return state


def _audit_line(monkeypatch, capsys):
    monkeypatch.setattr("sys.stdin", io.TextIOWrapper(io.BytesIO(b"")))
    rc = agent_cli.main(["security", "posture"])
    out = capsys.readouterr()
    text = out.out + out.err
    assert rc == 0, text
    line = [l for l in text.splitlines() if l.startswith("audit log")]
    assert line, text
    return line[0] + "\n" + text


def test_a_bounded_check_that_cannot_read_the_log_names_the_restart_route(
        host, monkeypatch, capsys):
    """The defect: the row diagnosed "UNVERIFIED in bounded time" and
    pointed only at a full read a start cannot pay. It must name
    ``audit restart`` -- the route that CLOSES a too-big log -- with the
    intact-log --force caveat. Base: the word "restart" is nowhere in it.
    """
    host["chain_problems"] = [{
        "line": 0, "kind": "checkpoint",
        "detail": ("the log carries no checkpoint (written before "
                   "checkpoints existed, or by a process without the "
                   "account key): the chain was not verified in bounded "
                   "time")}]
    text = _audit_line(monkeypatch, capsys)
    assert "audit restart" in text, text
    assert "--reason" in text, text
    assert "--force" in text, text
    # The restart route must not REPLACE the full-read route: verify is
    # still how a person reads the whole chain.
    assert "audit verify" in text, text


def test_the_checkpoint_problem_still_reads_degraded_not_tampered(
        host, monkeypatch, capsys):
    """Control on both trees: naming the route must not change the
    VERDICT -- a bounded check's own limit is still DEGRADED/UNVERIFIED,
    never TAMPERED, and never refuses an unattended start."""
    host["chain_problems"] = [{"line": 0, "kind": "checkpoint",
                               "detail": "no checkpoint"}]
    text = _audit_line(monkeypatch, capsys)
    first = text.splitlines()[0]
    assert "DEGRADED" in first and "UNVERIFIED" in first, first
    assert "TAMPERED" not in first, first


def test_a_proven_edit_row_is_unchanged_by_the_restart_route(
        host, monkeypatch, capsys):
    """The restart advice belongs to the bounded-check limit ONLY. A
    proven edit keeps its own wording (an edit is accounted for by the
    allow_missing exception, not by closing the log) -- and its row must
    not suggest restarting: restarting a TAMPERED log destroys the
    evidence of the edit. Mutant that moves the advice onto this row
    fails on the whole text, not just its first line. A control: green on
    the base too, where no row named the route.
    """
    host["chain_problems"] = [{"line": 4, "kind": "chain", "detail": "x"}]
    text = _audit_line(monkeypatch, capsys)
    first = text.splitlines()[0]
    assert "TAMPERED" in first and "line 4: chain" in first, first
    assert "audit restart" not in text, text

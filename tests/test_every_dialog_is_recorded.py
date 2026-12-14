"""Every approval dialog leaves one audit line, and a yes is "confirmed".

Measured on main: no interactive dialog was recorded anywhere.
``_ask_confirm`` wrote nothing, and ``_audit_call`` recorded a call a person
approved as ``ok`` -- the same word as a call nobody was asked about -- so the
friction report could count refusals but not a single dialog.

Now (dialog_audit, the one writer of ``event: dialog`` records): one line
per gate question through ``audit_log`` (its 0600 file, its chain), command
masked, whatever broker answers it -- the terminal broker's own record carries
the gate's kind and mode and is not written twice; the approved call's own
record says ``confirmed``; ``friction_report`` counts dialogs by mode and
kind.
"""
from __future__ import annotations

import json
import os
import stat
from pathlib import Path

import pytest

from delfin.agent import api_client as A
from delfin.agent import audit_log, friction_report


@pytest.fixture
def log(tmp_path, monkeypatch):
    path = tmp_path / "home" / ".delfin" / "audit.log"
    monkeypatch.setattr(audit_log, "_default_log_path", lambda: path)
    return path


def _records(path: Path) -> list[dict]:
    if not path.exists():
        return []
    return [json.loads(line) for line in path.read_text().splitlines()]


def _dialogs(path: Path) -> list[dict]:
    return [r for r in _records(path) if r.get("event") == "dialog"]


class _Asker:
    def __init__(self, answer=True, timed_out=False):
        self.answer = answer
        self.last_timed_out = timed_out

    def ask(self, name, args, preview):
        return self.answer


def _perms(tmp_path, asker, mode="default"):
    perms = A.KitToolPermissions(workspace=tmp_path, mode=mode)
    perms.confirm_callback = asker.ask
    return perms


@pytest.mark.parametrize("answer, timed_out, outcome", [
    (True, False, "approved"), (False, False, "denied"),
    (False, True, "timeout"),
])
def test_each_outcome_is_one_audit_line(tmp_path, log, answer, timed_out,
                                        outcome):
    perms = _perms(tmp_path, _Asker(answer, timed_out))
    A._ask_confirm(perms, "bash", {"command": "rm x.txt"}, "$ rm x.txt")
    rows = _dialogs(log)
    assert len(rows) == 1, rows
    row = rows[0]
    assert row["answer"] == outcome and row["decision"] == "dialog"
    assert row["kind"] == "bash" and row["tool"] == "bash"
    assert row["mode"] == "default"
    assert row["subject"] == "rm x.txt" and "command" not in row
    assert stat.S_IMODE(os.stat(log).st_mode) == 0o600


def test_a_write_dialog_records_its_kind_and_path(tmp_path, log):
    perms = _perms(tmp_path, _Asker(True), mode="acceptEdits")
    A._ask_confirm(perms, "write_file", {"path": "a.txt", "content": "x"},
                   "diff")
    row = _dialogs(log)[0]
    assert row["kind"] == "write" and row["subject"] == "a.txt"
    assert row["mode"] == "acceptEdits"
    assert "content" not in row


def test_the_recorded_command_is_masked(tmp_path, log):
    token = "ghp_" + "A" * 36
    perms = _perms(tmp_path, _Asker(True))
    cmd = f"curl -H 'Authorization: token {token}' https://x"
    A._ask_confirm(perms, "bash", {"command": cmd}, f"$ {cmd}")
    assert token not in log.read_text()


def test_an_approved_call_is_recorded_confirmed(tmp_path, log):
    perms = _perms(tmp_path, _Asker(True))
    (tmp_path / "x.txt").write_text("x\n")
    perms.read_tracker[str((tmp_path / "x.txt").resolve())] = (
        (tmp_path / "x.txt").stat().st_mtime)
    A._DocToolExecutor().execute("bash", {"command": "rm x.txt"}, perms)
    calls = [r for r in _records(log) if r.get("tool") == "bash"
             and r.get("event") != "dialog"]
    assert [r["decision"] for r in calls] == ["confirmed"], calls
    assert len(_dialogs(log)) == 1


def test_an_unasked_call_stays_ok(tmp_path, log):
    perms = _perms(tmp_path, _Asker(True))
    A._DocToolExecutor().execute("bash", {"command": "ls"}, perms)
    calls = [r for r in _records(log) if r.get("tool") == "bash"
             and r.get("event") != "dialog"]
    assert [r["decision"] for r in calls] == ["ok"], calls
    assert _dialogs(log) == []


def test_a_dialog_is_not_a_change_or_a_refusal(tmp_path, log):
    perms = _perms(tmp_path, _Asker(False))
    A._ask_confirm(perms, "bash", {"command": "rm x.txt"}, "$ rm x.txt")
    report = audit_log.build_changes_report(log_path=log)
    assert report["commands"] == [] and report["denied"] == []
    assert report["files_written"] == []


def test_the_friction_report_counts_dialogs_by_mode_and_kind(tmp_path, log):
    for mode, name, answer in (("default", "bash", True),
                               ("default", "bash", False),
                               ("default", "write_file", True),
                               ("acceptEdits", "bash", True)):
        perms = _perms(tmp_path, _Asker(answer), mode=mode)
        A._ask_confirm(perms, name, {"command": "rm x.txt"}
                       if name == "bash" else {"path": "a"}, "p")
    audit_log.append({"tool": "bash", "decision": "denied", "mode": "default",
                      "command": "rm -rf x", "reason": "deny-pattern"},
                     log_path=log)
    data = friction_report.collect(since_s=0.0, home=log.parent.parent)
    d = data["dialogs"]
    assert d["count"] == 4
    assert d["outcomes"] == {"approved": 3, "denied": 1}
    assert ["default", "bash", 2] in d["by_mode_kind"]
    assert ["default", "write", 1] in d["by_mode_kind"]
    assert ["acceptEdits", "bash", 1] in d["by_mode_kind"]
    assert data["refusals_by_mode"] == {"default": 1}
    assert data["actions"] == 1, "a dialog is not an action"
    text = friction_report.render_text(data)
    assert "Dialogs: 4" in text and "default/bash×2" in text
    assert "rm -rf" not in text and "x.txt" not in text


def test_a_terminal_dialog_is_one_record_with_the_gates_fields(tmp_path, log):
    """The terminal broker records who answered; inside a gate question its
    record carries the gate's kind and mode, and the gate adds none."""
    import threading
    from delfin.agent import terminal_confirm as tc
    broker = tc.TerminalConfirmBroker(session_id="s1", session_key="night-s1")
    perms = A.KitToolPermissions(workspace=tmp_path, mode="default")
    perms.confirm_callback = broker.callback
    waiting = threading.Event()        # the asking thread is in its wait
    asked: list = []
    enqueue = broker._enqueue

    class _Signal(threading.Event):
        def wait(self, timeout=None):
            waiting.set()
            return super().wait(timeout)

    def _enqueue(req):
        req.event = _Signal()
        asked.append(req)
        return enqueue(req)

    broker._enqueue = _enqueue

    def answer():
        waiting.wait()
        broker.resolve(asked[0], True)

    threading.Thread(target=answer, daemon=True).start()
    assert A._ask_confirm(perms, "bash", {"command": "rm x.txt"}, "$ rm x.txt")
    rows = _dialogs(log)
    assert len(rows) == 1, rows
    row = rows[0]
    assert row["answer"] == "approved" and row["by"] == "terminal"
    assert row["session_key"] == "night-s1"
    assert row["kind"] == "bash" and row["mode"] == "default"


def test_a_dashboard_dialog_is_recorded_too(tmp_path, log):
    """The dashboard broker writes no record of its own: the gate does."""
    from delfin.agent import kit_confirm as KC
    broker = KC.KitConfirmBroker(default_timeout_s=0.05)    # nobody answers
    perms = A.KitToolPermissions(workspace=tmp_path, mode="acceptEdits")
    perms.confirm_callback = broker.callback
    assert not A._ask_confirm(perms, "bash", {"command": "rm x"}, "$ rm x")
    rows = _dialogs(log)
    assert [(r["answer"], r["kind"], r["mode"]) for r in rows] == [
        ("timeout", "bash", "acceptEdits")]

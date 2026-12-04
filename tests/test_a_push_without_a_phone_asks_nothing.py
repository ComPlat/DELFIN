"""push_notification with nowhere to deliver asks nothing and says why;
one shell command asks once per outside path.

Seen 2026-12-04 on the Pi ("send hello to my phone", no phone paired):

* the tool raised the irreversible-action approval ("Sends a notification
  to the paired phone ...") although no phone was paired, then returned
  ``{"status":"noop","sent":false,"phone":false}``;
* the agent then searched its own source and ~/.delfin for the reason,
  raising five outside-workspace prompts, two identical for one command.

Now: without a phone on this session (messenger activation record) and
without a desktop to show it, the call returns at once, before any gate,
with "No phone connected to this session. /pair connects one, /sync on
links this session." With a phone the approval is asked exactly as
before. And one shell command asks once per path it reads outside.
"""

from __future__ import annotations

import json

import pytest

from delfin.agent import api_client as A
from delfin.agent import notify as N
from delfin.messenger import activation as ACT


@pytest.fixture
def headless(monkeypatch):
    monkeypatch.setattr(N, "notification_backend",
                        lambda: {"available": False, "backend": "",
                                 "detail": "test"})
    sent = []
    monkeypatch.setattr(N, "send_notification",
                        lambda *a, **k: sent.append(a) or False)
    return sent


@pytest.fixture
def asking_gate(monkeypatch):
    """A permission gate that asks about every push, as the watcher or the
    tainted-turn gate does in a real session (which one asks depends on
    the session's settings; here it always does, so the order is what is
    tested: the precheck before any gate)."""
    real = A._DocToolExecutor._run_permission_gate

    def _gate(self, name, args, perms, *a, **k):
        if name == "push_notification":
            preview = A._with_consequence(perms, name, args, "push")
            if not perms.confirm_callback(name, args, preview):
                return "refused by the user"
            return None
        return real(self, name, args, perms, *a, **k)

    monkeypatch.setattr(A._DocToolExecutor, "_run_permission_gate", _gate)


def _perms(tmp_path, asked, answer=True):
    def _confirm(name, args, preview):
        asked.append((name, preview))
        return answer
    return A.KitToolPermissions(workspace=tmp_path, mode="default",
                                confirm_callback=_confirm,
                                task_session_id="sess-push")


def test_no_phone_no_desktop_returns_at_once_without_asking(
        tmp_path, monkeypatch, headless, asking_gate):
    monkeypatch.setattr(ACT, "enabled", lambda sid, **k: False)
    notes = []
    monkeypatch.setattr(ACT, "post_note",
                        lambda *a, **k: notes.append(a) or True)
    asked = []
    out = json.loads(A._DocToolExecutor().execute(
        "push_notification", {"title": "hello"}, _perms(tmp_path, asked)))
    assert asked == [], "an approval for something that cannot happen"
    assert out["sent"] is False and out["phone"] is False
    assert out["error"].startswith(
        "No phone connected to this session. /pair connects one, "
        "/sync on links this session.")
    assert "nothing to look up" in out["error"]
    assert headless == [] and notes == []


def test_with_a_phone_the_approval_is_asked_as_before(
        tmp_path, monkeypatch, headless, asking_gate):
    monkeypatch.setattr(ACT, "enabled", lambda sid, **k: sid == "sess-push")
    notes = []
    monkeypatch.setattr(ACT, "post_note",
                        lambda sid, t, b="": notes.append((sid, t)) or True)
    asked = []
    out = json.loads(A._DocToolExecutor().execute(
        "push_notification", {"title": "hello"}, _perms(tmp_path, asked)))
    assert len(asked) == 1, "the gate is still reached and asks"
    assert "paired phone" in asked[0][1], "with the irreversible statement"
    assert out.get("phone") is True
    assert notes == [("sess-push", "hello")]


def test_with_a_phone_a_no_sends_nothing(tmp_path, monkeypatch, headless,
                                         asking_gate):
    monkeypatch.setattr(ACT, "enabled", lambda sid, **k: True)
    notes = []
    monkeypatch.setattr(ACT, "post_note",
                        lambda *a, **k: notes.append(a) or True)
    asked = []
    A._DocToolExecutor().execute(
        "push_notification", {"title": "hello"},
        _perms(tmp_path, asked, answer=False))
    assert len(asked) == 1
    assert notes == []


def test_a_desktop_alone_keeps_the_old_way(tmp_path, monkeypatch,
                                           asking_gate):
    """A desktop notification can still be shown: the call goes on to the
    gates as before (only an action that cannot happen skips them)."""
    monkeypatch.setattr(ACT, "enabled", lambda sid, **k: False)
    monkeypatch.setattr(N, "notification_backend",
                        lambda: {"available": True, "backend": "x",
                                 "detail": ""})
    monkeypatch.setattr(N, "send_notification", lambda *a, **k: True)
    asked = []
    out = json.loads(A._DocToolExecutor().execute(
        "push_notification", {"title": "hello"}, _perms(tmp_path, asked)))
    assert len(asked) == 1
    assert out["sent"] is True


def test_plan_mode_still_refuses_first(tmp_path, monkeypatch, headless):
    monkeypatch.setattr(ACT, "enabled", lambda sid, **k: False)
    perms = A.KitToolPermissions(workspace=tmp_path, mode="plan")
    out = json.loads(A._DocToolExecutor().execute(
        "push_notification", {"title": "x"}, perms))
    assert "plan mode (read-only)" in out["error"]


# -- one command, one question per outside path ---------------------------

def _outside(tmp_path):
    ws = tmp_path / "ws"
    ws.mkdir()
    other = tmp_path / "other"
    other.mkdir()
    (other / "notes.txt").write_text("n\n")
    return ws, other / "notes.txt"


def test_the_same_path_twice_in_one_command_is_asked_once(
        tmp_path, monkeypatch):
    # A directory a yes does not open (a home or key directory): before,
    # every mention of the file raised its own dialog.
    monkeypatch.setattr(A, "_is_grantable_read_dir", lambda p: False)
    ws, target = _outside(tmp_path)
    asked = []
    perms = _perms(ws, asked)
    alias = target.parent / ".." / target.parent.name / target.name
    cmd = f"cat {target} {alias} && wc -l {target}"
    out = A._DocToolExecutor()._gate_bash_read_paths(cmd, perms, str(ws))
    assert out is None
    reads = [p for _, p in asked if "[OUTSIDE-WORKSPACE READ]" in p]
    assert len(reads) == 1, f"asked {len(reads)} times for one path"


def test_two_different_paths_are_still_asked_each(tmp_path, monkeypatch):
    monkeypatch.setattr(A, "_is_grantable_read_dir", lambda p: False)
    ws, target = _outside(tmp_path)
    second = target.parent / "more.txt"
    second.write_text("m\n")
    asked = []
    perms = _perms(ws, asked)
    A._DocToolExecutor()._gate_bash_read_paths(
        f"cat {target} {second}", perms, str(ws))
    assert len(asked) == 2


def test_a_refusal_is_not_skipped(tmp_path, monkeypatch):
    monkeypatch.setattr(A, "_is_grantable_read_dir", lambda p: False)
    ws, target = _outside(tmp_path)
    asked = []
    perms = _perms(ws, asked, answer=False)
    out = A._DocToolExecutor()._gate_bash_read_paths(
        f"cat {target} {target}", perms, str(ws))
    assert out is not None and "blocked" in out
    assert len(asked) == 1

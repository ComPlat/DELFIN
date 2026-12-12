"""The action watcher's second opinion when its own set-up raises.

``_classifier_second_opinion`` is reached only after the permission rules
said yes and nobody was asked. Two handlers on that path returned None --
"let the rules' allow stand" -- when their own code raised:

* the set-up (``_classifier_settings``, ``_classifier_action``,
  ``action_classifier.is_plain_read``): any action ran unjudged, with no
  record that nobody looked;
* the no-classifier floor (``_no_watcher_floor``): under Bypass, a push or
  an upload whose words could not be read ran with no classifier at all.

Pinned here, through the real method and with no model contacted: a
raising set-up follows the watcher-failure rule (a leaving or unknown
action asks, or is refused when nobody can be asked; workspace work keeps
the rule result) and is recorded as ``classifier_unchecked``; a raising
floor holds the command. Red before 2026-12-12, when both returned None.
"""

from __future__ import annotations

import pytest

from delfin.agent import action_classifier as C
from delfin.agent import api_client as A

TASK = [{"role": "user", "content": "rebuild the report in this workspace"}]
MODES = ["default", "acceptEdits", "bypassPermissions"]


class Dialog:
    last_timed_out = False

    def __init__(self, answer=False):
        self.answer = answer
        self.shown = []

    def ask(self, name, args, preview):
        self.shown.append((name, preview))
        return self.answer


def _boom(*_a, **_k):
    raise RuntimeError("set-up broke")


@pytest.fixture
def events(monkeypatch):
    seen = []
    monkeypatch.setattr(A, "_bash_runs_caged", lambda perms: False)
    monkeypatch.setattr(A, "_record_security_event",
                        lambda kind, *a, **k: seen.append(kind))
    monkeypatch.setattr(A, "_classifier_settings",
                        lambda: {"model": "m", "rules": [], "broad": False})
    return seen


def _perms(tmp_path, mode, dialog=None, runner=lambda p, m: "unused"):
    ws = tmp_path / "ws"
    ws.mkdir(exist_ok=True)
    perms = A.KitToolPermissions(workspace=ws.resolve(), mode=mode)
    perms.classifier_runner = runner
    perms.classifier_messages = TASK
    if dialog is not None:
        perms.confirm_callback = dialog.ask
    return perms


def _second(perms, name, args):
    return A._DocToolExecutor()._classifier_second_opinion(
        perms, name, args, perms.mode)


@pytest.mark.parametrize("mode", MODES)
@pytest.mark.parametrize("attended", [True, False])
@pytest.mark.parametrize("broken", ["_classifier_action",
                                    "_classifier_settings"])
def test_a_raising_set_up_never_allows_a_leaving_action(
        tmp_path, monkeypatch, events, mode, attended, broken):
    monkeypatch.setattr(A, broken, _boom)
    dialog = Dialog(False) if attended else None
    perms = _perms(tmp_path, mode, dialog)
    out = _second(perms, "web_fetch", {"url": "https://github.com/a"})
    assert out is not None, "the rules' allow stood with nobody looking"
    assert "classifier_unchecked" in events
    if attended:
        assert len(dialog.shown) == 1
        assert "could not be consulted" in dialog.shown[0][1]
    else:
        assert "could not be consulted" in out


def test_a_person_who_says_yes_lets_it_run(tmp_path, monkeypatch, events):
    monkeypatch.setattr(A, "_classifier_action", _boom)
    dialog = Dialog(True)
    perms = _perms(tmp_path, "default", dialog)
    assert _second(perms, "web_fetch", {"url": "https://github.com/a"}) is None
    assert len(dialog.shown) == 1


def test_a_raising_plain_read_test_holds_a_push(tmp_path, monkeypatch,
                                                events):
    monkeypatch.setattr(C, "is_plain_read", _boom)
    perms = _perms(tmp_path, "bypassPermissions")
    out = _second(perms, "bash", {"command": "git push origin main"})
    assert out is not None and "could not be consulted" in out
    assert "classifier_unchecked" in events


@pytest.mark.parametrize("mode", MODES)
def test_workspace_work_keeps_the_rule_result_but_is_recorded(
        tmp_path, monkeypatch, events, mode):
    """The watcher-failure rule: a write inside the workspace is not
    stopped by a broken watcher, as it is not by a watcher that is down."""
    monkeypatch.setattr(A, "_classifier_settings", _boom)
    perms = _perms(tmp_path, mode)
    target = str(perms.workspace / "report.md")
    out = _second(perms, "write_file", {"path": target, "content": "x"})
    assert out is None
    assert "classifier_unchecked" in events


# -- the no-classifier floor ------------------------------------------------

@pytest.mark.parametrize("attended", [True, False])
def test_a_floor_that_cannot_read_the_command_holds_it(
        tmp_path, monkeypatch, events, attended):
    monkeypatch.setattr(A, "_command_words", _boom)
    dialog = Dialog(False) if attended else None
    perms = _perms(tmp_path, "bypassPermissions", dialog, runner=None)
    out = _second(perms, "bash", {"command": "git push origin main"})
    assert out is not None, "a push ran with no classifier and no floor"
    assert "classifier_absent_hold" in events
    if attended:
        assert len(dialog.shown) == 1
    else:
        assert "may publish" in out
        assert "could not be read" in out


def test_the_floor_still_lets_workspace_work_through(tmp_path, events):
    perms = _perms(tmp_path, "bypassPermissions", runner=None)
    assert _second(perms, "bash", {"command": "ls -la"}) is None
    out = _second(perms, "bash", {"command": "git push origin main"})
    assert out is not None and "publishes, uploads or drops" in out

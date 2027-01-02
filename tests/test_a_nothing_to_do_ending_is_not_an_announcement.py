"""A turn that ends "Nothing to do now." is NOT announcing an action.

Finding F1 (x2-50): the closing-participle branch of the detector was
``\\b\\w+ing\\b[^.!?\\n]{0,80}\\bnow\\b[\\s.!?…]*$`` — ANY -ing word. So
"Nothing to do now." and "Everything is fine now." announced an action, the
engine recorded a pending follow-up note, and the session ran a real extra
turn on a finished answer.

The fix narrows the participle branch to a closed list of action verbs. The
tests drive the real engine turn (``AgentEngine.stream_response``, the same
route the CLI and the dashboard take), plus the detector's own return value.

RED on origin/main: the engine stores ``pending_turn_continuation`` for both
finishing answers, and ``should_continue`` returns ``(True, note)``.
GREEN after: both return False / no note.
CONTROL (passes on both): "Pushing the branch now." and "Running the covering
tests now." still announce and still queue the follow-up.
"""

from __future__ import annotations

from unittest.mock import patch

import pytest

from delfin.agent import engine as E
from delfin.agent import turn_continuation as TC
from delfin.agent.api_client import StreamEvent


def _client(text):
    class _C:
        def stream_message(self, *_a, **_k):
            yield StreamEvent(type="text_delta", text=text)
            yield StreamEvent(type="message_delta", stop_reason="end_turn",
                              input_tokens=1, output_tokens=1)
    return _C()


def _run_engine_turn(tmp_path, text):
    with patch("delfin.agent.engine.create_client", return_value=_client(text)):
        eng = E.AgentEngine(repo_dir=str(tmp_path), backend="api",
                            provider="kit", model="kit.deepseek-v4-flash",
                            mode="solo")
    eng._open_task_count = lambda: 0
    eng.stream_response("status?", on_token=lambda _t: None)
    return eng


@pytest.mark.parametrize("text", [
    "Nothing to do now.",
    "Everything is fine now.",
    "Nothing is running now.",
])
def test_a_finishing_ending_is_not_an_announcement(tmp_path, text):
    assert TC.announced_action(text) is False, text
    cont, note = TC.should_continue(text, 0)
    assert (cont, note) == (False, ""), (text, cont, note)
    eng = _run_engine_turn(tmp_path, text)
    assert not eng.pending_turn_continuation, (
        f"a finished turn ({text!r}) queued a follow-up note: "
        f"{eng.pending_turn_continuation!r}")


@pytest.mark.parametrize("text", [
    "Pushing the branch now.",
    "Running the covering tests now.",
    "Pushing `feature/chat-resizer` to the remote now.",
])
def test_an_action_participle_still_announces(tmp_path, text):
    """Control: the real announcements the participle branch was built for
    keep working on both sides of the fix."""
    assert TC.announced_action(text) is True, text
    cont, note = TC.should_continue(text, 0)
    assert cont and note, (text, cont, note)
    eng = _run_engine_turn(tmp_path, text)
    assert eng.pending_turn_continuation, (
        f"the real announcement {text!r} stopped queueing a follow-up")


@pytest.mark.parametrize("text", [
    "Submitting the ORCA job now.",
    "Launching the geometry optimisation now.",
    "Computing the frequencies now.",
    "Downloading the structure now.",
])
def test_the_agents_own_action_verbs_still_announce(text):
    """The open \\w+ing branch caught these; the closed list must too, or
    a turn that ends on a job submission stops getting its follow-up."""
    assert TC.announced_action(text) is True, text

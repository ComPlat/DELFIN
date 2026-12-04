"""The re-attach after an empty turn must be exact — this guards its scope.

The fix (see test_continue_after_an_empty_turn_resumes_the_original_task)
holds the user row an empty turn took back and re-attaches it when the next
message is the notice's recommended action, "continue". This file pins the
three edges of that hold, so the mechanism cannot over-reach:

  a real new question after an empty turn must NOT pick up the held task —
      it is a new assignment, not a go-ahead;

  once a turn has ANSWERED, the held task is stale and a later "continue"
      must not resurrect it into an unrelated conversation;

  the mid-conversation shape of the field report — earlier turns already in
      the history, then a turn that ends reasoning-only, then "continue" —
      resumes the UNANSWERED task, not just the empty-first-turn case.

The first two are controls (green on the base and the branch: the base has
no hold at all, so they cannot fire there — the incident test named above
is the one that is red on the base). The third fails on the base for the
report's reason: the row was taken back and 'continue' arrived without it.
"""

from __future__ import annotations

from unittest.mock import MagicMock, patch

import pytest

from delfin.agent import engine as E
from delfin.agent.api_client import StreamEvent


TASK = "analyse the attached LC-MS csv and report the product distribution"


@pytest.fixture
def eng(tmp_path):
    with patch("delfin.agent.engine.create_client", return_value=MagicMock()):
        return E.AgentEngine(
            repo_dir=tmp_path, backend="api", provider="kit",
            model="kit.qwen3.5-397b-A17b", mode="solo")


def _reasoning_only(**kw):
    yield StreamEvent(type="thinking_delta", text="thinking hard " * 20)
    yield StreamEvent(type="message_delta", input_tokens=900,
                      output_tokens=400, cost_usd=0.03)


def _recorder(seen):
    def fine(**kw):
        rows = kw.get("messages") or []
        seen.append([str(m.get("content") or "")
                     for m in rows if m.get("role") == "user"])

        yield StreamEvent(type="text_delta", text="done")
    return fine


def test_a_new_question_after_an_empty_turn_does_not_pick_up_the_held_task(eng):
    """A genuine follow-up is a new assignment, not a go-ahead.

    How this could fail on the branch: if the re-attach keyed on anything
    looser than the bare word 'continue' (a prefix, any short message), a
    question like "what went wrong?" would silently carry the old task into
    a request the user believes is only their question.
    """
    seen: list[list[str]] = []
    eng.client.stream_message = MagicMock(side_effect=_reasoning_only)
    eng.stream_response(TASK)

    eng.client.stream_message = MagicMock(side_effect=_recorder(seen))
    eng.stream_response("what went wrong?")

    assert seen and seen[-1], "the follow-up request carried no user row"
    assert not any("LC-MS" in u for u in seen[-1]), (
        "a real new question picked up the held task — the re-attach must "
        f"key on 'continue' alone: {seen[-1]!r}")


def test_a_held_task_does_not_leak_into_a_later_unrelated_turn(eng):
    """Once a turn answered, the hold is stale and must be gone.

    How this could fail on the branch: if the hold were cleared only when
    re-attached, a much later 'continue' (a go-ahead on the ANSWERED topic)
    would resurrect the long-abandoned task into an unrelated conversation.
    """
    seen: list[list[str]] = []
    eng.client.stream_message = MagicMock(side_effect=_reasoning_only)
    eng.stream_response(TASK)

    eng.client.stream_message = MagicMock(side_effect=_recorder(seen))
    eng.stream_response("new question about something else")

    eng.client.stream_message = MagicMock(side_effect=_recorder(seen))
    eng.stream_response("continue")

    assert not any("LC-MS" in u for u in seen[-1]), (
        "the abandoned task leaked back in after an unrelated turn had "
        f"answered: {seen[-1]!r}")


def test_continue_mid_conversation_resumes_the_unanswered_task(eng):
    """The field report's shape: the session had history before the empty
    turn — the task is NOT the first message. After the empty turn and
    'continue', the next request must carry that unanswered task.

    Red on the base: _take_back_turn_row removed the row, so the request
    after 'continue' held the earlier turns but not the unanswered task.
    """
    seen: list[list[str]] = []
    eng.client.stream_message = MagicMock(side_effect=_recorder(seen))
    eng.stream_response("hello, I have a long LC-MS dataset to discuss")

    eng.client.stream_message = MagicMock(side_effect=_reasoning_only)
    notice = eng.stream_response(TASK)
    assert "empty turn" in notice.lower()

    eng.client.stream_message = MagicMock(side_effect=_recorder(seen))
    eng.stream_response("continue")

    assert any("report the product distribution" in u for u in seen[-1]), (
        "after an empty turn mid-conversation, 'continue' resumed nothing — "
        f"the request did not carry the unanswered task: {seen[-1]!r}")

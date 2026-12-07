"""'continue' after an empty turn resumes the original task.

FIELD REPORT (Pi, 2026-11-30, session a2104cf08): turn 1 hit the
max-tokens limit; the stream said "Send 'continue' to resume", and the
engine's empty-turn notice said the message is unchanged. The user sent
"continue" — and the session's engine_messages START with "continue",
the original LC-MS task gone. The model then worked 72 minutes without
a task and said so itself.

WHY. The empty-turn branch takes the unanswered user row back out of
the history (_take_back_turn_row), so the message the notices tell the
user to send arrives as the FIRST message: the turn resumes nothing.
The two notices also name different actions ("send 'continue'" vs
"send it again") — the report asks that they recommend the same one.

THE FIX. The taken-back row is held; when the next message is the
notice's own recommended action ("continue"), the held row goes back
in front of it, and the sanitiser merges both into one user row — so
the request the next turn sends contains the original task.
"""

from __future__ import annotations

from unittest.mock import MagicMock, patch

import pytest

from delfin.agent import engine as E
from delfin.agent.api_client import StreamEvent


@pytest.fixture
def eng(tmp_path):
    with patch("delfin.agent.engine.create_client", return_value=MagicMock()):
        return E.AgentEngine(
            repo_dir=tmp_path, backend="api", provider="kit",
            model="kit.qwen3.5-397b-A17b", mode="solo")


TASK = "analyse the attached LC-MS csv and report the product distribution"


def test_continue_after_an_empty_turn_resumes_the_original_task(eng):
    """The incident. After an empty turn, 'continue' must arrive at the
    model with the original task in the request — not alone."""
    seen = []

    def reasoning_only(**kw):
        yield StreamEvent(type="thinking_delta", text="thinking hard " * 20)
        yield StreamEvent(type="message_delta", input_tokens=900,
                          output_tokens=400, cost_usd=0.03)

    eng.client.stream_message = MagicMock(side_effect=reasoning_only)
    notice = eng.stream_response(TASK)
    assert "empty turn" in notice.lower()
    # Report item (b): both notices must recommend the SAME action — the
    # truncation notice in api_client already says "Send 'continue' to
    # resume", so the empty-turn notice must name it too.
    assert "continue" in notice.lower(), (
        "the empty-turn notice must recommend the same action the "
        "truncation notice recommends: send 'continue'")

    def fine(**kw):
        seen.append(kw.get("messages"))
        yield StreamEvent(type="text_delta", text="Resuming.")

    eng.client.stream_message = MagicMock(side_effect=fine)
    eng.stream_response("continue")

    rows = seen[-1] or []
    users = [str(m.get("content")) for m in rows if m.get("role") == "user"]
    assert users, "the next request carried no user row at all"
    assert any("LC-MS" in u for u in users), (
        "the request after 'continue' does not contain the original task — "
        "the empty turn took it back and 'continue' arrived alone")


def test_an_answered_turn_then_continue_is_unchanged(eng):
    """Control (green on base and branch): a turn that ANSWERED keeps its
    user row, so 'continue' sees the task either way. The re-attach must
    not touch answered turns."""
    seen = []

    def fine(**kw):
        seen.append(kw.get("messages"))
        yield StreamEvent(type="text_delta", text="done")

    eng.client.stream_message = MagicMock(side_effect=fine)
    eng.stream_response(TASK)
    eng.client.stream_message = MagicMock(side_effect=fine)
    eng.stream_response("continue")

    users = [str(m.get("content")) for m in (seen[-1] or [])
             if m.get("role") == "user"]
    assert any("LC-MS" in u for u in users)

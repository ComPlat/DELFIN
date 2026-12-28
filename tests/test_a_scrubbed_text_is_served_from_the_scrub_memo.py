"""The scrub memo is stored under the input's key, so a scrubbed text is a hit.

Finding F4 of PACKAGE v5-agent-security-small. ``scrub_secrets`` looked the
memo up with the ORIGINAL text but stored the entry under the key of the
SCRUBBED text (``text = held_out`` ran before ``_scrub_cache_put``). A text
that actually needed scrubbing was therefore never served from the memo: the
comment above ``_SCRUB_CACHE`` says ``tool_digest`` scrubs the SAME content
up to six times per elision, and every one of those repeat scrubs re-ran the
passes.

The observation is a call counter on ``redact_held_values`` (the decoded-form
pass the exact pass runs) plus the result identity: the memo returns the
stored object, so a hit yields the identical string.

RED on origin/main: the count is 2 for two identical calls.
"""

from __future__ import annotations

import pytest

from delfin.agent import output_guard as og

SECRET = "tok-SECRETVALUE1234567890"


@pytest.fixture(autouse=True)
def _clean_memo():
    og.begin_turn()
    yield
    og.begin_turn()


def _count_held(monkeypatch):
    calls = {"n": 0}
    real = og.redact_held_values

    def wrapped(*a, **k):
        calls["n"] += 1
        return real(*a, **k)

    monkeypatch.setattr(og, "redact_held_values", wrapped)
    return calls


def test_a_scrubbed_text_is_served_from_the_memo_on_the_second_call(monkeypatch):
    """exact_only branch: the put at the end of the exact pass."""
    calls = _count_held(monkeypatch)
    text = "log line with " + SECRET + " inside"
    first = og.scrub_secrets(text, exact_values=[SECRET], exact_only=True)
    second = og.scrub_secrets(text, exact_values=[SECRET], exact_only=True)
    assert SECRET not in first
    assert second == first
    assert calls["n"] == 1, (
        f"the second identical scrub re-ran the passes: {calls['n']} calls, "
        "the entry was not keyed on the input text")
    assert second is first, "not the memoised object"


def test_a_scrubbed_text_is_served_from_the_memo_on_the_second_call_full(monkeypatch):
    """Full branch: the put after the shape pass."""
    calls = _count_held(monkeypatch)
    text = "log line with " + SECRET + " inside"
    first = og.scrub_secrets(text, exact_values=[SECRET])
    second = og.scrub_secrets(text, exact_values=[SECRET])
    assert SECRET not in first
    assert second == first
    assert calls["n"] == 1, (
        f"the second identical scrub re-ran the passes: {calls['n']} calls")
    assert second is first, "not the memoised object"


def test_a_clean_text_is_still_served_from_the_memo_the_control(monkeypatch):
    """Control: passes on origin/main and on the branch. A text needing no
    rewrite (held_out == text) was already keyed on its own input."""
    calls = _count_held(monkeypatch)
    text = "an ordinary tool result " + "x" * 50
    first = og.scrub_secrets(text, exact_values=[SECRET])
    second = og.scrub_secrets(text, exact_values=[SECRET])
    assert first == second == text
    assert calls["n"] == 1

"""A delegate that ran out of budget: already honest, pinned from the other side.

This is the second failure mode the package asks about -- a delegate that
stalls or is slow rather than looping. Measured on origin/main, it is
ALREADY reported correctly: ``run_subagent`` breaks mid-stream on the
wall-clock and tool-call caps, sets ``error`` to
``"wall-clock budget exhausted (Ns)"`` / ``"tool-call budget exhausted (N)"``
and ``truncated=True``, and keeps the partial text the delegate had reached.
No change was needed, so none was made.

The caps are resolved from ``settings["agent"]["subagents"]`` inside
``run_subagent`` (``_subagent_limits``); the tool entry point does not take
them as arguments, and it must not -- they are the person's policy, not the
model's choice. So these tests set the setting and then drive
``_execute_subagent``, which is the same route a person tuning the limit in
the dashboard takes.

Two behaviour pins came out of the measurement rather than a fix:

* the tool-call cap is ``len(tool_calls_seen) > max_tool_calls``, so a run
  handed a cap of N is stopped once N+1 calls have been recorded. The pins
  below use a cap the stream is certain to pass, so they do not encode that
  off-by-one as intended behaviour -- the wording is simply not this
  package's to change.
* the ``stop_reason`` stays empty when a cap stops the run: the cap
  ``break``s out of the stream before the ``message_delta`` that carries a
  stop reason is read. That is why the budget case is recognised by
  ``truncated`` plus ``error``, and the loop case by ``stop_reason``. The
  loop fix must not collapse the two: a budget stop overwritten with a loop
  verdict would send the parent chasing the wrong remedy.

Driven through ``_execute_subagent``, so the contract asserted is the one
the generalist reads as JSON.
"""

from __future__ import annotations

import json
from types import SimpleNamespace

import pytest

import delfin.agent.api_client as ac
import delfin.user_settings as us
from delfin.agent import subagents as SA


@pytest.fixture
def tight_call_cap(monkeypatch):
    """A person-set cap of 3 tool calls for any delegated sub-agent."""
    real = us.load_settings

    def _settings():
        merged = dict(real() or {})
        agent = dict(merged.get("agent") or {})
        subs = dict(agent.get("subagents") or {})
        subs["max_tool_calls"] = 3
        agent["subagents"] = subs
        merged["agent"] = agent
        return merged

    monkeypatch.setattr(us, "load_settings", _settings)
    return 3


def _ev(**kw):
    return SimpleNamespace(
        type=kw.get("type", "text_delta"),
        text=kw.get("text", ""),
        tool_name=kw.get("tool_name", ""),
        tool_input=kw.get("tool_input", ""),
        tool_output=kw.get("tool_output", ""),
        input_tokens=kw.get("input_tokens", 0),
        output_tokens=kw.get("output_tokens", 0),
        stop_reason=kw.get("stop_reason"),
    )


class _Perms:
    def __init__(self, runner):
        self.subagent_runner = runner
        self.subagent_depth = 0
        self.task_session_id = ""


def _spawn(runner) -> dict:
    args = {"subagent_type": "explore", "description": "apply the migration",
            "prompt": "apply the migration to the three tables and report."}
    return json.loads(
        ac._doc_executor._execute_subagent(args, _Perms(runner)))


def _runner_for(client):
    def _run(*, subagent_type, description, prompt, isolation="",
             resume_from="", sa_id="", model="", output_schema=None):
        return SA.run_subagent(
            subagent_type=subagent_type,
            description=description,
            prompt=prompt,
            parent_client=client,
            parent_perms=None,
            isolation=isolation,
            resume_from=resume_from,
            sa_id=sa_id,
            model=model,
            output_schema=output_schema,
        ).to_payload()

    return _run


def _tool_heavy_client(tool_calls: int):
    """A round that keeps calling a failing tool until the cap stops it."""
    events = [_ev(type="text_delta", text="Working: applied to table 1. ")]
    for i in range(tool_calls):
        events.append(_ev(type="tool_use", tool_name="bash",
                          tool_input=f"psql -c 'alter table t{i}'",
                          tool_output="ERROR: relation does not exist"))
        events.append(_ev(type="tool_result",
                          tool_output="ERROR: relation does not exist"))
    events.append(_ev(type="message_delta", input_tokens=10, output_tokens=5,
                      stop_reason="end_turn"))
    client = SimpleNamespace()
    client._permissions = None
    client.set_permissions = lambda *a, **k: None
    client.stream_message = lambda *a, **k: iter(events)
    return client


# ---------------------------------------------------------------------------
# The measured baseline: budget exhaustion is already its own honest report
# ---------------------------------------------------------------------------

def test_a_tool_call_cap_is_reported_as_a_budget_stop(tight_call_cap):
    out = _spawn(_runner_for(_tool_heavy_client(tool_calls=40)))

    assert out["error"], "a budget-stopped delegate returned no error"
    assert "budget" in out["error"].lower()
    assert out["truncated"] is True
    # The partial work is kept -- it is what the parent can build on.
    assert "applied to table 1" in out["result"]


def test_a_budget_stop_does_not_acquire_a_loop_verdict(tight_call_cap):
    """The boundary the loop fix must not cross."""
    out = _spawn(_runner_for(_tool_heavy_client(tool_calls=40)))

    assert "loop" not in out["error"].lower(), (
        "a budget stop was labelled as a loop stop: the two failure modes "
        "have different remedies and must stay distinguishable"
    )


def test_a_budget_stop_is_not_reported_as_an_ended_turn(tight_call_cap):
    """It must not silently look like a completed run either."""
    out = _spawn(_runner_for(_tool_heavy_client(tool_calls=40)))

    assert out["truncated"] is True
    assert out["error"]
    assert out.get("stop_reason") != "end_turn"


def test_a_budget_stop_is_recognised_by_truncated_not_by_stop_reason(tight_call_cap):
    """Which field answers the budget question, before and after the fix.

    ``.get`` deliberately: on origin/main the payload has no ``stop_reason``
    key at all, so the fact under test is "the budget case never reports a
    stop reason -- absent or empty", and it is the ``truncated`` flag that
    tells a parent the run was cut short. Asserting the key's absence on one
    side and its emptiness on the other would be a test of the fix, not of
    the budget case, and this module's whole claim is that the budget case
    needed no fix.
    """
    out = _spawn(_runner_for(_tool_heavy_client(tool_calls=40)))

    assert out["truncated"] is True
    assert not out.get("stop_reason")

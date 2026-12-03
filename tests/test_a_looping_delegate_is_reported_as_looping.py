"""A delegate stopped by a loop guard was handed back as a clean run.

The client's round loop has three guards against a model that repeats
itself (``api_client.stream_message``). Each ends the run by yielding a
``notice`` and a ``message_delta`` carrying its own ``stop_reason``. For
the identical-SUCCESSFUL-call guard it also yields one answer-shaped
``text_delta``, because a stop with no answer text left the person with an
empty reply (measured: 536 s, ~492k input tokens, nothing back).

That sentence is harness prose, not the delegate's report -- it says the
run was STOPPED. ``run_subagent`` reads four event types and never reads
``stop_reason``, so the sentence fell through into ``final_text`` and the
generalist was handed ``error == ""``, ``truncated == False`` and a payload
that looks exactly like a completed run. A parent that asks a delegate to
apply a migration and gets back "Stopped: the same call to bash ran five
rounds in a row" had no field telling it the work was unfinished.

The person-facing turn drivers already answer for this stop family
(``repeat_stop.REPEAT_STOP_REASONS``); the delegate path was not among its
callers. These tests pin the delegate's half: the stop is carried, it is
named in ``error``, and the delegate's own text is not thrown away.

Driven through ``_execute_subagent`` -- the tool the generalist actually
calls -- so the contract that is asserted is the one the parent sees as
JSON, not an internal attribute.
"""

from __future__ import annotations

import json
from types import SimpleNamespace

import pytest

import delfin.agent.api_client as ac
from delfin.agent import subagents as SA


def _ev(**kw):
    """A StreamEvent-shaped object, as the client yields them."""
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


#: The exact sentence the identical-successful-call guard emits
#: (api_client.py, ``_identical_round_count >= 5``).
GUARD_SENTENCE = (
    "\n\nStopped: the same call to bash ran five rounds in a row and "
    "returned the same data each time, so repeating it cannot get further. "
    "To go on, ask for a different step -- other arguments, or a script "
    "that does the whole job in one run -- or send 'continue' to resume.\n"
)


def _loop_client(*, with_guard_text: bool, stop_reason: str):
    """A client whose single round ends in a loop guard, not a report.

    ``with_guard_text`` is True for the identical-successful-call guard,
    which emits answer-shaped text alongside the stop, and False for the
    two guards that end with no answer text at all.
    """
    events = [_ev(type="text_delta", text="Let me look at the file.")]
    events.append(_ev(type="notice", text="\u26a0 Aborting tool loop.\n"))
    if with_guard_text:
        events.append(_ev(type="text_delta", text=GUARD_SENTENCE))
    events.append(_ev(type="message_delta", input_tokens=10, output_tokens=5,
                      stop_reason=stop_reason))
    client = SimpleNamespace()
    client._permissions = None
    client.set_permissions = lambda *a, **k: None
    client.stream_message = lambda *a, **k: iter(events)
    return client


class _Perms:
    """The minimum ``perms`` ``_execute_subagent`` reads."""

    def __init__(self, runner):
        self.subagent_runner = runner
        self.subagent_depth = 0
        self.task_session_id = ""


def _spawn(runner, **extra) -> dict:
    args = {"subagent_type": "explore", "description": "apply the migration",
            "prompt": "apply the migration to the three tables and report."}
    args.update(extra)
    raw = ac._doc_executor._execute_subagent(args, _Perms(runner))
    return json.loads(raw)


def _runner_for(client):
    """A subagent_runner that runs the real run_subagent on a fake client.

    The signature mirrors the closure the client itself binds in
    ``_attach_subagent_runner`` -- the parent client and its permissions
    come from the binding, never from the tool arguments.
    """

    def _run(*, subagent_type, description, prompt, isolation="",
             resume_from="", sa_id="", model="", output_schema=None):
        res = SA.run_subagent(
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
        )
        return res.to_payload()

    return _run


# ---------------------------------------------------------------------------
# The defect: a loop stop with answer-shaped text arrives as a clean result
# ---------------------------------------------------------------------------

def test_a_loop_stopped_delegate_does_not_arrive_as_a_clean_run():
    """The parent must be able to see that this run was stopped."""
    out = _spawn(_runner_for(
        _loop_client(with_guard_text=True, stop_reason="no_progress_loop")))

    # The delegate's text is kept -- the guard says something useful.
    assert "Stopped: the same call" in out["result"]
    # ...but the payload says the run did not finish on its own terms.
    assert out["error"], (
        "a delegate stopped by the identical-call guard returned no error: "
        "the generalist cannot tell this from a completed run"
    )
    assert "loop" in out["error"].lower(), (
        f"the error does not name the loop abort: {out['error']!r}"
    )
    assert out["stop_reason"] == "no_progress_loop", (
        "the stop reason the client reported was not carried to the parent"
    )


def test_the_identical_error_guard_is_named_rather_than_reported_as_empty():
    """``sub-agent returned no text`` described the symptom, not the cause."""
    out = _spawn(_runner_for(
        _loop_client(with_guard_text=False,
                     stop_reason="consecutive_identical_errors")))

    assert out["error"], "a loop-stopped delegate returned no error at all"
    assert "loop" in out["error"].lower(), (
        f"the error does not name the loop abort: {out['error']!r}"
    )
    assert out["stop_reason"] == "consecutive_identical_errors"


def test_the_degenerate_test_loop_is_carried_too():
    out = _spawn(_runner_for(
        _loop_client(with_guard_text=False,
                     stop_reason="degenerate_test_loop")))

    assert out["stop_reason"] == "degenerate_test_loop"
    assert "loop" in out["error"].lower(), (
        f"the error does not name the loop abort: {out['error']!r}"
    )


# ---------------------------------------------------------------------------
# Control cases: a run that ends normally must stay clean
# ---------------------------------------------------------------------------

def _clean_client():
    events = [_ev(type="text_delta", text="Done: the migration applied to "),
              _ev(type="text_delta", text="all three tables."),
              _ev(type="message_delta", input_tokens=10, output_tokens=5,
                  stop_reason="end_turn")]
    client = SimpleNamespace()
    client._permissions = None
    client.set_permissions = lambda *a, **k: None
    client.stream_message = lambda *a, **k: iter(events)
    return client


def test_a_clean_run_keeps_an_empty_error_and_no_loop_wording():
    """The control: this one passes before and after the change."""
    out = _spawn(_runner_for(_clean_client()))

    assert out["error"] == ""
    assert out["truncated"] is False
    assert "all three tables" in out["result"]
    assert "Stopped:" not in out["result"]


def test_a_clean_run_reports_the_stop_reason_it_ended_on():
    """A normal stop reason is carried too, so the field is not loop-only."""
    out = _spawn(_runner_for(_clean_client()))
    assert out["stop_reason"] == "end_turn"


def test_the_verdict_survives_the_truncation_the_push_applies():
    """The background push truncates ``error`` to 160 chars (engine.py).

    A verdict written at the end of a long sentence is cut off exactly where
    a parent reads it, so the wording is pinned here: the first 160
    characters must already say the run was unfinished and name the loop.
    """
    out = _spawn(_runner_for(
        _loop_client(with_guard_text=True, stop_reason="no_progress_loop")))

    head = out["error"][:160].lower()
    assert "unfinished" in head
    assert "loop" in head
    assert "not a completed report" in head


def test_an_end_turn_stop_is_not_mistaken_for_a_loop():
    """A normal stop reason must not set an error."""
    out = _spawn(_runner_for(_clean_client()))
    assert "loop" not in out["error"].lower()

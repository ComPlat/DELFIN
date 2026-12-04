"""The agent round loop's behaviour, recorded before anything moves.

This is the safety net for the package that cuts the agent loop into a provider
adapter, a tool execution step, a permission decision, a context assembly and a
session: ``delfin/agent/api_client.py`` is ~1.9 MB and ``engine.py`` ~0.5 MB,
and most defects found in the week before this package sat in them (deferred
tools never joining the request, anchors moving on every edit, guards keyed on
raw arguments). An extraction is only safe if the behaviour before and after it
is COMPARABLE, and that needs a record, not a memory.

Each test drives one scenario through the product's own entry point
(``delfin.agent.cli.main(["-p", ...])``) with only the HTTP transport scripted
(see ``tests/_core_parity_support.py`` for what is real and why the snapshot is
deterministic), then compares the four observable surfaces of the loop -- the
requests sent, the events yielded, the tool calls dispatched, the session rows
written -- with the JSON fixture beside this test.

A deliberate behaviour change makes one of these red, and the fix is to run the
suite once with ``DELFIN_UPDATE_GOLDEN=1`` and commit the changed fixture with
its reason, so the change is visible in the diff of the commit that causes it.
A change nobody intended is a red test that names the surface and the line.

The scenarios, and the defect each one pins:

``plain_answer``        one round, no tools -- the baseline every other
                        scenario is read against.
``tool_round``          the model calls ``read_file``; the second request must
                        carry the tool result, and the call must reach the real
                        dispatch.
``deferred_describe``   a deferred tool is described and then called: the
                        described tool must join the NEXT request's ``tools``
                        array. Measured field failure (Hydrogen on Pi,
                        2026-12-01): it did not, the model could not call it,
                        and improvised 36 tool calls instead.
``repeated_call_stop``  the same call five rounds running must stop the loop
                        with ``no_progress_loop`` and a closing sentence, not
                        bleed to the round cap with no answer.
``endpoint_error``      a transient transport failure is retried once and the
                        retry is reported as a notice, not silently.
``max_tokens``          the output ceiling the request carries is the one the
                        role's budget names.
``empty_turn``          a round with no content and no tool call is re-asked
                        once, rather than declared empty for the user.
"""

from __future__ import annotations

import itertools
import os

import pytest

from _core_parity_support import (
    APITimeoutError,
    Call,
    answer,
    check_system_prompt,
    drive,
    empty_round,
    fixture_path,
    load_fixture,
    tool_round,
    whole_answer,
    write_fixture,
)

UPDATE = os.environ.get("DELFIN_UPDATE_GOLDEN") == "1"


def check(monkeypatch, tmp_path, name, brain, **kw):
    """Drive one scenario and compare its snapshot with the recorded fixture.

    A missing fixture is a failure, not a skip: a scenario that recorded
    nothing is a test that checks nothing. The diff is printed on failure so
    the changed surface names itself. Returns the run, so a test can also
    assert on the full (untruncated) text and on the engine.
    """
    run = drive(monkeypatch, tmp_path, name=name, brain=brain, **kw)
    doc = run.snapshot(name)
    path = fixture_path(name)
    if UPDATE:
        write_fixture(name, doc)
    assert path.exists(), (
        f"no recorded snapshot for {name!r}; write it with "
        f"DELFIN_UPDATE_GOLDEN=1 and commit it with its reason")
    recorded = load_fixture(name)
    if doc != recorded:
        pytest.fail(_describe(name, recorded, doc))
    # The prompt text itself lives in ONE fixture; each scenario pins its
    # digest, so a prompt change is reported here too, with the diff.
    check_system_prompt(UPDATE, run)
    return run


def _describe(name: str, recorded: dict, got: dict) -> str:
    """Say WHICH surface changed and show the first differing line of it."""
    import difflib
    import json

    lines = [f"{name}: the loop behaves differently than it did. If that is "
             f"the intention, run the suite once with DELFIN_UPDATE_GOLDEN=1 "
             f"and commit the changed snapshot with its reason."]
    for key in sorted(set(recorded) | set(got)):
        old = json.dumps(recorded.get(key), indent=2, sort_keys=True)
        new = json.dumps(got.get(key), indent=2, sort_keys=True)
        if old == new:
            continue
        lines.append(f"\n--- {key} ---")
        diff = list(difflib.unified_diff(
            old.splitlines(), new.splitlines(),
            fromfile=f"recorded/{key}", tofile=f"written/{key}", lineterm=""))
        lines.extend(diff[:40])
        if len(diff) > 40:
            lines.append(f"... {len(diff) - 40} more diff lines")
    return "\n".join(lines)


# --- the baseline -----------------------------------------------------------

def test_a_plain_answer_sends_one_request_and_writes_two_rows(
        monkeypatch, tmp_path):
    """The simplest turn: one request, one round, no tool call.

    This is the baseline the other scenarios are read against. It records the
    system prompt, the tool surface and the output ceiling the product
    assembles for a plain workspace.
    """
    doc = check(monkeypatch, tmp_path, "plain_answer", answer("All done."))
    assert doc.returncode == 0, doc.returncode
    snap = doc.snapshot("plain_answer")
    assert len(snap["requests"]) == 1, "a plain answer needs exactly one request"
    assert snap["tool_calls"] == [], "nothing was called, nothing may be logged"
    assert [r["role"] for r in snap["session"]] == ["user", "assistant"], \
        snap["session"]


def test_the_request_names_a_model_and_a_ceiling(monkeypatch, tmp_path):
    """The provider adapter's own contract, visible without a snapshot.

    Green before and after the extraction if the adapter is really an adapter:
    the model, that it streams, and an output ceiling are all decided by
    DELFIN and sent on every request.
    """
    run = drive(monkeypatch, tmp_path, name="plain_answer", brain=answer("ok"))
    req = run.record["requests"][0]
    assert req.get("model"), "no model on the request"
    assert req.get("stream") is True, "the round loop streams"
    assert int(req.get("max_tokens") or 0) > 0, "no output ceiling was sent"
    assert req.get("messages"), "no conversation was sent"
    assert req.get("tools"), "a coding turn must offer tools"


# --- a tool round -----------------------------------------------------------

def test_a_tool_round_feeds_the_result_back_and_dispatches_the_call(
        monkeypatch, tmp_path):
    """The model reads a file; round 2 must carry the result.

    Pins three things at once: the tool call reached the REAL dispatch (the
    call is recorded with a verdict, so a call that answered "Unknown tool"
    cannot pass as a call that worked), the result entered the conversation,
    and the turn took a second round instead of ending on the call.
    """
    brain = [
        tool_round([Call(0, "call-1", "read_file", {"path": "notes.md"})]),
        answer("I read it."),
    ]
    run = check(monkeypatch, tmp_path, "tool_round", brain)
    doc = run.snapshot("tool_round")
    assert len(doc["requests"]) == 2, "a tool round needs a second request"
    assert doc["tool_calls"], "the call never reached the real dispatch"
    assert doc["tool_calls"][0]["name"] == "read_file"
    assert doc["tool_calls"][0]["verdict"] == "ok", doc["tool_calls"][0]
    # The result is in the conversation the second request carries.
    second = doc["requests"][1]["messages"]
    assert any(m.get("role") == "tool" for m in second), (
        "the tool result never entered the conversation")


# --- the deferred-tool join -------------------------------------------------

def test_a_described_tool_joins_the_next_request(monkeypatch, tmp_path):
    """A tool fetched with describe_native_tool must be callable next round.

    Deferral sends the schemas of the hot tools and lets the model fetch a cold
    one. Measured field failure (Hydrogen 1.0 on the Pi, 2026-12-01): asked for
    a reminder in one minute the model described ``schedule_wakeup``, could not
    call it -- a vLLM-served model can only call what the request's ``tools``
    array lists -- and improvised an xtb job, stray files and 23 ``bash true``
    calls over 36 tool calls.

    The assertion that can fail here is the membership of the described name in
    the SECOND request's tools; the input that would make it fail for the wrong
    reason is a tool already hot, which is why the control below asserts the
    name was absent from the first request.
    """
    cold = "schedule_wakeup"
    brain = [
        tool_round([Call(0, "call-1", "describe_native_tool", {"name": cold})]),
        answer("Scheduled."),
    ]
    run = check(monkeypatch, tmp_path, "deferred_describe", brain)
    doc = run.snapshot("deferred_describe")
    assert len(doc["requests"]) == 2, "describing a tool does not end the turn"

    def names(req):
        surface = doc["tool_surfaces"][req["tools_sha256"]]
        return {((t.get("function") or {}).get("name")) for t in surface}

    first, second = names(doc["requests"][0]), names(doc["requests"][1])
    assert cold not in first, (
        f"{cold} was already hot, so this scenario measures nothing")
    assert cold in second, (
        "the described tool did not join the next request's tools array, so a "
        "model can only improvise around a tool it just fetched")
    assert doc["tool_calls"], "the describe call never reached the dispatch"
    assert doc["tool_calls"][0]["verdict"] == "ok", doc["tool_calls"][0]


# --- the repeated-call guard ------------------------------------------------

def test_the_same_call_five_rounds_stops_with_an_answer(
        monkeypatch, tmp_path):
    """A no-progress loop ends on ``no_progress_loop``, with a closing sentence.

    Before the closing sentence existed, a stop here ended the turn with no
    answer at all -- measured: 536 s, ~492k input tokens, empty reply. So the
    stop must arrive as a ``message_delta`` with that stop reason AND as answer
    text the person can read.
    """
    # One id per round, as a provider issues them. Reusing a single id made
    # the re-read ledger (reread.py) answer every second read with "unchanged
    # since you read these lines" under that id; the round after it found no
    # row under its own id and read for real, so the two results alternated
    # and the guard -- which since the results-joined signature counts two
    # rounds identical only when their RESULTS match too -- never counted a
    # repeat. Measured on a base of 1ba078721: a repeated id gave 101 requests
    # and a max_tool_rounds stop with an empty answer, ascending ids gave the
    # no_progress_loop stop with its closing sentence, which is what a real
    # turn does.
    _ids = itertools.count(1)
    same = lambda: tool_round(
        [Call(0, f"call-{next(_ids)}", "read_file", {"path": "notes.md"})])
    run = check(monkeypatch, tmp_path, "repeated_call_stop", same)
    doc = run.snapshot("repeated_call_stop")
    reasons = [e.get("stop_reason") for e in doc["events"]
               if e["type"] == "message_delta"]
    assert "no_progress_loop" in reasons, (
        f"the loop did not stop on no progress; stop reasons were {reasons}")
    # ``-p`` reports that verdict as a non-zero exit (cli.py:845-880 folds
    # both no-progress reasons into "error"), which is what a script driving
    # the CLI reads. Pinned so a silent change to it is visible.
    assert doc["returncode"] == 1, (
        f"a no-progress stop exited {doc['returncode']}; a script driving -p "
        f"reads 0 as 'the work was done'")
    text = run.answer_text()
    assert "Stopped" in text and "continue" in text, (
        "the stop carried no answer text: the person reads an empty turn")


# --- the transport ----------------------------------------------------------

def test_a_transient_endpoint_error_is_retried_and_reported(
        monkeypatch, tmp_path):
    """One transient failure, one retry, and the retry is SAID.

    A retry the user cannot see is indistinguishable from a slow endpoint;
    the notice is what makes the wait explicable. The request count is asserted
    directly because it is the part that must not drift.
    """
    run = check(monkeypatch, tmp_path, "endpoint_error",
                [APITimeoutError("upstream timed out"), answer("Second try.")])
    doc = run.snapshot("endpoint_error")
    notices = [e for e in doc["events"] if e["type"] == "notice"]
    assert notices, "the retry was silent"
    assert any("retry" in (e.get("text") or "").lower()
               or "attempt" in (e.get("text") or "").lower()
               or "retrying" in (e.get("text") or "").lower()
               for e in notices), [e.get("text") for e in notices]
    assert "Second try." in run.answer_text(), (
        "the retried answer never reached the person")


# --- the output ceiling -----------------------------------------------------

def test_the_max_tokens_scenario_records_the_ceiling(
        monkeypatch, tmp_path):
    """``-p`` without ``--max-tokens`` takes the ROLE's budget, not a constant.

    Measured defect this pins: ``cmd_run`` turned the ``chat`` default 0 into
    4096 with ``args.max_tokens or 4096`` -- an eighth of the solo budget, on
    the ``-p`` path only. The fixture records the number sent.
    """
    run = check(monkeypatch, tmp_path, "max_tokens", answer("ok"))
    ceiling = run.snapshot("max_tokens")["requests"][0]["max_tokens"]
    assert isinstance(ceiling, int) and ceiling > 4096, (
        f"the -p path sent {ceiling}; the role's budget is what its help says")


# --- the empty round --------------------------------------------------------

def test_an_empty_round_is_asked_again(monkeypatch, tmp_path):
    """A round with no content and no tool call is not an answer.

    Measured 2026-09-07 at the protocol level: with a tool surface advertised,
    the streamed request returned an empty content channel while the identical
    request non-streaming returned the answer, and the engine reported
    ``[empty turn]`` for a question the model had answered. The re-ask must
    happen -- and it must happen as a NON-STREAMED request, because that is the
    shape the fallback uses (api_client.py:36839).
    """
    run = check(monkeypatch, tmp_path, "empty_turn",
                [empty_round(), whole_answer("Answered on the second ask.")])
    doc = run.snapshot("empty_turn")
    assert len(doc["requests"]) >= 2, (
        "the empty round was accepted as the answer instead of re-asked")
    assert doc["requests"][1]["stream"] is False, (
        "the re-ask went out streamed; the fallback shape is non-streamed, and "
        "a streamed re-ask is the request that just came back empty")
    assert "Answered on the second ask." in run.answer_text(), (
        "the re-ask's answer never reached the person")
    # A turn that ends with an answer exits 0: the retry made it a real turn.
    assert doc["returncode"] == 0, doc["returncode"]

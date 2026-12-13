"""A pin is honoured by the in-turn compaction of its own turn.

WHY THIS FILE EXISTS

``in_turn_compaction.compact`` rewrites the history BETWEEN two rounds of
one tool-call turn. The engine's ``pin_message`` marks a row
``{"_pinned": True}`` and every whole-history stage honours it (the
sliding-window trim, the hard-clear of old tool output, the summary).
The in-turn compactor read no pin at all: a message the person had asked
to keep verbatim went into the digest like any other round, and the
record did not say a pin had been cut.

Measured on the base (``origin/main``), case by case, below.

WHAT THIS FILE DOES *NOT* CLAIM -- THE REMAINING WIRE BOUNDARY

``compact`` can honour a pin only on a row that still carries one. The
product's in-turn path cannot: ``api_client`` copies each caller row as
``{role, content, tool_calls, tool_call_id, name}`` (api_client.py, the
loop over ``messages`` before the round loop), so the private flag is gone
before ``compact`` is ever called. ``test_the_pin_stops_at_the_wire_
boundary_today`` records that measured fact rather than hiding it; the
one-line change that carries the flag across is in ``scratch/PR.md`` for
the operator, because that file is protected. Until it lands, this file
proves the compactor's half and this paragraph names the other half.

EACH CASE NAMES THE INPUT THAT WOULD MAKE IT FAIL.
"""

from __future__ import annotations

import json
import types

import pytest

from delfin.agent import api_client
from delfin.agent import in_turn_compaction as itc
from tests.core_parity_record import neutralise_host_trust_store

HEADER = itc._SUMMARY_HEADER


def _history(*, pin_row=None, rounds=6, result_chars=4000):
    """A turn's rows: a goal, then ``rounds`` assistant+tool pairs.

    ``pin_row`` is an index into this list -- the same address
    ``AgentEngine.pin_message`` takes. None means no pin (the control).
    """
    msgs = [{"role": "user", "content": "goal"}]
    for i in range(rounds):
        msgs.append({
            "role": "assistant",
            "content": f"round {i} reasoning",
            "tool_calls": [{"id": f"call-{i}", "type": "function",
                            "function": {"name": "bash",
                                         "arguments": "{}"}}],
        })
        msgs.append({"role": "tool", "tool_call_id": f"call-{i}",
                     "content": "[Command results]\n" + "x" * result_chars})
    if pin_row is not None:
        msgs[pin_row]["_pinned"] = True
    return msgs


def _compacted(msgs, *, budget=3000, keep_last_rounds=2):
    return itc.compact(msgs, budget_chars=budget,
                       keep_last_rounds=keep_last_rounds)


def _calls(rows):
    return {str(tc.get("id")) for m in rows
            for tc in (m.get("tool_calls") or [])}


# --- the assertion that must flip ---------------------------------------

def test_a_pinned_old_round_is_not_compacted_away():
    """The pinned round is still in the result, whole and verbatim.

    ``msgs[1]`` is the FIRST round's assistant row: the oldest round, and
    the first one a cut takes. On the base it goes; its text survives
    nowhere, because a digest line keeps only the head of a TOOL result
    and an assistant row is not digested at all.

    Fails on the base by construction: there ``rounds_compacted`` is 4 and
    ``call-0`` is not in the result.
    """
    msgs = _history(pin_row=1, rounds=6)
    new, rec = _compacted(msgs)
    assert rec is not None, "nothing compacted; the input is not over budget"
    assert any(m.get("content") == "round 0 reasoning" for m in new), (
        "the pinned round was compacted away; surviving rows: "
        + repr([str(m.get("content"))[:40] for m in new]))
    assert "call-0" in _calls(new), (
        "the pinned round's tool call was dropped with it")


def test_a_pin_on_a_tool_result_protects_its_pair():
    """Pinning either half of a round protects the whole round.

    A pin names a round, not a row: cutting the assistant row and keeping
    its result would leave an orphaned tool row (API 400) *and* lose the
    thing that was pinned. ``msgs[2]`` is round 0's tool result, so this
    case fails on the base if the fix reads only assistant rows.

    Fails on the base: the pair is cut as a round.
    """
    msgs = _history(pin_row=2, rounds=6)
    new, rec = _compacted(msgs)
    assert rec is not None, "nothing compacted; the input is not over budget"
    assert "call-0" in _calls(new)
    assert any(m.get("role") == "tool"
               and m.get("tool_call_id") == "call-0" for m in new), (
        "pinning the tool result did not keep the result")


def test_every_pin_survives_not_just_the_oldest():
    """With two pins, both survive -- the cut works around them.

    Fails on the base: both pinned rounds are cut.
    """
    msgs = _history(pin_row=None, rounds=6)
    msgs[1]["_pinned"] = True          # round 0, assistant
    msgs[3]["_pinned"] = True          # round 1, assistant
    new, rec = _compacted(msgs)
    assert rec is not None, "nothing compacted; the input is not over budget"
    assert {"call-0", "call-1"} <= _calls(new), (
        "a pinned round was cut: calls kept = " + repr(sorted(_calls(new))))


# --- the record ---------------------------------------------------------

def test_the_record_names_the_pinned_rounds_it_kept():
    """The record carries the price of a pin, not only the cut.

    Fails on the base, where the key does not exist at all (reported
    record there: keys without ``pinned_kept``).
    """
    msgs = _history(pin_row=1, rounds=6)
    _new, rec = _compacted(msgs)
    assert rec is not None, "nothing compacted; the input is not over budget"
    assert rec.get("pinned_kept"), (
        "the record does not name the pinned rounds it kept: " + repr(rec))
    assert rec.get("pinned_rounds_kept") == 1, (
        "one round is pinned, the record must say one: " + repr(rec))


def test_the_record_carries_the_lost_facts_of_an_in_turn_cut():
    """``lost`` is on the in-turn record, not only on the summary path.

    CONTROL for the record shape: this passes on BOTH trees. It is here so
    a change to the record block cannot quietly drop ``lost``, which the
    audit row also asks for.
    """
    msgs = _history(pin_row=None, rounds=6)
    _new, rec = _compacted(msgs)
    assert rec is not None
    assert "lost" in rec, "the in-turn record lost its fact-loss report"
    assert set(rec["lost"]) >= {"denials", "tests", "files", "instructions"}


# --- CONTROL: the cut still happens --------------------------------------

def test_an_unpinned_round_is_still_compacted():
    """CONTROL: with no pin the same history still shrinks.

    Passes on the base AND on the branch. It exists so a "fix" that stops
    compacting altogether cannot pass this file.
    """
    msgs = _history(pin_row=None, rounds=6)
    new, rec = _compacted(msgs)
    assert rec is not None, "no compaction fired; this control measures nothing"
    assert "call-0" not in _calls(new), (
        "the oldest round survived an unpinned cut")
    assert any(str(m.get("content") or "").startswith(HEADER) for m in new), (
        "no summary row was spliced in")


def test_a_pin_that_eats_the_whole_budget_still_compacts_the_rest():
    """A pin does not veto the cut: unpinned rounds still go.

    The pin is a protection, not a suicide pact -- if every old round were
    pinned the compactor would decline, and the turn would die of
    ``context_length_exceeded`` instead. Fails on the base only in that
    the pinned round is also cut; the ``call-1`` half passes there.
    """
    msgs = _history(pin_row=1, rounds=6)
    new, _rec = _compacted(msgs, budget=3000)
    kept = _calls(new)
    assert "call-0" in kept, "the pinned round was cut"
    assert "call-1" not in kept, (
        "compaction stalled on the pin instead of cutting the next round")


def test_a_pin_outside_the_cut_range_costs_nothing():
    """A pin the cut never reached must not be reported as room lost.

    ``pinned_kept`` answers "how much could the budget not take because it
    was pinned". A generous budget stops after one round, so a pin on the
    LAST round -- which the contract protects anyway, and which the loop
    never reaches -- cost the turn nothing. Counting every pinned row
    would report 2 here and make the number a count of pins, not of loss.

    Fails on the base (no key at all) and would also fail against the
    first version of this fix, which counted ``pinned_rows``.
    """
    msgs = _history(pin_row=11, rounds=6)      # the LAST round's assistant
    new, rec = _compacted(msgs, budget=20_000)  # generous: one round taken
    assert rec is not None, "nothing compacted; the input is not over budget"
    assert "call-0" not in _calls(new), "the cut did not actually fire"
    assert rec.get("pinned_kept") == 0, (
        "a pin the cut never reached was reported as room lost: " + repr(rec))
    assert rec.get("pinned_rounds_kept") == 0, repr(rec)


# --- the measured boundary this package cannot cross ---------------------

def test_the_pin_stops_at_the_wire_boundary_today(tmp_path, monkeypatch):
    """MEASURED BLOCKER: the round loop's rows carry no private key.

    ``_pinned`` is private on purpose (a provider must never see it), and
    the client copies each caller row as role/content plus the tool keys.
    So the in-turn compactor, which works on those rows, cannot see a pin
    -- and that is why ``compact`` honouring one is not enough on its own.

    This test PASSES on both trees. It is not a claim that the behaviour
    is right: it pins the fact ``scratch/PR.md`` reports, so that whoever
    applies the operator patch is told by a failing test if the two halves
    ever disagree.
    """
    ws = tmp_path / "ws"
    ws.mkdir()
    (ws / "f.txt").write_text("x")
    # The product's client is built for real here, and its constructor reads
    # SSL_CERT_FILE / SSL_CERT_DIR from the ambient shell. A shell carrying a
    # CA path from an earlier run makes the constructor raise
    # FileNotFoundError before a single request, so the case would report the
    # host's leftover state instead of the wire boundary it is named for.
    # No socket is opened (the model client is replaced below), so the
    # pointer is an accident of construction; the repo's own helper removes
    # it for the duration.
    neutralise_host_trust_store(monkeypatch)
    seen: list[list] = []

    class _Stream:
        def __init__(self, i):
            self.i = i

        def __iter__(self):
            if self.i >= 1:
                delta = types.SimpleNamespace(
                    content="done", tool_calls=None, reasoning_content=None)
                fin = "stop"
            else:
                delta = types.SimpleNamespace(
                    content="y", reasoning_content=None,
                    tool_calls=[types.SimpleNamespace(
                        index=0, id="c0",
                        function=types.SimpleNamespace(
                            name="read_file", arguments=json.dumps(
                                {"path": str(ws / "f.txt")})))])
                fin = "tool_calls"
            return iter((types.SimpleNamespace(
                usage=None,
                choices=[types.SimpleNamespace(delta=delta,
                                               finish_reason=fin)]),))

        def close(self):
            pass

    class _Stub:
        class chat:
            class completions:
                @staticmethod
                def create(**kw):
                    seen.append(json.loads(json.dumps(kw.get("messages"))))
                    return _Stream(len(seen) - 1)

    client = api_client.OpenAIClient(
        api_key="x", model="kit.glm-5.3", provider="kit",
        base_url="https://ki-toolbox.scc.kit.edu/api/v1",
        permissions=api_client.KitToolPermissions(
            workspace=ws, mode="bypassPermissions", task_session_id="S"))
    client.client = _Stub()
    for _ev in client.stream_message(
            messages=[{"role": "user", "content": "goal", "_pinned": True}],
            system="t", max_tokens=8):
        pass
    assert seen, "the loop sent no request"
    assert not any("_pinned" in r for rows in seen for r in rows), (
        "a private key reached the request: the boundary stopped stripping "
        "it, so the in-turn compactor now sees pins and this file's "
        "module-level cases no longer describe the product path -- re-read "
        "scratch/PR.md and close the gap")

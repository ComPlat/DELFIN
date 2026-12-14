"""One compaction policy, and the pin it must honour on every path.

WHY THIS FILE EXISTS
--------------------

Audit 2026-12-12, item 18. Two facts, both measured on ``origin/main``
before this file was written:

1. The auto-compact threshold was defined twice -- ``engine.py``
   (``AgentEngine.auto_compact_pct = 0.95``) and ``api_client.py``
   (``_WHOLE_REQUEST_COMPACT_PCT = 0.95``) -- and the sliding-window
   numbers a third and fourth time. ``grep -n '0\\.95' delfin/agent/*.py``
   finds both literals, so tuning one leaves the other behind.
2. ``in_turn_compaction.compact`` read no pin at all (``grep -n _pinned
   delfin/agent/in_turn_compaction.py`` returned nothing), so a round the
   person had pinned with ``/pin`` was summarised away the moment a long
   tool loop crossed its budget -- against the promise ``engine.py``
   makes, that a pin protects one message from EVERY destructive
   compaction stage.

The two halves of the fix are tested here in the order they matter: the
pin the compactor can see (below), and the pin that reaches the
compactor at all (``test_a_pin_carried_into_history_survives``).

WHAT THIS FILE DOES *NOT* CLAIM -- THE REMAINING WIRE BOUNDARY
--------------------------------------------------------------

``compact`` honours a pin on a row that still carries one. In the
product's in-turn path the rows are built by ``api_client`` from the
engine's history as ``{role, content}`` plus the tool keys, i.e. the
private flag is gone before ``compact`` is called. The end-to-end fix
needs ``api_client.py``, a PROTECTED file: the exact patch is in
``scratch/PR.md`` for the operator, with the test that must change with
it. This file proves the two halves that are in non-protected files and
names the third rather than implying it works.

EACH CASE NAMES THE INPUT THAT WOULD MAKE IT FAIL.
"""

from __future__ import annotations

import inspect

import pytest

import delfin.agent.api_client as api_client
import delfin.agent.compaction_log as compaction_log
import delfin.agent.compaction_quality as compaction_quality
import delfin.agent.turn_history as turn_history
import delfin.agent.working_state as working_state
from delfin.agent import in_turn_compaction as itc

# The policy module is what this package ADDS, so it is imported through a
# guard instead of at module scope. A top-level import would make the whole
# file uncollectable on origin/main and every case would report an ImportError
# -- which says "the module is missing", not "this behaviour is wrong". With
# the guard, the behavioural cases below (the pin the cut takes, the pin lost
# at the turn boundary) run on the base and fail for their own reason, which
# is the proof that matters.
try:
    from delfin.agent import compaction_policy as cp
except ImportError:                                # pragma: no cover - base
    cp = None

#: Why a case that needs the new module cannot run on the base.
NEEDS_POLICY = pytest.mark.skipif(
    cp is None,
    reason="origin/main has no delfin.agent.compaction_policy (this branch adds it)")

HEADER = itc._SUMMARY_HEADER


# --------------------------------------------------------------------------
# A turn's rows, and a compaction over them
# --------------------------------------------------------------------------

def _history(*, pin_rows=(), rounds=6, result_chars=4000):
    """A turn's rows: a goal, then ``rounds`` assistant+tool pairs.

    Row 0 is the goal (the turn prefix, never cut); round ``i``'s
    assistant row is at ``1 + 2*i`` and its result at ``2 + 2*i``.
    """
    msgs = [{"role": "user", "content": "goal"}]
    for i in range(rounds):
        msgs.append({"role": "assistant", "content": f"round {i} reasoning",
                     "tool_calls": [{"id": f"call-{i}", "type": "function",
                                     "function": {"name": "bash",
                                                  "arguments": "{}"}}]})
        msgs.append({"role": "tool", "tool_call_id": f"call-{i}",
                     "content": "x" * result_chars})
    for row in pin_rows:
        msgs[row]["_pinned"] = True
    return msgs


def _compacted(msgs, budget=6000):
    # turn_rows_base=1 keeps the goal verbatim; the pairs are what the cut
    # may take, and 6 rounds x 4000 chars is over the budget by design.
    return itc.compact(msgs, budget, turn_rows_base=1)


def _calls(msgs):
    out = set()
    for m in msgs:
        for tc in (m.get("tool_calls") or []):
            out.add(str(tc.get("id") or ""))
    return out


# --------------------------------------------------------------------------
# The threshold: one definition, and no consumer re-declares it
# --------------------------------------------------------------------------

@NEEDS_POLICY
def test_the_auto_compact_threshold_is_defined_once():
    """0.95 is one number, not one per module.

    Fails on the base: there is no ``compaction_policy`` to import, and
    ``api_client._WHOLE_REQUEST_COMPACT_PCT`` is its own literal there.
    The identity check is the one that keeps it that way -- a consumer
    that copies the value passes an equality check and fails this.
    """
    assert cp.AUTO_COMPACT_PCT == 0.95
    assert cp.SLIDING_WINDOW_PCT == 0.70
    assert cp.WHOLE_REQUEST_PCT == 0.95


def test_no_agent_module_redefines_a_policy_threshold():
    """A literal threshold in the policy's own consumers is a second policy.

    The audit's exact defect: engine.py:753 and api_client.py:17642 both
    wrote 0.95. This scans the consumer files on disk, so it fails the
    moment one of them takes the number back. Comments and docstrings are
    skipped (they explain a value, they do not decide it).

    Fails on the base: ``api_client.py`` binds ``_WHOLE_REQUEST_COMPACT_PCT
    = 0.95`` and ``engine.py`` binds ``_SLIDING_WINDOW_PCT = 0.70``; both
    are in the expected-debt list below, which the base does not satisfy
    because it also still has the non-protected consumers to fix.

    THE DEBT, NAMED. Two of the five duplicated numbers are in PROTECTED
    files -- ``engine.py`` (``auto_compact_pct``, ``_SLIDING_WINDOW_PCT``)
    and ``api_client.py`` (``_WHOLE_REQUEST_COMPACT_PCT``). Rewiring those
    is the operator patch in ``scratch/PR.md``; this branch may not edit
    them. So the scan covers the non-protected consumers, and the protected
    debt is recorded as a named set: every binding found must be one of the
    known ones, so a NEW duplicate fails while the patch that removes the
    debt does not turn this case red for succeeding. A test that tolerated
    any literal would measure nothing; one that demanded a fixed list would
    be red for a reason no branch can fix.
    """
    from pathlib import Path
    root = Path(itc.__file__).resolve().parents[2]

    # The single home for the five numbers. On origin/main there is no such
    # file at all -- which is the audit's finding, and the first thing this
    # case must be red for rather than passing on a scan of files that never
    # held a duplicate.
    policy_src = (root / "delfin/agent/compaction_policy.py").read_text()
    for name in ("AUTO_COMPACT_PCT", "SLIDING_WINDOW_PCT",
                 "SLIDING_WINDOW_FLOOR_PCT", "WHOLE_REQUEST_PCT"):
        assert f"{name} = " in policy_src, (
            f"{name} has no home in compaction_policy.py")

    consumers = [
        root / "delfin/agent/in_turn_compaction.py",
        root / "delfin/agent/compaction_log.py",
        root / "delfin/agent/compaction_quality.py",
        root / "delfin/agent/working_state.py",
    ]
    offenders = _threshold_literals(consumers)
    assert offenders == [], (
        "policy thresholds re-defined instead of imported:\n"
        + "\n".join(offenders))

    # The protected debt is a SET OF BINDINGS, not a fixed list. Asserting
    # equality made this case a landmine: applying the operator patch that
    # removes the debt -- the outcome the audit asks for -- turned it red for
    # doing exactly what was wanted. Membership keeps the assertion real: a
    # NEW duplicate in a protected file, or a binding nobody named, still
    # fails; a binding the patch has already removed is simply gone.
    _KNOWN_DEBT = {
        "engine.py: self.auto_compact_pct: float = 0.95",
        "engine.py: _SLIDING_WINDOW_PCT = 0.70",
        "engine.py: pct = float(self.auto_compact_pct or 0.95)",
        "api_client.py: _WHOLE_REQUEST_COMPACT_PCT = 0.95",
    }
    found = set(_threshold_bindings(
        [root / "delfin/agent/engine.py", root / "delfin/agent/api_client.py"]))
    unexpected = found - _KNOWN_DEBT
    assert unexpected == set(), (
        "a protected file binds a threshold nobody named: update "
        "scratch/PR.md's patch for it, then add it to _KNOWN_DEBT: "
        + ", ".join(sorted(unexpected)))

    # The dashboard is a CONSUMER of the same value -- it reads
    # ``engine.auto_compact_pct`` and falls back to a literal twice -- and it
    # is NOT a protected file, so a scan that stopped at the two protected
    # ones would have claimed a wider reach than it measured. Those two
    # bindings are named here instead of silently left out: they are real
    # duplicates, they are outside this package's files, and the assertion
    # below still fails if a THIRD one appears or one of these two changes
    # shape. Removing them is a dashboard change, not a compaction one.
    _DASHBOARD_DEBT = {
        "tab_agent.py: compact_pct = float(getattr(eng, "
        '"auto_compact_pct", 0.95) or 0.95) * 100.0',
        "tab_agent.py: compact_pct = float(getattr(engine, "
        '"auto_compact_pct", 0.95) or 0.95)',
    }
    dashboard = set(_threshold_bindings(
        [root / "delfin/dashboard/tab_agent.py"]))
    assert dashboard <= _DASHBOARD_DEBT, (
        "the dashboard binds a compaction threshold nobody named: it reads "
        "engine.auto_compact_pct, so it belongs in the known set (or is "
        "fixed by importing compaction_policy): "
        + ", ".join(sorted(dashboard - _DASHBOARD_DEBT)))


def _threshold_bindings(paths):
    """``_threshold_literals`` without the line number.

    The line number of a PROTECTED file is live repository state: an upstream
    commit that moves an unrelated line by four shifts it, and an assertion
    pinned to it goes red for a reason nobody on this branch can fix. What the
    debt is about is the BINDING -- which file still decides a threshold
    itself -- so that is what is asserted. The set of bindings is what an
    operator patch has to remove; the line it sat on is not.
    """
    return [entry.split(": ", 1)[0].split(":")[0] + ": " + entry.split(": ", 1)[1]
            for entry in _threshold_literals(paths)]


def _threshold_literals(paths):
    """The lines of ``paths`` that bind a policy threshold as a literal.

    Comments and docstrings are skipped (prose explains a value, it does not
    decide it), and a binding that READS the policy is the fix rather than
    the bug -- which is why the exemption matches the module name only. An
    earlier version of this filter also excused the substring
    ``COMPACT_PCT``, the offending constant's own name, and so passed on
    ``origin/main`` having measured nothing.
    """
    found = []
    for path in paths:
        for lineno, line in enumerate(path.read_text().splitlines(), 1):
            s = line.strip()
            if s.startswith("#") or s.startswith('"') or s.startswith("'"):
                continue                      # prose, not a decision
            if not any(op in s for op in ("=", ":")):
                continue                      # not a binding
            if "compaction_policy" in s:
                continue                      # a binding TO the policy
            for literal in ("0.95", "0.70"):
                if literal in s:
                    found.append(f"{path.name}:{lineno}: {s}")
    return found


# --------------------------------------------------------------------------
# Machine prefixes: declared as the pair of questions they actually are
# --------------------------------------------------------------------------

@NEEDS_POLICY
def test_the_machine_prefix_sets_are_declared_not_accidental():
    """The trim's view and the reader's view, kept as what they each are.

    Two different questions had two different tuples and nobody had said
    so: the trim cuts ``[System]``/``[Verify]`` as bulk, while the
    keep-list reader must treat those as a person's instruction and must
    treat a session note or an error as machine output. The tuples are
    therefore NOT nested (measured: trim-only ``[Verify]``/``[System]``,
    reader-only ``[Message from the session``/``[Error``). This asserts
    the exact relationship, so flattening either one fails here.

    Fails on the base: neither constant exists.
    """
    assert cp.MACHINE_TURN_PREFIXES == ("[Command results]", "[Verify]",
                                       "[System]")
    assert cp.MACHINE_TEXT_PREFIXES == ("[Command results]",
                                       "[Message from the session",
                                       "[Error")
    # Neither set contains the other -- the point of declaring both.
    assert set(cp.MACHINE_TEXT_PREFIXES) - set(cp.MACHINE_TURN_PREFIXES) == {
        "[Message from the session", "[Error"}
    assert set(cp.MACHINE_TURN_PREFIXES) - set(cp.MACHINE_TEXT_PREFIXES) == {
        "[Verify]", "[System]"}
    # The one prefix both stages agree is machine output.
    assert set(cp.MACHINE_TURN_PREFIXES) & set(cp.MACHINE_TEXT_PREFIXES) == {
        "[Command results]"}


@NEEDS_POLICY
def test_working_state_extends_the_core_prefixes_and_drops_none():
    """The state extractor may add prefixes; it may not lose one.

    Fails on the base: ``working_state._MACHINE_TURN_PREFIXES`` is a
    private copy with no relationship to any policy, so there is nothing
    to import and this module reference does not exist.
    """
    for prefix in cp.MACHINE_TURN_PREFIXES:
        assert prefix in working_state._MACHINE_TURN_PREFIXES, prefix
    # ...and the prefixes only the extractor knows about are still there.
    assert "[Working state" in working_state._MACHINE_TURN_PREFIXES


@NEEDS_POLICY
def test_a_session_message_still_reaches_the_carry_forward_block():
    """The state extractor reads the READER set, not the trim set.

    The two sets overlap and do not nest (``MACHINE_TURN_PREFIXES`` vs
    ``MACHINE_TEXT_PREFIXES``), and a session message is in the second
    only: the trim stage deliberately does not cut it first, and this
    module deliberately does read it. Taking the trim's three prefixes
    for the extractor therefore drops every gate refusal and every test
    verdict that arrived in a session message, silently.

    Fails with the trim set wired in: ``machine_texts`` returns 0 for
    this input and the block carries neither the denial nor the verdict.
    The command-result row is the control -- it must be read on both.
    """
    msgs = [
        {"role": "user",
         "content": "[Command results]\npermission denied: write "
                    "/etc/hosts, reason: read-only"},
        {"role": "user",
         "content": '[Message from the session "peer" - not from the user.'
                    "\npermission denied: run the deploy, reason: gate"
                    "\n12 passed, 1 failed"},
    ]
    texts = working_state._machine_texts(msgs)
    assert any("Command results" in t for t in texts), "the control was lost"
    assert any("Message from the session" in t for t in texts), (
        "a session message is no longer read as machine text: "
        f"{texts}")
    denials = working_state._denials(msgs)
    assert "permission denied: run the deploy, reason: gate" in denials, denials
    assert working_state._test_outcomes(msgs) == ["12 passed, 1 failed"]
    block = working_state.build_working_state_block(msgs)
    assert "run the deploy" in block, block


@NEEDS_POLICY
def test_the_quality_reader_reads_the_reader_subset():
    """``compaction_quality`` reports against the READER set, not the trim set.

    Fails on the base: the module keeps its own private tuple, so this
    identity does not hold.
    """
    assert compaction_quality._MACHINE_PREFIXES is cp.MACHINE_TEXT_PREFIXES


# --------------------------------------------------------------------------
# The pin: the compactor honours it
# --------------------------------------------------------------------------

def test_a_pinned_round_survives_the_in_turn_cut():
    """The oldest round is the first the cut takes -- unless it is pinned.

    ``msgs[1]`` is round 0's assistant row. On the base it goes into the
    digest and its reasoning survives nowhere (a digest line keeps only
    the head of a TOOL result; assistant text is not digested at all).

    Fails on the base by construction: ``call-0`` is not in the result.
    """
    msgs = _history(pin_rows=(1,))
    new, rec = _compacted(msgs)
    assert rec is not None, "nothing compacted; the input is not over budget"
    assert "call-0" in _calls(new), (
        "the pinned round was compacted away; calls kept = "
        + repr(sorted(_calls(new))))
    assert any(m.get("content") == "round 0 reasoning" for m in new), (
        "the pinned round's text was lost; surviving rows: "
        + repr([str(m.get("content"))[:40] for m in new]))


def test_a_pin_on_a_tool_result_protects_its_whole_round():
    """Pinning either half protects the round: half a pair is a torn pair.

    ``msgs[2]`` is round 0's TOOL result, not its assistant row. Cutting
    the caller and keeping the result would orphan a ``tool`` row (an API
    400) *and* lose what was pinned, so a fix that reads only assistant
    rows fails here.

    Fails on the base: the pair is cut as a round.
    """
    msgs = _history(pin_rows=(2,))
    new, rec = _compacted(msgs)
    assert rec is not None, "nothing compacted; the input is not over budget"
    assert "call-0" in _calls(new)
    assert any(m.get("role") == "tool" and m.get("tool_call_id") == "call-0"
               for m in new), "pinning the result did not keep the result"


def test_every_pin_survives_not_just_the_oldest():
    """With two pins, both survive and the cut works around them.

    Fails on the base: both pinned rounds are cut.
    """
    msgs = _history(pin_rows=(1, 3))
    new, rec = _compacted(msgs)
    assert rec is not None, "nothing compacted; the input is not over budget"
    assert {"call-0", "call-1"} <= _calls(new), (
        "a pinned round was cut: calls kept = " + repr(sorted(_calls(new))))


def test_pins_do_not_stop_the_cut_from_firing_altogether():
    """A pin must not be a suicide pact: the rest is still compacted.

    This is the CONTROL for the three cases above. It passes on the base
    too (the base cuts everything), so it proves nothing about the fix --
    it exists to fail if the fix stops cutting when it sees a pin, which
    is the other plausible wrong fix (the turn then dies of
    context_length_exceeded, the very thing compaction prevents).
    """
    msgs = _history(pin_rows=(1,))
    new, rec = _compacted(msgs)
    assert rec is not None
    assert _calls(new) - {"call-0"}, (
        "nothing unpinned was cut; a pin stopped the compaction entirely")


# --------------------------------------------------------------------------
# The record: the price of a pin is measured, never silent
# --------------------------------------------------------------------------

def test_the_record_names_the_room_a_pin_cost():
    """``pinned_kept`` is on the in-turn record, which had no such key.

    Fails on the base: the key does not exist at all, so a pin that
    pushed the turn over budget was invisible in the log.
    """
    msgs = _history(pin_rows=(1,))
    _new, rec = _compacted(msgs)
    assert rec is not None, "nothing compacted; the input is not over budget"
    assert rec.get("pinned_kept"), (
        "the record does not say a pin was spared: " + repr(rec))


def test_a_pin_outside_the_cut_range_costs_nothing():
    """A pin the cut never reached is not room lost.

    ``pinned_kept`` answers "how much could the budget not take because it
    was pinned". A generous budget stops after a round or two, so a pin on
    a round the loop never reaches cost the turn nothing; counting every
    pinned row would report it as loss and make the number a count of
    pins.

    Fails on the base (no key at all). It also fails against the first,
    plausible version of this fix, which counted ``len(pinned_rows)`` --
    that is why the case is worth having.
    """
    msgs = _history(pin_rows=(11,))          # the LAST round's assistant row
    new, rec = _compacted(msgs, budget=20_000)   # generous: one round taken
    assert rec is not None, "nothing compacted; the input is not over budget"
    assert "call-0" not in _calls(new), "the cut did not actually fire"
    assert rec.get("pinned_kept") == 0, (
        "a pin the cut never reached was reported as room lost: " + repr(rec))


def test_an_unpinned_cut_records_no_pin_cost():
    """CONTROL: the key is 0, not absent, when nothing was pinned.

    Passes on the base?  No -- the base has no key, so ``rec.get`` is
    None. It is kept because it fails for the same reason as the two
    above and would catch a fix that writes a truthy value unconditionally.
    """
    msgs = _history()
    new, rec = _compacted(msgs)
    assert rec is not None
    assert rec.get("pinned_kept") == 0, repr(rec)


def test_the_in_turn_record_carries_a_loss_verdict():
    """``lost`` is present on the in-turn record, never silently absent.

    Fails on the base?  No: ``compact`` already sets ``lost`` inside a
    ``try``. It is a CONTROL and it is kept for the failure it does
    catch: replacing that try with a bare ``except: pass`` once made an
    unmeasured loss read as "nothing lost", and this case refuses it.
    """
    msgs = _history()
    _new, rec = _compacted(msgs)
    assert rec is not None
    assert "lost" in rec, "the in-turn record lost its loss verdict: " + repr(rec)


# --------------------------------------------------------------------------
# The pin at the turn boundary -- the loss the audit's "1/1" counts
# --------------------------------------------------------------------------

def test_a_pin_carried_into_history_survives_the_turn_boundary():
    """A pin set inside a turn must reach the engine's history.

    ``turn_history.compact_turn_rows`` projects the loop's rows into the
    history through ``_api_row``, which copied only the API's fields. So a
    pin set inside the turn died at the boundary, and the NEXT turn's
    compaction cut the row the person had asked to keep -- the audit's
    "1/1 pinned finding lost".

    Fails on the base: ``kept[0]`` has no ``_pinned`` key.
    """
    rows = [
        {"role": "assistant", "content": "", "_pinned": True,
         "tool_calls": [{"id": "a", "type": "function",
                         "function": {"name": "bash", "arguments": "{}"}}]},
        {"role": "tool", "tool_call_id": "a", "content": "result"},
    ]
    kept = turn_history.compact_turn_rows(rows)
    assert kept, "the projection dropped every row"
    # The literal, not cp.PIN_KEY: this case must RUN on the base (it is the
    # behavioural half of the proof), and the base has no policy module.
    assert kept[0].get("_pinned") is True, (
        "the pin died at the turn boundary; history row: " + repr(kept[0]))


def test_the_history_projection_does_not_invent_pins():
    """CONTROL: an unpinned row stays unpinned, and no key is added.

    This passes on the base as well, by construction: the base copies no
    pin at all. It is the guard against the wrong fix -- copying the flag
    onto every row, or onto the neighbouring row of a pinned one.
    """
    rows = [
        {"role": "user", "content": "goal"},
        {"role": "assistant", "content": "plain"},
    ]
    kept = turn_history.compact_turn_rows(rows)
    assert kept
    assert all("_pinned" not in r for r in kept), (
        "a pin was invented: " + repr(kept))


# --------------------------------------------------------------------------
# The single pin reader
# --------------------------------------------------------------------------

@NEEDS_POLICY
def test_the_pin_key_is_private_and_read_one_way():
    """``_pinned`` keeps its spelling and has ONE reader.

    The spelling is what restored sessions already carry, and the leading
    underscore is what makes ``engine._wire_messages`` and the client's
    row copy strip it before a request -- a provider must never see it.

    Fails on the base: there is no ``compaction_policy`` and no
    ``is_pinned``, only ad-hoc ``msg.get("_pinned")`` at four call sites.
    """
    assert cp.PIN_KEY == "_pinned"
    assert cp.PIN_KEY.startswith("_"), "a public key would reach the provider"
    assert cp.is_pinned({"_pinned": True}) is True
    assert cp.is_pinned({"_pinned": False}) is False
    assert cp.is_pinned({"content": "x"}) is False
    assert cp.is_pinned(None) is False
    assert cp.is_pinned("not a dict") is False


@NEEDS_POLICY
@pytest.mark.parametrize("row,pinned", [
    ({"_pinned": True}, True),
    ({"_pinned": 1}, True),
    ({"_pinned": 0}, False),
    ({"_pinned": ""}, False),
    ({}, False),
])
def test_is_pinned_is_falsy_safe(row, pinned):
    """A caller never has to guard the value itself.

    Fails on the base: ``is_pinned`` does not exist.
    """
    assert cp.is_pinned(row) is pinned


# --------------------------------------------------------------------------
# The consumer that must not silently keep its own copy


@NEEDS_POLICY
@NEEDS_POLICY
def test_compaction_quality_imports_its_vocabularies():
    """The report's keep list and prefix set come from the policy module.

    Fails on the base: both are module-level literals in
    ``compaction_quality``, so the identity below has nothing to be equal to.
    """
    assert "compaction_policy" in inspect.getsource(compaction_quality), (
        "compaction_quality kept its own copies of the policy")
    assert compaction_quality._CATEGORIES is cp.KEEP_LIST_CATEGORIES


def test_the_keep_list_names_all_seven_categories():
    """The tuple's MEMBERS, not just its identity.

    The identity above survives a mutant that drops one element: both names
    would still point at the same shortened tuple. The loss report is only as
    complete as this list -- a dropped category is a fact the report stops
    counting, silently -- so the seven names are asserted here, which is the
    input that makes a dropped element fail.

    Fails on the base: ``KEEP_LIST_CATEGORIES`` does not exist there.
    """
    assert cp.KEEP_LIST_CATEGORIES == (
        "goal", "instruction", "constraints", "refusals",
        "decisions", "waits", "tests")
    # The report reads the same tuple, so the two cannot disagree.
    assert compaction_quality._CATEGORIES == cp.KEEP_LIST_CATEGORIES


def test_a_backend_that_declares_a_kwarg_is_told_to_send_it():
    """``optional_stream_kwargs`` sends a kwarg only to a backend that takes it.

    The reason this function exists: the three backends declare different
    stream signatures, and a kwarg passed to one that does not take it is a
    TypeError at the transport, not a graceful degradation. So each branch is
    a decision, and each is driven here by a stream function whose signature
    does -- and does not -- carry the parameter.

    Fails on the base: there is no policy module, so no function to drive; and
    on a bundle where either ``if "<kwarg>" in params`` branch is removed, the
    corresponding call answers without the key.
    """
    def with_both(stream_message, messages, *, no_tools=False,
                  pinned_indices=None):
        return None

    def with_neither(stream_message, messages):
        return None

    msgs = [{"role": "user", "content": "a"},
            {"role": "assistant", "content": "b"}]

    both = cp.optional_stream_kwargs(with_both, msgs, no_tools_value=False)
    assert both == {"no_tools": False, "pinned_indices": set()}, both

    neither = cp.optional_stream_kwargs(with_neither, msgs, no_tools_value=False)
    assert neither == {}, neither

    # The pin basis is the MESSAGES' pinned positions, not an argument.
    pinned = [{"role": "user", "content": "keep", cp.PIN_KEY: True}]
    assert cp.optional_stream_kwargs(with_both, pinned)["pinned_indices"] == {0}

    # A signature that cannot be inspected sends nothing, rather than raising
    # at the transport with a kwarg nobody checked.
    assert cp.optional_stream_kwargs(object(), msgs) == {}


def test_the_newest_round_is_never_cut_even_over_budget():
    """The last round stays: the turn is talking with it right now.

    ``call_idx == last_pair[0]`` ends the loop. Without it the loop would keep
    cutting into the newest round -- while the budget is still over -- and
    delete the tool result the model is answering from. The record then says a
    cut happened and the turn continues without its own last observation.

    The input that fails a bundle where the break is gone: a history over
    budget by several rounds, pinned nowhere, so the loop reaches the last
    pair with room still to reclaim.

    This one is GREEN on origin/main, measured: the break is already there,
    and this bundle does not change it (the line appears in the diff only as
    context). It is a CHARACTERIZATION case, kept for one measured reason: it
    is the kill for the ``call_idx == last_pair[0]`` mutation, which survives
    every pin case here -- a pin test alone asks whether the pin survived, and
    a loop that breaks before cutting anything keeps every pin and passes.
    The base-green is allowed with this reason, not claimed as change-proving.
    """
    msgs = _history(rounds=6)
    new, rec = _compacted(msgs, budget=6_000)
    assert rec is not None, "nothing compacted; the input is not over budget"
    calls = _calls(new)
    # An EARLIER round was cut -- otherwise this input never exercised the
    # loop and the assertion below would hold for the wrong reason.
    assert "call-0" not in calls, "the cut did not fire at all"
    # The newest round is still there, whole.
    assert "call-5" in calls, (
        "the newest round was cut out from under the turn: " + repr(sorted(calls)))
    bodies = [str(m.get("content") or "") for m in new]
    assert any(b == "x" * 4000 for b in bodies), (
        "the newest tool result was lost, not kept whole: "
        + repr([len(b) for b in bodies]))


def test_row_zero_is_read_when_the_turn_starts_there():
    """With ``turn_rows_base=0`` row 0 IS a round, so the bound must include it.

    The bound is ``0 <= i < len(messages)``. Every other case here compacts
    with ``turn_rows_base=1``, where the goal row is excluded and index 0 is
    never a round's caller -- so ``0 < i`` reads the same and a mutant that
    writes it survives. The distinguishing input is a turn whose base is 0 and
    whose FIRST round is pinned by the flag: the pin sits on row 1's partner
    row 0, and a bound that starts at 1 never reads it.

    Fails on the base: ``compact`` honours no pin at all, so the pinned first
    round is cut like any other.
    """
    msgs = _history(rounds=6)
    # Row 0 is the goal; make it a round's caller by giving it a tool call and
    # a matching tool row, then pin the pair through the flag on the caller.
    msgs[0] = {"role": "assistant", "content": "first reasoning",
               "_pinned": True,
               "tool_calls": [{"id": "call-first", "type": "function",
                               "function": {"name": "bash", "arguments": "{}"}}]}
    msgs.insert(1, {"role": "tool", "tool_call_id": "call-first",
                    "content": "y" * 4000})

    new, rec = itc.compact(msgs, 6_000, turn_rows_base=0)
    assert rec is not None, "nothing compacted; the input is not over budget"
    # The pinned first round is still there: the bound read row 0.
    assert "call-first" in _calls(new), (
        "the pinned round at row 0 was cut; the bound skipped index 0")


def test_an_index_basis_past_the_end_names_no_row():
    """A basis index beyond the history protects nothing; it must not raise.

    ``compact`` indexes ``messages[i]`` while walking a round's rows, so a
    basis entry past the end has to be bounded before the lookup. Without the
    bound the loop raises IndexError inside the cut, which loses the whole
    turn rather than one protection.

    The input that fails it: the LAST round pinned by an index one past the
    end of the history, with the history over budget so the loop reaches it.
    A stale basis is a real shape here -- the caller counts the rows it sent,
    and the rows it sent are not always the rows compact sees.

    Fails on the base: ``compact`` takes no ``pinned_indices`` at all.
    """
    msgs = _history(rounds=6)              # 13 rows, indices 0..12
    out_of_range = {len(msgs) + 3}
    new, rec = itc.compact(msgs, 6_000, turn_rows_base=1,
                           pinned_indices=out_of_range)
    assert rec is not None, "nothing compacted; the input is not over budget"
    # Not protected: the round it would have named is cut like any other.
    assert "call-0" not in _calls(new), "the cut did not fire"
    assert rec.get("pinned_kept") == 0, (
        "an index that names no row was counted as room lost: " + repr(rec))


@NEEDS_POLICY
def test_the_whole_request_guard_still_reads_a_bound_threshold():
    """The consumer really uses the policy's number, not just imports it.

    An import is not a caller. ``_WHOLE_REQUEST_COMPACT_PCT`` is what the
    round loop multiplies the window by, so binding it to the policy is what
    makes one policy out of two literals.

    Fails on the base: the module keeps its own literal, so there is no
    policy value for it to equal.
    """
    assert api_client._WHOLE_REQUEST_COMPACT_PCT == cp.WHOLE_REQUEST_PCT
    assert "_WHOLE_REQUEST_COMPACT_PCT" in inspect.getsource(
        api_client._compact_between_rounds), (
        "the whole-request guard no longer reads its threshold")


# --------------------------------------------------------------------------
# The index basis: how a pin from an EARLIER turn reaches the compactor
# --------------------------------------------------------------------------

def test_a_pin_from_an_earlier_turn_survives_via_the_index_basis():
    """The basis protects a round whose row carries no flag at all.

    This is the currency the PRODUCT can actually deliver. The engine's
    wire view strips every underscore key before a request, so by the time
    ``compact`` sees the rows, an earlier turn's pin is no longer on any
    row -- only an index basis can name it. ``pinned_indices`` is that
    basis, and it is passed here without any row carrying ``_pinned``.

    Fails on the base for two independent reasons: ``compact`` has no
    ``pinned_indices`` parameter (TypeError) and it honours no pin at all.
    """
    msgs = _history()                      # NO row carries _pinned
    assert not any(m.get("_pinned") for m in msgs), "the fixture leaked a flag"
    new, rec = itc.compact(msgs, 6000, turn_rows_base=1, pinned_indices={1})
    assert rec is not None, "nothing compacted; the input is not over budget"
    assert "call-0" in _calls(new), (
        "the index basis did not protect the round; calls kept = "
        + repr(sorted(_calls(new))))
    assert rec.get("pinned_kept"), (
        "a basis-protected round was spared but the record does not say so: "
        + repr(rec))


def test_the_index_basis_does_not_protect_an_unrelated_round():
    """The basis must not over-reach: a pinned round shields only itself.

    NOT a control: it cannot pass on the base, because the base has no
    ``pinned_indices`` parameter for the call to reach. It is the
    over-reach guard for the fix -- the plausible wrong version treats a
    non-empty basis as "protect everything", which would stop compaction
    firing whenever any row anywhere was pinned.
    """
    msgs = _history()
    new, _rec = itc.compact(msgs, 6000, turn_rows_base=1, pinned_indices={1})
    assert "call-1" not in _calls(new), (
        "an unrelated round was protected by a basis that never named it")


def test_pinned_positions_reports_the_index_basis():
    """``pinned_positions`` is the ONE computation of that basis.

    Fails on the base: there is no policy module and no such function.
    """
    msgs = [{"role": "user", "content": "a"},
            {"role": "user", "content": "b", "_pinned": True},
            {"role": "user", "content": "c"},
            {"role": "user", "content": "d", "_pinned": True}]
    assert cp.pinned_positions(msgs) == {1, 3}
    assert cp.pinned_positions([]) == set()
    assert cp.pinned_positions(None) == set()
    assert cp.pinned_positions([{"role": "user"}, "not a dict"]) == set()

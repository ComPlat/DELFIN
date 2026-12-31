"""A live session's own records become the replay transcript they grade.

The two halves of F2 were disconnected. A live attempt writes its records
through the three real writers into its own home; the metrics are produced
from a *transcript*; and nothing turned the first into the second, so a
live run could only be graded by hand-writing a transcript that described
it. `longhorizon/export.py` is that bridge.

What this file measures, in order:

* the round trip is LOSSLESS: records written by the real writers, exported
  and replayed, produce the same record counts and the same reduced
  metrics as replaying the original transcript. The stored records carry
  fields their writers do not accept (`ts`, attribution columns, the
  compaction's `state_block_sections`/`lost`); an export that passed them
  on would make `replay` skip whole events, which shows up here as a
  different count.
* a store that is absent is REPORTED with a reason, never silently an
  empty transcript — "no records" and "looked in the wrong place" must not
  look alike.
* a record that cannot be placed in session order is skipped with its
  reason, and the records around it still export.
* the compaction event survives with its own `kind` (`compaction_kind`),
  which is what carries the boundary that `redone_work` is computed across.

Every test here calls the module's public entry point. Nothing is asserted
about a private helper's behaviour: the question is whether a caller gets
the transcript, not whether a function exists.
"""
from __future__ import annotations

import json
import time

import pytest


@pytest.fixture()
def home(tmp_path, monkeypatch):
    """A home the writers really write into.

    The writers read their target from module-level paths (`_DIR`,
    `_LOG_DIR`), resolved at import; this is the same redirection the
    product uses (`state_paths.RedirectedUserState`), so the test exercises
    the writers' own IO path rather than a stand-in.
    """
    from delfin.agent import state_paths

    root = tmp_path / "home"
    (root / ".delfin").mkdir(parents=True)
    redirect = state_paths.RedirectedUserState(root)
    redirect.__enter__()
    try:
        yield root
    finally:
        redirect.__exit__(None, None, None)


def _write_session(session: str, *, compactions: int = 1,
                   planted_late: str = "ORCA finished with error") -> dict:
    """Write one session through the REAL writers; return the transcript
    that describes what was written.

    The late tool record carries the planted fact, so a working export
    scores `recall_late = 1.0` and a lossy one scores less."""
    from delfin.agent import compaction_log, tool_trace, turn_metrics

    for turn in range(6):
        turn_metrics.record(session, provider="p", model="m", role="solo",
                            total_ms=100 + turn, output_chars=10,
                            tool_calls=1, input_tokens=100, output_tokens=10,
                            cached_tokens=50)
    for i in range(8):
        late = i == 7
        tool_trace.record(session, tool="read_file",
                          tool_input={"path": f"f{i}.py"},
                          output=(f"the mapping is {planted_late} maps to "
                                  f"strategy code 7" if late else "ok"),
                          duration_ms=5, ok=True)
        if compactions and i == 3:
            # The boundary goes in the MIDDLE: `redone_work` counts a call
            # whose identity was seen in an earlier compaction EPOCH, so a
            # compaction written after every tool record yields 0 however
            # good the export is.
            #
            # The sleep is not decoration. `record_compaction` rounds its ts
            # to MILLISECONDS while tool_trace keeps sub-millisecond floats,
            # and metrics.measure advances an epoch only on a STRICT
            # `compaction_ts < record_ts`. A fast run therefore collapses the
            # boundary onto its neighbours and the epoch never switches --
            # measured: the same fixture scored redone_work 1 standalone and
            # 0 under pytest, which is the timing, not the export.
            time.sleep(0.005)
            for _ in range(compactions):
                compaction_log.record_compaction(
                    session, kind="auto", tokens_before=900, tokens_after=300,
                    messages_compacted=4, note="between rounds")
            time.sleep(0.005)
    # A repeat of an EARLIER call, now in the epoch after the boundary: that
    # is exactly what redone_work counts.
    tool_trace.record(session, tool="read_file",
                      tool_input={"path": "f0.py"}, output="ok",
                      duration_ms=5, ok=True)
    return {"session": session}


def _ground_truth(session: str, planted: str) -> dict:
    """The metrics the STORE itself yields, straight from the real readers.

    This is the reference the exported transcript must reproduce. It is not
    a hand-written expectation: if these records say `redone_work` is 1, an
    export that reports 0 has lost the boundary; if they say 0, the test
    must not demand 1."""
    from delfin.agent import compaction_log, tool_trace, turn_metrics
    from delfin.agent.longhorizon import metrics

    res = metrics.measure(
        turn_metrics.read(session), tool_trace.read(session),
        compaction_log.read_compactions(session),
        planted_facts=[{"fact_id": "f", "value": planted, "probe": 1}])
    return json.loads(metrics.to_json(res))


def _reduce(transcript, *, session: str, planted: str) -> dict:
    """Grade a transcript by replaying it into a redirected store."""
    from delfin.agent import compaction_log, tool_trace, turn_metrics
    from delfin.agent.longhorizon import replay

    # The replay re-stamps every record with the wall clock, because that is
    # what the real writers do. `record_compaction` rounds its ts to
    # MILLISECONDS while `tool_trace` keeps a sub-millisecond float, and
    # `metrics.measure` advances an epoch only on a STRICT
    # `compaction_ts < record_ts`. On a fast machine the boundary therefore
    # lands in the same millisecond as its neighbour and `redone_work` reads 0
    # where the same records unbiased say 1.
    #
    # Measured on the base: 4 of 20 runs of the round-trip test failed with
    # "redone_work: exported transcript says 0, the session's own records say
    # 1". That is the fixture's timing, not the export. So all three writers
    # read ONE monotonic counter, advancing 10 ms per reading: the values are
    # exact at millisecond precision at any speed, and the order is the order
    # of the calls. Each module's `time` binding is replaced, not the `time`
    # module itself, so nothing outside this replay observes the shim.
    clock = {"t": 0.0}

    class _Clock:
        @staticmethod
        def time() -> float:
            clock["t"] += 0.010
            return clock["t"]

    saved = [(m, m.time) for m in (turn_metrics, tool_trace, compaction_log)]
    for module, _original in saved:
        module.time = _Clock
    try:
        return replay.replay(
            transcript, session=session,
            planted_facts=[{"fact_id": "f", "value": planted, "probe": 1}])
    finally:
        for module, original in saved:
            module.time = original


def test_exported_records_replay_to_the_same_metric_as_the_original(home):
    """The round trip loses nothing the reducers read.

    RED on main: there is no export, so a live session's records cannot
    become a transcript at all. Falsified by an export that passes a field
    the writer rejects: `replay` then skips the event and the counts fall
    below the written ones.
    """
    from delfin.agent.longhorizon import export

    session = "live-a"
    planted = "ORCA finished with error"
    _write_session(session, compactions=1, planted_late=planted)

    report = export.read_records(home, session)

    # Nothing was lost on the way in: one skipped event would mean a record
    # the reducers would not see.
    assert report["skipped_events"] == [], report["skipped_events"]
    assert report["counts"] == {"turn": 6, "tool": 9, "compaction": 1}, \
        report["counts"]

    # Replaying the EXPORTED transcript gives the same picture as the
    # records themselves say: turn/tool/compaction counts, the recall of the
    # planted fact, and the rework across the compaction boundary.
    got = _reduce(report["events"], session="graded", planted=planted)
    metrics = got["metrics"]
    truth = _ground_truth(session, planted)
    # The store's own reduced metrics are the reference, so a difference here
    # is the EXPORT losing something and not the fixture disagreeing with
    # itself.
    for key in ("turns", "tool_calls", "compactions", "facts_total",
                "facts_recalled_late", "redone_work"):
        assert metrics[key] == truth[key], (
            f"{key}: exported transcript says {metrics[key]}, the session's "
            f"own records say {truth[key]}")
    assert truth["redone_work"] >= 1, (
        "fixture precondition: the repeated call sits after a compaction "
        "boundary, so the store itself must count one rework")
    assert metrics["facts_recalled_late"] == 1, (
        "the late record carrying the planted fact did not survive the export")


def test_fields_the_writers_do_not_accept_are_reported_not_passed_on(home):
    """`ts` and the attribution columns are stored but not writable.

    They are dropped from the event AND named, once per kind — dropped
    silently they would look like fields the record never had, and passed
    on they would make `replay` skip the whole event. RED on main: no
    export exists to report them.
    """
    from delfin.agent.longhorizon import export

    session = "live-fields"
    _write_session(session, compactions=1)
    report = export.read_records(home, session)

    for kind in ("turn", "tool", "compaction"):
        assert "ts" in report["dropped_fields"][kind], (
            f"{kind}: every record carries ts, so it must be named as dropped")
    assert "molecule_id" in report["dropped_fields"]["turn"], (
        "the attribution columns are written onto every turn record and are "
        "not parameters of turn_metrics.record")


def test_an_absent_store_is_reported_with_its_reason(tmp_path):
    """No records is a statement about the store, not a silent empty list.

    RED on main: no export, so nothing can distinguish an empty session from
    a wrong home — which is exactly the failure a careless live run has.
    """
    from delfin.agent.longhorizon import export

    empty = tmp_path / "nothing-here"
    empty.mkdir()
    report = export.read_records(empty, "nobody")

    assert report["events"] == []
    reasons = " ".join(e["reason"] for e in report["skipped_events"])
    assert "store directory not found" in reasons
    assert str(empty / ".delfin") in reasons, (
        "the reason must name the root the records would have been in")


def test_a_record_without_a_timestamp_is_skipped_and_the_rest_survive(
        home, tmp_path):
    """A record that cannot be placed in session order is reported.

    The reducers read position as time and place a compaction boundary
    between calls; an unorderable record appended somewhere arbitrary would
    move that boundary and change `redone_work`. So it is skipped WITH its
    reason, and the other records still export.
    RED on main: no export exists.
    """
    from delfin.agent import tool_trace
    from delfin.agent.longhorizon import export

    session = "live-tsless"
    _write_session(session, compactions=0)
    path = tool_trace.trace_path(session)
    original = path.read_text(encoding="utf-8")
    rows = [json.loads(x) for x in original.splitlines() if x.strip()]
    # Drop the ts from one record, exactly as a truncated write would.
    rows[2].pop("ts", None)
    path.write_text(
        "\n".join(json.dumps(r) for r in rows) + "\n", encoding="utf-8")

    report = export.read_records(home, session)

    assert report["counts"]["tool"] == len(rows) - 1, (
        "the unorderable record must be the only one lost")
    ts_reasons = [e for e in report["skipped_events"]
                  if "no usable ts" in e["reason"]]
    assert len(ts_reasons) == 1, report["skipped_events"]
    assert ts_reasons[0]["record"] is not None, (
        "the skipped record itself is kept in the report, so it can be read")


def test_per_request_rows_are_not_counted_as_turns(home):
    """turn_metrics writes a second file of per-request rows.

    Counting those as turns would multiply every token count by the number
    of requests. They are counted apart and said, not folded in.
    RED on main: no export exists.
    """
    from delfin.agent import turn_metrics
    from delfin.agent.longhorizon import export

    session = "live-requests"
    _write_session(session, compactions=0)
    turn_metrics.record_request(session, model="m", total_ms=10,
                                input_tokens=100, output_tokens=10)
    turn_metrics.record_request(session, model="m", total_ms=11,
                                input_tokens=100, output_tokens=10)

    report = export.read_records(home, session)

    assert report["counts"]["turn"] == 6, (
        "the turn count is the turn records, not the request rows")
    assert report["requests_ignored"] == 2


def test_no_compaction_row_gives_an_empty_compaction_count_not_an_error(home):
    """A session that never compacted exports cleanly.

    A long-horizon run under the compaction threshold is a legitimate run;
    the metrics must then say `compactions: 0` and the accept rule rejects
    it on its own threshold, rather than the export failing.
    RED on main: no export exists.
    """
    from delfin.agent.longhorizon import export

    session = "live-nocompact"
    _write_session(session, compactions=0, planted_late="TIMEOUT_WARNING")
    report = export.read_records(home, session)

    assert report["counts"]["compaction"] == 0
    got = _reduce(report["events"], session="graded",
                  planted="TIMEOUT_WARNING")
    assert got["metrics"]["compactions"] == 0
    assert got["metrics"]["turns"] == 6, "the turns still exported"


def test_a_compaction_record_without_a_kind_exports_with_the_writers_own_fallback(
        home):
    """The compaction KIND travels as ``compaction_kind``, not lost or guessed.

    A record written before the field existed gets the writer's own fallback,
    "auto" -- the same one ``replay._emit`` uses -- and the event keeps the
    dispatch key "compaction" separate from it. An export that dropped the
    kind, or invented another name for it, changes what replay records.

    RED on main: no export exists.
    """
    from delfin.agent import compaction_log
    from delfin.agent.longhorizon import export

    session = "live-kindless"
    _write_session(session, compactions=0)
    # One compaction row with no ``kind`` field, as a pre-field record has.
    path = compaction_log._log_path(session)
    path.write_text(json.dumps({
        "ts": time.time(), "session": session,
        "tokens_before": 900, "tokens_after": 300,
        "messages_compacted": 4,
    }) + "\n", encoding="utf-8")

    report = export.read_records(home, session)
    compaction_events = [e for e in report["events"]
                         if e.get("kind") == "compaction"]
    assert len(compaction_events) == 1, report["events"]
    ev = compaction_events[0]
    assert ev.get("compaction_kind") == "auto", (
        "the writer's own fallback for a kindless record is 'auto'; the "
        f"exported event says {ev.get('compaction_kind')!r}")


def test_the_compaction_kind_is_not_the_dispatch_key(home):
    """The event's dispatch key stays "compaction" and the kind travels apart.

    ``record_compaction`` requires a ``kind`` (auto/manual/...), while the
    transcript dispatches on ``kind == "compaction"``. If the export puts the
    writer's kind into the dispatch key, replay sees an unknown event kind
    and skips the compaction -- and the epoch boundary ``redone_work`` is
    computed across disappears.

    RED on main: no export exists.
    """
    from delfin.agent.longhorizon import export

    session = "live-kind-key"
    _write_session(session, compactions=1)
    report = export.read_records(home, session)
    events = [e for e in report["events"] if e.get("kind") == "compaction"]
    assert len(events) == 1, report["events"]
    assert events[0]["compaction_kind"] == "auto", (
        f"the compaction kind is lost: {events[0]!r}")
    assert events[0]["kind"] == "compaction"


def test_the_round_trip_holds_when_the_clock_is_fast(home):
    """The round trip, with the boundary in ONE millisecond of its neighbours.

    `record_compaction` rounds its ts to milliseconds and `metrics.measure`
    advances an epoch only on a strict `compaction_ts < record_ts`, so the
    round trip used to depend on how fast the machine wrote the fixture: at
    the base, 4 of 20 plain runs of the test above failed here, redone_work 0
    where the store itself says 1.

    This test states that case directly instead of hoping the scheduler
    produces it. The clock is frozen at a fixed value, so every record lands
    in the same millisecond; the order within the millisecond is the order of
    the calls, which is what the writers' own counter preserves. The export
    then has to survive the comparison the reducers make, at any speed.

    RED on the base for the stated reason: the fixture's replay had no way to
    pin the clock, so the same assertion failed 4 times in 20.
    """
    from delfin.agent import compaction_log, tool_trace, turn_metrics
    from delfin.agent.longhorizon import export

    class _Frozen:
        """Every reading is the same instant: the worst case, not a fast one."""

        @staticmethod
        def time() -> float:
            return 1_700_000_000.0

    session = "live-same-millisecond"
    saved = [(m, m.time)
             for m in (turn_metrics, tool_trace, compaction_log)]
    try:
        for module, _original in saved:
            module.time = _Frozen
        _write_session(session, compactions=1, planted_late="SAME_MS_FACT")
    finally:
        for module, original in saved:
            module.time = original

    report = export.read_records(home, session)
    assert report["skipped_events"] == [], report["skipped_events"]
    assert report["counts"] == {"turn": 6, "tool": 9, "compaction": 1}, \
        report["counts"]

    got = _reduce(report["events"], session="graded", planted="SAME_MS_FACT")
    truth = _ground_truth(session, "SAME_MS_FACT")
    # `_reduce` pins its own monotonic clock, so the replay is deterministic
    # whatever the host did; the export must have carried every record.
    for key in ("turns", "tool_calls", "compactions", "facts_recalled_late"):
        assert got["metrics"][key] == truth[key], (
            f"{key}: replay says {got['metrics'][key]}, the store says "
            f"{truth[key]}")


def test_the_state_root_passed_directly_is_recognised_by_its_stores(tmp_path):
    """A caller holding the state root itself needs no `.delfin` underneath.

    `state_root_for(home)` answers `home/.delfin` when that exists; a caller
    that already holds a copy of `.delfin` (its stores directly inside) is
    recognised by those sub-directories instead. This pins the precedence:
    with BOTH a nested `.delfin` and a store directory beside it, the
    nested one wins (a home that has both answers by the writer's layout).
    RED on main: no export module exists, so the import fails.
    """
    from delfin.agent.longhorizon import export

    # (1) A pure state root: stores directly inside, no `.delfin` nested.
    direct = tmp_path / "direct"
    (direct / "turn_metrics").mkdir(parents=True)
    assert export.state_root_for(direct) == direct

    # (2) With both, the writer's own layout (nested `.delfin`) wins, so a
    # negated `nested.is_dir()` check (which would fall through to the
    # direct-store branch) answers the wrong root here.
    both = tmp_path / "both"
    (both / ".delfin" / "compaction_log").mkdir(parents=True)
    (both / "tool_traces").mkdir()
    assert export.state_root_for(both) == both / ".delfin"

    # (3) Neither shape: the nested path is reported, naming where records
    # would have been written.
    nowhere = tmp_path / "nowhere"
    nowhere.mkdir()
    assert export.state_root_for(nowhere) == nowhere / ".delfin"

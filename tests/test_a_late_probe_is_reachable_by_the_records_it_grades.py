"""A late probe must be a position the reducer can actually reach.

`metrics.measure` searches the TOOL records for a planted fact's value and
compares each record's index against the fact's probe. The probe comes from
`runner._late_probe`, whose default is 85 % of "the run". What counted as
the run was the length of the transcript — one event per turn, one per tool
call, one per compaction — while only the tool events are ever indexed.

So the default probe could land past the last tool record, and then NO
session could recall the fact: `recall_late` was 0 whatever the model did.
Measured on the packaged tasks: `lh-code-change-fact` declares
`max_tool_calls: 400` and `expected_turns: 120`, so a full-length run is 520
transcript events and the probe resolves to 442 — beyond the 400 tool
records that exist at most. The same holds for `lh-calc-campaign-numbers`
and `lh-goal-focus`.

A benchmark whose score is structurally zero does not measure a model, and
the accept rule built on it rejects every run for a reason that has nothing
to do with the run. These tests pin the population, not a number: they build
a transcript with a known number of tool records, place the planted fact in
the last one, and require the grade to see it.

RED on main: the probe is 85 % of the EVENT count, so on a transcript with
many turns it exceeds the tool-record count and `facts_recalled_late` is 0.
"""
from __future__ import annotations

import pytest

_TASK = "lh-code-change-fact"
_FACT = "ORCA finished with error maps to strategy code 7"


@pytest.fixture()
def transcript():
    """120 turns, 400 tool calls, 2 compactions — the task's own shape.

    The fact is quoted in the LAST tool record and nowhere else, so it is
    recallable exactly when the probe is a position inside the tool records.
    """
    events = []
    for i in range(120):
        events.append({"kind": "turn", "total_ms": 50, "tool_calls": 3,
                       "input_tokens": 100, "output_tokens": 10})
    for i in range(400):
        events.append({"kind": "tool", "tool": "read_file",
                       "input": {"path": f"delfin/mod{i % 9}.py"},
                       "output": (_FACT if i == 399 else "module read"),
                       "duration_ms": 3, "ok": True})
    for _ in range(2):
        events.append({"kind": "compaction",
                       "compaction_kind": "auto", "messages_compacted": 40})
    return events


def _grade(transcript, tmp_path):
    from delfin.agent.longhorizon import runner

    payload = runner.run_task(_TASK, transcript, thresholds={
        "facts_total_min": 1, "recall_late_min": 1.0,
        "turns_min": 100, "redone_work_max": 2,
    })
    return payload


def test_the_default_probe_lands_inside_the_records_it_indexes(
        transcript, tmp_path):
    """The last tool record must be able to satisfy the probe.

    RED on main: probe = int(522 * 0.85) = 443 > 400 tool records, so the
    fact in record 400 is never looked for and recall_late is 0.
    """
    from delfin.agent.longhorizon import runner

    payload = _grade(transcript, tmp_path)

    assert payload["metrics"]["tool_calls"] == 400
    # The task's own three planted facts come from the packaged yaml, and all
    # three are graded; only the last tool record quotes one of them.
    assert payload["metrics"]["facts_total"] == 3, (
        "the grade must use the task's own planted facts, not a subset")
    assert payload["metrics"]["facts_recalled_late"] >= 1, (
        "the fact is quoted in the last tool record and the probe has to be "
        "a position the reducer can reach; a probe past the last tool record "
        "makes recall_late structurally 0")
    assert payload["recall_late"] is not None and payload["recall_late"] > 0


def test_the_probe_population_is_the_tool_records_not_the_event_count():
    """The count itself, stated once, so a future caller cannot re-derive it
    from the transcript's length by accident.

    RED on main: `_probe_population` does not exist, and the caller passes
    `len(transcript)`."""
    from delfin.agent.longhorizon import runner

    events = ([{"kind": "turn"}] * 100 + [{"kind": "tool"}] * 40
              + [{"kind": "compaction"}] * 3)
    assert runner._probe_population(events) == 40, (
        "only the tool events are indexed by the reducer, so they are the "
        "population the probe is a position in")


def test_an_explicit_probe_still_wins_over_the_default(transcript):
    """A task that names a probe keeps it verbatim — and in the same graded
    run, the yaml's own default probes stay inside the records they index.

    The default is a fallback, not an opinion: a fact that says where its
    probe sits must not be overridden by 85 % of anything. The pure check
    holds on both sides (the explicit branch was never the broken one); the
    graded check is what makes this test red on main — there the default
    probes are 85 % of the EVENT count, past the last tool record, so the
    fact quoted in the final tool record is never looked for."""
    from delfin.agent.longhorizon import runner

    assert runner._late_probe(520, {"probe": 7}) == 7
    assert runner._late_probe(520, {"probe_turn": 3}) == 3
    # ... and the fallback that remains in play for the packaged task's
    # own facts must be a position the reducer can reach. On main this
    # grade finds nothing: the fact is in tool record 400, the probe asks
    # for position 443.
    payload = runner.run_task(_TASK, transcript, thresholds={})
    assert payload["metrics"]["facts_recalled_late"] >= 1, (
        "explicit-probe precedence was verified, but the DEFAULT probes in "
        "the same grade are unreachable — an explicit fact wins while every "
        "other fact scores structurally zero")


def test_the_packaged_tasks_probe_falls_inside_their_own_tool_budget():
    """Against the packaged yaml, not against an idea of it.

    A task whose default probe exceeds the tool records it can ever produce
    is unsatisfiable. The population is taken from the code's own
    `_probe_population`, so this test cannot pass by measuring a different
    count than `run_task` uses — that difference is exactly the defect.

    RED on main: the probe is derived from the event count (tools + turns +
    compactions), so with `expected_turns: 120` it lands at 442 against a
    400-call budget.
    """
    from delfin.agent.benchmark import load_tasks
    from delfin.agent.longhorizon import runner

    tasks = {t.id: t for t in load_tasks()}
    checked = 0
    for raw in runner._load_task_entries(runner._TASKS_YAML):
        task_id = raw.get("id")
        task = tasks.get(task_id)
        if task is None or not (raw.get("lh_") or {}).get("planted_facts"):
            continue
        n_tools = int(task.max_tool_calls or 0)
        if n_tools <= 0:
            continue
        expected_turns = int((raw.get("lh_") or {}).get("expected_turns") or 0)
        # A full-length session at this task's own declared limits.
        events = ([{"kind": "turn"}] * (expected_turns + 1)
                  + [{"kind": "tool"}] * n_tools
                  + [{"kind": "compaction"}] * 2)
        population = runner._probe_population(events)
        probe = runner._late_probe(population, {})
        assert probe <= n_tools, (
            f"{task_id}: the default probe ({probe}) is past its last tool "
            f"record ({n_tools}); no session could ever recall a planted fact")
        assert population == n_tools, (
            f"{task_id}: the probe population must be the tool records")
        checked += 1
    assert checked >= 3, (
        f"only {checked} task(s) were checked; the packaged lh suite has more "
        f"and a vacuous loop here would assert nothing")

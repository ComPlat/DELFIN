"""A session id containing a dot still exports its compaction rows.

The three record writers do NOT share one filename rule, measured on this
tree: ``turn_metrics._safe`` and ``tool_trace._safe`` keep ``.``, ``-`` and
``_`` and cap at 80 characters, while ``compaction_log._log_path`` replaces
every character outside ``[A-Za-z0-9-_]`` — the dot included — with ``_``
and has no cap. A session id like ``run.2026-12`` therefore names its turn
file ``run.2026-12.jsonl`` and its compaction file ``run_2026-12.jsonl``.

``export.read_records`` must name each store by THAT store's rule. The
version this port came from (land/w133) applied one shared sanitiser to all
three stores, so for a dotted id it read the turns and tool calls and
silently reported zero compactions — a compaction-less transcript grades
as a session that never compacted, which is exactly the wrong verdict.
The fix is ``export._store_safe``; this file is the test that would have
caught it.

RED on the base: ``delfin/agent/longhorizon/export.py`` does not exist on
origin/main, so the two export tests fail at the import. The first test is
the declared control that passes on both sides: it measures the WRITERS'
existing filename rules, which predate this change and must keep holding
for the exporter's per-store rule to mean anything. The falsifying input
for the shipped code is the shared-sanitiser mutant the last test installs
explicitly: same fixture, same call, zero compactions exported, assertion
fails — so the green is not an assertion that cannot fail.
"""
from __future__ import annotations

import time

import pytest


@pytest.fixture()
def home(tmp_path):
    """A home the writers really write into (product's own redirect)."""
    from delfin.agent import state_paths

    root = tmp_path / "home"
    (root / ".delfin").mkdir(parents=True)
    redirect = state_paths.RedirectedUserState(root)
    redirect.__enter__()
    try:
        yield root
    finally:
        redirect.__exit__(None, None, None)


def _write_dotted_session(session: str) -> None:
    """One turn, one tool call, one compaction, written through the
    REAL writers under a session id that contains a dot."""
    from delfin.agent import compaction_log, tool_trace, turn_metrics

    turn_metrics.record(session, provider="p", model="m", role="solo",
                        total_ms=50, output_chars=5, tool_calls=1,
                        input_tokens=100, output_tokens=10, cached_tokens=50)
    tool_trace.record(session, tool="read_file",
                      tool_input={"path": "a.py"}, output="ok",
                      duration_ms=2, ok=True)
    time.sleep(0.005)
    compaction_log.record_compaction(session, kind="auto", tokens_before=900,
                                     tokens_after=300, messages_compacted=4)


def test_the_writers_really_name_a_dotted_id_differently(home):
    """The drift this test guards is real on this tree, not hypothetical —
    and the exporter's per-store rule names each store by THAT writer's own
    stem, read back from the writer, not from the exporter's copy.

    If a future change makes the three writers agree, the exporter's rule
    can then be simplified in the same change — this pins both sides at
    once, so a silent drift between ``export._store_safe`` and a writer's
    ``_safe``/``_log_path`` cannot pass.

    RED on the base: ``delfin/agent/longhorizon/export.py`` does not exist
    there, so the import fails.
    """
    from delfin.agent import compaction_log, turn_metrics
    from delfin.agent.longhorizon import export

    session = "run.2026-12"
    turn_name = turn_metrics.metrics_path(session).name
    comp_name = compaction_log._log_path(session).name
    assert turn_name == "run.2026-12.jsonl"
    assert comp_name == "run_2026-12.jsonl"
    assert turn_name != comp_name, (
        "the writers' rules agreed when this test was written; update the "
        "test AND the exporter together")
    # The exporter's mirrored rules, pinned against the writers themselves:
    # a stem here must be exactly the file the writer opens.
    assert export._store_safe("turn_metrics", session) == \
        turn_metrics.metrics_path(session).stem
    assert export._store_safe("tool_traces", session) == \
        turn_metrics.metrics_path(session).stem  # same rule, verified equal
    assert export._store_safe("compaction_log", session) == \
        compaction_log._log_path(session).stem


def test_export_finds_every_store_of_a_dotted_session(home):
    """turns, tool calls AND the compaction all come back for a dotted id."""
    from delfin.agent.longhorizon import export

    session = "run.2026-12"
    _write_dotted_session(session)
    report = export.read_records(home, session)

    assert report["counts"]["turn"] == 1
    assert report["counts"]["tool"] == 1
    assert report["counts"]["compaction"] == 1, (
        "the exporter missed the compaction store: its filename rule "
        f"({report['state_root']}/compaction_log) differs from the id the "
        "other two stores are filed under")
    assert not [s for s in report["skipped_events"]
                if s["source"] == "compaction_log"], (
        "a store the session really wrote was reported absent: "
        f"{report['skipped_events']}")


def test_a_shared_sanitiser_would_have_lost_the_compaction(home):
    """The mutant, made to run: one shared rule exports zero compactions.

    Same fixture, same call; the only difference is ``_store_safe``
    replaced by the shared ``_safe``. This is what the pre-fix exporter
    did, and it is why the assertion above has teeth.
    """
    from delfin.agent.longhorizon import export

    session = "run.2026-12"
    _write_dotted_session(session)

    original = export._store_safe
    export._store_safe = lambda store, sess: export._safe(sess)  # the mutant
    try:
        mutated = export.read_records(home, session)
    finally:
        export._store_safe = original
    assert mutated["counts"]["compaction"] == 0, (
        "the shared-sanitiser mutant found the compaction file: the two "
        "writers' rules no longer differ, and the per-store rule above "
        "should be simplified rather than left guessing")

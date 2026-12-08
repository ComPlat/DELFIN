"""Every summary counter has a producer behind it, or does not exist.

Item 6 of the review of draft PR #1111: ``n_script_fallbacks`` was added to
``summarise_run`` with no producer — ``script_fallback_calls`` is written
nowhere in the tree, ``BenchmarkResult`` declares no such field, and the
definition counted any ``write_file`` as a fallback. A counter that can only
ever report ``None`` says nothing about a run and reads, in a report, as if
it did.

The rule this test holds the summary to: a key named ``n_<thing>`` must have
a field on ``BenchmarkResult`` that the runner can write. The check derives
both sides (``summarise_run``'s own keys, ``BenchmarkResult``'s own fields),
so a counter added later without a producer fails here without anyone
updating a list.
"""

from __future__ import annotations

import dataclasses

from delfin.agent.benchmark import BenchmarkResult, summarise_run


def _summary_counters() -> set[str]:
    """The ``n_<thing>`` keys ``summarise_run`` reports."""
    return {k for k in summarise_run([]) if k.startswith("n_")}


def _declared_fields() -> set[str]:
    return {f.name for f in dataclasses.fields(BenchmarkResult)}


def _names_a_field(counter: str, fields: set[str]) -> bool:
    """Does ``counter`` name a field a producer could write?

    The counter and the field are written by different hands, so the
    names differ in inflection and in what they append: ``n_silent_ends``
    reads ``silent_end``, ``n_stop_reasons_known`` reads ``stop_reason``.
    The counter's stem is matched WHOLE — as the field itself, or the
    field with the counter's trailing plural folded — never as a loose
    prefix: a stem like ``n_s`` once matched ``silent_end`` and any other
    field that happens to begin with the same letter, because
    ``startswith`` on a one-letter stem says nothing about the name.
    """
    stem = counter.removeprefix("n_")
    singular = stem[:-1] if stem.endswith("s") else stem
    # Whole-name match, plus the compound head: a counter names its field
    # as the HEAD of a compound ("n_stop_reasons_known" -> "stop_reason",
    # the noun the qualifier hangs on), never as a loose prefix — a stem
    # like "n_s" once matched "silent_end" and any other field beginning
    # with the same letter, because a prefix of one letter says nothing.
    for f in fields:
        if f in (stem, singular):
            return True
        if stem.endswith(f) or singular.endswith(f):
            return True
        # compound head: "stop_reasons_known" -> head "stop_reasons",
        # plural/singular folded back onto the field.
        head = stem.rsplit("_", 1)[0] if "_" in stem else stem
        head_sing = head[:-1] if head.endswith("s") else head
        if f in (head, head_sing):
            return True
    return False


def test_every_summary_counter_has_a_field_a_producer_can_write():
    """A counter with no result field behind it can never report a number.

    The input that fails this: a key added to ``summarise_run`` whose name
    has no counterpart on ``BenchmarkResult`` — exactly ``n_script_fallbacks``
    was. The input that passes: ``n_silent_ends``, whose field
    ``silent_end`` the runner sets.
    """
    counters = _summary_counters()
    fields = _declared_fields()
    orphaned = sorted(
        c for c in counters
        # n_tasks/n_pass/n_fail count the scored rows themselves and need no
        # field; every other counter counts a property of a row.
        if c not in {"n_tasks", "n_pass", "n_fail"}
        and not _names_a_field(c, fields))
    assert not orphaned, (
        "summarise_run reports counter(s) with no producer: "
        f"{orphaned}. Either give the counter a BenchmarkResult field the "
        "runner writes, or drop it — a counter that is always None/0 reads "
        "as a measurement of nothing.")


def test_the_script_fallback_counter_is_gone():
    """The specific removal, named: this counter had no producer.

    Refuted by: ``n_script_fallbacks`` appearing in the summary again
    without a field for it (which the test above would also catch), or
    ``script_fallback_calls`` appearing on ``BenchmarkResult`` without a
    producer writing it.
    """
    assert "n_script_fallbacks" not in summarise_run([]), (
        "the counter is back and still has no producer: nothing in the "
        "tree writes script_fallback_calls, and its definition counted any "
        "write_file as a fallback")
    assert "script_fallback_calls" not in _declared_fields(), (
        "a field appeared for the fallback counter — if a producer now "
        "writes it, keep both and delete this test with the reason")

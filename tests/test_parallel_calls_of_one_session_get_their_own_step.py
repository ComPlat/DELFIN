"""Parallel tool calls of one session are each given their own step.

``step_journal.auto_start`` reads the journal tail, derives (turn, step) and
appends the start, in three unsynchronised steps; the append lock covered
only the append. Parallel tool calls run on a thread pool and journal into
the session's one file, so two calls that read the tail before either
appended were both handed the same (turn, step) (measured on origin/main
892d55cc1: [(1, 1), (1, 1)]). ``open_steps`` pairs a finish with its start on
that key alone, so the finish of one call closed the start of the other: a
side-effecting call that died mid-way read as finished and the resume note
said nothing about it.

The race is made deterministic by holding each reader after its read until
the other has read too (or a short timeout passes, which is what a
serialised start does).
"""
from __future__ import annotations

import threading

import pytest

from delfin.agent import session_store
from delfin.agent import step_journal as sj


@pytest.fixture
def journal(tmp_path, monkeypatch):
    monkeypatch.setattr(session_store, "_SESSIONS_DIR", str(tmp_path))
    return tmp_path


def _race(monkeypatch, calls):
    """Run ``calls`` (callables) on threads whose tail reads overlap."""
    original = sj.read_steps
    arrived = threading.Semaphore(0)
    go = threading.Event()
    readers = len(calls)

    def overlapping_read(*a, **k):
        out = original(*a, **k)
        arrived.release()
        go.wait(0.5)
        return out

    monkeypatch.setattr(sj, "read_steps", overlapping_read)
    results = [None] * readers

    def run(i):
        results[i] = calls[i]()

    threads = [threading.Thread(target=run, args=(i,)) for i in range(readers)]
    for t in threads:
        t.start()
    for _ in range(readers):
        arrived.acquire(timeout=2.0)
    go.set()
    for t in threads:
        t.join(timeout=10)
    monkeypatch.setattr(sj, "read_steps", original)
    return results


def test_two_parallel_starts_get_two_steps(journal, monkeypatch):
    recs = _race(monkeypatch, [
        lambda: sj.auto_start("s", tool="write_file", turn_key="k"),
        lambda: sj.auto_start("s", tool="bash", turn_key="k"),
    ])
    keys = sorted((r["turn"], r["step"]) for r in recs)
    assert keys == [(1, 1), (1, 2)], keys


def test_one_finish_does_not_close_the_other_call(journal, monkeypatch):
    """The consequence: B finishes, A died mid-call -> A stays open."""
    a, b = _race(monkeypatch, [
        lambda: sj.auto_start("s", tool="write_file", turn_key="k"),
        lambda: sj.auto_start("s", tool="bash", turn_key="k"),
    ])
    sj.auto_finish("s", b, ok=True, result="done")
    open_out, _ = sj.open_steps("s")
    assert [(e["turn"], e["step"]) for e in open_out] == [(a["turn"], a["step"])]


def test_sequential_starts_number_as_before(journal):
    """Control: one call after the other numbers 1, 2 in the same turn."""
    first = sj.auto_start("s", tool="bash", turn_key="k")
    sj.auto_finish("s", first, ok=True)
    second = sj.auto_start("s", tool="bash", turn_key="k")
    assert (first["turn"], first["step"]) == (1, 1)
    assert (second["turn"], second["step"]) == (1, 2)

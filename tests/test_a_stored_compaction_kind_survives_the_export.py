"""A stored compaction's kind survives the export, not just its counts.

The exporter's compaction mapping has two halves: the event's dispatch
``kind`` is always ``"compaction"``, and the record's own compaction kind
(``auto``, ``manual``, ``summary_unavailable``) travels as the transcript's
``compaction_kind`` so it cannot collide with the dispatch key
(``replay._emit`` puts it back as the writer's required ``kind``). Counting
tests alone cannot tell the two halves apart -- a transcript whose
compaction_kind silently became ``"auto"`` for every record still counts
one compaction. A long-horizon run's ``summary_unavailable`` rows (the
failure IS the observable fact, per compaction_log's docstring) would
report as clean auto-compactions.

The shipped tests all record ``kind="auto"``: for them, propagating the
stored kind and hard-coding "auto" are indistinguishable -- which is
exactly the shape of the mutation this file exists to kill.

RED on the base: ``delfin/agent/longhorizon/export.py`` does not exist on
origin/main, so the import fails.
"""
from __future__ import annotations

import pytest


@pytest.fixture()
def home(tmp_path):
    from delfin.agent import state_paths

    root = tmp_path / "home"
    (root / ".delfin").mkdir(parents=True)
    redirect = state_paths.RedirectedUserState(root)
    redirect.__enter__()
    try:
        yield root
    finally:
        redirect.__exit__(None, None, None)


def test_each_stored_compaction_kind_arrives_under_its_own_name(home):
    """Three kinds written; the transcript distinguishes all three.

    ``auto`` alone is what every other suite records; the assertion below
    fails for a hard-coded ``"auto"`` (the manual and unavailable rows come
    back labelled auto) and passes only when the stored kind propagates.
    """
    from delfin.agent import compaction_log
    from delfin.agent.longhorizon import export

    session = "kinds-run"
    for kind in ("auto", "manual", "summary_unavailable"):
        compaction_log.record_compaction(
            session, kind=kind, tokens_before=900, tokens_after=300,
            messages_compacted=4, note=f"the {kind} one")

    report = export.read_records(home, session)
    compactions = [e for e in report["events"] if e["kind"] == "compaction"]
    assert [c.get("compaction_kind") for c in compactions] == [
        "auto", "manual", "summary_unavailable"], (
        "the transcript lost a stored compaction's own kind: "
        f"{compactions}")
    # The dispatch key stays the event kind, never the compaction kind --
    # the collision this split exists to prevent.
    assert all(c["kind"] == "compaction" for c in compactions)


def test_the_replay_writes_the_kind_back_through_the_real_writer(home):
    """The transcript's compaction_kind lands as record_compaction's kind.

    Round trip through ``replay.replay`` into a redirected store: reading
    the re-written rows back is the product's own answer to whether the
    mapping is right -- not the exporter asserting about itself.
    """
    from delfin.agent import compaction_log
    from delfin.agent.longhorizon import export, replay

    session = "kinds-roundtrip"
    compaction_log.record_compaction(session, kind="manual",
                                     tokens_before=900, tokens_after=300,
                                     messages_compacted=4)
    events = export.transcript_from_records(home, session)
    assert [e.get("compaction_kind") for e in events] == ["manual"]

    other = "kinds-replayed"
    replay.replay(events, session=other)
    rows = compaction_log.read_compactions(other)
    assert [r["kind"] for r in rows] == ["manual"], (
        f"the replay re-stamped the stored kind: {rows}")

"""One stored entry missing its time does not stop every schedule on the host.

Input: the user's schedule store (``schedules._DIR``) holding one healthy
confirmed due entry plus one confirmed entry whose ``when`` (or ``tz``) key
is absent -- a hand-edited file, or a build that wrote a different shape.
Output: ``take_due`` still returns the healthy entry (and marks it running),
and pauses the broken entry with a recorded reason rather than raising.

What was wrong: ``_spec`` read ``entry["when"]`` with a bare index inside
``take_due``'s per-entry loop, whose only handler is ``except
ScheduleError``. A ``KeyError`` escaped the whole scan: the schedule runner
caught it and took ``due = []``, so NO schedule on the host fired on any
poll while that one entry stayed in the store. The same held for a missing
``tz`` at ``next_fire(spec, now, entry["tz"])``.
"""

from __future__ import annotations

import json

import pytest

from delfin.agent import schedules

T0 = 1_800_000_000.0          # a fixed instant; never this machine's clock


@pytest.fixture
def store(tmp_path, monkeypatch):
    monkeypatch.setattr(schedules, "_DIR", tmp_path / "sched_store")
    monkeypatch.setattr(schedules, "_hostname", lambda: "here")
    ws = tmp_path / "ws"
    ws.mkdir()
    return ws


def _add_due(ws, text):
    return schedules.add(text, workspace=str(ws), created_by="test",
                         confirm=True, now=T0, tz="UTC")


def _break_key(entry_id, key):
    """Remove ``key`` from the stored entry and re-confirm what is left.

    Removing a field changes the fingerprint, so the entry would read as
    unconfirmed and never reach ``_spec``; ``confirm`` re-seals the entry
    exactly as a build that never wrote the key would have stored it.
    """
    path = schedules._file()
    data = json.loads(path.read_text())
    data["entries"][str(entry_id)].pop(key)
    path.write_text(json.dumps(data))
    schedules.confirm(entry_id, now=T0)


@pytest.mark.parametrize("key", ["when", "tz"])
def test_a_broken_entry_does_not_stop_the_healthy_one(store, key):
    healthy = _add_due(store, "alle 1h healthy")
    broken = _add_due(store, "alle 1h broken")
    _break_key(broken["id"], key)

    due = schedules.take_due("here", now=T0 + 7200)

    assert [d["id"] for d in due] == [healthy["id"]]
    assert schedules.get(healthy["id"])["running"] == "starting"


@pytest.mark.parametrize("key", ["when", "tz"])
def test_the_broken_entry_is_paused_with_a_recorded_reason(store, key):
    _add_due(store, "alle 1h healthy")
    broken = _add_due(store, "alle 1h broken")
    _break_key(broken["id"], key)

    schedules.take_due("here", now=T0 + 7200)

    assert schedules.get(broken["id"])["paused"] is True
    rows = [r for r in schedules.runs() if r["id"] == broken["id"]]
    assert rows and rows[-1]["status"] == "failed"
    assert key in rows[-1]["text"] or "no time" in rows[-1]["text"]
    # The exact branch the pause names: for a missing ``when`` it is
    # _spec's own guard ("missing or empty"), not parse_when's generic
    # "no schedule found at the start" -- dropping the guard's raise
    # falls through to parse_when(None), whose wording this refuses.
    # For ``tz`` the loop records its own wording ("its 'tz' is missing").
    if key == "when":
        assert "missing or empty" in rows[-1]["text"]
    else:
        assert "its 'tz' is missing" in rows[-1]["text"]


def test_an_unknown_time_zone_name_also_pauses_only_that_entry(store):
    """A tz that names no real zone is the same class of bad entry as a
    missing one: spent_today resolves it AFTER the try block, so one bad
    name used to raise out of take_due for every schedule on the host."""
    healthy = _add_due(store, "alle 1h healthy")
    broken = _add_due(store, "alle 1h broken")
    path = schedules._file()
    data = json.loads(path.read_text())
    data["entries"][str(broken["id"])]["tz"] = "Nowhere/Olympus"
    path.write_text(json.dumps(data))
    schedules.confirm(broken["id"], now=T0)

    due = schedules.take_due("here", now=T0 + 7200)

    assert [d["id"] for d in due] == [healthy["id"]]
    assert schedules.get(broken["id"])["paused"] is True


def test_the_schedule_view_still_renders_an_entry_without_a_tz(store):
    """``schedules.describe_next`` (the /schedule next-run text) used a
    bare tz index and raised KeyError on an entry that lost it."""
    broken = _add_due(store, "alle 1h broken")
    _break_key(broken["id"], "tz")
    entry = schedules.get(broken["id"])

    assert schedules.spent_today(entry) == 0.0
    assert schedules.describe_next(entry) != ""


def test_a_healthy_store_still_runs_as_before(store):
    """Control: with both keys present the ordinary answer is unchanged."""
    entry = _add_due(store, "alle 1h healthy")
    assert schedules.take_due("here", now=T0 + 3599) == []
    due = schedules.take_due("here", now=T0 + 3600)
    assert [d["id"] for d in due] == [entry["id"]]
    assert schedules.take_due("here", now=T0 + 99999) == []

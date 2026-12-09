"""The stop's evidence is measured by WHEN it was read, so the window must end after it.

The rule these cases belong to lives in ``capacity``: nothing is judged while
``EMERGENCY_STOPPED`` exists. That part was already tested in
``test_a_stop_is_not_a_capacity_measurement.py``, and its cases pass on the
package's base -- which is exactly why the defect this file is about could hide
behind them.

The defect: the first window after the stop started at the STOP'S START, so
everything a member wrote during the stop was measured once the flag was
lifted. Two shapes cannot be excluded by a window start at all, and each has a
case here:

* a friction row is stamped with the clock of the pass that READS it
  (``friction.sweep(now=...)``), so bytes written after the last held pass carry
  the settling pass's own clock;
* a TURN record carries the MEMBER's ``ts``, inside the stop, whatever any
  sweep did.

So the first pass after a clear settles instead of judging: it sweeps at its own
clock, records that clock in the stop's mark and answers ``held``. The window
the next pass opens starts there at the earliest, and a row stamped exactly at
the boundary is excluded
(``since < t``), so the stop's evidence is behind the cursor and behind the
boundary at once.

Each case writes its evidence where a member writes it -- after the first held
pass, or between two held passes -- rather than before the only held pass, which
that pass would have swept and which would make the case pass on an
implementation that is wrong.

This file is ADDED by the change, so the base does not hold it: it is red there
because it is not there, and red again -- for the reason named above -- when
copied onto the package's base. There are seven cases here; the land duty runs
each of them on both trees and says which came back red. Each case states which
of the two it is measured to be.

Nothing here reads this machine: the waves root, the capacity state and the
turn-metrics directory are all under ``tmp_path``, the host is faked at the
seams the guard reads, and no member process is started.
"""
from __future__ import annotations

import pytest
from test_a_stop_is_not_a_capacity_measurement import (  # noqa: E402,F401
    _flag,
    _seed_cap,
)
from test_a_stop_is_not_a_capacity_measurement import (  # noqa: E402,F401
    swarm as _small_swarm,
)
from test_swarm_capacity_holds_where_it_is_read import (  # noqa: E402,F401
    M_A,
)
from test_swarm_capacity_holds_where_it_is_read import (
    swarm as _rich_swarm_fixture,
)
from test_the_cap_counts_the_stalls_a_member_retried_through import (  # noqa: E402,F401
    ON,
    _models,
    _zero_byte,
)

from delfin.agent.swarm import capacity

#: The full fixture (members, turn records, member logs, a test clock), by the
#: name it is bound to over there; a fixture is registered under the name it is
#: BOUND to in the module that defines it, so this alias is load-bearing rather
#: than unused.
_RICH = _rich_swarm_fixture


@pytest.fixture()
def rich_swarm(request):
    """The full fixture, delegated -- the same seam its own file uses."""
    return request.getfixturevalue("_rich_swarm_fixture")


@pytest.fixture()
def swarm(request):
    """The small fixture (waves root, clock, the decision switched ON)."""
    return request.getfixturevalue("_small_swarm")


def test_bytes_written_after_the_only_held_pass_are_not_judged(rich_swarm):
    """Probe (a): the evidence arrives AFTER the stop's only held pass.

    A guard tick reads a member's log, the member writes another cut request,
    and the pass that follows is the FIRST after the clear -- so nothing swept
    those bytes at a clock inside the stop. ``friction.sweep`` stamps them with
    the settling pass's own clock, and an implementation whose window starts at
    the stop's start measures them: cap 16 -> 4 on an outage.

    RED on such an implementation; GREEN when the pass sweeps at its own clock,
    records it as the window start and judges nothing, because the next window
    opens there.
    """
    swarm = rich_swarm
    swarm["settings"](capacity=dict(ON), model_caps={})
    tids = swarm["members"](specs=[(f"h{i}", M_A) for i in range(8)])
    capacity._save({"at": swarm["clock"]["now"] - 61,
                    "models": {M_A: {"cap": 16, "clean": 0}}})
    for tid in tids:
        swarm["turn"](member_=tid, model=M_A, tool_calls=3, ttft_ms=800,
                      total_ms=1500)
    _flag(swarm)
    assert capacity.decide()["decision"] == "held"      # the ONLY held pass

    # ...and the cuts come after it, one hour into the stop.
    swarm["advance"](3600)
    for tid in tids[:3]:
        _zero_byte(swarm, tid)
    (swarm["root"] / "EMERGENCY_STOPPED").unlink()

    settled = capacity.decide()
    assert settled["decision"] == "held", settled
    swarm["advance"](61)
    got = capacity.decide()
    assert got["decision"] == "decide", got
    row = _models(got)[M_A]
    assert row["stalls"] == 0, row
    assert row["cap"] == 16, row


def test_turn_records_written_during_a_stop_are_not_judged(rich_swarm):
    """Probe (c): TURN records, not friction rows -- a different clock.

    A friction row is stamped by the pass that reads it, so sweeping during
    the stop moves it out of the way. A turn record carries the MEMBER's own
    ``ts`` (``turn_metrics.record``), which is inside the stop and stays there:
    ``autoscale.member_records(since, until)`` reads any window covering the
    stop, whatever a sweep did. So the boundary is what excludes these, not the
    cursor -- the settling pass has to move the start to its own clock.

    The turns below carry no first token and a wall time past ``slow_s``, which
    is ``autoscale.kind_of``'s stall. Three of them over 8 live meet
    ``max(2, 8 // 3)``: cap 16 -> 4 if the window reaches back into the stop.
    """
    swarm = rich_swarm
    swarm["settings"](capacity=dict(ON), model_caps={})
    tids = swarm["members"](specs=[(f"h{i}", M_A) for i in range(8)])
    capacity._save({"at": swarm["clock"]["now"] - 61,
                    "models": {M_A: {"cap": 16, "clean": 0}}})
    for tid in tids:
        swarm["turn"](member_=tid, model=M_A, tool_calls=3, ttft_ms=800,
                      total_ms=1500)
    _flag(swarm)
    assert capacity.decide()["decision"] == "held"

    # Stalled turns, stamped with the clock they were written at -- inside the
    # stop, after the held pass.
    swarm["advance"](3600)
    for tid in tids[:3]:
        swarm["turn"](member_=tid, model=M_A, tool_calls=0, ttft_ms=None,
                      total_ms=900_000)
    (swarm["root"] / "EMERGENCY_STOPPED").unlink()

    settled = capacity.decide()
    assert settled["decision"] == "held", settled
    swarm["advance"](61)
    got = capacity.decide()
    assert got["decision"] == "decide", got
    row = _models(got)[M_A]
    assert row["stalls"] == 0, row
    assert row["cap"] == 16, row


def _told(monkeypatch) -> list:
    """The attention items the decision raised, captured at the guard's seam."""
    from delfin.agent.swarm import guard
    got: list = []
    monkeypatch.setattr(guard, "_attention",
                        lambda kind, title, detail: got.append((kind, title, detail)))
    return got


def test_a_settlement_whose_sweep_fails_still_ends(swarm, monkeypatch):
    """A sweep that ALWAYS raises does not freeze the cap: the settle is one
    pass, the next one judges, and a person is told.

    The settle used to hold and keep the mark whenever its sweep raised, so
    with a ledger on a full disk every later pass settled again and none ever
    judged -- the cap frozen, nobody told (review of #1101, 2026-12-08). The
    ordinary decision ignores a failed sweep; the settle now does the same,
    and says so as an attention item, because the stop's unread bytes may then
    be read into the next window.

    RED ON THE PACKAGE'S BASE: the second pass is ``held`` again, and no
    attention item is raised. GREEN: ``decide``, and one item names the sweep.
    """
    from delfin.agent.swarm import friction
    told = _told(monkeypatch)
    _seed_cap(swarm, "m-a", 40)
    _flag(swarm)
    assert capacity.decide()["decision"] == "held"
    (swarm["root"] / "EMERGENCY_STOPPED").unlink()

    def _boom(*a, **k):
        raise OSError("the ledger is on a full disk")

    monkeypatch.setattr(friction, "sweep", _boom)
    got = capacity.decide()
    assert got["decision"] == "held", got
    assert "sweep failed" in got["why"], got

    swarm["clock"]["now"] += 61
    again = capacity.decide()
    assert again["decision"] == "decide", again
    assert any("sweep failed" in detail for _k, _t, detail in told), told


def test_a_torn_state_does_not_freeze_the_cap_after_a_stop(rich_swarm):
    """A torn state with no audit row to rebuild from has no caps and cannot
    take a clock -- and the settle no longer needs it to: the window start is
    kept in the stop's own mark. So the pass after the settle judges, exactly
    as an ordinary pass on a torn state does.

    RED ON THE PACKAGE'S BASE: the settle refused while the caps were unknown
    and kept the mark, so every later pass settled again -- five passes, all
    ``held``. GREEN: held once, then decided.
    """
    swarm = rich_swarm
    swarm["settings"](capacity=dict(ON), model_caps={})
    swarm["members"](specs=[(f"h{i}", M_A) for i in range(6)])
    capacity._state_file().write_text("{torn")
    _flag(swarm)
    assert capacity.decide()["decision"] == "held"
    (swarm["root"] / "EMERGENCY_STOPPED").unlink()

    assert capacity.decide()["decision"] == "held"      # the settle
    answers = []
    for _ in range(3):
        swarm["advance"](61)
        answers.append(capacity.decide()["decision"])
    assert answers[0] == "decide", answers


def test_a_settlement_that_cannot_record_its_start_is_said_and_ends(swarm, monkeypatch):
    """The mark carries the window start; when it cannot be written the settle
    still ends after its one pass -- the mark is removed so the next pass
    judges instead of settling again -- and a person is told, because that
    window may then reach into the stop.

    RED ON THE PACKAGE'S BASE: no attention item (the base kept the start in
    the state, and a failure there held every later pass silently).
    """
    told = _told(monkeypatch)
    _seed_cap(swarm, "m-a", 40)
    _flag(swarm)
    assert capacity.decide()["decision"] == "held"
    (swarm["root"] / "EMERGENCY_STOPPED").unlink()

    def _readonly(*a, **k):
        raise OSError("read-only file system")

    monkeypatch.setattr(capacity, "write_text_atomic", _readonly)
    got = capacity.decide()
    assert got["decision"] == "held", got
    assert any("could not be recorded" in detail for _k, _t, detail in told), told

    swarm["clock"]["now"] += 61
    again = capacity.decide()
    assert again["decision"] == "decide", again


def test_a_mark_that_cannot_be_read_holds_the_decision(swarm, monkeypatch):
    """FAIL CLOSED: a stop mark nobody can READ is not an absent mark.

    Only "no such file" means no stop; any other failure to read the mark
    settles -- and says so, since a mark that stays unreadable settles every
    pass. It cannot be reached through a real filesystem without root (a
    mode-``000`` file is still readable through the owner's write-and-rename),
    so the failure is raised at the seam: a path whose ``read_text`` reports
    what the filesystem says when it will not answer.
    """
    told = _told(monkeypatch)
    _seed_cap(swarm, "m-a", 40)
    _flag(swarm)
    assert capacity.decide()["decision"] == "held"
    (swarm["root"] / "EMERGENCY_STOPPED").unlink()
    mark = swarm["root"] / ".capacity.stopped"
    assert mark.exists(), "the held pass records the stop it saw"

    real = type(mark)

    class _Unreadable(real):          # a mark that cannot be read
        def read_text(self, *a, **k):
            raise PermissionError("the mark cannot be read")

    with pytest.MonkeyPatch.context() as mp:
        mp.setattr(capacity, "_stop_mark", lambda: _Unreadable(str(mark)))
        got = capacity.decide()

    # Held, by the settle's own reason: a decision that read this as "no stop"
    # would open a window over the interval the stop covered.
    assert got["decision"] == "held", got
    assert "stop is over" in got["why"], got
    assert any("could not be read" in detail for _k, _t, detail in told), told


def test_a_stop_cleared_before_any_tick_is_still_settled(rich_swarm, monkeypatch):
    """The brake itself records the stop: a stop set and cleared between two
    ticks is settled like any other.

    Only a held pass wrote the mark, so a stop that no tick saw -- the flag
    written by ``emergency_stop``, members stalling under it, the flag cleared
    by ``clear_stop`` before the next tick -- left nothing to settle, and the
    next tick judged the stop's stalled turns.

    RED ON THE PACKAGE'S BASE: the first tick after the clear decides and the
    cap falls 16 -> 2. GREEN: that tick settles, the one after decides on the
    window after the stop, and the cap holds.
    """
    from delfin.agent.swarm import guard, wave
    swarm = rich_swarm
    swarm["settings"](capacity=dict(ON), model_caps={})
    tids = swarm["members"](specs=[(f"h{i}", M_A) for i in range(6)])
    capacity._save({"at": swarm["clock"]["now"] - 61,
                    "models": {M_A: {"cap": 16, "clean": 0}}})
    monkeypatch.setattr(guard, "_attention", lambda *a: None)
    # The brake's side effects on processes and units are not what is measured.
    with pytest.MonkeyPatch.context() as mp:
        mp.setattr(wave, "stop", lambda run, **k: {"stopped": []})
        mp.setattr(guard, "_systemctl", lambda *a: None)
        guard.emergency_stop("a person's decision")
    for tid in tids[:2]:
        swarm["turn"](member_=tid, model=M_A, tool_calls=0, ttft_ms=None,
                      total_ms=600_000)
    guard.clear_stop()

    first = guard.tick()["capacity"]
    assert first["decision"] == "held", first
    swarm["advance"](61)
    got = guard.tick()["capacity"]
    assert got["decision"] == "decide", got
    row = _models(got)[M_A]
    assert row["stalls"] == 0, row
    assert row["cap"] == 16, row

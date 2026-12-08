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
clock, writes ``at = now`` and answers ``held``. The window the next pass opens
starts there, and a row stamped exactly at the boundary is excluded
(``since < t``), so the stop's evidence is behind the cursor and behind the
boundary at once.

Each case writes its evidence where a member writes it -- after the first held
pass, or between two held passes -- rather than before the only held pass, which
that pass would have swept and which would make the case pass on an
implementation that is wrong.

This file is ADDED by the change, so the base does not hold it: it is red there
because it is not there, and red again -- for the reason named above -- when
copied onto the package's base. There are four cases here; the land duty runs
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
    writes ``at=now`` and judges nothing, because the next window opens there.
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


def test_a_settlement_that_cannot_sweep_opens_no_window(swarm):
    """FAIL CLOSED: a settling pass that cannot read the stop's bytes holds.

    The sweep is what puts the stop's evidence behind the cursor, so a pass
    that opened the window anyway would judge exactly what it never read. It
    answers ``held``, says why, keeps the mark, and the next pass tries again.

    A scoped ``pytest.MonkeyPatch`` rather than the fixture's: ``undo()`` on the
    fixture's object would also drop the clock and the settings this test needs
    to reach the decision at all.
    """
    from delfin.agent.swarm import friction
    _seed_cap(swarm, "m-a", 40)
    _flag(swarm)
    assert capacity.decide()["decision"] == "held"
    (swarm["root"] / "EMERGENCY_STOPPED").unlink()

    def _boom(*a, **k):
        raise OSError("the ledger is on a full disk")

    with pytest.MonkeyPatch.context() as mp:
        mp.setattr(friction, "sweep", _boom)
        got = capacity.decide()
    assert got["decision"] == "held", got
    assert "no window is opened" in got["why"], got

    # The mark survives, so the pass after the sweep works again settles it.
    settled = capacity.decide()
    assert settled["decision"] == "held", settled
    assert "stop is over" in settled["why"], settled


def test_a_mark_that_cannot_be_looked_for_holds_the_decision(swarm):
    """FAIL CLOSED: a stop mark nobody can ``stat`` is not an absent mark.

    The detection asks by ``stat`` rather than ``exists`` because
    ``Path.exists`` answers False for a permission error -- and a stop nobody
    could see must hold the decision, not release it into a window that would
    then measure the interval the stop covered. This is the arm that decides
    that, and it cannot be reached through a real filesystem without root: a
    mode-``000`` file is still stat-able by its owner, so the unreadable case is
    raised at the seam instead.

    A plain ``Path`` cannot raise here -- ``stat`` walks to the real one -- so
    the mark is answered by a path whose ``stat`` reports what the filesystem
    says when it will not answer at all.
    """
    _seed_cap(swarm, "m-a", 40)
    _flag(swarm)
    assert capacity.decide()["decision"] == "held"
    (swarm["root"] / "EMERGENCY_STOPPED").unlink()
    mark = swarm["root"] / ".capacity.stopped"
    assert mark.exists(), "the held pass records the stop it saw"

    real = type(mark)

    class _Unanswerable(real):        # a path that cannot be looked for
        def stat(self, *, follow_symlinks=True):
            raise PermissionError("the mark cannot be looked for")

    with pytest.MonkeyPatch.context() as mp:
        mp.setattr(capacity, "_stop_mark", lambda: _Unanswerable(str(mark)))
        got = capacity.decide()

    # Held, and by the settle's own reason rather than by a missing mark: a
    # decision that read this as "no stop" would open a window over the interval
    # the stop covered.
    assert got["decision"] == "held", got
    assert "stop is over" in got["why"], got



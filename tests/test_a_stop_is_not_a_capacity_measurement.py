"""A stop is not a measurement: nothing is judged while EMERGENCY_STOPPED exists.

The operator's script this module retires refused on one condition above all
others -- it never judged a cap while the stop flag existed -- and #1059 did not
carry that rule into the module. The guard happens to shield the decision today
by returning before it (``guard._tick``'s flag branch), but that is tick ORDER:
``decide`` is a public function, the module's docstring promises it is safe to
call on its own, and a brake that lands MID-tick (``wave_emergency_stop`` from
the MCP server, ``honeytoken``, a person) reaches the decision with the flag
already on disk. A stop ends the members, so an interval measured across one
reads as stalls and give-ups that no deployment caused, and that is a cap
lowered on an outage.

Second change: ``delfin-agent swarm wave capacity`` now carries ``stalls``
beside the other numbers the decision judged. It is the FIRST of the three bad
conditions, so a report that left it out showed a cap lowered "on 3 stalls"
beside a blank stalls column.

Red on the base, for the reason each case names: the base has no stop rule (the
flag is ignored and the decision is taken) and no ``stalls`` key in a report
row. The control case (no flag) passes on both trees and pins that an ordinary
interval is decided exactly as before.

Three of the cases are written so that they would still fail on an
implementation whose first window after a clear starts at the stop's START.
Those live in ``test_a_settle_moves_the_window_past_a_stop.py``, which the base
does not hold -- so they are red there because they are absent, and red again
when copied onto it, which is what the land gate requires of this package's
evidence.

A word on what each case HERE is. A PIN passes on main's own copy of the module
and shows the change did not break something. A PROOF is red there for the
reason it names and shows the change. The file's own cases are all red on main
except the no-flag control, and each says which it is.

Nothing here reads this machine's state: the waves root, the capacity state,
the audit file and the turn-metrics directory are all under ``tmp_path``, the
settings come from the test, and no member process is started.
"""
from __future__ import annotations

import json

import pytest
from test_swarm_capacity_holds_where_it_is_read import (  # noqa: E402,F401
    M_A,
)
from test_swarm_capacity_holds_where_it_is_read import (  # noqa: E402,F401
    swarm as _rich_swarm_fixture,
)
from test_the_cap_counts_the_stalls_a_member_retried_through import (  # noqa: E402,F401
    ON,
    _models,
    _zero_byte,
)

from delfin.agent.swarm import capacity, wave

#: The full fixture (members, turn records, member logs, a test clock) the
#: stop-interval tests need, plus the two helpers they share with it. Named
#: ``rich_swarm`` so it cannot shadow the small local ``swarm`` fixture below.
#:
#: The alias is load-bearing rather than unused: a fixture is registered under
#: the name it is BOUND to in this module, so ``swarm as _rich_swarm_fixture``
#: is what makes ``getfixturevalue("_rich_swarm_fixture")`` resolve -- plain
#: ``swarm`` would be shadowed by the small fixture defined below, and the two
#: imports of one module are kept apart because the sorted form of an
#: ``as``-import is its own statement.


@pytest.fixture()
def rich_swarm(request):
    """The full fixture, delegated.

    A thin fixture rather than an alias and a rebinding inside each test: the
    alias form made every test's parameter shadow the import (F811), which is
    exactly the kind of duplication that later reads as two fixtures.
    """
    return request.getfixturevalue("_rich_swarm_fixture")


@pytest.fixture()
def swarm(tmp_path, monkeypatch):
    """A waves root, settings that switch the decision ON, and a clock."""
    root = tmp_path / "waves"
    root.mkdir()
    metrics = tmp_path / "turn_metrics"
    metrics.mkdir()
    from delfin.agent import turn_metrics as tm
    monkeypatch.setattr(tm, "_DIR", metrics)

    own = dict(wave._DEFAULTS, waves_root=str(root), min_available_gb=0,
               max_load_per_core=1e9, min_available_frac=0.0,
               capacity={"interval_s": 60, "min": 1, "max": 100},
               model_caps={}, model_siblings={})
    monkeypatch.setattr(wave, "settings", lambda: dict(own))
    import delfin.user_settings as _us
    monkeypatch.setattr(_us, "load_settings",
                        lambda: {"agent": {"swarm": dict(own)}})
    clock = {"now": 1_700_000_000.0}
    monkeypatch.setattr(capacity, "_now", lambda: clock["now"], raising=False)
    return {"root": root, "own": own, "clock": clock, "metrics": metrics}


def _seed_cap(swarm, model: str, cap: int, at: float | None = None) -> dict:
    """The state a previous decision left: one model's cap and the clock."""
    st = {"at": swarm["clock"]["now"] - 3600.0 if at is None else at,
          "models": {capacity._key("p1", model): {"cap": cap, "clean": 0,
                                                  "hist": [0.0]}},
          "trial_by_model": {}, "hold_by_model": {}}
    (swarm["root"] / ".capacity.json").write_text(json.dumps(st))
    return st


def _flag(swarm) -> None:
    (swarm["root"] / "EMERGENCY_STOPPED").write_text("2026-12-06 stopped\n")


# -- 1. the rule ---------------------------------------------------------------------

def test_a_stop_means_no_cap_is_decided_and_nothing_is_written(swarm):
    """Under the flag the decision refuses and leaves the state and the audit
    file exactly as they were.

    PROOF, RED ON MAIN: main's ``capacity`` has no ``held()`` at all -- the
    flag is never read, so a stopped swarm is decided and a cap moves. Measured
    on an untouched copy of main with this file: ``AttributeError: module
    'delfin.agent.swarm.capacity' has no attribute 'held'`` at the first
    assertion below. (The docstring here used to call this a pin that passes on
    the base; that was wrong, and it is corrected.)"""
    _seed_cap(swarm, "m-a", 40)
    before = (swarm["root"] / ".capacity.json").read_text()
    _flag(swarm)

    got = capacity.decide()

    assert got["decision"] == "held", got
    assert "EMERGENCY_STOPPED" in got["why"], got
    assert (swarm["root"] / ".capacity.json").read_text() == before
    assert not (swarm["root"] / "capacity.jsonl").exists(), \
        "a decision row was appended while the swarm was stopped"
    # The clock the last real decision wrote is untouched WHILE THE FLAG IS UP,
    # and that is exactly why the window cannot be left to it: read straight
    # across the stop and the swarm is charged for an outage it was told not to
    # judge. The stop's own interval is closed by the pass that finds the flag
    # gone (`_settle_stop`), which is what
    # test_the_interval_a_stop_hid_is_not_judged_afterwards measures.
    assert json.loads(before)["at"] == (swarm["clock"]["now"] - 3600.0)


def test_the_interval_a_stop_hid_is_not_judged_afterwards(rich_swarm):
    """The stop's own evidence is never measured: probe (b), the normal case.

    The evidence is written BETWEEN two held passes -- a member keeps writing
    while the guard ticks during a stop, and `friction.sweep` stamps a row with
    the clock of the pass that READS it. So a line written after the first held
    pass carries a later clock, and an implementation whose first window after
    the clear starts at the STOP'S START measures it: the row is inside the
    window and the cap falls 16 -> 4 on an outage.

    Acutely, the cap here is 16 with 8 live at the floor. Three cut requests
    after the first held pass meet ``max(2, 8 // 3)``. RED on an implementation
    that starts the window at the mark; GREEN when the first pass after the
    clear sweeps at its own clock, writes ``at=now`` and judges nothing.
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

    held = capacity.decide()
    assert held["decision"] == "held", held

    # THE ORDERING THIS CASE IS ABOUT: the cuts arrive AFTER the first held
    # pass, while the stop is still in force. This is what a stop looks like
    # when the guard keeps ticking -- a member writes, a pass reads, the member
    # writes again -- and it is the ordering the old version of this test
    # missed: it wrote the cuts BEFORE the only held pass, which that pass swept
    # at its own clock, so it passed on an implementation whose window still
    # started at the stop's start.
    swarm["advance"](1800)                 # half an hour into the stop
    for tid in tids[:3]:
        _zero_byte(swarm, tid)
    assert capacity.decide()["decision"] == "held", "still stopped"

    swarm["advance"](1800)                 # the hour the outage lasted
    (swarm["root"] / "EMERGENCY_STOPPED").unlink()

    # The first pass after the clear judges NOTHING: it sweeps the stop's bytes
    # at its own clock and moves the window start there.
    settled = capacity.decide()
    assert settled["decision"] == "held", settled
    assert "stop is over" in settled["why"], settled

    # The next pass opens a window that cannot contain anything above.
    swarm["advance"](61)
    got = capacity.decide()
    assert got["decision"] == "decide", got
    row = _models(got)[M_A]
    assert row["stalls"] == 0, row          # the stop's evidence, not counted
    assert row["action"] == "hold", row
    assert row["cap"] == 16, row            # ...and the cap did not move


def test_a_second_stop_does_not_inherit_the_first_boundary(rich_swarm):
    """Two stops in one run: the second one's evidence must not be judged
    either.

    The mark is REMOVED by the settling pass, not carried forward, and the
    second stop writes its own. An implementation that left the first stop's
    settlement in place -- or that reused the first stop's boundary for the
    second -- puts the second stop's evidence inside the measured interval and
    charges the model for it. This is what the ``_clear_stop_since()`` at the
    end of :func:`capacity._settle_stop` is for; nothing else reaches it twice,
    so without this case that call could be deleted with every test still green.
    """
    swarm = rich_swarm
    swarm["settings"](capacity=dict(ON), model_caps={})
    tids = swarm["members"](specs=[(f"h{i}", M_A) for i in range(8)])
    _seed_cap(swarm, M_A, 16, at=swarm["clock"]["now"] - 61)

    # First stop: an hour, evidence arriving while it runs, then a clear.
    _flag(swarm)
    assert capacity.decide()["decision"] == "held"
    swarm["advance"](3600)
    for tid in tids[:3]:
        _zero_byte(swarm, tid)
    (swarm["root"] / "EMERGENCY_STOPPED").unlink()
    assert capacity.decide()["decision"] == "held"      # settles the first stop
    swarm["advance"](61)
    first = capacity.decide()
    assert first["decision"] == "decide", first
    assert _models(first)[M_A]["cap"] == 16, first

    # Second stop, one interval later, with its own three stalls -- again
    # arriving DURING it, after its own held pass.
    swarm["advance"](61)
    _flag(swarm)
    assert capacity.decide()["decision"] == "held"
    swarm["advance"](3600)
    for tid in tids[3:6]:
        _zero_byte(swarm, tid)
    (swarm["root"] / "EMERGENCY_STOPPED").unlink()

    settled = capacity.decide()
    assert settled["decision"] == "held", settled
    swarm["advance"](61)
    got = capacity.decide()
    assert got["decision"] == "decide", got
    row = _models(got)[M_A]
    assert row["stalls"] == 0, row          # the SECOND stop's evidence, not counted
    assert row["cap"] == 16, row


def test_the_next_window_after_a_stop_is_measured_normally(rich_swarm):
    """The control: a stop costs ONE window, and the window after it is judged
    as usual.

    PIN, GREEN ON BOTH TREES -- and that is the point of it. On main the stop
    rule is absent, so the first pass after a clear decides; here the settling
    pass holds and the pass after it decides. Either way the evidence written a
    full interval later is counted, so this case fails on both trees if
    "skip the stop" were implemented as "never measure again", which would pin
    every cap forever after one outage.

    The evidence is written AFTER the stop is settled and the clock is advanced
    past a whole interval, so it belongs to neither stop's interval.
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
    held = capacity.decide()
    assert held["decision"] == "held", held
    swarm["advance"](3600)
    (swarm["root"] / "EMERGENCY_STOPPED").unlink()
    # Settling on main is a decision; on this branch it is a held pass. Either
    # answer opens the next window at this clock, which is all this case needs.
    assert capacity.decide()["decision"] in ("decide", "held")

    # A full interval later, three members stall: this window IS judged.
    swarm["advance"](61)
    for tid in tids[:3]:
        _zero_byte(swarm, tid)
    got = capacity.decide()
    row = _models(got)[M_A]
    assert row["stalls"] == 3, row
    assert row["action"] == "down", row
    assert row["cap"] == 4, row             # live 8 - step 4


def test_the_evidence_that_would_lower_a_cap_is_not_read_during_a_stop(swarm):
    """The case the rule exists for: three stalls over six live would lower the
    cap to live minus a step. Under the flag the cap does not move.

    PROOF, RED ON MAIN: main never reads the flag, so the pass decides from the
    live members and lowers the cap -- a deployment charged for an outage it
    did not cause. (The base's own copy of this case decides, and the cap moves
    from 40; measured there.)
    """
    _seed_cap(swarm, "m-a", 40)
    _flag(swarm)

    got = capacity.decide(live=[{"model": "m-a", "provider": "p1"}] * 6)

    assert got["decision"] == "held", got
    st = json.loads((swarm["root"] / ".capacity.json").read_text())
    assert st["models"][capacity._key("p1", "m-a")]["cap"] == 40, st


def test_without_a_flag_the_interval_is_decided_as_before(swarm):
    """The control, and it passes on BOTH trees: no flag, so the pass runs, the
    clock advances and one audit row is written. This is what pins that the
    stop rule did not become "never decide"."""
    _seed_cap(swarm, "m-a", 40)

    got = capacity.decide()

    assert got["decision"] == "decide", got
    lines = (swarm["root"] / "capacity.jsonl").read_text().splitlines()
    assert len(lines) == 1, lines
    st = json.loads((swarm["root"] / ".capacity.json").read_text())
    assert st["at"] == swarm["clock"]["now"], st


def test_the_flag_is_read_where_the_brake_writes_it(swarm):
    """The rule reads ``capacity.held``, which reads ``guard._flag()``, the one
    place that names the file -- not a second path spelled here. ``held`` answers
    "" when no stop holds, and names the flag when one does; the control is that
    the same call answers "" once the brake's flag is gone (``clear_stop``).

    A PIN ON THE LAND BASE, A PROOF AGAINST MAIN. Measured on an untouched
    copy of ``origin/land/w204`` with this file, this case PASSES -- that base
    already carries ``capacity.held()`` (``capacity.py:982``) from an earlier
    landing (``0be9d219a``). Against ``origin/main``, which has no ``held`` at
    all (``git show origin/main:delfin/agent/swarm/capacity.py | grep -c '^def
    held'`` -> 0), the accessor is absent and this case cannot pass. So on the
    tree the land duty measures it is a PIN -- it holds the accessor working --
    and the settling pass this bundle adds is shown by
    ``test_a_settle_moves_the_window_past_a_stop.py``. The green-on-base
    finding is that fact, not a defect in this case.
    """
    assert capacity.held() == ""
    _flag(swarm)
    got = capacity.held()
    assert "EMERGENCY_STOPPED" in got and "no model is judged" in got, got
    (swarm["root"] / "EMERGENCY_STOPPED").unlink()
    assert capacity.held() == ""


# -- 2. the report a person reads ----------------------------------------------------

def _audit(swarm, model: str, **nums) -> None:
    row = {"t": swarm["clock"]["now"] - 60, "decision": "decide", "interval_s": 60.0,
           "live": 6,
           "models": [dict({"model": model, "action": "down", "cap": 5,
                            "cap_before": 24, "live": 6, "rl_share": 0.02,
                            "calls": 90, "requests": 88, "retries": 2,
                            "stalls": 3, "giveups": 0, "finals": 4,
                            "what": "3 stall(s) over 6 live; cap 24 -> 5 (live 6)"},
                           **nums)]}
    (swarm["root"] / "capacity.jsonl").write_text(json.dumps(row) + "\n")


def test_the_capacity_verb_shows_the_stalls_the_decision_judged(swarm, capsys):
    """``delfin-agent swarm wave capacity`` -- through ``cli.main``, the console
    script's own entry point -- reports the stalls the last decision acted on
    beside the calls, refused share and give-ups. On the base the key is absent,
    so the reason reads "3 stalls" next to a row that does not carry the count."""
    from delfin.agent import cli
    _seed_cap(swarm, "m-a", 5)
    _audit(swarm, "m-a")

    assert cli.main(["swarm", "wave", "capacity"]) == 0

    out = json.loads(capsys.readouterr().out)
    row = [r for r in out["shown"] if r["model"] == "m-a"][0]
    assert row["stalls"] == 3, row
    # ...and the numbers it sits beside are the same decision's.
    assert row["calls"] == 90 and row["giveups"] == 0, row
    assert "3 stall(s)" in row["last"], row

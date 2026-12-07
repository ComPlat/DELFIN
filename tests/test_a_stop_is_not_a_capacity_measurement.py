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

Nothing here reads this machine's state: the waves root, the capacity state,
the audit file and the turn-metrics directory are all under ``tmp_path``, the
settings come from the test, and no member process is started.
"""
from __future__ import annotations

import json

import pytest

from delfin.agent.swarm import capacity, wave

#: The full fixture (members, turn records, member logs, a test clock) the
#: stop-interval tests need, plus the two helpers they share with it. Named
#: ``rich_swarm`` so it cannot shadow the small local ``swarm`` fixture below.
from test_swarm_capacity_holds_where_it_is_read import (  # noqa: E402,F401
    M_A,
    swarm as _rich_swarm_fixture,
)
from test_the_cap_counts_the_stalls_a_member_retried_through import (  # noqa: E402,F401
    ON,
    _models,
    _zero_byte,
)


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

    PIN, GREEN ON BASE AND BRANCH: the base's ``capacity.held()`` already
    refuses the decision, so this case holds the behaviour the change must not
    lose rather than showing the change. Measured on an untouched base copy with
    this file: it passes there (4 passed, with the three others below). What the
    base does NOT do is bound the next window to the stop -- that is the claim,
    and it is
    ``test_the_interval_a_stop_hid_is_not_judged_afterwards`` that shows it."""
    _seed_cap(swarm, "m-a", 40)
    before = (swarm["root"] / ".capacity.json").read_text()
    _flag(swarm)

    got = capacity.decide()

    assert got["decision"] == "held", got
    assert "EMERGENCY_STOPPED" in got["why"], got
    assert (swarm["root"] / ".capacity.json").read_text() == before
    assert not (swarm["root"] / "capacity.jsonl").exists(), \
        "a decision row was appended while the swarm was stopped"
    # The clock the last real decision wrote is untouched, and that is exactly
    # why the window cannot be left to it: the next judged pass would start at
    # this `at` and measure across the WHOLE stop, charging the swarm for an
    # outage it was told not to judge. `decide` therefore records the stop's
    # own clock in `.capacity.stopped` and starts the next window there; see
    # test_the_interval_a_stop_hid_is_not_judged_afterwards.
    assert json.loads(before)["at"] == (swarm["clock"]["now"] - 3600.0)


def test_the_interval_a_stop_hid_is_not_judged_afterwards(rich_swarm):
    """The stop's own evidence is never measured, not even on the first pass
    after the flag is lifted.

    The shape from the review: past the floor at 8 live, evidence that would
    lower the cap arrives DURING the stop, an hour passes, a person clears the
    flag. The base leaves the clock where the last real decision wrote it and
    holds, so the next pass measures ``since=at`` across the whole stop and
    charges the swarm for the outage -- cap 16 -> 8 on numbers the rule said
    not to judge. GREEN: the held pass records the stop's own clock and the
    next window starts there, so the stop's evidence is excluded.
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

    # Three members' requests are cut while the swarm is stopped: exactly the
    # evidence that would meet max(2, 8 // 3) and lower the cap.
    for tid in tids[:3]:
        _zero_byte(swarm, tid)
    held = capacity.decide()
    assert held["decision"] == "held", held

    swarm["advance"](3600)                 # the hour the outage lasted
    (swarm["root"] / "EMERGENCY_STOPPED").unlink()

    got = capacity.decide()
    assert got["decision"] == "decide", got
    row = _models(got)[M_A]
    assert row["stalls"] == 0, row          # the stop's evidence, not counted
    assert row["action"] == "hold", row
    assert row["cap"] == 16, row            # ...and the cap did not move


def test_a_second_stop_does_not_inherit_the_first_boundary(rich_swarm):
    """Two stops in one run: the second one's evidence must not be judged
    either.

    The mark is written once, by the first held pass, and never moved. So a mark
    that is not dropped when its window has been used turns the SECOND stop's
    boundary into the first stop's, and the evidence the second stop hid is
    swept at a clock no window excludes -- it lands in the measured interval
    and is charged to the model. This is what the "the marker is spent"
    statement at the end of the judged pass is for; nothing else in the file
    reaches it twice, so without this case that statement could be deleted with
    every test still green (measured: it was).
    """
    swarm = rich_swarm
    swarm["settings"](capacity=dict(ON), model_caps={})
    tids = swarm["members"](specs=[(f"h{i}", M_A) for i in range(8)])
    _seed_cap(swarm, M_A, 16, at=swarm["clock"]["now"] - 61)

    # First stop: evidence that would lower the cap, then an hour, then a clear.
    _flag(swarm)
    for tid in tids[:3]:
        _zero_byte(swarm, tid)
    assert capacity.decide()["decision"] == "held"
    swarm["advance"](3600)
    (swarm["root"] / "EMERGENCY_STOPPED").unlink()
    first = capacity.decide()
    assert first["decision"] == "decide", first
    assert _models(first)[M_A]["cap"] == 16, first

    # Second stop, one interval later, with its own three stalls -- written
    # BEFORE the held pass, as in the first stop, because the mark is that
    # pass's own clock and evidence arriving later is evidence the stop did not
    # hide.
    swarm["advance"](61)
    _flag(swarm)
    for tid in tids[3:6]:
        _zero_byte(swarm, tid)
    assert capacity.decide()["decision"] == "held"
    swarm["advance"](3600)
    (swarm["root"] / "EMERGENCY_STOPPED").unlink()

    got = capacity.decide()
    assert got["decision"] == "decide", got
    row = _models(got)[M_A]
    assert row["stalls"] == 0, row          # the SECOND stop's evidence, not counted
    assert row["cap"] == 16, row


def test_the_next_window_after_a_stop_is_measured_normally(rich_swarm):
    """The control, and it passes on BOTH trees: the boundary is spent by the
    first judged pass, so evidence that arrives AFTER the stop is judged as
    usual. PIN, not a claim: it passes on an untouched base copy with this file
    (measured: 4 passed there). Without this, "skip an interval" could be met by
    never measuring again, which would silently pin every cap after one outage."""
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
    first = capacity.decide()
    assert _models(first)[M_A]["cap"] == 16, first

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
    cap to live minus a step. Under the flag the cap does not move -- on the
    base it does, which is a deployment charged for an outage it did not
    cause."""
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
    the same call answers "" once the brake's flag is gone (``clear_stop``)."""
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

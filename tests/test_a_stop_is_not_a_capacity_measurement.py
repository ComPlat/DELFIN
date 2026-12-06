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
    file exactly as they were. On the base the flag is ignored: the decision is
    taken, the clock advances and one audit row is appended."""
    _seed_cap(swarm, "m-a", 40)
    before = (swarm["root"] / ".capacity.json").read_text()
    _flag(swarm)

    got = capacity.decide()

    assert got["decision"] == "held", got
    assert "EMERGENCY_STOPPED" in got["why"], got
    assert (swarm["root"] / ".capacity.json").read_text() == before
    assert not (swarm["root"] / "capacity.jsonl").exists(), \
        "a decision row was appended while the swarm was stopped"
    # The clock the last real decision wrote is untouched, so the window this
    # stop hid is still measured (up to one interval) after the flag is lifted.
    assert json.loads(before)["at"] == (swarm["clock"]["now"] - 3600.0)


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

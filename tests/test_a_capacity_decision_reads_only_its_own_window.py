"""A capacity decision reads only its own window, and a state it cannot
trust never reads as "no limit".

Second review of #1059 (2026-12-05), each case measured on the branch before
this file:

* F1 -- when no ledger row fell in the window, the whole ledger was counted:
  one interval with 20 refusals was counted again in every clean interval
  after it ("cap already binds; waiting" forever), three give-ups once read
  as three give-ups in every later interval, and five legacy rows without a
  timestamp took a cap from 20 to 6;
* F2 -- a model live on two providers was decided as one row and filed
  under the first live member's provider, which capped the clean deployment
  and left the refusing one unlimited;
* F3 -- a stored cap of ``"four"`` read as no limit;
* F4 -- a state rebuilt after a tear lost the pending trial and hold;
* F5 -- with ``trial_intervals: 1`` the baseline was the whole history.
"""
import json
import unittest.mock as _m

import pytest
from test_swarm_capacity_holds_where_it_is_read import (  # noqa: F401
    M_A,
    M_B,
    _models,
    swarm,
)

from delfin.agent.swarm import capacity, friction, wave

ON = {"interval_s": 60, "min": 1, "max": 100}


def _interval(swarm, tids, *, retries=0, requests=10, giveups=0):  # noqa: F811
    for tid in tids:
        for _ in range(requests):
            swarm["request"](member_=tid, model=M_A)
        swarm["turn"](member_=tid, model=M_A, tool_calls=requests)
        for k in range(retries):
            swarm["retry"](tid, 1)
    for tid in tids[:giveups]:
        swarm["give_up"](tid)


def test_stale_refusals_are_not_recounted_in_a_quiet_interval(swarm):  # noqa: F811
    """A model refused 20 % in interval 1, then clean for 5 intervals.
    Expected: intervals 2.. read rl_share 0 and the model goes healthy."""
    swarm["settings"](capacity=dict(ON), model_caps={})
    tids = swarm["members"](specs=[(f"h{i}", M_A) for i in range(10)])
    capacity._save({"at": swarm["clock"]["now"] - 61,
                    "models": {M_A: {"cap": 10, "clean": 0}}})
    _interval(swarm, tids, retries=2)
    capacity.decide(live=wave.live_members())
    seen = []
    for i in range(5):
        swarm["advance"](61)
        _interval(swarm, tids, retries=0)
        r = _models(capacity.decide(live=wave.live_members()))[M_A]
        seen.append(r)
    assert seen[0]["retries"] == 0, seen[0]
    assert seen[0]["rl_share"] == 0.0, seen[0]


def test_stale_giveups_are_not_recounted(swarm):  # noqa: F811
    swarm["settings"](capacity=dict(ON), model_caps={})
    tids = swarm["members"](specs=[(f"h{i}", M_A) for i in range(10)])
    capacity._save({"at": swarm["clock"]["now"] - 61,
                    "models": {M_A: {"cap": 20, "clean": 0}}})
    _interval(swarm, tids, giveups=3)
    capacity.decide(live=wave.live_members())
    seen = []
    for i in range(3):
        swarm["advance"](61)
        _interval(swarm, tids)
        r = _models(capacity.decide(live=wave.live_members()))[M_A]
        seen.append(r)
    assert seen[0]["giveups"] == 0, seen[0]


def test_untimestamped_legacy_ledger_rows_are_not_counted(swarm):  # noqa: F811
    """Docstring of _ledger_count: a row with no ``t`` is not counted."""
    swarm["settings"](capacity=dict(ON), model_caps={})
    tids = swarm["members"](specs=[(f"h{i}", M_A) for i in range(10)])
    capacity._save({"at": swarm["clock"]["now"] - 61,
                    "models": {M_A: {"cap": 20, "clean": 0}}})
    led = friction._ledger_path()
    led.parent.mkdir(parents=True, exist_ok=True)
    with led.open("a") as fh:
        for _ in range(5):
            fh.write(json.dumps({"run": "old", "id": "x", "model": M_A, "src": "log",
                                 "kind": "giveup", "code": "last_attempt",
                                 "detail": "retrying 7/7"}) + "\n")
    _interval(swarm, tids)
    r = _models(capacity.decide(live=wave.live_members()))[M_A]
    assert r["giveups"] == 0, r



def test_non_integer_stored_cap_is_not_no_limit(swarm):  # noqa: F811
    swarm["settings"](capacity=dict(ON), model_caps={})
    capacity._write_state(capacity._state_file(),
                          {"at": 1, "models": {M_A: {"cap": "four"}}})
    assert capacity.cap_of(M_A) is not None


def test_a_tear_keeps_the_trial_and_the_hold(swarm):  # noqa: F811
    """The decision's own audit row is what a torn state is rebuilt from;
    the pending raise and the hold must come back with it."""
    swarm["settings"](capacity=dict(ON), model_caps={})
    now = swarm["clock"]["now"]
    capacity._save({"at": now - 61,
                    "models": {M_A: {"cap": 8}, M_B: {"cap": 4}},
                    "trial_by_model": {M_A: {"model": M_A, "from": 4, "to": 8,
                                             "base": 60.0, "after": []}},
                    "hold_by_model": {M_B: now + 7000}})
    capacity.decide(live=[])
    capacity._state_file().write_text('{"at": 1, "models": {')
    st = capacity._load()
    assert st.get("rebuilt"), st
    assert M_A in st.get("trial_by_model", {}), st
    assert st.get("hold_by_model", {}).get(M_B) == now + 7000, st


def test_trial_intervals_one_baseline(swarm):  # noqa: F811
    """trial_intervals=1: the baseline should be this interval alone."""
    swarm["settings"](capacity=dict(ON, trial_intervals=1), model_caps={})
    tids = swarm["members"](specs=[(f"h{i}", M_A) for i in range(4)])
    capacity._save({"at": swarm["clock"]["now"] - 61,
                    "models": {M_A: {"cap": 4, "clean": 1,
                                     "hist": [1000.0, 1000.0, 1000.0, 1000.0, 1000.0, 1000.0]}}})
    _interval(swarm, tids, requests=10)
    capacity.decide(live=wave.live_members())
    tr = capacity._load()["trial_by_model"][M_A]
    assert tr["base"] == 40.0, tr


def test_unknown_state_without_provider_cap_binds_max(swarm):  # noqa: F811
    """Documented: with no provider cap the fallback is ``max``, a bound."""
    swarm["settings"](capacity=dict(ON), model_caps={}, provider_caps={})
    capacity._state_file().parent.mkdir(parents=True, exist_ok=True)
    capacity._state_file().write_text("{torn")
    assert capacity.cap_of(M_A, provider="p1") == ON["max"]

def _second_run_on_p2(swarm, n=4):  # noqa: F811
    st = wave.load_state("r2")
    st["driven"] = True
    wave.run_dir("r2").mkdir(parents=True, exist_ok=True)
    for i in range(n):
        st.setdefault("agents", {})[f"b{i}"] = {
            "pid": 910000 + i, "branch": f"wave/r2/b{i}",
            "worktree": str(wave.run_dir("r2") / f"b{i}"),
            "log": str(wave.run_dir("r2") / f"b{i}.log"),
            "started": swarm["clock"]["now"], "key": "",
            "task": {"id": f"b{i}", "brief": "work", "base": "main",
                     "provider": "p2", "model": M_A}}
    wave._save_state("r2", st)


@pytest.mark.parametrize("reverse", [False, True])
def test_a_model_on_two_providers_is_not_decided(swarm, reverse):  # noqa: F811
    """p1 refused, p2 clean, the same model id: one row cannot say which
    refused, so no cap is filed under either; the row says why."""
    swarm["settings"](capacity=dict(ON), model_caps={}, provider_caps={})
    a = swarm["members"](run="r1", specs=[(f"a{i}", M_A) for i in range(4)], provider="p1")
    _second_run_on_p2(swarm)
    live = {900000 + i for i in range(4)} | {910000 + i for i in range(4)}
    with _m.patch.object(wave, "alive", lambda pid: int(pid) in live):
        capacity._save({"at": swarm["clock"]["now"] - 61, "models": {}})
        for tid in a:
            for _ in range(10):
                swarm["request"](member_=tid, model=M_A, run="r1")
            swarm["turn"](member_=tid, model=M_A, tool_calls=10, run="r1")
            for _ in range(5):
                swarm["retry"](tid, 1, run="r1")
        for i in range(4):
            for _ in range(10):
                swarm["request"](member_=f"b{i}", model=M_A, run="r2")
            swarm["turn"](member_=f"b{i}", model=M_A, tool_calls=10, run="r2")
        members = wave.live_members()
        out = capacity.decide(live=list(reversed(members)) if reverse else members)
        row = _models(out)[M_A]
        assert row["action"] == "hold" and "cap not decided" in row["what"], row
        assert capacity.cap_of(M_A, provider="p1") is None
        assert capacity.cap_of(M_A, provider="p2") is None

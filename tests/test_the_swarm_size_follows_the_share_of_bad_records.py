"""The swarm's size follows the SHARE of bad evidence, not any single stall.

Measured on the shared swarm (``autoscale.jsonl``, 2026-12-24): with 40 live
members on one provider an interval carries 160-640 member records, and 1-6
members stall in most intervals. Under the rule that any stall makes an
interval bad, the target took a step down on 147 of 331 decisions and sat at
its floor of 40.

The rule, per provider, worst provider deciding:

  * stalls over MEMBERS (a stall is counted once per member), slow answers
    over ANSWERS (request records, plus the turn records of a member that
    wrote none), the larger share is the provider's;
  * at or under ``stall_share_max`` (10 %) clean, above twice that -- or a
    third of the members stalled, ``capacity``'s bound -- bad, in between
    hold with the clean streak reset;
  * a provider with fewer than ``min_records`` (20) records: any stall or
    slow answer is bad; an interval with fewer in all is never clean;
  * any rate-limit error is bad.

Every case asserts the DECISION first, so a mutant of the rule fails on what
the swarm does, not on the wording of ``why``. Cases drive ``guard.tick``
with the module suite's own fixture; the ledger-stall cases hand ``cut`` to
``autoscale.step``, the parameter the tick passes it.
"""
from __future__ import annotations

import json

from delfin.agent.swarm import guard, wave

from test_the_swarm_sizes_itself_from_what_its_members_measure import (  # noqa: F401
    _autoscale, swarm)

_ON = {"interval_s": 60, "min": 1, "max": 250}
_LIVE = 40


def _start(swarm, clean: int = 0, live: int = _LIVE, **auto):  # noqa: F811
    """``live`` members on ``p1`` at a target of ``live``, ``clean`` clean
    intervals already behind them."""
    _autoscale()
    swarm["settings"](autoscale=dict(_ON, **auto))
    swarm["members"](tids=tuple(f"m{i}" for i in range(live)))
    swarm["seed"](live, clean=clean)


def _stalled(swarm, member: str, provider: str = "p1") -> None:  # noqa: F811
    swarm["turn"](member_=member, provider=provider, total_ms=600_000,
                  ttft_ms=None, first_event_ms=None)


def _interval(swarm, *, records: int, stalls: int = 0, slow: int = 0,  # noqa: F811
              rate_limits: int = 0, members: int = _LIVE) -> None:
    """``records`` turn records over ``members`` members: the first ``stalls``
    records are one stalled turn each on a distinct member, then ``slow``
    slow first tokens, then ``rate_limits`` 429s, the rest healthy."""
    for i in range(records):
        member = f"m{i % members}"
        if i < stalls:
            _stalled(swarm, member)
        elif i < stalls + slow:
            swarm["turn"](member_=member, total_ms=200_000, ttft_ms=200_000)
        elif i < stalls + slow + rate_limits:
            swarm["turn"](member_=member, total_ms=2_000,
                          error="429 Too Many Requests")
        else:
            swarm["turn"](member_=member)


def _tick() -> dict:
    return guard.tick()["autoscale"]


# -- growth and the threshold ------------------------------------------------------------

def test_two_stalled_members_of_forty_grow_the_size_after_two_intervals(swarm):  # noqa: F811
    """2 of 40 members (5 %) in 60 records is clean: one interval holds, the
    second raises 40 to 48, and the row names the share and its unit."""
    _start(swarm)
    _interval(swarm, records=60, stalls=2)
    first = _tick()
    assert first["decision"] == "hold" and first["clean_streak"] == 1, first
    assert first["bad_share"] == 0.05 and first["stalls"] == 2, first
    assert first["judged"]["p1"]["members"] == _LIVE, first
    assert first["stall_share_max"] == 0.10 and first["min_records"] == 20, first
    swarm["advance"](61)
    _interval(swarm, records=60, stalls=2)
    second = _tick()
    assert second["decision"] == "up", second
    assert second["target_before"] == 40 and second["target"] == 48, second
    assert "2 of 40 member(s)" in second["why"], second


def test_a_share_exactly_at_the_threshold_is_clean(swarm):  # noqa: F811
    """4 of 40 members is exactly 10 %: clean, so the second interval grows."""
    _start(swarm, clean=1)
    _interval(swarm, records=60, stalls=4)
    out = _tick()
    assert out["decision"] == "up" and out["target"] == 48, out


def test_a_share_above_the_threshold_holds_and_resets_the_streak(swarm):  # noqa: F811
    """5 of 40 (12.5 %): not clean, not clearly bad."""
    _start(swarm, clean=1)
    _interval(swarm, records=60, stalls=5)
    out = _tick()
    assert out["decision"] == "hold" and out["target"] == 40, out
    assert out["clean_streak"] == 0, out


def test_a_share_exactly_at_twice_the_threshold_still_only_holds(swarm):  # noqa: F811
    """8 of 40 is exactly 20 %: the down band starts ABOVE it."""
    _start(swarm, clean=1)
    _interval(swarm, records=60, stalls=8)
    out = _tick()
    assert out["decision"] == "hold" and out["target"] == 40, out


def test_a_share_above_twice_the_threshold_steps_down(swarm):  # noqa: F811
    """9 of 40 (22.5 %): one step down at once."""
    _start(swarm, clean=1)
    _interval(swarm, records=60, stalls=9)
    out = _tick()
    assert out["decision"] == "down" and out["target"] == 32, out
    assert out["clean_streak"] == 0, out


def test_a_third_of_the_members_stalled_is_bad_whatever_the_records(swarm):  # noqa: F811
    """14 of 40 members stalled while the other 26 wrote 12 records each:
    326 records, 4.3 % of them bad, and still a step down -- the unit is the
    member. Under the widest setting (0.25, down above 50 %) the third-of-
    the-members bound ``capacity`` applies still decides."""
    _start(swarm, stall_share_max=0.25)
    for i in range(14):
        _stalled(swarm, f"m{i}")
    for i in range(14, _LIVE):
        for _ in range(12):
            swarm["turn"](member_=f"m{i}")
    out = _tick()
    assert out["decision"] == "down" and out["target"] == 32, out
    assert out["records"] == 326, out
    assert "14 of 40 members stalled" in out["why"], out


def test_every_member_stalled_steps_down(swarm):  # noqa: F811
    """All 40 stalled once and each wrote 10 healthy records too."""
    _start(swarm)
    for i in range(_LIVE):
        _stalled(swarm, f"m{i}")
        for _ in range(10):
            swarm["turn"](member_=f"m{i}")
    out = _tick()
    assert out["decision"] == "down" and out["bad_share"] == 1.0, out


def test_one_member_stalling_three_times_is_one_stall(swarm):  # noqa: F811
    """The stall is the member's: three stalled turns by m0 are 1 of 40."""
    _start(swarm, clean=1)
    for _ in range(3):
        _stalled(swarm, "m0")
    _interval(swarm, records=57)
    out = _tick()
    assert out["decision"] == "up", out
    assert out["stalls"] == 1 and out["bad_share"] == 0.025, out


def test_five_stalls_in_twenty_records_shrink_the_size(swarm):  # noqa: F811
    """20 live members, 20 records, 5 of the members stalled: 25 % is above
    twice the threshold, one step down (20 -> 16)."""
    _autoscale()
    swarm["settings"](autoscale=dict(_ON))
    swarm["members"](tids=tuple(f"m{i}" for i in range(20)))
    swarm["seed"](20)
    _interval(swarm, records=20, stalls=5, members=20)
    out = _tick()
    assert out["decision"] == "down" and out["target"] == 16, out
    assert out["bad_share"] == 0.25, out


# -- slow answers are judged over answers -----------------------------------------------

def test_slow_answers_are_judged_over_answers(swarm):  # noqa: F811
    """7 slow of 60 answers (11.7 %) holds; 13 of 60 (21.7 %) steps down."""
    _start(swarm, clean=1)
    _interval(swarm, records=60, slow=7)
    held = _tick()
    assert held["decision"] == "hold" and held["clean_streak"] == 0, held
    swarm["advance"](61)
    _interval(swarm, records=60, slow=13)
    down = _tick()
    assert down["decision"] == "down" and down["target"] == 32, down


def test_a_slow_first_request_is_one_slow_answer_not_two(swarm):  # noqa: F811
    """The four slow members also wrote a request record repeating the slow
    first token. Answers: 36 turn rows + 4 request rows = 40, slow 4 (10 %):
    clean. Counting both rows would be 8 of 44 (18 %) and hold."""
    _start(swarm, clean=1)
    slow = {"total_ms": 200_000, "ttft_ms": 200_000}
    for i in range(_LIVE):
        row = swarm["turn"](member_=f"m{i}", **(slow if i < 4 else {}))
        if i < 4:
            with (swarm["metrics"] / "r1.requests.jsonl").open("a") as fh:
                fh.write(json.dumps(row) + "\n")
    out = _tick()
    assert out["decision"] == "up", out
    assert out["slow"] == 4 and out["judged"]["p1"]["answers"] == 40, out


# -- small samples ----------------------------------------------------------------------

def test_nineteen_records_with_one_stall_are_no_sample(swarm):  # noqa: F811
    """1 of 40 members (2.5 %) in 19 records: too few, so the stall is bad."""
    _start(swarm, clean=1)
    _interval(swarm, records=19, stalls=1)
    out = _tick()
    assert out["decision"] == "down" and out["target"] == 32, out
    assert "fewer than 20 records" in out["why"], out


def test_twenty_records_with_one_stall_are_a_sample(swarm):  # noqa: F811
    _start(swarm, clean=1)
    _interval(swarm, records=20, stalls=1)
    out = _tick()
    assert out["decision"] == "up" and out["target"] == 48, out


def test_nineteen_clean_records_are_carried_not_counted(swarm):  # noqa: F811
    """Too few to count clean on their own, no evidence against the endpoint
    either: hold with the streak kept and the 19 records carried. One more
    clean record next interval completes the sample: the second clean
    interval, and the size grows."""
    _start(swarm, clean=1)
    _interval(swarm, records=19)
    out = _tick()
    assert out["decision"] == "hold" and out["clean_streak"] == 1, out
    assert out["carried_records"] == 19, out
    swarm["advance"](61)
    _interval(swarm, records=1)
    nxt = _tick()
    assert nxt["decision"] == "up" and nxt["target"] == 48, nxt
    assert nxt["carried_records"] == 0, nxt


def test_a_stall_drops_the_carried_records(swarm):  # noqa: F811
    """A bad small sample is bad at once, and what was carried goes with it.
    After the step down (40 -> 32, with 40 still live), 1 clean record and
    then 20 make ONE clean sample: a hold. Had the 19 records from before the
    stall survived, the 1 would have completed a sample and the 20 a second,
    and the size would grow again straight after the step down."""
    _start(swarm, clean=1)
    _interval(swarm, records=19)
    _tick()
    swarm["advance"](61)
    _interval(swarm, records=5, stalls=1)
    bad = _tick()
    assert bad["decision"] == "down" and bad["target"] == 32, bad
    swarm["advance"](61)
    _interval(swarm, records=1)
    assert _tick()["decision"] == "hold"
    swarm["advance"](61)
    _interval(swarm, records=20)
    nxt = _tick()
    assert nxt["decision"] == "hold" and nxt["target"] == 32, nxt
    assert nxt["clean_streak"] == 1, nxt

def _quiet_swarm_grows(swarm, live: int) -> list[dict]:  # noqa: F811
    """Every setting at its default (``agent.swarm.autoscale: {}``: min 1,
    interval 300 s, min_records 20) and 8 healthy records per member per
    interval -- the shared swarm's median rate."""
    _autoscale()
    swarm["settings"](autoscale={})
    swarm["members"](tids=tuple(f"m{i}" for i in range(live)))
    rows = []
    for _ in range(8):
        for i in range(live):
            for _ in range(8):
                swarm["turn"](member_=f"m{i}")
        rows.append(_tick())
        swarm["advance"](301)
    return rows


def test_a_quiet_two_member_swarm_grows_with_the_defaults(swarm):  # noqa: F811
    """16 records an interval: two intervals make one clean sample, four make
    the two clean intervals in a row, and the size goes 2 -> 6."""
    rows = _quiet_swarm_grows(swarm, 2)
    assert [r["decision"] for r in rows[:4]] == ["hold", "hold", "hold", "up"], rows
    assert rows[3]["target_before"] == 2 and rows[3]["target"] == 6, rows[3]


def test_a_fresh_one_member_swarm_leaves_the_minimum(swarm):  # noqa: F811
    """At ``min: 1`` one member writes 8 records an interval: three intervals
    make a sample, and the size leaves 1."""
    rows = _quiet_swarm_grows(swarm, 1)
    ups = [r for r in rows if r["decision"] == "up"]
    assert ups and ups[0]["target_before"] == 1 and ups[0]["target"] == 5, rows


def test_min_records_zero_judges_every_sample_by_its_share(swarm):  # noqa: F811
    _start(swarm, clean=1, min_records=0)
    _interval(swarm, records=5, stalls=1)
    out = _tick()
    assert out["decision"] == "up", out


# -- ledger stalls ----------------------------------------------------------------------

def _step(cut: dict) -> dict:
    return _autoscale().step({}, live=wave.live_members(), cut=cut)


def test_a_ledger_stall_with_no_record_is_bad(swarm):  # noqa: F811
    """Two members whose requests were cut and retried, and no record at all:
    0 records is no sample, and two stalled members are bad."""
    _start(swarm, clean=1)
    out = _step({("r1", "m0"): "m", ("r1", "m1"): "m"})
    assert out["decision"] == "down" and out["stalls"] == 2, out


def test_ledger_stalls_count_against_members_and_once_each(swarm):  # noqa: F811
    """60 healthy records, and the ledger names 9 members stalled -- one of
    them also stalled a turn, which is still one stall: 9/40 = 22.5 %."""
    _start(swarm, clean=1)
    _stalled(swarm, "m0")
    _interval(swarm, records=59)
    out = _step({("r1", f"m{i}"): "m" for i in range(9)})
    assert out["decision"] == "down" and out["stalls"] == 9, out
    assert out["bad_share"] == 0.225, out


# -- providers ----------------------------------------------------------------------------

def _second_provider(swarm, tids) -> None:  # noqa: F811
    """Move ``tids`` to provider ``p2`` in the run's state, as a member
    started on that provider records it."""
    st = wave.load_state("r1")
    for tid in tids:
        st["agents"][tid]["task"]["provider"] = "p2"
    wave._save_state("r1", st)


def test_one_dead_provider_is_not_hidden_by_a_healthy_one(swarm):  # noqa: F811
    """36 members answer on p1 (504 records); on p2 two of four members
    stall in 24 records. Over all 40 that is 5 % -- clean; p2 alone is 2/4 =
    50 %, and the worst provider decides."""
    _start(swarm, clean=1)
    p2 = [f"m{i}" for i in range(36, 40)]
    _second_provider(swarm, p2)
    for i in range(36):
        for _ in range(14):
            swarm["turn"](member_=f"m{i}")
    for n, tid in enumerate(p2):
        if n < 2:
            _stalled(swarm, tid, provider="p2")
        for _ in range(6 if n >= 2 else 5):
            swarm["turn"](member_=tid, provider="p2")
    out = _tick()
    assert out["decision"] == "down" and out["target"] == 32, out
    assert out["judged"]["p2"]["share"] == 0.5, out
    assert out["judged"]["p1"]["verdict"] == "ok", out


def test_a_provider_whose_live_members_wrote_nothing_holds(swarm):  # noqa: F811
    """36 members answer on p1; the 4 live on p2 wrote nothing and no ledger
    row names them. p1's records are not evidence about p2: hold, and the
    streak starts over."""
    _start(swarm, clean=1)
    _second_provider(swarm, [f"m{i}" for i in range(36, 40)])
    for i in range(36):
        for _ in range(5):
            swarm["turn"](member_=f"m{i}")
    out = _tick()
    assert out["decision"] == "hold" and out["clean_streak"] == 0, out
    assert out["judged"]["p2"]["verdict"] == "silent", out


def test_a_task_that_names_no_provider_is_counted_where_its_records_are(swarm):  # noqa: F811
    """The tasks carry no provider; the members' records say p1. The live
    members are counted under p1, where their evidence is -- not as a silent
    provider "unknown" that would hold the size forever."""
    _start(swarm, clean=1)
    st = wave.load_state("r1")
    for a in st["agents"].values():
        a["task"].pop("provider", None)
    wave._save_state("r1", st)
    _interval(swarm, records=60)
    out = _tick()
    assert out["decision"] == "up", out
    assert out["judged"]["p1"]["live"] == _LIVE, out


def test_two_healthy_providers_grow(swarm):  # noqa: F811
    _start(swarm, clean=1)
    _second_provider(swarm, [f"m{i}" for i in range(36, 40)])
    _interval(swarm, records=36, members=36)
    for i in range(36, 40):
        for _ in range(6):
            swarm["turn"](member_=f"m{i}", provider="p2")
    out = _tick()
    assert out["decision"] == "up", out


# -- rate limits and settings -----------------------------------------------------------

def test_one_rate_limit_still_blocks_growth(swarm):  # noqa: F811
    _start(swarm, clean=1)
    _interval(swarm, records=60, rate_limits=1)
    out = _tick()
    assert out["decision"] == "down" and out["rate_limits"] == 1, out
    assert out["target"] == 32 and out["clean_streak"] == 0, out


def test_a_zero_threshold_restores_the_any_stall_rule(swarm):  # noqa: F811
    _start(swarm, clean=1, stall_share_max=0)
    _interval(swarm, records=60, stalls=1)
    out = _tick()
    assert out["decision"] == "down" and out["target"] == 32, out


def test_a_percentage_typed_as_a_whole_number_is_clamped(swarm):  # noqa: F811
    """``5`` meant 5 %; it is read as the cap, 0.25. 12 of 40 members (30 %)
    is then above it and holds -- read as 5.0 it would be clean and grow --
    and 40 slow answers of 60 (66.7 %) step down."""
    _start(swarm, clean=1, stall_share_max=5)
    _interval(swarm, records=60, stalls=12)
    held = _tick()
    assert held["decision"] == "hold" and held["clean_streak"] == 0, held
    assert held["stall_share_max"] == 0.25, held
    swarm["advance"](61)
    _interval(swarm, records=60, slow=40)
    down = _tick()
    assert down["decision"] == "down", down


def test_a_negative_threshold_or_record_count_is_clamped(swarm):  # noqa: F811
    _start(swarm, stall_share_max=-1, min_records=-5)
    auto = _autoscale().config()
    assert auto["stall_share_max"] == 0.0 and auto["min_records"] == 0, auto


# -- the denominators -------------------------------------------------------------------

def test_unmapped_child_rows_do_not_dilute_the_live_members(swarm):  # noqa: F811
    """9 of 40 live members stalled (22.5 %: down), and 20 delegation rows
    whose parent cannot be named, each under its own child name. Counted as
    members they would make 9 of 60 (15 %) and only hold."""
    _start(swarm, clean=1)
    _interval(swarm, records=60, stalls=9)
    for n in range(20):
        swarm["turn"](member_=f"child{n}")
    out = _tick()
    assert out["decision"] == "down" and out["target"] == 32, out
    assert out["judged"]["p1"]["members"] == 60, out
    assert out["bad_share"] == 0.225, out


def test_a_provider_with_no_live_member_is_judged_over_the_members_seen(swarm):  # noqa: F811
    """Delegation rows on p3, a provider no live member was started on: 10
    child names, 30 records, one of them stalled. Over the 10 seen that is
    10 % -- clean, and the size grows."""
    _start(swarm, clean=1)
    _interval(swarm, records=40)
    _stalled(swarm, "child0", provider="p3")
    for n in range(29):
        swarm["turn"](member_=f"child{n % 10}", provider="p3")
    out = _tick()
    assert out["decision"] == "up", out
    assert out["judged"]["p3"]["live"] == 0, out
    assert out["judged"]["p3"]["share"] == 0.1, out


def test_slow_answers_are_divided_by_answers_not_records(swarm):  # noqa: F811
    """40 turn rows; 20 of the members also wrote a request record, 5 of
    those slow. The answers are 20 + 20 = 40, so 5 slow is 12.5 %: hold.
    Over the 60 records it would be 8.3 % and grow."""
    _start(swarm, clean=1)
    for i in range(_LIVE):
        row = swarm["turn"](member_=f"m{i}")
        if i < 20:
            if i < 5:
                row = dict(row, total_ms=200_000, ttft_ms=200_000)
            with (swarm["metrics"] / "r1.requests.jsonl").open("a") as fh:
                fh.write(json.dumps(row) + "\n")
    out = _tick()
    assert out["decision"] == "hold" and out["clean_streak"] == 0, out
    assert out["judged"]["p1"]["answers"] == 40 and out["records"] == 60, out


def test_exactly_a_third_of_the_members_stalled_is_bad(swarm):  # noqa: F811
    """At the widest setting (0.25, down above 50 %), 13 of 39 is the third:
    down. 12 of 39 is not: 30.8 %, above 25 %, a hold."""
    _start(swarm, clean=1, live=39, stall_share_max=0.25)
    _interval(swarm, records=60, stalls=13, members=39)
    out = _tick()
    assert out["decision"] == "down", out
    swarm["advance"](61)
    _interval(swarm, records=60, stalls=12, members=39)
    nxt = _tick()
    assert nxt["decision"] == "hold", nxt


def test_one_stall_in_five_members_is_not_the_third(swarm):  # noqa: F811
    """5 members, 1 stalled in 20 records: the third bound needs at least 2,
    and 1 of 5 is exactly 20 % -- a hold, not a step down."""
    _start(swarm, clean=1, live=5)
    _interval(swarm, records=20, stalls=1, members=5)
    out = _tick()
    assert out["decision"] == "hold" and out["target"] == 5, out

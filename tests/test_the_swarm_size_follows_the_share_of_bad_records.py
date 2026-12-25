"""The swarm's size follows the SHARE of bad records, not any single stall.

Measured on the shared swarm (``autoscale.jsonl``, 2026-12-24): with 40 live
members on one provider an interval carries 160-640 member records, and 1-6
of them stall in most intervals. Under the rule that any stall makes an
interval bad, the target took a step down on 147 of 331 decisions and sat at
its floor of 40 -- the same few cuts per interval at any size, judged as if
the endpoint had stopped answering.

The rule now reads ``(stalls + slow) / records``: at or under
``stall_share_max`` (5 %) the interval is clean, above twice that it is bad,
between the two it holds. Fewer than ``min_records`` (20) records are no
sample, and there one stall stays bad. A rate-limit error stays bad at any
share. Every case drives ``guard.tick``, the path the systemd unit and
``wave tick`` reach, with the fixture of the module's own suite.

Base/branch: on origin/main the grow case and the marginal case are red on
the DECISION (one stall there is a step down). The shrink, small-sample and
rate-limit cases take the same decision on both trees and are red there only
on the share and rule the audit row now names; the ``stall_share_max: 0``
case is green on both. Together they pin that what the old rule refused is
still refused.
"""
from __future__ import annotations

from delfin.agent.swarm import guard

from test_the_swarm_sizes_itself_from_what_its_members_measure import (  # noqa: F401
    _autoscale, swarm)

_ON = {"interval_s": 60, "min": 1, "max": 250}
_LIVE = 40


def _interval(swarm, *, records: int, stalls: int = 0, rate_limits: int = 0):
    """One interval as the shared swarm writes it: ``records`` member turn
    records spread over the live members, the first ``stalls`` of them a turn
    whose first token never came (one per member: a stall is counted once per
    member), then ``rate_limits`` records that ended on a 429."""
    for i in range(records):
        member = f"m{i % _LIVE}"
        if i < stalls:
            swarm["turn"](member_=member, total_ms=600_000, ttft_ms=None,
                          first_event_ms=None)
        elif i < stalls + rate_limits:
            swarm["turn"](member_=member, total_ms=2_000,
                          error="429 Too Many Requests")
        else:
            swarm["turn"](member_=member)


def _start(swarm, **auto):
    _autoscale()
    swarm["settings"](autoscale=dict(_ON, **auto))
    swarm["members"](tids=tuple(f"m{i}" for i in range(_LIVE)))
    swarm["seed"](_LIVE)


def test_two_stalls_in_sixty_records_grow_the_size_after_two_intervals(swarm):
    """2 of 60 records (3.3 %) is within 5 %: the first interval holds as one
    clean interval, the second raises 40 to 48, and the row names the share."""
    _start(swarm)
    _interval(swarm, records=60, stalls=2)
    first = guard.tick()["autoscale"]
    assert first["decision"] == "hold" and "two in a row" in first["why"], first
    assert first["stalls"] == 2 and first["records"] == 60, first
    assert first["bad_share"] == round(2 / 60, 4), first
    assert first["stall_share_max"] == 0.05 and first["min_records"] == 20, first
    swarm["advance"](61)
    _interval(swarm, records=60, stalls=2)
    second = guard.tick()["autoscale"]
    assert second["decision"] == "up", second
    assert second["target_before"] == 40 and second["target"] == 48, second
    assert "3.3%" in second["why"], second


def test_five_stalls_in_twenty_records_shrink_the_size(swarm):
    """5 of 20 (25 %) is above twice the threshold: one step down at once."""
    _start(swarm)
    _interval(swarm, records=20, stalls=5)
    out = guard.tick()["autoscale"]
    assert out["decision"] == "down", out
    assert out["target_before"] == 40 and out["target"] == 32, out
    assert out["bad_share"] == 0.25 and "above 10.0%" in out["why"], out


def test_one_rate_limit_still_blocks_growth(swarm):
    """One 429 in 60 records takes the step down even after a clean interval:
    a refusal is the endpoint saying no, not a latency sample to average."""
    _start(swarm)
    swarm["seed"](_LIVE, clean=1)
    _interval(swarm, records=60, rate_limits=1)
    out = guard.tick()["autoscale"]
    assert out["decision"] == "down" and out["rate_limits"] == 1, out
    assert out["target"] == 32 and out["clean_streak"] == 0, out
    assert "rate-limit error is bad" in out["why"], out


def test_a_share_between_the_threshold_and_twice_it_holds(swarm):
    """4 of 60 (6.7 %): not clean, not clearly bad -- the size holds and the
    clean streak starts over, so the next clean interval does not grow it."""
    _start(swarm)
    swarm["seed"](_LIVE, clean=1)
    _interval(swarm, records=60, stalls=4)
    out = guard.tick()["autoscale"]
    assert out["decision"] == "hold" and out["target"] == _LIVE, out
    assert out["clean_streak"] == 0, out


def test_a_single_stall_in_a_small_sample_is_still_bad(swarm):
    """1 of 10 records: too few to be a share, so the old rule applies."""
    _start(swarm)
    _interval(swarm, records=10, stalls=1)
    out = guard.tick()["autoscale"]
    assert out["decision"] == "down" and out["target"] == 32, out
    assert "fewer than 20 records" in out["why"], out


def test_a_zero_threshold_restores_the_any_stall_rule(swarm):
    """``stall_share_max: 0`` is the previous behaviour: one stall in 60 is a
    step down."""
    _start(swarm, stall_share_max=0)
    _interval(swarm, records=60, stalls=1)
    out = guard.tick()["autoscale"]
    assert out["decision"] == "down" and out["target"] == 32, out

"""Each quota caller keeps its own policy: clamp vs reject, 65 min vs 25 h.

The parser moved to ``transport_retry.parse_quota_reset`` and the three
callers became thin: the hourly one clamps a reset further out than its
65-minute window to that edge, the daily one clamps to 25 hours, and the
swarm one REJECTS a reset further out than a day and an hour instead of
clamping (a stage that waited 25 h on a clock-skewed proxy answer would
sleep through its own deadline). Those differences are arguments now, and
this file pins them so the consolidation did not quietly flatten one into
another.

Every test here except the last is a CONTROL: it passes on the base and on
the branch, because it pins behaviour that the move had to preserve. The
last one (a garbled count field) is a DERIVED behaviour difference the
consolidation introduced: the daily copy now tolerates what the owner always
tolerated, and that test is red on the base for exactly that reason.
"""
from __future__ import annotations

import datetime
import time

import pytest

EPOCH = datetime.datetime(2026, 12, 24, 12, 0,
                          tzinfo=datetime.timezone.utc).timestamp()
RESET_T = datetime.datetime(2026, 12, 24, 13, 0,
                            tzinfo=datetime.timezone.utc).timestamp()

_HOURLY_HEAD = ("Hourly token quota exceeded: 7,000,000 / 6,000,000 free "
                "tokens used. ")


def test_the_hourly_parser_clamps_a_far_reset_to_65_minutes():
    from delfin.agent.transport_retry import _quota_429_reset
    got = _quota_429_reset(
        _HOURLY_HEAD + "Quota resets at 2026-12-26 00:00 UTC.", now=EPOCH)
    assert got is not None, "a far hourly reset parses, then clamps"
    assert got[0] == EPOCH + 65 * 60, got


def test_the_daily_parser_clamps_a_far_reset_to_25_hours():
    from delfin.agent.daily_quota import parse_daily_429
    body = ("429 Daily request quota exceeded: 2,001 / 2,000 requests "
            "today. Quota resets at 2026-12-26 00:00 UTC.")
    got = parse_daily_429(body, now=EPOCH)
    assert got is not None, "a far daily reset parses, then clamps"
    assert got[0] == EPOCH + 25 * 3600.0, got
    assert (got[1], got[2]) == (2001, 2000), got


def test_the_swarm_parser_rejects_a_reset_beyond_25_hours():
    """Not clamped: the stage must not sleep 25 h on a stale proxy answer."""
    from delfin.agent.swarm.quota_wait import quota_reset_wait_s
    body = ("HTTP 429 Daily request quota exceeded. Quota resets at "
            "2026-12-26 12:00 UTC")            # 48 h out
    clock = time.time
    time.time = lambda: EPOCH
    try:
        assert quota_reset_wait_s(body, log_age_s=0.0) is None
    finally:
        time.time = clock


def test_the_swarm_parser_counts_relative_seconds_from_the_logs_age():
    from delfin.agent.swarm.quota_wait import quota_reset_wait_s
    body = ("HTTP 429 Daily request quota exceeded. Quota resets in 3600s")
    clock = time.time
    time.time = lambda: EPOCH
    try:
        got = quota_reset_wait_s(body, log_age_s=1000.0)
    finally:
        time.time = clock
    assert got == pytest.approx(2600.0), got


def test_the_swarm_parser_never_answers_a_negative_wait():
    """A reset already past answers 0.0 (stay quiet for no time), not None:
    the stage keys on ``None`` meaning 'no reset stated'."""
    from delfin.agent.swarm.quota_wait import quota_reset_wait_s
    body = ("HTTP 429 Daily request quota exceeded. Quota resets at "
            "2026-12-24 11:00 UTC")
    clock = time.time
    time.time = lambda: EPOCH
    try:
        got = quota_reset_wait_s(body, log_age_s=0.0)
    finally:
        time.time = clock
    assert got == 0.0, got


def test_the_daily_parser_ignores_a_body_without_its_marker():
    from delfin.agent.daily_quota import parse_daily_429
    assert parse_daily_429(
        _HOURLY_HEAD + "Quota resets in 300s.", now=EPOCH) is None


def test_the_hourly_parser_ignores_a_plain_rate_limit_body():
    from delfin.agent.transport_retry import _quota_429_reset
    assert _quota_429_reset(
        "429 Too Many Requests: per-minute rate limit reached, retry in 30s.",
        now=EPOCH) is None


def test_an_unknown_over_wait_policy_is_a_caller_bug_not_a_body():
    """A misspelt ``over_wait`` raises instead of silently clamping/rejecting.

    The policy is the caller's argument, not body text: a typo would flip
    the swarm's reject into a clamp (or the reverse) with nothing to say
    so. The owner refuses an unknown policy with ValueError. RED on the base
    (``transport_retry.parse_quota_reset`` does not exist there).
    """
    from delfin.agent.transport_retry import parse_quota_reset
    with pytest.raises(ValueError, match="over_wait"):
        parse_quota_reset("Quota resets in 30s.", marker="", max_wait_s=60.0,
                          over_wait="c1amp", now=EPOCH)


def test_the_swarm_parser_accepts_a_reset_exactly_at_25_hours():
    """The reject threshold is strictly BEYOND 25 h: at exactly 25 h the
    stated reset is honoured (a ``>`` boundary, not ``>=``)."""
    from delfin.agent.swarm.quota_wait import quota_reset_wait_s
    body = ("HTTP 429 Daily request quota exceeded. Quota resets at "
            "2026-12-25 13:00 UTC")           # exactly 25 h after EPOCH
    clock = time.time
    time.time = lambda: EPOCH
    try:
        got = quota_reset_wait_s(body, log_age_s=0.0)
    finally:
        time.time = clock
    assert got == pytest.approx(25 * 3600.0), got


def test_a_garbled_count_field_does_not_discard_the_stated_reset():
    """A body whose count field is not a number still states its reset.

    The hourly copy has always survived this (its count extraction has its
    own ``except ValueError``); the daily copy let the ValueError reach its
    outer ``except Exception: return None``, so one malformed count threw
    away a perfectly good reset instant and the counter correction with it.
    After the merge the daily caller keeps the owner's tolerance: the
    instant is read, the counts fall back to 0 (which ``correct_from_429``
    treats as "nothing stated"). RED on the base for the daily half.
    """
    from delfin.agent.daily_quota import parse_daily_429
    from delfin.agent.transport_retry import _quota_429_reset

    hook = ("Hourly token quota exceeded: 1.2.3 / 2.3.4 free tokens used. "
            "Quota resets at 2026-12-24 13:00 UTC.")
    assert _quota_429_reset(hook, now=EPOCH) == (RESET_T, 0, 0)

    daily = ("429 Daily request quota exceeded: 1.2.3 / 2.3.4 requests "
             "today. Quota resets at 2026-12-24 13:00 UTC.")
    got = parse_daily_429(daily, now=EPOCH)
    assert got == (RESET_T, 0, 0), got

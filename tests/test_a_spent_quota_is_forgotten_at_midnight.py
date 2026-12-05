"""A spent Stack Exchange quota is forgotten at the next UTC midnight.

Measured 2026-12-05 (PR #1070 review, reworked here): the spent quota was a
plain ``_SE_QUOTA_SPENT = True`` with no clock. Nothing ever cleared it, so one
zero-quota answer turned Stack Exchange off for the rest of a long-lived
process -- a dashboard or an agent session that ran over midnight lost the
source although the API's quota had reset (it is 300 requests a day per
address, reset at 00:00 UTC).

The clock is a seam (``search_sources._utc_now``), and these tests move it.
"""

from __future__ import annotations

import pytest

from delfin.agent import search_sources as ss

#: A fixed instant: 2026-12-05T12:00:00Z. The next UTC midnight is the 6th.
_NOON = 1796472000.0
_MIDNIGHT = 1796515200.0


@pytest.fixture(autouse=True)
def _fresh(monkeypatch):
    """No pause carried in from another test, and a clock two tests can move."""
    ss.forget_stackexchange_pause()
    yield
    ss.forget_stackexchange_pause()


def _move_clock(monkeypatch, value: float):
    """Set the module's UTC clock, whether or not the seam exists yet.

    ``raising=False`` is deliberate: on a tree without the seam the attribute
    is attached but nothing reads it, so the test fails on the QUOTA behaviour
    (which is what it is about) rather than on a missing symbol.
    """
    monkeypatch.setattr(ss, "_utc_now", lambda: value, raising=False)


def test_a_spent_quota_is_held_until_the_next_midnight(monkeypatch):
    """The mechanism: an answer with no quota left pauses the API."""
    _move_clock(monkeypatch, _NOON)
    ss._note_se_answer("unix", {"quota_remaining": 0})
    paused = ss.stack_exchange_paused()
    assert paused, "a spent quota must pause the API"
    assert "quota is spent" in paused, paused


def test_a_spent_quota_is_forgotten_after_the_utc_midnight(monkeypatch):
    """RED on the base: the flag never expired, so this stayed paused for the
    life of the process. The next day's first search may ask again."""
    _move_clock(monkeypatch, _NOON)
    ss._note_se_answer("unix", {"quota_remaining": 0})
    assert ss.stack_exchange_paused(), "control: it must be paused before the reset"

    _move_clock(monkeypatch, _MIDNIGHT + 1.0)
    assert ss.stack_exchange_paused() is None, (
        "the quota was still held after the UTC midnight that resets it")


def test_one_second_before_midnight_it_is_still_paused(monkeypatch):
    """The boundary, so the test above is not passing on an unrelated clear:
    at 23:59:59 UTC the day's quota is still spent."""
    _move_clock(monkeypatch, _NOON)
    ss._note_se_answer("unix", {"quota_remaining": 0})
    _move_clock(monkeypatch, _MIDNIGHT - 1.0)
    assert ss.stack_exchange_paused(), "the quota reset before the UTC day ended"


def test_the_reset_is_the_next_midnight_and_not_a_flat_day(monkeypatch):
    """The reset is aligned to UTC and not to ``now + 24 h``: asked at 23:00
    UTC, the quota comes back at 00:00 UTC -- one hour later, not one day."""
    late = _MIDNIGHT - 3600.0                       # 2026-12-05T23:00:00Z
    _move_clock(monkeypatch, late)
    ss._note_se_answer("unix", {"quota_remaining": 0})
    assert ss.stack_exchange_paused(), "control: a spent quota pauses the API"
    _move_clock(monkeypatch, _MIDNIGHT + 1.0)
    assert ss.stack_exchange_paused() is None, (
        "the reset waited a whole day instead of for the next UTC midnight")


def test_quota_left_does_not_pause_anything(monkeypatch):
    """The control for the whole mechanism: a normal answer records nothing."""
    _move_clock(monkeypatch, _NOON)
    ss._note_se_answer("unix", {"quota_remaining": 290})
    assert ss.stack_exchange_paused() is None
    _move_clock(monkeypatch, _MIDNIGHT + 1.0)
    assert ss.stack_exchange_paused() is None


def test_a_backoff_is_unaffected_by_the_midnight(monkeypatch):
    """A ``backoff`` is the server saying "not yet", in its own seconds -- it
    is not the daily quota and must not be cleared by the midnight. The
    monotonic clock (which the backoff uses) is left alone here; only the UTC
    wall clock moves."""
    _move_clock(monkeypatch, _NOON)
    ss._note_se_answer("unix", {"backoff": 3600, "error_name": "throttle_violation"})
    _move_clock(monkeypatch, _MIDNIGHT + 1.0)
    assert ss.stack_exchange_paused(), "a server backoff was cleared by the clock"


def test_forget_still_clears_everything(monkeypatch):
    """The explicit reset keeps working: a fresh key or a new day clears the
    pause regardless of the clock."""
    _move_clock(monkeypatch, _NOON)
    ss._note_se_answer("unix", {"quota_remaining": 0})
    assert ss.stack_exchange_paused()
    ss.forget_stackexchange_pause()
    assert ss.stack_exchange_paused() is None

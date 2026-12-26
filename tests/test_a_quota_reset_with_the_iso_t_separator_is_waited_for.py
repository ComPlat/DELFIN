"""An ISO-8601 reset stamp ('resets at 2026-12-03T08:00 UTC') is waited for.

The stage's quota hold (delfin/agent/swarm/quota_wait.py, 2026-12-03 S2)
reads the reset an endpoint states out of a 429. Its regex admits BOTH
separators between date and time (``[ T]``), but the strptime format it
parses with carries a hard space -- so an ISO-8601 'T' stamp raised
ValueError, was swallowed as "no reset stated", and the stage fell back
to the flat 15-minute retry the module exists to prevent: the three
error resumes burned inside the outage. Measured on the base: a T stamp
returns None, a space stamp returns the seconds.
"""

from __future__ import annotations

import time

from delfin.agent.swarm.quota_wait import quota_reset_wait_s


def _stamp_in(hours: float) -> str:
    return time.strftime("%Y-%m-%d %H:%M",
                         time.gmtime(time.time() + hours * 3600))


def test_an_iso_t_separated_reset_stamp_is_waited_for():
    """The red case: the regex's own 'T' separator must parse."""
    stamp = _stamp_in(6).replace(" ", "T")
    err = f"HTTP 429 Daily request quota exceeded. Quota resets at {stamp} UTC"
    wait = quota_reset_wait_s(err, log_age_s=1000.0)
    assert wait is not None, (
        "a T-separated ISO reset was discarded as 'no reset stated' -- "
        "the stage retries every 15 min inside the outage")
    assert 5.5 * 3600 < wait < 6.1 * 3600, wait


def test_a_space_separated_reset_stamp_still_parses():
    """Control, green on BOTH sides: the form that always worked."""
    err = (f"HTTP 429 Daily request quota exceeded. "
           f"Quota resets at {_stamp_in(6)} UTC")
    wait = quota_reset_wait_s(err, log_age_s=1000.0)
    assert wait is not None
    assert 5.5 * 3600 < wait < 6.1 * 3600, wait


def test_an_iso_stamp_with_seconds_parses():
    """The seconds form of the T separator: the regex takes it, the
    strptime format must too."""
    stamp = time.strftime("%Y-%m-%dT%H:%M:%S",
                          time.gmtime(time.time() + 3 * 3600))
    err = f"429 quota exceeded. Quota resets at {stamp} UTC"
    wait = quota_reset_wait_s(err, log_age_s=0.0)
    assert wait is not None
    assert 2.9 * 3600 < wait < 3.1 * 3600, wait


def test_an_error_that_names_no_reset_still_gets_none():
    """Control, green on BOTH sides: no reset stated -> None."""
    assert quota_reset_wait_s("HTTP 429 slow down", log_age_s=0.0) is None
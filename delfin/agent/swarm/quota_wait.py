"""How long a quota error asks the stage to stay quiet.

Extracted from ``swarm/stages.py`` unchanged (the size ratchet: the stage
module may not grow, and ``advance`` is at its own function ceiling). The
stage's error-resume path asks this before it spends one of its three
resumes: a daily quota that answers "resets at 08:00 UTC" must be waited
for, not retried every fifteen minutes until the budget is spent inside the
outage (2026-12-03 review, S2).
"""
from __future__ import annotations

import time

from ..transport_retry import (
    QUOTA_RESET_LENIENT_ABS_RE,
    QUOTA_RESET_LENIENT_REL_RES,
    parse_quota_reset,
)

#: The furthest reset the stage will wait for on a quota error's own word:
#: the quotas that state a reset are hourly or daily, so a reset further
#: out than a day and an hour is a clock skew or a stale proxy answer and
#: is not trusted -- the flat ``ERROR_RESUME_AFTER_S`` applies instead
#: (the same clamp rule ``api_client._quota_429_reset`` uses for hourly).
QUOTA_RESET_WAIT_MAX_S = 25 * 3600.0


def quota_reset_wait_s(error: str, log_age_s: float) -> float | None:
    """Seconds to stay quiet for a quota error that names its own reset
    (``429 ... quota ... resets at 2026-12-03 08:00 UTC`` / ``resets in
    1800 s``), or None when the error states none. The flat 15 min was the
    field finding (2026-12-03 review, S2): a daily quota that resets in six
    hours was retried every 15 minutes, burning all three error resumes
    inside the outage and holding the member as endpoint-failed for a
    capacity the endpoint had promised to return. Relative seconds count
    from the member's ending (the error answered then); an absolute stamp
    is read as UTC. A stated reset beyond a day and an hour is not trusted.
    """
    now = time.time()
    parsed = parse_quota_reset(
        error, marker="", max_wait_s=QUOTA_RESET_WAIT_MAX_S, over_wait="reject",
        now=now, relative_age_s=log_age_s,
        abs_re=QUOTA_RESET_LENIENT_ABS_RE,
        rel_res=QUOTA_RESET_LENIENT_REL_RES)
    if parsed is None:
        return None
    return max(0.0, parsed[0] - now)

"""How long a quota error asks the stage to stay quiet.

Extracted from ``swarm/stages.py`` unchanged (the size ratchet: the stage
module may not grow, and ``advance`` is at its own function ceiling). The
stage's error-resume path asks this before it spends one of its three
resumes: a daily quota that answers "resets at 08:00 UTC" must be waited
for, not retried every fifteen minutes until the budget is spent inside the
outage (2026-12-03 review, S2).
"""
from __future__ import annotations

import datetime
import re
import time

#: The furthest reset the stage will wait for on a quota error's own word:
#: the quotas that state a reset are hourly or daily, so a reset further
#: out than a day and an hour is a clock skew or a stale proxy answer and
#: is not trusted -- the flat ``ERROR_RESUME_AFTER_S`` applies instead
#: (the same clamp rule ``api_client._quota_429_reset`` uses for hourly).
QUOTA_RESET_WAIT_MAX_S = 25 * 3600.0

_QUOTA_RESET_ABS_RE = re.compile(
    r"quota.{0,80}?resets at\s+(\d{4}-\d{2}-\d{2}[ T]\d{2}:\d{2}(?::\d{2})?)"
    r"(?:\s*utc)?", re.IGNORECASE)
_QUOTA_RESET_REL_RE = re.compile(r"quota.{0,80}?resets in\s+(\d+)\s*s",
                                 re.IGNORECASE)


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
    t = (error or "")
    m = _QUOTA_RESET_ABS_RE.search(t)
    if m:
        stamp = m.group(1)
        fmt = ("%Y-%m-%d %H:%M" if len(stamp) == 16 else "%Y-%m-%d %H:%M:%S")
        try:
            dt = datetime.datetime.strptime(stamp, fmt).replace(
                tzinfo=datetime.timezone.utc)
        except ValueError:
            return None
        wait = dt.timestamp() - time.time()
    else:
        m = _QUOTA_RESET_REL_RE.search(t)
        if not m:
            return None
        wait = int(m.group(1)) - log_age_s
    if wait > QUOTA_RESET_WAIT_MAX_S:
        return None
    return max(0.0, wait)

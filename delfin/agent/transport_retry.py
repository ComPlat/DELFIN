"""Retry timing for the model transport: how long to wait, and when not to.

Moved verbatim (content-anchored, by script) from delfin/agent/api_client.py;
the old module re-exports these names so every existing import path keeps
working. This module imports stdlib only -- the dependency points the other
way, and importing it does not load api_client.

What lives here is the arithmetic a retry turns on, not the turn itself: the
transient backoff ladder, the server's own ``Retry-After`` (parsed, floored
and capped), the hourly token-quota reset, and the predicates that tell a
context-length refusal and an infrastructure outage apart from a real answer.
Each is a pure function of its argument and the environment, which is what
makes them separable from the client that uses them.
"""
from __future__ import annotations

import datetime
import os
import re
import time
from email.utils import parsedate_to_datetime
from typing import Any, Optional

def _env_count(name: str, default: int) -> int:
    """A non-negative integer from env ``name``, else ``default``.

    Read at import: a value that is no count (``abc``, ``-1``) keeps the
    default with a warning instead of failing the import of the agent."""
    raw = str(os.environ.get(name) or "").strip()
    if not raw:
        return default
    try:
        value = int(raw)
    except ValueError:
        value = -1
    if value < 0:
        import logging
        logging.getLogger(__name__).warning(
            "%s=%r is not a non-negative integer; using %d",
            name, raw, default)
        return default
    return value


_RETRY_AFTER_MAX_S = 300.0

_RETRY_AFTER_MIN_S = 1.0

def _retry_after_stated_seconds(exc: Any, *, now: float | None = None
                                ) -> Optional[float]:
    """What the server asked for, in seconds, with no ceiling applied.

    Input: the exception a failed request raised. Output: the wait the
    SERVER asked for, floored at _RETRY_AFTER_MIN_S but NOT capped, or
    None when there is no usable header.

    The two callers want different things from the same number, and the
    difference matters: :func:`_retry_after_seconds` wants a wait it is
    willing to sleep, while :func:`_retry_after_outlasts_patience` wants
    to know that the stated wait is longer than that. Parsing it once
    keeps the two from disagreeing about what the header said.

    Why read it at all: the backoff ladder is a guess made here, while
    Retry-After is the one number the service actually knows. On a shared
    research endpoint (Blablador, KIT) guessing long wastes the user's
    turn and guessing short adds load to something already struggling.

    Both forms RFC 9110 allows are accepted: delta-seconds, and an
    HTTP-date, which is resolved against *now*. A date in the past yields
    the floor rather than a negative wait.

    Never raises and never trusts: an exception that carries no response,
    no headers, or a header that is not a number or a date, answers None,
    and the caller falls back to the ladder. A quota 429 is NOT handled
    here -- that one carries its own reset (``_quota_429_reset``) and
    parks the run until it, which is a different and longer decision.
    """
    try:
        response = getattr(exc, "response", None)
        headers = getattr(response, "headers", None)
        if headers is None:
            return None
        raw = headers.get("retry-after") or headers.get("Retry-After")
    except Exception:
        return None
    if raw is None:
        return None
    text = str(raw).strip()
    if not text:
        return None
    seconds: Optional[float] = None
    try:
        seconds = float(text)
    except ValueError:
        try:
            from email.utils import parsedate_to_datetime
            when = parsedate_to_datetime(text)
        except Exception:
            return None
        if when is None:
            return None
        try:
            import datetime as _dt
            if when.tzinfo is None:
                when = when.replace(tzinfo=_dt.timezone.utc)
            seconds = when.timestamp() - (now if now is not None
                                          else time.time())
        except Exception:
            return None
    if seconds is None or seconds != seconds:          # NaN
        return None
    return max(_RETRY_AFTER_MIN_S, float(seconds))

def _retry_after_seconds(exc: Any, *, now: float | None = None
                         ) -> Optional[float]:
    """A Retry-After this client is willing to sleep, or None.

    None means "no usable number, let the ladder decide" -- including a
    stated wait beyond _RETRY_AFTER_MAX_S, because a turn that sleeps for
    half an hour is indistinguishable from a hang. A caller that retries
    on None must first ask :func:`_retry_after_outlasts_patience`,
    since retrying SOONER than the server asked is the one response that
    makes a rate limit worse.
    """
    seconds = _retry_after_stated_seconds(exc, now=now)
    if seconds is None or seconds > _RETRY_AFTER_MAX_S:
        return None
    return seconds

def _retry_after_outlasts_patience(exc: Any, *, now: float | None = None
                                   ) -> Optional[float]:
    """The stated wait when it is longer than we will sleep, else None.

    Such a wait must end the attempt rather than shorten it. Blablador's
    documented behaviour is the case that makes this concrete: exceeding
    a per-minute limit blocks that model for 60 s, and EVERY further
    violation doubles the block, to a maximum of 3600 s. The ladder's
    longest step is 240 s, so a 20-minute block would be retried into
    four times, each retry a fresh violation -- turning a 20-minute block
    into an hour. The ladder is built for a proxy hiccup, where retrying
    is free; against a counter that punishes retries it is the wrong
    instrument.

    Returns the number so the caller can name it: a person told "the
    service asked for 18 minutes" can decide, while an unexplained
    failure after four silent retries tells them nothing.
    """
    seconds = _retry_after_stated_seconds(exc, now=now)
    if seconds is not None and seconds > _RETRY_AFTER_MAX_S:
        return seconds
    return None

def _transient_retry_delay(attempt: int) -> float:
    """Seconds to wait before transient-retry ``attempt`` (1-based).

    The first three stay short (1.5, 3, 6 s: a proxy hiccup); later ones
    back off to minutes (30, 60, 120, 240 s, then 240) with +-20 % jitter, so
    a KIT outage of ~8 minutes is ridden out instead of ending the turn.
    Measured 2026-11-06/07: 504/503 bursts of several minutes ended dozens of
    unattended sessions after the old 1.5/3/6 s schedule (10.5 s in total).
    ``DELFIN_STREAM_RETRY_DELAY_SCALE`` scales the wait (the test suite sets 0).
    """
    import random
    base = (1.5, 3.0, 6.0, 30.0, 60.0, 120.0, 240.0)
    d = base[attempt - 1] if attempt <= len(base) else base[-1]
    if attempt > 3:
        d *= random.uniform(0.8, 1.2)
    try:
        scale = float(os.environ.get("DELFIN_STREAM_RETRY_DELAY_SCALE", "1"))
    except ValueError:
        scale = 1.0
    return max(0.0, d * scale)

_QUOTA_429_MARKER = "hourly token quota exceeded"

_QUOTA_RESET_MAX_S = 65 * 60

# The one copy of the quota-reset body patterns (2026-12-25). The strict
# forms read a 429 body that says ``quota resets at <time> utc`` with the
# ``utc`` word required; the lenient forms are the same wording as it
# survives in a member's log tail (a gap-tolerant prefix, ``utc`` optional).
_QUOTA_COUNTS_RE = re.compile(r"exceeded:\s*([\d,.\s]+)\s*/\s*([\d,.\s]+)")
_QUOTA_RESET_ABS_RE = re.compile(
    r"quota resets at\s+(\d{4}-\d{2}-\d{2}[ tT]\d{2}:\d{2}(?::\d{2})?)"
    r"\s*utc\b")
_QUOTA_RESET_REL_RES: tuple[re.Pattern[str], ...] = (
    re.compile(r"resets in\s+(\d+)\s*s"),
    re.compile(r"resets at\s+[^(]*\(in\s+(\d+)\s*s\)"),
)
QUOTA_RESET_LENIENT_ABS_RE = re.compile(
    r"quota.{0,80}?resets at\s+(\d{4}-\d{2}-\d{2}[ tT]\d{2}:\d{2}(?::\d{2})?)"
    r"(?:\s*utc)?")
QUOTA_RESET_LENIENT_REL_RES: tuple[re.Pattern[str], ...] = (
    re.compile(r"quota.{0,80}?resets in\s+(\d+)\s*s"),
)


def _quota_reset_stamp(stamp: str) -> float | None:
    """Epoch seconds (UTC) of a matched reset stamp, or None.

    The patterns accept both the space and the ISO ``T`` separator
    (``YYYY-MM-DD HH:MM`` / ``YYYY-MM-DDTHH:MM[:SS]``); strptime's space
    format parses the space only, so the separator is normalised here --
    once, for every caller. Matched text arrives lower-cased, so a ``t``
    is normalised too.
    """
    fmt = "%Y-%m-%d %H:%M" if len(stamp) == 16 else "%Y-%m-%d %H:%M:%S"
    try:
        dt = datetime.datetime.strptime(
            stamp.replace("T", " ").replace("t", " "), fmt).replace(
                tzinfo=datetime.timezone.utc)
    except ValueError:
        return None
    return dt.timestamp()


def parse_quota_reset(body: str, *, marker: str, max_wait_s: float,
                      over_wait: str = "clamp",
                      now: float | None = None,
                      relative_age_s: float = 0.0,
                      abs_re: re.Pattern[str] | None = None,
                      rel_res: tuple[re.Pattern[str], ...] | None = None,
                      ) -> tuple[float, int, int] | None:
    """Parse a quota 429's stated reset, or None.

    The ONE parser behind the hourly token quota (:func:`_quota_429_reset`),
    the daily request quota
    (:func:`delfin.agent.daily_quota.parse_daily_429`) and the swarm's
    quota wait (:func:`delfin.agent.swarm.quota_wait.quota_reset_wait_s`).
    Each caller passes its own differences as arguments instead of copying
    the mechanism: :data:`marker` (``""`` for no marker check),
    :data:`max_wait_s`, whether a reset further out is clamped to that edge
    (``over_wait="clamp"``) or rejected as untrusted (``over_wait="reject"``),
    and the pattern set (strict by default, :data:`relative_age_s` for how
    long ago a relative "in Ns" was written).

    Output: ``(reset_epoch_s, used, limit)`` when the body carries
    ``marker`` (if one is named) and a reset could be read, else ``None``.
    The reset instant prefers the absolute UTC time ("Quota resets at
    2026-11-09 22:00 UTC"); the relative "in Ns" is the fallback, because
    the absolute instant survives a stalled run's start-up delay while
    "in Ns" was measured the moment the endpoint answered.

    An unknown ``over_wait`` policy raises :class:`ValueError` -- a caller
    that misspells it is a bug, not a body the parser should shrug off.
    Everything the BODY can do (bad numbers, a stamp that is not a date,
    NUL or non-string input) answers ``None`` and never raises.
    """
    if over_wait not in ("clamp", "reject"):
        raise ValueError(f"unknown over_wait policy {over_wait!r}")
    try:
        low = str(body or "").lower()
        if marker and marker.lower() not in low:
            return None
        t_now = float(now if now is not None else time.time())
        used = limit = 0
        try:
            m = _QUOTA_COUNTS_RE.search(low)
            if m:
                used = int(float(m.group(1).replace(",", "").replace(" ", "")))
                limit = int(float(m.group(2).replace(",", "").replace(" ", "")))
        except (ValueError, AttributeError):
            used = limit = 0
        reset = None
        m = (abs_re or _QUOTA_RESET_ABS_RE).search(low)
        if m:
            reset = _quota_reset_stamp(m.group(1))
        if reset is None:
            for rel_re in (rel_res if rel_res is not None
                           else _QUOTA_RESET_REL_RES):
                m = rel_re.search(low)
                if m:
                    try:
                        reset = t_now + int(m.group(1)) - float(relative_age_s)
                    except (ValueError, TypeError):
                        reset = None
                    break
        if reset is None:
            return None
        if over_wait == "reject":
            if reset > t_now + max_wait_s:
                return None
        else:
            # A clamp, not a branch: at the boundary ``reset == t_now + MAX``
            # the two forms are the same value, and a branch here is an
            # equivalent mutant the mutation gate cannot kill.
            reset = min(reset, t_now + max_wait_s)
        return (reset, used, limit)
    except Exception:
        return None


def _quota_429_reset(body: str, *, now: float | None = None
                     ) -> tuple[float, int, int] | None:
    """Parse the hourly token-quota 429's body, or None.

    Input: the exception's text (the body, whatever ``str(exc)`` embeds).
    Output: ``(reset_epoch_s, tokens_used, tokens_limit)`` when the body
    is a quota 429 whose reset could be read, else ``None`` -- and
    ``None`` for every NON-quota 429, so a plain per-minute rate limit
    keeps the transient backoff ladder.

    The reset instant prefers the absolute UTC time ("Quota resets at
    2026-11-09 22:00 UTC"); the relative "in Ns" is the fallback, because
    the absolute instant survives a stalled run's start-up delay while
    "in Ns" was measured the moment the endpoint answered. A reset further
    than :data:`_QUOTA_RESET_MAX_S` away is clamped to the window's edge:
    an hourly quota cannot reset further out than that. Never raises.
    """
    return parse_quota_reset(body, marker=_QUOTA_429_MARKER,
                             max_wait_s=_QUOTA_RESET_MAX_S, now=now)

_TRANSIENT_API_STATUS = frozenset({408, 409, 425, 429, 500, 502, 503, 504})

_INFRA_EXHAUSTION_MARKERS: tuple[str, ...] = (
    "operationalerror",
    "remaining connection slots",
    "too many connections",
    "connection pool",
    "sqlalche.me",
    "temporarily unavailable",
    # The gateway saying its OWN connection to the model server failed
    # (Open WebUI in front of the KIT endpoint, measured 2026-09-21: the
    # turn died on this 400 and the session stood 24 minutes at its
    # prompt). A chat request cannot be malformed into this message.
    "server connection error",
    # The proxy's connection to vLLM broke off mid-response (litellm
    # "Response payload is not completed" / aiohttp TransferEncodingError),
    # and the litellm router's cooldown while every deployment of a model
    # is down. Both measured 2026-09-25 on kit.glm-5.3, ending turns of
    # four supervised sessions; neither can be caused by the request.
    "response payload is not completed",
    "transferencodingerror",
    "no deployments available for selected model",
    # Measured 2026-11-03: the same proxy fault reported with the
    # completion marker spelled differently ("payload not completed",
    # no "is") inside a 400 whose body is a bare
    # litellm.APIConnectionError. The exception name in the body says
    # the CONNECTION failed; a chat request cannot cause it.
    "apiconnectionerror",
    "response payload not completed",
)

_MODEL_UNAVAILABLE_PHRASES = (
    "is temporarily unavailable",
    "is currently unavailable",
    "is temporarily down",
    "is not available"
)

_CONTEXT_LENGTH_HINTS = (
    "context_length_exceeded", "context length exceeded",
    "maximum context length", "reduce the length", "too many tokens",
    "exceeds the maximum", "prompt is too long", "input is too long"
)

def _is_context_length_error(exc: Exception) -> bool:
    """Whether an API error means the request exceeded the model's context
    window. Such a 400 is deterministic (retrying the identical request just
    fails again), so instead of crashing the turn we end it cleanly and let the
    engine compact before the next turn."""
    msg = str(exc).lower()
    if any(h in msg for h in _CONTEXT_LENGTH_HINTS):
        return True
    name = type(exc).__name__.lower()
    return "contextwindow" in name or "contextlength" in name

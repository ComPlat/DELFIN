"""Per-provider DAILY request quota, shared by every DELFIN process.

Field cases 2026-12-01 and 12-02: the KIT toolbox allows 2,000 requests
per day per key (reset 00:00 UTC). With several KIT seats the quota was
gone by mid-morning; after that every KIT member died at its FIRST request
with HTTP 429 "Daily request quota exceeded: 2,001 / 2,000 requests today.
Quota resets at <time>", and nothing in DELFIN knew the key was spent:
members kept starting, kept dying, and (before w98) were marked final with
zero work.

This module keeps one counter per provider key in the SERVICE runtime
directory -- the same directory and the same flock discipline the endpoint
concurrency gate uses (endpoint_gate.py), so every DELFIN process of the
account shares one count, not one per process. Three consumers:

* the round loop in api_client counts every outgoing request (``count``)
  and, on a daily-quota 429, corrects the count from the endpoint's own
  numbers (``correct_from_429``) and waits the reset out;
* the swarm's start path refuses a NEW member whose provider is below its
  reserve (``can_start``) -- a member already running is never touched;
* ``wave status`` shows the hold (``status_lines``).

The counter is advisory bookkeeping of an EXTERNAL limit: the endpoint is
always the authority. That is why a 429 corrects the local count instead
of the other way around, and why a missing or broken counter never stops
a request -- it fails open, like the endpoint gate itself.
"""

from __future__ import annotations

import datetime
import errno
import json
import os
import re
import time
from pathlib import Path
from typing import Optional

# The provider defaults the field cases measured: KIT, 2,000 requests per
# day, reset 00:00 UTC. Settings (``agent.daily_quota``) override per
# provider; a provider absent from settings and from here is untracked.
DEFAULT_DAILY_QUOTAS = {"kit": {"limit": 2000, "reset_utc": "00:00"}}

# The tick will not START a new member on a provider whose remaining
# requests for the day are below this fraction of the limit: the last
# requests belong to the members already running, so they can finish
# instead of the whole swarm dying at 2,001/2,000 together.
DEFAULT_RESERVE_FRACTION = 0.10

# A 429 may state a reset further out than the end of "today" by clock
# skew; clamp waits to 24 h + this margin so a nonsense stamp cannot park
# a member for a week.
_MAX_WAIT_S = 24 * 3600.0 + 3600.0

_STATE_LOCK_TIMEOUT_S = 5.0

# The verbatim marker of the KIT daily request quota (lower-cased compare).
# The HOURLY token quota's marker ("hourly token quota exceeded",
# api_client._QUOTA_429_MARKER) is a different body and must not match.
DAILY_QUOTA_429_MARKER = "daily request quota exceeded"


def root_dir() -> Optional[Path]:
    """The directory the counters live in, or None when there is none.

    The service runtime directory is shared by every DELFIN process of the
    user on this host -- that sharing is the whole point (same source as
    endpoint_gate.gate_root). An unsafe or missing rundir disables the
    counter rather than failing the request.
    """
    try:
        from .service.rundir import ensure_runtime_dir
        return ensure_runtime_dir() / "daily_quota"
    except Exception:
        return None


def _provider_key(provider: str, base_url: str = "") -> str:
    """The key one counter is shared under: the provider name, lower-cased.

    A provider name is empty when the caller only knows the URL: the
    toolbox URL maps to "kit" (the field case is a per-key limit on the
    KIT gateway), anything else without a name is untracked (empty key).
    """
    name = (provider or "").strip().lower()
    if not name and base_url:
        # The SAME host rule api_client._infer_provider_from_base_url
        # uses: decide on the parsed host, never a substring of the whole
        # URL (a substring match once sent a foreign URL the KIT key).
        from urllib.parse import urlsplit
        try:
            parts = urlsplit(base_url.strip().lower()
                             if "://" in base_url else "http://" + base_url)
            host = (parts.hostname or "").rstrip(".")
            name = "kit" if (host == "kit.edu"
                             or host.endswith(".kit.edu")) else ""
        except ValueError:
            name = ""
    return "".join(c if c.isalnum() or c in "-._" else "_" for c in name)


def _settings_for(key: str) -> Optional[dict]:
    """``{"limit": int, "reset_utc": "HH:MM"}`` for one provider key, or
    None when the provider is untracked. Settings merge over the defaults;
    a broken settings file answers the defaults, never raises."""
    cfg = {k: dict(v) for k, v in DEFAULT_DAILY_QUOTAS.items()}
    try:
        from delfin.user_settings import load_settings
        raw = ((load_settings() or {}).get("agent") or {}).get("daily_quota")
        if isinstance(raw, dict):
            for name, entry in raw.items():
                if isinstance(entry, dict):
                    cfg[str(name).strip().lower()] = {**cfg.get(
                        str(name).strip().lower(), {}), **entry}
    except Exception:
        pass
    entry = cfg.get(key)
    if not isinstance(entry, dict):
        return None
    try:
        limit = int(entry.get("limit", 0))
    except (TypeError, ValueError):
        return None
    if limit <= 0:
        # 0 or negative is the documented "off" switch for a provider.
        return None
    reset = str(entry.get("reset_utc") or "00:00")
    m = re.fullmatch(r"(\d{1,2}):(\d{2})", reset.strip())
    if not m or int(m.group(1)) > 23 or int(m.group(2)) > 59:
        reset = "00:00"
        hour, minute = 0, 0
    else:
        hour, minute = int(m.group(1)), int(m.group(2))
    return {"limit": limit, "reset_utc": f"{hour:02d}:{minute:02d}",
            "reset_hour": hour, "reset_minute": minute}


def _next_reset(now: float, hour: int, minute: int) -> float:
    """The next UTC instant with that clock time strictly after *now*."""
    when = datetime.datetime.fromtimestamp(now, tz=datetime.timezone.utc)
    candidate = when.replace(hour=hour, minute=minute, second=0,
                             microsecond=0)
    if candidate.timestamp() <= now:
        candidate += datetime.timedelta(days=1)
    return candidate.timestamp()


def _quota_day(now: float, hour: int, minute: int) -> str:
    """The label of the quota day containing *now*: the local-date part of
    the window that ends at the next reset. Shifting the clock back by the
    reset instant makes midnight of the shifted clock the real boundary."""
    shifted = datetime.datetime.fromtimestamp(
        now - (hour * 3600 + minute * 60), tz=datetime.timezone.utc)
    return shifted.strftime("%Y-%m-%d")


class _FileLock:
    """A blocking flock with a deadline (same discipline as endpoint_gate's
    state lock): the counter file is written by several processes."""

    def __init__(self, path: Path) -> None:
        self._path = path

    def __enter__(self) -> "_FileLock":
        import fcntl
        self._fd = os.open(str(self._path), os.O_RDWR | os.O_CREAT, 0o600)
        deadline = time.monotonic() + _STATE_LOCK_TIMEOUT_S
        while True:
            try:
                fcntl.flock(self._fd, fcntl.LOCK_EX | fcntl.LOCK_NB)
                return self
            except OSError as exc:
                if exc.errno not in (errno.EWOULDBLOCK, errno.EAGAIN,
                                     errno.EACCES):
                    os.close(self._fd)
                    raise
                if time.monotonic() >= deadline:
                    os.close(self._fd)
                    raise TimeoutError(f"state lock busy: {self._path}") from None
                time.sleep(0.02)

    def __exit__(self, *exc) -> None:
        import fcntl
        try:
            fcntl.flock(self._fd, fcntl.LOCK_UN)
        finally:
            os.close(self._fd)


def _dir_for(key: str) -> Optional[Path]:
    root = root_dir()
    if root is None or not key:
        return None
    try:
        d = root / key
        d.mkdir(parents=True, exist_ok=True)
        return d
    except OSError:
        return None


def _read_day(dirpath: Path) -> dict:
    try:
        raw = json.loads((dirpath / "day.json").read_text())
        return raw if isinstance(raw, dict) else {}
    except (OSError, ValueError):
        return {}


def _write_day(dirpath: Path, state: dict) -> None:
    """Atomically replace the counter file: a reader sees the old count or
    the new one, never a torn file (same as endpoint_gate._write_state)."""
    try:
        from . import state_paths
        state_paths.write_text_atomic(dirpath / "day.json",
                                      json.dumps(state, indent=2))
    except Exception:
        pass


def _roll(day: dict, now: float, cfg: dict) -> dict:
    """The counter as of *now*: a stored day older than the current quota
    day reads as zero, so the reset needs no scheduled job -- the first
    request after 00:00 (UTC) starts a new count by itself."""
    if day.get("day") != _quota_day(now, cfg["reset_hour"],
                                    cfg["reset_minute"]):
        return {"day": _quota_day(now, cfg["reset_hour"], cfg["reset_minute"]),
                "used": 0, "limit": cfg["limit"], "corrected": False}
    out = dict(day)
    # A settings change takes effect the same day; a 429 correction that
    # RAISED the limit above the settings value survives until the reset
    # (the endpoint is the authority for the day it stated it for).
    if not out.get("corrected"):
        out["limit"] = cfg["limit"]
    out.setdefault("used", 0)
    return out


def snapshot(provider: str, base_url: str = "",
             now: float | None = None) -> Optional[dict]:
    """``{"used", "limit", "reset_epoch", "remaining", "provider"}`` for
    one provider right now, or None when it is untracked. Reads only --
    no count is taken. Never raises."""
    try:
        key = _provider_key(provider, base_url)
        if not key:
            return None
        cfg = _settings_for(key)
        if cfg is None:
            return None
        dirpath = _dir_for(key)
        if dirpath is None:
            return None
        t_now = time.time() if now is None else float(now)
        with _FileLock(dirpath / "state.lock"):
            day = _roll(_read_day(dirpath), t_now, cfg)
        limit = int(day.get("limit") or cfg["limit"])
        used = int(day.get("used") or 0)
        return {"provider": key, "used": used, "limit": limit,
                "remaining": max(0, limit - used),
                "reset_epoch": _next_reset(t_now, cfg["reset_hour"],
                                           cfg["reset_minute"])}
    except Exception:
        return None


def count(provider: str, base_url: str = "", n: int = 1,
          now: float | None = None) -> Optional[int]:
    """Add ``n`` requests to today's counter and return the new used count
    (None when untracked). Called once per outgoing request from the round
    loop; it must never break a request, so every failure answers None."""
    try:
        key = _provider_key(provider, base_url)
        if not key:
            return None
        cfg = _settings_for(key)
        if cfg is None:
            return None
        dirpath = _dir_for(key)
        if dirpath is None:
            return None
        t_now = time.time() if now is None else float(now)
        with _FileLock(dirpath / "state.lock"):
            day = _roll(_read_day(dirpath), t_now, cfg)
            day["used"] = int(day.get("used") or 0) + int(n)
            day["limit"] = int(day.get("limit") or cfg["limit"])
            _write_day(dirpath, day)
        return int(day["used"])
    except Exception:
        return None


def correct_from_429(provider: str, base_url: str = "", body: str = "",
                     now: float | None = None) -> Optional[dict]:
    """Adopt the numbers an endpoint's daily-429 body states.

    The body carries the endpoint's own count ("2,001 / 2,000 requests
    today") -- the local count can only be behind it (requests other
    processes made were counted here, requests another account holder made
    were not). The used count moves UP to what the endpoint says, never
    down; the limit follows it when the endpoint knows a higher one.
    Returns the corrected snapshot, or None when the body is no daily-429.
    """
    parsed = parse_daily_429(body, now=now)
    if parsed is None:
        return None
    try:
        key = _provider_key(provider, base_url)
        if not key:
            return None
        cfg = _settings_for(key)
        if cfg is None:
            return None
        dirpath = _dir_for(key)
        if dirpath is None:
            return None
        t_now = time.time() if now is None else float(now)
        reset_said, used_said, limit_said = parsed
        with _FileLock(dirpath / "state.lock"):
            day = _roll(_read_day(dirpath), t_now, cfg)
            day["used"] = max(int(day.get("used") or 0), used_said)
            day["limit"] = max(int(day.get("limit") or cfg["limit"]),
                               limit_said, day["used"])
            day["corrected"] = True
            _write_day(dirpath, day)
        return {"provider": key, "used": day["used"], "limit": day["limit"],
                "remaining": max(0, day["limit"] - day["used"]),
                "reset_epoch": reset_said}
    except Exception:
        return None


def parse_daily_429(body: str, *,
                    now: float | None = None) -> Optional[tuple]:
    """``(reset_epoch, used, limit)`` from a daily-request-quota 429 body,
    or None when the body is not one. Never raises.

    The KIT body (measured 2026-12-01)::

        Daily request quota exceeded: 2,001 / 2,000 requests today.
        Quota resets at 2026-12-04 00:00 UTC (in 43251s).

    The absolute instant wins over the relative one (a stalled run's retry
    must not re-arm a shorter wait), the relative one is the fallback;
    either way the wait is clamped to :data:`_MAX_WAIT_S` -- the hourly
    parser's 65-minute clamp must NOT be reused here, a daily reset can
    honestly be almost 24 hours away.
    """
    try:
        text = str(body or "")
        low = text.lower()
        if DAILY_QUOTA_429_MARKER not in low:
            return None
        t_now = float(now if now is not None else time.time())
        used = limit = 0
        m = re.search(r"exceeded:\s*([\d,.\s]+)\s*/\s*([\d,.\s]+)", low)
        if m:
            used = int(float(m.group(1).replace(",", "").replace(" ", "")))
            limit = int(float(m.group(2).replace(",", "").replace(" ", "")))
        reset = None
        m = re.search(r"quota resets at\s+(\d{4}-\d{2}-\d{2}[ T]"
                      r"\d{2}:\d{2}(?::\d{2})?)\s*utc\b", low)
        if m:
            stamp = m.group(1)
            fmt = ("%Y-%m-%d %H:%M" if len(stamp) == 16
                   else "%Y-%m-%d %H:%M:%S")
            dt = datetime.datetime.strptime(stamp, fmt).replace(
                tzinfo=datetime.timezone.utc)
            reset = dt.timestamp()
        if reset is None:
            m = re.search(r"resets in\s+(\d+)\s*s", low)
            if not m:
                m = re.search(r"resets at\s+[^(]*\(in\s+(\d+)\s*s\)", low)
            if m:
                reset = t_now + int(m.group(1))
        if reset is None:
            return None
        if reset > t_now + _MAX_WAIT_S:
            reset = t_now + _MAX_WAIT_S
        return (reset, used, limit)
    except Exception:
        return None


def _reserve_fraction() -> float:
    """``agent.swarm.daily_quota_reserve`` (fraction of the daily limit a
    provider keeps for the members already running). Outside [0, 0.9] or
    broken -> the default; 0 turns the reserve off (starts never held)."""
    frac = DEFAULT_RESERVE_FRACTION
    try:
        from delfin.user_settings import load_settings
        raw = ((load_settings() or {}).get("agent") or {}).get(
            "swarm", {}).get("daily_quota_reserve")
        if isinstance(raw, (int, float)) and not isinstance(raw, bool):
            if 0.0 <= float(raw) <= 0.9:
                frac = float(raw)
    except Exception:
        pass
    return frac


def can_start(provider: str, base_url: str = "",
              now: float | None = None) -> tuple[bool, str]:
    """May a NEW member start on this provider within today's quota?

    ``(True, "")`` when the provider is untracked or still has more than
    the reserve left; ``(False, reason)`` when the remaining requests for
    today are at or below ``reserve_fraction * limit`` -- the reason names
    used/limit and the reset so every door (the tick, the CLI, an
    orchestrator) can say the same sentence. Members already running are
    not this function's question and are never stopped by it.
    """
    snap = snapshot(provider, base_url, now=now)
    if snap is None:
        return (True, "")
    frac = _reserve_fraction()
    if frac <= 0.0:
        return (True, "")
    reserve = max(1, int(round(frac * snap["limit"])))
    if snap["remaining"] > reserve:
        return (True, "")
    when = datetime.datetime.fromtimestamp(
        snap["reset_epoch"], tz=datetime.timezone.utc).strftime(
        "%Y-%m-%d %H:%M UTC")
    return (False, f"daily request quota: {snap['used']}/{snap['limit']} "
                   f"used, reserve {reserve} left for running members, "
                   f"resets at {when}")


def status_lines(now: float | None = None) -> dict:
    """One line per provider with a daily quota that is below its reserve
    -- ``wave status`` shows these so a person sees WHY starts are held.
    Providers with quota left are silent (a status full of "fine" lines is
    noise); an untracked or unreachable counter answers {}."""
    out: dict = {}
    try:
        keys = set(DEFAULT_DAILY_QUOTAS)
        try:
            from delfin.user_settings import load_settings
            raw = ((load_settings() or {}).get("agent") or {}).get(
                "daily_quota")
            if isinstance(raw, dict):
                keys |= {str(k).strip().lower() for k in raw}
        except Exception:
            pass
        for key in sorted(keys):
            ok, why = can_start(key, now=now)
            if not ok:
                out[key] = why
    except Exception:
        return {}
    return out

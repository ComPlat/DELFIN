"""Pause-until gates: one registry for "not before this instant".

A pause-until gate maps a key to the monotonic instant after which that key
may be asked again. Two modules built their own copy of it: the literature
source cooldown after an HTTP 429 (``scholarly_sources._COOLDOWN``) and the
Stack Exchange backoff (``search_sources._SE_BACKOFF_UNTIL``). The Stack
Exchange copy also paused every site through the ``""`` key on a
``throttle_violation``, and its lookup took the site entry first: an EXPIRED
per-site entry then masked an ACTIVE global pause, so the site was asked
again during the backoff. That is why the lookup here takes the LATER of the
key's entry and the global one, and why there is one place for the dict.

Pacing (a minimum interval between requests) and concurrency (a semaphore)
are different mechanisms and are not this: ``source_apis._rate_limit``,
``source_apis._HostSlot`` and ``endpoint_gate.EndpointGate`` stay where they
are.
"""
from __future__ import annotations

import threading
import time

#: The key that pauses every key in a registry: Stack Exchange's
#: ``throttle_violation`` pauses the whole API, not one site.
ALL_KEYS = ""


class PauseRegistry:
    """``{key -> monotonic until}`` with a lock and a global entry.

    The lookup takes the LATER of the key's own entry and the global one
    (``ALL_KEYS``), and expired entries are pruned on sight: an entry in the
    past suppresses nothing, and keeping it is what made the old
    ``get(site) or get("")`` lookup mask an active global pause with a stale
    per-site one. Every read and write takes the lock; callers run their
    searches in thread pools, so the dict is never touched unlocked.
    """

    def __init__(self) -> None:
        self._until: dict[str, float] = {}
        self._lock = threading.Lock()

    def _later_of(self, key: str, at: float) -> float:
        """The later of the key's own entry and the global one, at instant
        ``at`` -- pruning either entry the instant has arrived at. One body
        for every lookup, so the max-of-key-and-global rule is written once.
        """
        own = self._until.get(key, 0.0)
        every = self._until.get(ALL_KEYS, 0.0)
        if own <= at:
            self._until.pop(key, None)
        if every <= at:
            self._until.pop(ALL_KEYS, None)
        return max(own, every)

    def until(self, key: str = "", now: float | None = None) -> float:
        """The latest instant *key* may not be asked, 0.0 when never paused.

        The later of *key*'s own entry and the global entry: an expired
        per-key entry must never hide an active global pause. Entries already
        in the past are dropped on sight, so a long-lived process does not
        accumulate one stale entry per site it ever asked.
        """
        at = time.monotonic() if now is None else now
        with self._lock:
            return self._later_of(key, at)

    def pause_until(self, key: str, until: float) -> None:
        """Pause *key* until the monotonic instant *until* (never shorter)."""
        with self._lock:
            self._until[key] = max(self._until.get(key, 0.0), float(until))

    def pause_for(self, key: str, seconds: float) -> None:
        """Pause *key* for *seconds* from now."""
        self.pause_until(key, time.monotonic() + float(seconds))

    def clear(self) -> None:
        """Forget every recorded pause."""
        with self._lock:
            self._until.clear()

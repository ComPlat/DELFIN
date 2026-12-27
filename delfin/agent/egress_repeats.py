"""Which refusals of the egress proxy are recorded: a repeated refusal of the
same local port in one session is answered, not recorded again.

Measured over every swarm run to 2026-12-27 (``swarm wave friction``):
92,162 refusal records "port 11434 is not allowed" from 511 members. The
members did not retry by hand: DELFIN's own code probes a local model server
(the dashboard's model list, ``model_capabilities``), and one command a
member ran to check a rendering met the refusal up to eight times -- each a
security event and a ``permission_denied`` in the member's stream.

The first refusal of a local port in a session is recorded as before and
carries the whole reason. Every repeat gets the same 403 with the same
reason and nothing is let through; it is COUNTED instead of recorded, and
the count is written once as ``egress_denied_repeats`` (host, port, count,
first and last time) when the session ends or the proxy closes
(:meth:`LocalPortRefusals.flush`), so the trail stays complete. A
port refusal of a host outside this machine and its local network is
recorded every time, as is every other refusal: only the one verdict that
cannot change within a session (the port is not in ``allowed_ports``) is
deduplicated. Keyed by ``id(perms)``: the proxy keeps the session's
permissions only as a weak reference, so the id is the session's handle.
"""
from __future__ import annotations

import ipaddress
import threading
import time

#: The head of a refused-port reason. ``EgressProxy.decide`` writes it and
#: :meth:`LocalPortRefusals.first` recognises it: the two read one string.
PORT_REFUSED = "blocked by DELFIN's egress proxy: port {port} is not allowed"


def local_host_key(host: str) -> str:
    """The key of a host on this machine or its local network, or "": every
    loopback spelling is "loopback", a private or link-local address literal
    is itself. A name is not resolved: only the loopback names count."""
    from .egress_proxy import _is_loopback   # the proxy's own loopback rule
    h = str(host or "").strip("[]").lower()
    if _is_loopback(h):
        return "loopback"
    try:
        ip = ipaddress.ip_address(h)
    except ValueError:
        return ""
    return h if (ip.is_private or ip.is_link_local) else ""


class LocalPortRefusals:
    """The local ports refused and recorded once, per session, with the
    repeats counted."""

    def __init__(self) -> None:
        # (id(perms), key, port) -> {host, port, count, first, last}
        self._seen: dict = {}
        self._lock = threading.Lock()

    def first(self, why: str, perms, host: str, port: int) -> bool:
        """Whether the refusal ``why`` of ``host:port`` is to be recorded:
        always, except a repeat of the same refused local port in the same
        session."""
        key = local_host_key(host)
        if not key or not str(why).startswith(PORT_REFUSED.format(port=port)):
            return True
        entry = (id(perms), key, int(port))
        now = time.time()
        with self._lock:
            row = self._seen.get(entry)
            if row is not None:
                row["count"] += 1
                row["last"] = now
                return False
            self._seen[entry] = {"host": str(host), "port": int(port),
                                 "count": 0, "first": now, "last": now}
        return True

    def flush(self, session: int | None = None) -> list[dict]:
        """The repeat counts of one session (``id(perms)``), or of every
        session when ``session`` is None, removed from the ledger: one dict
        ``{host, port, count, first, last}`` per local port refused again
        (``count`` = refusals after the recorded first one)."""
        with self._lock:
            keys = [k for k in self._seen if session is None or k[0] == session]
            rows = [self._seen.pop(k) for k in keys]
        return [r for r in rows if r["count"] > 0]


def describe(row: dict) -> str:
    """The security-log detail of one :meth:`LocalPortRefusals.flush` row."""
    stamp = lambda t: time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime(t))  # noqa: E731
    return (f"{row['host']}:{row['port']} refused {row['count']} more time(s) "
            f"after the recorded first refusal, {stamp(row['first'])} to "
            f"{stamp(row['last'])}; each repeat got the same 403")


def record(row: dict) -> None:
    """The security record of one :meth:`LocalPortRefusals.flush` row: not a
    new denial (``blocked=False`` keeps it out of the turn's denials)."""
    from .security_events import _record_security_event
    _record_security_event("egress_denied_repeats", "bash", describe(row),
                           blocked=False)

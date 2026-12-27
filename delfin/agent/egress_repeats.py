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
reason and nothing is let through; only the record is not written again. A
port refusal of a host outside this machine and its local network is
recorded every time, as is every other refusal: only the one verdict that
cannot change within a session (the port is not in ``allowed_ports``) is
deduplicated. Keyed by ``id(perms)``: the proxy keeps the session's
permissions only as a weak reference, so the id is the session's handle.
"""
from __future__ import annotations

import ipaddress
import threading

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
    """The local ports refused and recorded once, per session."""

    def __init__(self) -> None:
        self._seen: set = set()
        self._lock = threading.Lock()

    def first(self, why: str, perms, host: str, port: int) -> bool:
        """Whether the refusal ``why`` of ``host:port`` is to be recorded:
        always, except a repeat of the same refused local port in the same
        session."""
        key = local_host_key(host)
        if not key or not str(why).startswith(PORT_REFUSED.format(port=port)):
            return True
        entry = (id(perms), key, int(port))
        with self._lock:
            if entry in self._seen:
                return False
            self._seen.add(entry)
        return True

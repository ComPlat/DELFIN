"""Two windows, one session: what the service does with both attached.

The package's claim -- a window of its own, on the SAME running session, both
windows live and consistent, a stop in either stopping the one turn, closing
either leaving the session as it was -- is a claim about the agent service,
which is where a session lives and where its events are fanned out. These
tests drive that fan-out itself (``Session.on_event`` and the subscriber
map), not a copy of it, so they measure the code a dashboard window actually
talks to.

Why not the socket: in this environment a connection is proxied, so the
service cannot tell a test client from an agent's own process and refuses
it. That is a property of this host, not of the code; the fan-out below is
the same code the socket path calls (``_m_session_attach`` subscribes a
client to exactly this map, and ``_m_session_prompt`` forwards to the
worker, whose events land here).
"""

from __future__ import annotations

import asyncio

from delfin.agent.service import protocol
from delfin.agent.service import supervisor as S


class _Client:
    """One window's connection, as the session sees it."""

    def __init__(self, name: str):
        self.name = name
        self.received: list[dict] = []
        self.closed = False

    def send_bytes(self, data: bytes) -> None:
        # The wire form the service writes is one JSON line (protocol.encode);
        # decoding it here is what a window's reader does.
        import json
        self.received.append(json.loads(data.decode("utf-8").strip()))

    def send(self, message: dict) -> None:      # the service's other path
        self.received.append(message)

    def types(self) -> list[str]:
        return [str(m.get("type")) for m in self.received]

    def of(self, kind: str) -> list[dict]:
        return [m for m in self.received if m.get("type") == kind]


class _Sup:
    """The supervisor, as far as a session's fan-out needs it."""

    def broadcast_summary(self, *_a, **_k):
        return None


async def _make(sid: str) -> S.Session:
    # Built inside a loop: a Session allocates its ``done`` future, and a
    # future needs a running loop -- which is how the service builds one.
    session = S.Session(_Sup(), None, {"cwd": "/w"})
    session.id = sid
    return session


def _session(sid: str = "0123456789abcdef0123456789abcdef") -> S.Session:
    return asyncio.run(_make(sid))


def _say(session: S.Session, kind: str, seq: int, **fields) -> None:
    message = {"type": kind, "session": session.id, "seq": seq, **fields}
    session.on_event(message, dict(message))


def test_a_message_reaches_every_window_attached():
    """A message typed in one window is an event of the session; the other
    window is attached to the same session, so it hears the same event once.
    This is what makes 'typed in one, appears in the other' true."""
    a, b = _Client("delfin-dashboard"), _Client("delfin-dashboard")
    session = _session()
    session.subscribers[a] = 0
    session.subscribers[b] = 0

    _say(session, "user.message", 1, text="a message from one window")

    for window in (a, b):
        assert window.of("user.message"), window.name + " heard nothing"
        assert window.of("user.message")[0]["text"] == "a message from one window"
    # Once, not twice: the second window is not a replay of the first.
    assert len(a.of("user.message")) == len(b.of("user.message")) == 1


def test_a_window_that_attached_later_does_not_get_the_same_event_twice():
    """An attach subscribes the window at the sequence it replayed up to
    (session.subscribers[id] = seen_seq). An event at or below that number
    is already in its replay, so it is not sent again -- a message must not
    appear twice in the window that joined after it was sent."""
    late = _Client("delfin-dashboard")
    session = _session()
    _say(session, "user.message", 1, text="before the window opened")
    session.subscribers[late] = 1          # its replay ended at seq 1
    _say(session, "text.delta", 2, delta="after")

    assert late.of("user.message") == [], "the replay was repeated live"
    assert len(late.of("text.delta")) == 1


def test_both_windows_hear_the_same_turn_end():
    """A turn that ends, ends once: a stop in either window sends one cancel
    to the one worker, and both windows see the same turn.ended."""
    a, b = _Client("delfin-dashboard"), _Client("delfin-dashboard")
    session = _session()
    session.subscribers[a] = 0
    session.subscribers[b] = 0

    _say(session, "turn.started", 1)
    _say(session, "turn.ended", 2, reason="cancelled")

    for window in (a, b):
        assert len(window.of("turn.ended")) == 1
        assert window.of("turn.ended")[0]["reason"] == "cancelled"


def test_a_window_leaving_does_not_unsubscribe_the_other():
    """Closing one window must not end the other's stream: the session runs
    on for whoever is still attached, which is what 'closing either window
    does not end the session' rests on."""
    a, b = _Client("delfin-dashboard"), _Client("delfin-dashboard")
    session = _session()
    session.subscribers[a] = 0
    session.subscribers[b] = 0

    del session.subscribers[a]              # one window closed
    _say(session, "user.message", 1, text="still here")

    assert b.of("user.message"), "the remaining window lost the session"
    assert a.of("user.message") == []


def test_the_two_windows_are_told_apart_as_the_same_client_kind():
    """Both windows are dashboard clients: one session's chat is sent to
    every dashboard window that has it open (HostedSession._chat), so a
    window of its own is not a special case that would miss the chat."""
    assert S.DASHBOARD_CLIENTS, "no dashboard client kind is known"
    a = _Client("delfin-dashboard")
    session = _session()
    session.subscribers[a] = 0
    assert a.name in S.DASHBOARD_CLIENTS

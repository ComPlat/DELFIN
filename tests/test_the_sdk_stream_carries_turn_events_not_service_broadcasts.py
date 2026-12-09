"""A turn's stream carries the turn's events, not the service's broadcasts.

The service sends ``session.summary`` to every greeted client whenever its
roster changes (``supervisor``'s broadcast), with ``"session": <that
session>`` on it. It therefore lands in the same stream a turn is read from,
passes the per-session filter, and is NOT a name ``Event`` carries: the
protocol declares it in ``SERVICE_EVENTS``, outside ``EVENTS``. Before the
fix, one arriving mid-turn made ``Event`` raise, so the turn died with an
SDKError that named an event the program had never asked for.

Both halves are asserted, because either alone is satisfiable by a worse
answer than this:

* the broadcast does not end the turn and does not reach the caller;
* a name in NEITHER protocol table still raises (fail closed) -- a filter
  that dropped everything it did not recognise would pass the first half and
  silently lose a row a program switches on.
"""

from __future__ import annotations

import pytest

from delfin.agent.sdk import SDKError
from delfin.agent.sdk._service import OverService


class _Connection:
    """The part of ``ServiceClient`` a turn reads: its collected events.

    A scripted connection, not a second client implementation: it holds what
    the service sent and nothing else, so the test measures the reader and
    not a socket or a host.
    """

    def __init__(self, events: list[dict]) -> None:
        self.events = events
        self.closed = False
        self.hello = {"mayAct": True}

    def send(self, method, params=None):
        return 1


def _service(events: list[dict]) -> OverService:
    backend = OverService.__new__(OverService)
    backend._client = _Connection(events)
    backend._session_id = "s-1"
    backend.workspace = "."
    backend.options = {}
    return backend


def test_a_service_broadcast_does_not_end_the_turn():
    """A ``session.summary`` for this session is skipped, and the turn goes on."""
    events = [
        {"type": "turn.started", "session": "s-1"},
        # The roster broadcast: sent to every greeted client, and this one
        # names the session whose turn is running.
        {"type": "session.summary", "session": "s-1", "summary": {}},
        {"type": "text.ended", "session": "s-1", "text": "the answer"},
        {"type": "turn.ended", "session": "s-1", "error": ""},
    ]
    backend = _service(events)
    seen, after, hops = [], 0, 0
    while hops < 10:
        event, after = backend._next_turn_event(after, None, 5)
        seen.append(event.type)
        hops += 1
        if event.type in ("turn.ended", "session.ended"):
            break
    assert seen == ["turn.started", "text.ended", "turn.ended"], seen


def test_a_name_the_protocol_does_not_declare_still_raises():
    """Fail closed: an undeclared name is an error, not a row to skip."""
    events = [
        {"type": "turn.started", "session": "s-1"},
        {"type": "sdk.invented.this", "session": "s-1"},
    ]
    backend = _service(events)
    # Past the turn's own start, the next row is the invented one: the reader
    # must refuse it rather than hand it on or skip it.
    _, after = backend._next_turn_event(0, None, 5)
    with pytest.raises(SDKError) as raised:
        backend._next_turn_event(after, None, 5)
    assert "sdk.invented.this" in str(raised.value)


def test_the_session_broadcast_of_another_session_is_not_this_turns():
    """A summary naming a different session is filtered out entirely."""
    events = [
        {"type": "session.summary", "session": "s-2", "summary": {}},
        {"type": "text.ended", "session": "s-1", "text": "mine"},
    ]
    backend = _service(events)
    event, _ = backend._next_turn_event(0, None, 5)
    assert event.type == "text.ended"
    assert event.get("text") == "mine"

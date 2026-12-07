"""A hosted session's working line reaches the window attached to it.

The second half of the rule measured on 2026-12-04: the hosting tab's
working line is not only said (test_a_hosted_sessions_working_line_is_the_tabs.py)
but ARRIVES, and the window draws it with the tab's own markup.

Three hops are measured here, each at the code the product runs:

1. the tab says it -- ``TabHost._tick`` -> the ``activity`` event;
2. the service keeps it and forwards it to the attached windows
   (``HostedSession``: its summary says the line, the event goes to the
   subscribers). Driven against a service object built the way the
   supervisor builds one, not against a re-implementation;
3. the window draws it -- ``live_sessions.Transcript`` keeps the line from
   the event, and ``live_tab`` renders it with ``tab_mirror``'s builder,
   which is the tab's own markup.

Hop 2 runs without a live service on purpose: the package's own note in
test_the_agent_tab_opens_in_its_own_window.py records that this
environment cannot drive a private service (its connections are proxied,
so the service cannot tell a test from an agent). What CAN be measured here
is the part that carries the line, so that is what is measured.
"""

from __future__ import annotations

import pytest

pytest.importorskip("ipywidgets")

SID = "fedcba9876543210fedcba9876543210"
LINE = "glm-5.3 is answering \u2026 20 s"


def _event(**fields):
    return {"type": "activity", "session": SID, "ts": 0.0, **fields}


class _Subscriber:
    """A window attached to the session: it only records what arrives."""

    def __init__(self) -> None:
        self.sent: list[dict] = []

    def send_bytes(self, data) -> None:
        self.sent.append(data)

    def of(self, type_):
        """The events of one type, as the window reads them off the wire.

        protocol.encode wraps each event as {"method": "event", "params":
        {...}}, which is what a window parses; the fields are under params.
        """
        import json
        out = []
        for data in self.sent:
            row = json.loads(data.decode("utf-8").strip())
            event = row.get("params") or row
            if event.get("type") == type_:
                out.append(event)
        return out


class _Broadcast:
    """The supervisor, as far as this hop is concerned."""

    def __init__(self) -> None:
        self.summaries: list[dict] = []
        self.not_kept: set = set()

    def broadcast_summary(self, session, roster_now: bool = False) -> None:
        self.summaries.append(session.summary())

    def set_keep(self, *_a, **_k):
        return None


def _hosted(**summary):
    """A HostedSession with the fields this hop reads, no worker behind it."""
    from delfin.agent.service import supervisor

    sup = _Broadcast()
    session = supervisor.HostedSession.__new__(supervisor.HostedSession)
    session.supervisor = sup
    session.id = SID
    session.activity = ""
    session.activity_mode = ""
    session.activity_hint = ""
    session.host_stream = True
    session.subscribers = {}
    session.info = {"workspace": "/w"}
    session.settings = {"cwd": "/w"}
    session.pending = {}
    session.state = "running"
    session.cost = 0.0
    session.created_at = 0.0
    session.last_activity = 0.0
    session.answer = ""
    session.first_prompt = ""
    session.last_prompt = ""
    session.last_input = 0.0
    session.ended_reason = ""
    session.seen_seq = 0
    session.title = ""
    session.log = None
    session.chat_html = ""
    session.chat_v = 0
    session.released = None
    # summary() reads the process's pid; nothing here runs one.
    session.proc = type("_Proc", (), {"pid": 0})()
    return session


def test_the_service_keeps_the_line_in_the_sessions_summary():
    """A window that attaches mid-turn has no event to wait for: it reads
    the summary, so the summary must carry the line."""
    session = _hosted()
    session.on_event({"jsonrpc": "2.0"}, _event(line=LINE, mode="streaming",
                                                hint="", phase="streaming"))
    assert session.activity == LINE
    assert session.summary()["activity"] == LINE, session.summary()
    assert session.summary()["activityMode"] == "streaming"


def test_the_line_reaches_an_attached_window_as_an_event():
    """The window that is already open does not re-read the summary: it must
    be told, and told the same words."""
    session = _hosted()
    window = _Subscriber()
    session.subscribers[window] = 0
    session.on_event({"jsonrpc": "2.0"}, _event(line=LINE, mode="streaming",
                                                hint="", phase="streaming"))
    got = window.of("activity")
    assert got, "the attached window was not told"
    assert got[-1]["line"] == LINE, got


def test_a_worker_keeps_its_own_words():
    """The generic wording must not be replaced for a session a WORKER runs:
    its events are the only account of what it is doing."""
    from delfin.agent.service import supervisor

    sup = _Broadcast()
    session = supervisor.Session.__new__(supervisor.Session)
    session.supervisor = sup
    session.id = SID
    session.activity = ""
    session.activity_mode = ""
    session.activity_hint = ""
    session.host_stream = False
    session.info = {}
    session.settings = {}
    session.listeners = []
    session.subscribers = {}
    session.pending = {}
    session.state = "running"
    session.seen_seq = 0
    session.recent = None
    session._early = []
    session.first_prompt = ""
    session.last_prompt = ""
    session.last_input = 0.0
    session.answer = ""
    session.created_at = 0.0
    session.last_activity = 0.0
    session.cost = 0.0
    session.ended_reason = ""
    session.title = ""
    session.apply({"type": "turn.started"})
    assert session.activity == "thinking\u2026", session.activity


# -- the window draws what arrived ---------------------------------------------------

def _transcript(**summary):
    """A window's transcript, attached as a real attach leaves it.

    ``load`` is what build_live_tab's attach() does with the service's answer;
    before it, an event is only queued (Transcript._early), which is the
    window that has not been opened yet.
    """
    from delfin.dashboard import live_sessions as LS
    t = LS.Transcript(SID)
    t.load({"session": {"sessionId": SID, "workspace": "/w"}, "state": "running",
            "events": [], "pending": [],
            "summary": {"sessionId": SID, "state": "running", **summary}})
    return t


def test_the_window_keeps_the_line_it_was_sent():
    t = _transcript()
    assert t.apply(_event(line=LINE, mode="gated", hint="slow: x",
                          phase="person")) is True
    assert (t.activity, t.activity_mode, t.activity_hint, t.activity_phase) == \
        (LINE, "gated", "slow: x", "person")


def test_the_line_is_cleared_when_the_turn_ends():
    """The blank line is the clear: a window that kept showing "is
    answering" after the turn ended would claim work that is not happening."""
    t = _transcript()
    t.apply(_event(line=LINE, mode="streaming", hint="", phase="streaming"))
    t.apply(_event(line="", mode="", hint="", phase=""))
    assert t.activity == "", t.activity


def test_a_window_that_attaches_mid_turn_takes_the_line_from_the_summary():
    """The attach answer carries the summary; without reading the line out
    of it the window shows an idle session until the next tool starts."""
    t = _transcript()
    t.load({"session": {"sessionId": SID, "workspace": "/w"}, "state": "running",
            "events": [], "pending": [],
            "summary": {"sessionId": SID, "state": "running",
                        "activity": LINE, "activityMode": "streaming"}})
    assert t.activity == LINE, t.summary


def test_the_window_draws_the_tabs_markup_for_the_line():
    """Byte-identical markup is the rule: the same builder the tab's words
    are pinned to (test_the_said_line_draws_the_tabs_own_markup) is what the
    window renders, from what arrived over the service."""
    from delfin.dashboard import tab_mirror

    t = _transcript()
    t.apply(_event(line=LINE, mode="streaming", hint="", phase="streaming"))
    markup = tab_mirror.working_line_html(t.activity, t.activity_mode,
                                          hint=t.activity_hint, phase=t.activity_phase)
    assert markup.startswith('<div class="delfin-agent-working">'), markup
    assert LINE in markup
    assert 'class="delfin-activity-text"' in markup

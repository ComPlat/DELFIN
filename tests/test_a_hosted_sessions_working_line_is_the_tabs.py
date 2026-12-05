"""The second window's working line is the agent tab's own line.

Rule (owner, 2026-11-16, restated 2026-12-04): a running session seen in
another window is the agent tab itself. Measured on 2026-12-04: the tab
showed the working line (spinner, activity icon and label, "the model is
answering … 20 s", a thinking preview) while the live view showed nothing
at all.

The cause was not in the live view's rendering: the hosting tab never said
what line it was on, so the session's summary carried no activity for a
dashboard-hosted session and an attached window had nothing to draw.

What is measured here, at the product's own entry points:

* ``TabHost._tick`` observes a tab's ``state`` and says the line the tab
  is on (``activity``), twice a second at most, and a blank one when the
  turn ends -- driven through TabHost, not through the sender;
* the line it says is the line the tab itself would draw for that state:
  one reader (``tab_mirror.activity_from_state``) and one builder
  (``tab_mirror.working_line_html``), both of which the second window
  calls, so the two cannot drift apart;
* the live view draws that HTML for the same state, and clears it when the
  turn ends.

The service's own summary/forwarding is measured in
tests/test_a_hosted_sessions_working_line_reaches_an_attached_window.py.
"""

from __future__ import annotations

import pytest

pytest.importorskip("ipywidgets")

SID = "fedcba9876543210fedcba9876543210"


def _clock(start: float = 1000.0):
    """A clock the test advances, so a phase's seconds are what it says."""
    class _Clock:
        t = start

        def __call__(self) -> float:
            return self.t

        def advance(self, seconds: float) -> None:
            self.t += seconds

    return _Clock()


def _engine(*, phase: str = "streaming", **kw):
    """A stand-in engine whose ``activity`` is the product's own Activity.

    The real class, not a fake: the reader under test
    (``tab_mirror.activity_from_state``) goes through
    ``delfin.agent.activity.resolve_attr``, which accepts nothing else --
    and driving the real writer methods is what makes these cases the
    phases a turn actually passes through.
    """
    from delfin.agent import activity as A

    clock = _clock()
    act = A.Activity(now=clock)
    act.begin_turn(kw.get("model", "glm-5.3"))
    held = None
    if phase == "streaming":
        act.output()
    elif phase == "tool":
        act.tool_start(kw.get("tool", "bash"), {"command": kw.get("arg", "pytest -q")})
    elif phase in ("person", "approval"):
        # The turn stays blocked on the person: the context is entered and
        # deliberately not left, which is the state a gate leaves the line in.
        held = act.awaiting(kw.get("person", A.APPROVAL))
        held.__enter__()
    elif phase == "idle":
        act.end_turn()
    clock.advance(kw.get("phase_s", 20.0))

    class _Engine:
        activity = act
        #: The open ``awaiting`` block, so a test can close it.
        held = None

    engine = _Engine()
    engine.held = held
    return engine


class _State(dict):
    """A tab's state dict with an engine on it, as tab_agent keeps it."""


class _Chat:
    def __init__(self, value=""):
        self.value = value


class _Emitted:
    def __init__(self) -> None:
        self.events: list[tuple[str, dict]] = []

    def live(self, type_, **fields):
        self.events.append((type_, fields))
        return True

    def of(self, type_):
        return [f for t, f in self.events if t == type_]


class _QuietFollower:
    """The chat follower, silent: this file is about the working line."""

    repliers: dict = {}

    def step(self, messages, streaming, pending):
        return None


class _Link:
    closed = False

    def __init__(self) -> None:
        self.got = _Emitted()

    def emit_live(self, type_, **fields):
        return self.got.live(type_, **fields)

    def emit(self, type_, **fields):
        return self.got.live(type_, **fields)


def _host(state: dict) -> "object":
    """A TabHost whose link is a stand-in that only records what is said."""
    from delfin.dashboard import hosted_sessions as H

    host = H.TabHost.__new__(H.TabHost)
    host.adapter = {"state": state, "chat_html": _Chat("")}
    host.state = state
    host.sid = SID
    host.cwd = "/w"
    host.title = ""
    host.keep = True
    host.fake = False
    host.path = None
    host.follower = _QuietFollower()
    host._stop = __import__("threading").Event()
    host._released = False
    host._chat = {"sent": "", "v": 0, "at": 0.0}
    host._working = {"line": "", "at": 0.0}
    host._info = {}
    host.link = _Link()
    return host


def _worked_state(**kw) -> _State:
    state = _State({"chat_messages": [], "streaming": True,
                    "engine": _engine(**kw)})
    return state


# -- the hosting tab says its own line ----------------------------------------------

def test_the_hosting_tab_says_the_line_it_is_on():
    """RED on the base: TabHost said nothing about the working line, so a
    second window had nothing to draw and a plainly working session read as
    idle there."""
    host = _host(_worked_state())
    host._tick()
    said = host.link.got.of("activity")
    assert said, "the tab said nothing about its working line"
    assert said[0]["line"].startswith("glm-5.3 is answering"), said[0]
    assert said[0]["phase"] == "streaming"


def test_the_end_of_the_turn_clears_the_line():
    """A line that outlives its turn is worse than none: the window would
    claim the agent is still answering after it stopped."""
    host = _host(_worked_state())
    host._tick()
    assert host.link.got.of("activity")[-1]["line"], "nothing was said to clear"

    host.state["engine"] = _engine(phase="idle")
    host.state["streaming"] = False
    host._tick()
    assert host.link.got.of("activity")[-1]["line"] == "", \
        "the working line was left standing after the turn ended"


def test_the_same_line_is_not_sent_twice_a_second():
    """The tab repaints its line every second and a tool's line changes with
    every call: sending each one would put the service's summary write (and
    every attached window's redraw) on that clock."""
    host = _host(_worked_state())
    host._tick()
    first = len(host.link.got.of("activity"))
    for _ in range(20):
        host._tick()
    assert len(host.link.got.of("activity")) == first, \
        "the line was re-sent 20 times inside one rate-limit window"


def test_a_different_line_goes_out_at_once():
    """The rate limit is on repeats, not on news: a tool starting is what a
    person watching the other window needs to see."""
    host = _host(_worked_state())
    host._tick()
    host.state["engine"] = _engine(phase="tool", tool="bash", arg="pytest -q")
    host._tick()
    said = host.link.got.of("activity")
    assert said[-1]["line"].startswith("running bash:"), said[-1]
    assert "pytest -q" in said[-1]["line"], said[-1]
    assert said[-1]["phase"] == "tool"


def test_an_idle_session_with_nothing_shown_says_nothing():
    """A quiet session must not fill the summary with empty changes."""
    host = _host(_State({"chat_messages": [], "streaming": False, "engine": None}))
    host._tick()
    assert host.link.got.of("activity") == []


# -- the line is the tab's own, not a second rendering -------------------------------

def test_the_said_line_draws_the_tabs_own_markup():
    """One reader, one builder: the line the service is told to carry renders
    to the markup the tab's own line uses (its classes and its spinner), so
    the page's chat scripts and stylesheet treat the second window's line
    exactly as the tab's."""
    from delfin.dashboard import tab_mirror

    host = _host(_worked_state())
    host._tick()
    said = host.link.got.of("activity")[-1]
    markup = tab_mirror.working_line_html(said["line"], said["mode"],
                                          hint=said["hint"], phase=said["phase"])
    assert markup.startswith('<div class="delfin-agent-working">'), markup
    assert 'class="delfin-spinner"' in markup
    assert 'class="delfin-activity-icon"' in markup
    assert 'class="delfin-activity-label"' in markup
    assert 'class="delfin-activity-text"' in markup
    assert "is answering" in markup


def test_the_reader_and_the_tab_agree_on_the_phase_and_the_mode():
    """The variant (gated / stale) and the phase are the tab's own reading:
    a turn blocked on the person is amber in both, and says so."""
    from delfin.agent import activity as A
    from delfin.dashboard import tab_mirror

    got = tab_mirror.activity_from_state(_worked_state(phase=A.PERSON,
                                                       person=A.APPROVAL))
    assert got["mode"] == "gated", got
    assert got["text"].startswith("waiting for your approval"), got
    markup = tab_mirror.working_line_html(got["text"], got["mode"],
                                          hint=got["hint"], phase=got["phase"])
    assert "delfin-agent-working--gated" in markup, markup

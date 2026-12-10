"""A program embeds the agent through ``delfin.agent.sdk``.

The SDK's promise is that a Python program can drive a whole agent turn the
way a person drives one from a terminal: give it a workspace and a prompt,
read the answer, watch the events, and answer an approval if it asks one.
These tests hold that promise against the real components -- the product's
turn driver, the worker's transcript, its approval broker and the gate --
with the scripted backend, so nothing here needs a key, a network or a
machine that happens to have one installed.

What each test would fail on if the SDK were wrong:

* ``run()`` names ``write_file`` AND the file is on disk -- a facade that
  only relayed the scripted text would report the call and write nothing;
* ``stream()`` yields protocol event names only -- an SDK that invented its
  own vocabulary would hand a caller names nothing else in DELFIN uses;
* ``permission.asked`` is answered by ``approve()`` and the turn continues
  -- an SDK that ran the turn on the caller's own thread would deadlock on
  that question instead, which is the bug this threading exists to avoid;
* ``connect()`` runs the same program against a real service, on the same
  socket the TUI and the dashboard use.
"""

from __future__ import annotations

import time

import pytest

from delfin.agent.service import protocol
try:
    from delfin.agent.sdk import (Agent, Result, SDKError, SDK_VERSION,
                                  tool_names)
except ImportError:  # the package is the bundle's own: a base tree has none
    class _Absent:
        """Stands in for the package where it does not exist.

        This file has to COLLECT on a base, or the duty reports a usage error
        instead of a red test and learns nothing about the change. Every use
        below therefore fails its own test, which is the verdict.
        """

        def __init__(self, what: str) -> None:
            object.__setattr__(self, "_what", what)

        def _fail(self, *a, **k):
            raise AssertionError(
                f"delfin.agent.sdk is absent from this tree ({self._what})")

        __getattr__ = __call__ = _fail

    Agent = Result = SDKError = SDK_VERSION = tool_names = _Absent(
        "delfin.agent.sdk")

#: Every event name a caller may see. Taken from the protocol rather than
#: typed here: the point is that the SDK adds none of its own.
PROTOCOL_EVENTS = frozenset(protocol.EVENTS)


@pytest.fixture
def home(tmp_path, monkeypatch):
    """A HOME of this test's own, so no ~/.delfin sink is reachable.

    The suite already redirects its in-memory sinks; these tests also move
    the environment, because the SDK may start an engine that resolves a
    path through ``Path.home()`` at import time.
    """
    user = tmp_path / "home"
    (user / ".delfin").mkdir(parents=True)
    state = tmp_path / "state"
    (state / ".delfin").mkdir(parents=True)
    monkeypatch.setenv("HOME", str(user))
    monkeypatch.setenv("DELFIN_STATE", str(state))
    monkeypatch.setenv("DELFIN_SCRATCH_STATE", str(state))
    return user


@pytest.fixture
def workspace(tmp_path):
    ws = tmp_path / "project"
    ws.mkdir()
    return ws


# ---------------------------------------------------------------------------
# The in-process backend
# ---------------------------------------------------------------------------

def test_a_run_names_the_write_it_made_and_the_file_is_there(home, workspace):
    agent = Agent(workspace, backend="fake", permission_mode="acceptEdits")
    result = agent.run("show me tools")

    assert isinstance(result, Result)
    assert "write_file" in tool_names(result), result.tool_calls
    # The call is not the claim: the file the scripted turn wrote is here.
    written = workspace / "notes" / "plan.md"
    assert written.is_file()
    assert "Plan" in written.read_text(encoding="utf-8")
    assert result.ok, result.error
    assert result.session_id, "a turn belongs to a session"


def test_a_run_reports_the_usage_and_text_of_its_turn(home, workspace):
    agent = Agent(workspace, backend="fake", permission_mode="acceptEdits")
    result = agent.run("show me tools")

    assert result.text.strip()
    assert set(result.usage) == {"input_tokens", "output_tokens", "cost_usd"}
    assert result.usage["input_tokens"] > 0
    assert result.usage["output_tokens"] >= 0


def test_a_stream_yields_protocol_event_names_only(home, workspace):
    agent = Agent(workspace, backend="fake", permission_mode="acceptEdits")
    seen: list[str] = []
    for event in agent.stream("show me tools", timeout_s=60):
        seen.append(event.type)

    assert seen, "a turn that ran must produce events"
    unknown = sorted(set(seen) - PROTOCOL_EVENTS)
    assert unknown == [], f"the SDK passed non-protocol names: {unknown}"
    # The rows a program needs are among them, so the check above is not
    # vacuously satisfied by an empty or trivial stream.
    assert "text.delta" in seen
    assert "tool.started" in seen


def test_a_permission_asked_is_answered_and_the_turn_continues(home, workspace):
    agent = Agent(workspace, backend="fake")           # mode "default": asks
    asked: list[str] = []
    seen: list[str] = []
    answered = False
    for event in agent.stream("please edit the energy parser", timeout_s=60):
        seen.append(event.type)
        if event.type == "permission.asked":
            asked.append(str(event.get("requestId") or ""))
            assert event.get("options"), "a question offers keys to answer with"
            assert agent.approve(asked[-1], "y") is True
            answered = True

    assert answered, f"the turn never asked; it sent {sorted(set(seen))}"
    assert asked and asked[0], "a permission.asked must carry a request id"
    # The question was settled, and the turn went on to finish.
    assert "permission.resolved" in seen
    assert "tool.ended" in seen


def test_an_approve_for_an_unknown_request_raises(home, workspace):
    agent = Agent(workspace, backend="fake")
    with pytest.raises(SDKError):
        agent.approve("p-not-a-real-request", "y")


def test_a_run_declines_a_question_instead_of_hanging_on_it(home, workspace):
    """A synchronous run has nobody to ask, so it must not wait for one.

    This is the failure a naive facade has: it runs the turn inline, the
    gate asks, and the call never returns. ``run()`` therefore has no
    approval channel, and the refusal is on the turn rather than a yes
    nobody gave.
    """
    agent = Agent(workspace, backend="fake")
    started = time.monotonic()
    result = agent.run("please edit the energy parser", timeout_s=60)
    elapsed = time.monotonic() - started

    assert elapsed < 60, "run() waited for an answer nobody could give"
    assert isinstance(result, Result)
    # Refused, so the edit never happened -- and it did not hang to find out.
    assert not (workspace / "delfin" / "xtb.py").exists()


def test_the_workspace_must_exist(home, tmp_path):
    with pytest.raises(SDKError):
        Agent(tmp_path / "not-here", backend="fake")


def test_an_unknown_backend_is_refused(home, workspace):
    with pytest.raises(SDKError):
        Agent(workspace, backend="telepathy")


def test_the_version_is_a_string_a_caller_can_pin():
    assert SDK_VERSION == "0.1"


def test_may_act_reports_what_the_service_says_about_this_connection(home,
                                                                     service):
    """``Agent.may_act()`` answers for the connection its turns use.

    The service files a connection as a window (may act) or as an agent
    session's child (may watch only), and the SDK has to hand that verdict to
    the caller instead of leaving it to guess. The assertion is the AGREEMENT
    between the two -- ``may_act()`` true exactly when an acting call is
    accepted -- so it holds on both answers and is not a statement about what
    this host happens to be:

    * a window: ``may_act()`` is True and ``run()`` succeeds, and the SDK
      must not claim watch-only for a connection that can act;
    * an agent child: ``may_act()`` is False and ``run()`` is refused, and an
      SDK that answered True there would have told a caller it may act and
      then failed on its first prompt.

    Both disagree with a stale or guessed answer, which is what an SDK that
    read the verdict off a second connection (a different peer) did.
    """
    from delfin.agent.sdk import connect

    agent = connect(service.socket, workspace=str(service.workspace()),
                    backend="fake")
    try:
        may = agent.may_act()
        if may:
            assert agent.run("hello there", timeout_s=120).ok
        else:
            with pytest.raises(SDKError):
                agent.run("hello there", timeout_s=120)
    finally:
        agent.__exit__()


def test_an_in_process_agent_may_always_act(home, workspace):
    """A program with its own engine has no service to be refused by."""
    agent = Agent(workspace, backend="fake")
    assert agent.may_act() is True


# ---------------------------------------------------------------------------
# The same program, over a real service
# ---------------------------------------------------------------------------

@pytest.fixture
def service(tmp_path):
    from tui_service import ServiceProcess

    svc = ServiceProcess(tmp_path)
    try:
        yield svc
    finally:
        svc.stop()


def _may_act(service, agent) -> bool:
    """Whether the service files this program as a window or an agent child.

    Asked through the SDK, on the connection the turns use. It used to open
    its own connection and read ``hello.mayAct`` there, which is the same
    question asked of a DIFFERENT peer: the service decides by the pid the
    socket reports (``SO_PEERCRED``), and on a host whose sockets cross a pid
    namespace -- a container, a sandbox -- that pid cannot be walked, so the
    service fails closed and files every connection as an agent child. The
    prober then answered "watch only" while the connection under test was
    something else, and the two halves of each test disagreed with each other.
    The SDK carries the verdict of its own connection, so this asks that.
    """
    return agent.may_act()


def test_connect_speaks_the_protocol_and_acts_only_when_allowed(home, service):
    """``connect()`` is the same API over the service, and says so honestly.

    Acting (creating and prompting a session) is the service's decision, not
    the SDK's: a connection it files as a window may, and one it files as an
    agent child may only watch. Both outcomes are the documented contract,
    so this asserts the half that holds on every host, then the half the
    service's verdict selects.
    """
    from delfin.agent.sdk import connect

    agent = connect(service.socket, workspace=str(service.workspace()),
                    backend="fake")
    try:
        if _may_act(service, agent):
            result = agent.run("hello there", timeout_s=120)
            assert isinstance(result, Result)
            assert result.session_id, "the service created a session"
            assert result.ok, result.error
        else:
            # Watch-only: the refusal reaches the caller as an SDKError that
            # names the protocol's own reason, rather than hanging or being
            # swallowed into an empty Result.
            with pytest.raises(SDKError) as refused:
                agent.run("hello there", timeout_s=120)
            assert "may watch, not act" in str(refused.value)
    finally:
        agent.__exit__()


def test_a_service_turn_yields_protocol_event_names(home, service):
    """Every event a service turn hands back is a protocol name.

    The stream is the SDK's own view of the protocol, so an event whose name
    the protocol does not know raises rather than being handed on -- a
    program switching on ``event.type`` must never silently miss a row.

    A connection the service files as an agent child cannot start a turn at
    all: its ``session.create`` is refused with the protocol's own reason.
    That is the documented outcome of that answer, asserted here rather than
    skipped. A skip made this test's verdict depend on the host's pid
    namespace: on a host whose sockets cross one, every connection is filed
    as a child and the test never ran, while the failure it was written to
    catch -- an SDK inventing event names -- stayed unmeasured.
    """
    from delfin.agent.sdk import connect

    agent = connect(service.socket, workspace=str(service.workspace()),
                    backend="fake")
    try:
        if not _may_act(service, agent):
            with pytest.raises(SDKError) as refused:
                list(agent.stream("hello there", timeout_s=120))
            assert "may watch, not act" in str(refused.value)
            return
        seen = [event.type for event in agent.stream("hello there",
                                                     timeout_s=120)]
    finally:
        agent.__exit__()
    assert "turn.started" in seen, f"the turn never started: {seen}"
    assert sorted(set(seen) - PROTOCOL_EVENTS) == []
    assert "turn.ended" in seen, "the turn's own ending is among its events"


def test_a_plan_mode_agent_writes_nothing_through_the_sdk(home, workspace):
    """An SDK turn is gated by the mode it was given, as a CLI turn is.

    The scripted turn announces ``write_file``; the SDK performs it through
    the product's gate. A fixed permissive mode there would let a plan-mode
    program write files that ``--permission-mode plan`` refuses.
    """
    agent = Agent(workspace, backend="fake", permission_mode="plan")
    agent.run("show me tools", timeout_s=60)

    assert not (workspace / "notes" / "plan.md").exists()


def test_a_write_outside_the_workspace_is_refused_through_the_sdk(home, workspace, tmp_path):
    """The gate's cage holds for an SDK turn: no file lands outside it."""
    from delfin.agent.sdk import _inprocess

    agent = Agent(workspace, backend="fake", permission_mode="acceptEdits")
    gate = agent._ensure().driver._gate()
    outside = tmp_path / "escaped.txt"
    for target in (outside, workspace / ".." / "escaped.txt"):
        gate("write_file", {"path": str(target), "content": "x"})
    assert not outside.exists()
    assert _inprocess  # the module under test is the one imported


def test_a_session_is_saved_resumed_and_forked_through_the_product_store(home, workspace):
    from delfin.agent import session_store

    agent = Agent(workspace, backend="fake", permission_mode="acceptEdits")
    agent.run("show me tools", timeout_s=60)
    session = agent.session()
    sid = session.save(title="sdk")

    record = session_store.load_session(sid)
    assert record and record["engine_messages"], "save wrote nothing"

    again = type(session).resume(sid, workspace=workspace, backend="fake")
    assert again.agent._driver.engine.messages == record["engine_messages"]

    forked = again.fork()
    assert forked.session_id != sid
    assert session_store.load_session(forked.session_id)["engine_messages"] \
        == record["engine_messages"]

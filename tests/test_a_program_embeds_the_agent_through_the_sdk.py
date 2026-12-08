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
from delfin.agent.sdk import Agent, Result, SDKError, SDK_VERSION, tool_names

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


def _may_act(service) -> bool:
    """Whether the service files this process as a window or an agent child.

    It decides by the pid the socket reports (``SO_PEERCRED``) and reads
    that process's environment. In a container whose unix sockets cross a
    pid namespace the reported pid is not the connecting one, so the check
    fails closed and files everything as an agent child. That is the
    sandbox's answer about the host, not the SDK's behaviour, and the tests
    below assert what each answer means instead of assuming one.
    """
    from delfin.agent.service.client import ServiceClient

    with ServiceClient(service.socket, client="sdk-test-probe") as c:
        return bool(c.hello.get("mayAct"))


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
        if _may_act(service):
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
    """Every event a service turn hands back is a protocol name."""
    from delfin.agent.sdk import connect

    if not _may_act(service):
        pytest.skip("the service files this host as an agent child; the "
                    "acting half is asserted by the test above")

    agent = connect(service.socket, workspace=str(service.workspace()),
                    backend="fake")
    try:
        seen = [event.type for event in agent.stream("hello there",
                                                     timeout_s=120)]
    finally:
        agent.__exit__()
    assert "turn.started" in seen, f"the turn never started: {seen}"
    assert sorted(set(seen) - PROTOCOL_EVENTS) == []
    assert "turn.ended" in seen, "the turn's own ending is among its events"

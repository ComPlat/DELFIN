"""``delfin.agent.sdk`` -- DELFIN's agent as a small, versioned Python API.

A program embeds the agent the way a person uses it: give it a workspace and
a prompt, read the answer and the events, answer an approval if it asks one.

    from delfin.agent.sdk import Agent

    agent = Agent("/tmp/project", backend="fake")
    result = agent.run("write me a plan file")
    print(result.text, result.tool_calls)

Everything it reaches is a public seam of the product:

* the turn driver is ``repl.run_turn`` -- the same one ``delfin-agent chat``
  and the dashboard use;
* the event vocabulary is ``service.protocol.EVENTS``, so an ``Event.type``
  is a name the worker emits and the TUI already draws;
* the engines are ``engine.AgentEngine`` (``backend="real"``) and
  ``service.fake_engine.FakeEngine`` (``backend="fake"``);
* approvals are ``service.approvals.ProtocolBroker``, the worker's own;
* sessions are ``session_store``, and ``connect()`` is ``service.client``.

Version ``SDK_VERSION`` names the surface, not the product: ``0.1`` is the
first. ``tests/test_sdk_surface_is_frozen.py`` pins every public name and
``Result`` field against ``tests/fixtures/sdk_surface.json`` and fails unless
``SDK_VERSION`` changes with them, so a caller can pin a version and mean it.
"""

from __future__ import annotations

from pathlib import Path
from typing import Any, Iterator

from ._inprocess import InProcess
from ._service import OverService
from .events import Event, Result, SDKError, tool_names

#: The public surface's version. Bump it when a name here or a ``Result``
#: field changes; the frozen-surface test fails until this and the fixture
#: agree.
SDK_VERSION = "0.1"

__all__ = [
    "Agent",
    "Event",
    "Result",
    "SDKError",
    "SDK_VERSION",
    "Session",
    "connect",
    "tool_names",
]

#: The backends ``Agent(backend=...)`` accepts.
BACKENDS = ("real", "fake")


class Session:
    """A conversation that outlives this process.

    ``save()`` writes it through ``session_store`` -- the product's own
    record, the one ``delfin-agent --resume`` reads -- so a session saved
    from a program is the same artefact as one saved from a terminal.

    ``resume()`` reopens the messages; ``fork()`` copies them under a new id
    and leaves the original untouched. Both build a new ``Agent``, because
    the engine's history is loaded at construction.
    """

    def __init__(self, agent: "Agent", session_id: str) -> None:
        self.agent = agent
        self.session_id = session_id

    # -- persistence -------------------------------------------------------
    def save(self, *, title: str = "") -> str:
        """Write this session's record; returns its id."""
        from .. import session_store

        engine = self.agent._driver.engine
        session_store.save_session(
            self.session_id,
            engine_messages=list(getattr(engine, "messages", []) or []),
            title=title or "",
            provider=str(getattr(engine, "provider", "") or ""),
            model=str(getattr(engine, "client", None).model
                      if getattr(engine, "client", None) is not None else ""),
            workspace=str(self.agent.workspace),
            project_dir=str(self.agent.workspace),
        )
        return self.session_id

    @classmethod
    def resume(cls, session_id: str, *, workspace: Any = None,
               **options: Any) -> "Session":
        """Reopen a saved session, with its messages in place."""
        from .. import session_store

        record = session_store.load_session(session_id)
        if record is None:
            raise SDKError(f"no saved session {session_id!r}")
        agent = _agent_for_record(record, workspace, options)
        engine = agent._driver.engine
        engine.messages = list(record.get("engine_messages") or [])
        return cls(agent, session_id)

    def fork(self, *, new_id: str | None = None) -> "Session":
        """Copy this session's messages under a fresh id."""
        from .. import session_store

        self.save()
        forked = session_store.fork_session(self.session_id, new_id)
        if not forked:
            raise SDKError(f"could not fork {self.session_id!r}")
        return Session.resume(forked, workspace=self.agent.workspace,
                              **_options_of(self.agent))


def _agent_for_record(record: dict[str, Any], workspace: Any,
                      options: dict[str, Any]) -> "Agent":
    where = workspace or record.get("workspace") or record.get("project_dir")
    if not where:
        raise SDKError("the saved session names no workspace; pass workspace=")
    return Agent(where, **options)


def _options_of(agent: "Agent") -> dict[str, Any]:
    """How this agent was built, so a fork can be built the same way."""
    return dict(agent.options)


class Agent:
    """DELFIN's agent, driven by a program.

    ``backend="fake"`` runs on the scripted engine: no key, no network, and
    deterministic enough for tests. ``backend="real"`` runs the product's
    own engine against the configured provider.

    ``connect()`` gives the same object over the agent service, for a
    program that should share a session with a window instead of owning one.
    """

    def __init__(self, workspace: Any, *, model: str = "", provider: str = "",
                 permission_mode: str = "default", mode: str = "solo",
                 effort: str = "", add_dirs: Any = (), read_dirs: Any = (),
                 settings_home: Any = None, backend: str = "real") -> None:
        if backend not in BACKENDS:
            raise SDKError(f"unknown backend {backend!r}: one of {BACKENDS}")
        self.workspace = Path(workspace).expanduser()
        if not self.workspace.is_dir():
            raise SDKError(f"no workspace directory {str(self.workspace)!r}")
        self.backend = backend
        self.options: dict[str, Any] = {
            "backend": backend, "model": model, "provider": provider,
            "mode": mode, "permission_mode": permission_mode,
            "effort": effort, "add_dirs": tuple(add_dirs or ()),
            "read_dirs": tuple(read_dirs or ()),
        }
        #: Where this agent's own state lives. ``None`` means the user's
        #: real ``~/.delfin``; a program (and every test) passes its own,
        #: through the product's one redirect rather than a second one.
        self.settings_home = Path(settings_home).expanduser() \
            if settings_home else None
        self._backend: Any = None

    # -- the backend -------------------------------------------------------
    @property
    def _driver(self) -> Any:
        if self._backend is None:
            raise SDKError("this Agent is connected to the service; use "
                           "run()/stream() on the object connect() returned")
        return self._backend.driver

    def _make_backend(self) -> Any:
        if self.backend == "service":
            raise SDKError("a service agent is built by connect()")
        return InProcess(workspace=self.workspace, options=self.options)

    # -- turns -------------------------------------------------------------
    def run(self, prompt: str, *, unattended: bool = False,
            timeout_s: float | None = None) -> Result:
        """One whole turn. A question nobody can answer is declined.

        Synchronous, so there is no moment at which this call could answer
        an approval -- use ``stream()`` for a turn that may ask one.
        """
        return self._ensure().run(prompt, unattended=unattended,
                                  timeout_s=timeout_s)

    def stream(self, prompt: str, *, unattended: bool = False,
               timeout_s: float | None = None) -> Iterator[Event]:
        """A turn's events as they happen, answerable with ``approve()``.

        The turn runs on its own thread, so a ``permission.asked`` reaches
        the caller while the turn still waits on it.
        """
        return self._ensure().stream(prompt, unattended=unattended,
                                     timeout_s=timeout_s)

    def approve(self, request_id: str, choice: str) -> bool:
        """Answer an open ``permission.asked``; False when it is not open."""
        return self._ensure().approve(request_id, choice)

    def may_act(self) -> bool:
        """Whether this program may start and prompt sessions.

        A program owning its own engine always may. One connected to the
        service gets the service's own verdict: a connection it files as an
        agent session's child may watch, not act, and an acting call then
        raises ``SDKError`` rather than failing later or hanging.
        """
        return bool(self._ensure().may_act())

    # -- sessions ----------------------------------------------------------
    @property
    def session_id(self) -> str:
        return self._ensure().session_id

    def session(self) -> Session:
        """This agent's conversation, as a saveable/forkable object."""
        return Session(self, self.session_id)

    # -- plumbing ----------------------------------------------------------
    def _ensure(self) -> Any:
        if self._backend is None:
            self._backend = self._make_backend()
        return self._backend

    def __enter__(self) -> "Agent":
        return self

    def __exit__(self, *exc: Any) -> None:
        close = getattr(self._backend, "close", None)
        if callable(close):
            close()


def connect(socket: Any = None, **options: Any) -> Agent:
    """The same ``Agent`` API, over the agent service's socket.

    ``socket`` names the service's unix socket; ``None`` takes the one
    ``service.rundir`` resolves for this user, which is the service a
    dashboard or ``delfin-agent service`` is running.
    """
    agent = Agent.__new__(Agent)
    agent.workspace = Path(options.get("workspace") or ".").expanduser()
    agent.backend = "service"
    agent.options = dict(options)
    agent.settings_home = None
    agent._backend = OverService(socket=socket, **options)
    return agent

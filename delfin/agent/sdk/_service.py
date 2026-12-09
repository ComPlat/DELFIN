"""The service backend: the same API, over the agent service's socket.

``connect()`` gives a program the ``Agent`` surface while the turn runs in a
service worker -- the process a dashboard hosts sessions in -- instead of in
the caller's own. ``service.client.ServiceClient`` is the transport; nothing
new is spoken on the wire.

The mapping is one-to-one, which is the point:

    Agent.run(prompt)        -> session.create, session.prompt, turn.ended
    Agent.stream(prompt)     -> the same, as the events arrive
    Agent.approve(id, key)   -> permission.reply
    Session.resume(id, ...)  -> session.create(resume=id)
    Session.fork()           -> session.create(resume=id, fork=True)
    Agent.session_id         -> the id session.create answered with

A request the service refuses arrives as ``ServiceError`` with the protocol's
own reason; it is re-raised as ``SDKError`` so a program has one exception to
catch at the SDK boundary and still sees the code.
"""

from __future__ import annotations

from pathlib import Path
from typing import Any, Iterator

from .events import Event, Result, SDKError
from ..service import protocol

#: How long to wait for a turn to end when the caller named no timeout.
#: A service turn may legitimately run for an hour; this is only the
#: plumbing's own ceiling on a single request, not on the turn.
_REQUEST_TIMEOUT_S = 60.0

#: Events that close a turn: whichever arrives first ends ``stream()``.
_TERMINAL = ("turn.ended", "session.ended")

#: The service's own broadcasts, which it sends to every greeted client and
#: which therefore reach a turn's stream: they carry a ``session`` field, so
#: the per-session filter lets them through, but they are not the turn's
#: events and ``Event`` does not carry them. Read off the protocol's own
#: tables rather than listed here, so a name the service adds is covered.
_NOT_A_TURN_EVENT = (frozenset(protocol.SERVICE_EVENTS)
                     | frozenset(protocol.HOST_EVENTS)) - frozenset(protocol.EVENTS)


class OverService:
    """``Agent``'s methods, spoken to a running agent service."""

    def __init__(self, socket: Any = None, **options: Any) -> None:
        self.socket = socket
        self.workspace = Path(options.get("workspace") or ".").expanduser()
        self.options = options
        self._client: Any = None
        self._session_id = ""

    # -- connection --------------------------------------------------------
    @property
    def client(self) -> Any:
        if self._client is None:
            self._client = self._connect()
        return self._client

    def _connect(self) -> Any:
        from ..service.client import ServiceClient, ServiceError

        try:
            return ServiceClient(self.socket, client="delfin-sdk")
        except (ServiceError, OSError) as exc:
            raise SDKError(
                f"no agent service to connect to ({exc}); start one with "
                f"`delfin-agent service` or pass its socket") from exc

    def close(self) -> None:
        client, self._client = self._client, None
        if client is not None:
            client.close()

    def may_act(self) -> bool:
        """Whether the service files this program as a window or an agent child.

        Asked on the connection the turns use, and not on a second one: the
        answer is the service's verdict on THIS process (``hello`` carries
        it), and a prober connection would be a different peer on a host
        whose sockets cross a pid namespace -- the same answer for the wrong
        reason. True means ``session.create``/``session.prompt`` may act;
        False means watch only, and an acting call raises ``SDKError``.
        """
        return bool(self.client.hello.get("mayAct"))

    # -- the session -------------------------------------------------------
    @property
    def session_id(self) -> str:
        return self._session_id

    def _create(self, *, resume: str = "", fork: bool = False) -> str:
        wanted = {
            "cwd": str(self.workspace),
            "model": str(self.options.get("model") or ""),
            "provider": str(self.options.get("provider") or ""),
            "effort": str(self.options.get("effort") or ""),
            "mode": str(self.options.get("mode") or ""),
            "permissionMode": str(self.options.get("permission_mode") or ""),
            "addDirs": list(self.options.get("add_dirs") or []),
            "readDirs": list(self.options.get("read_dirs") or []),
            "fake": self.options.get("backend") == "fake",
        }
        params = {k: v for k, v in wanted.items() if v not in ("", [], False)}
        if resume:
            params["resume"] = resume
        if fork:
            params["fork"] = True
        answer = self._request("session.create", params)
        sid = str((answer or {}).get("sessionId") or "")
        if not sid:
            raise SDKError("the service created no session")
        self._session_id = sid
        return sid

    def _request(self, method: str, params: dict | None = None,
                 timeout: float = _REQUEST_TIMEOUT_S) -> Any:
        from ..service.client import ServiceError

        try:
            return self.client.request(method, params, timeout=timeout)
        except ServiceError as exc:
            raise SDKError(f"{method} was refused: {exc.message} "
                           f"(code {exc.code})") from exc

    # -- turns -------------------------------------------------------------
    def stream(self, prompt: str, *, unattended: bool = False,
               timeout_s: float | None = None) -> Iterator[Event]:
        """Send the prompt; yield the session's events until the turn ends.

        ``unattended`` is the caller's statement that nobody will answer an
        approval: a ``permission.asked`` is then declined as it arrives, so
        the worker is not left waiting on a question this program will
        never answer. A caller streaming with the default (attended) must
        answer each ``permission.asked`` itself.
        """
        sid = self.session_id or self._create()
        # Where this TURN starts. Everything before it is the session's
        # earlier life (a replay, a resumed conversation), which belongs to
        # no turn of ours; everything after it is what this call produced.
        seen = len(self.client.events)
        self._request("session.prompt", {"sessionId": sid, "text": prompt})
        deadline = None
        if timeout_s:
            import time

            deadline = time.monotonic() + float(timeout_s)
        while True:
            event, seen = self._next_turn_event(seen, deadline, timeout_s)
            if unattended and event.type == "permission.asked":
                # Nobody will answer: decline it rather than leave the
                # worker waiting on a question this program never reads.
                self.approve(str(event.get("requestId") or ""), "n")
            yield event
            if event.type in _TERMINAL:
                return

    def _next_turn_event(self, after: int, deadline: float | None,
                         timeout_s: float | None) -> tuple[Event, int]:
        """``(the next event this session sent after ``after``, its index)``.

        Only this session's TURN events count: one connection may hold
        several sessions, and the caller advances past exactly the event it
        was handed.

        The service also broadcasts its own service-level rows to every
        greeted client -- ``session.summary`` on each roster change, with
        ``"session": <that session>`` -- so they reach this stream and pass
        the filter above while the turn runs. They are not the turn's own
        events and ``Event`` does not carry them: the protocol declares them
        in ``SERVICE_EVENTS``/``HOST_EVENTS``, outside ``EVENTS``. Skipping
        them keeps the stream to what the turn produced.

        A name in NEITHER table is still an error, not something to skip --
        a program switching on ``event.type`` must never silently miss a row
        (fail closed). That is the difference between this and a filter that
        drops everything it does not recognise.
        """
        import time

        sid = self.session_id
        while True:
            events = self.client.events
            for index in range(after, len(events)):
                raw = events[index]
                if str(raw.get("session") or sid) != sid:
                    continue
                name = str(raw.get("type") or "")
                if name in _NOT_A_TURN_EVENT:
                    after = index + 1
                    continue
                return (Event(type=name, data=raw), index + 1)
            if deadline is not None and time.monotonic() >= deadline:
                raise SDKError(
                    f"the turn did not finish within {timeout_s} s")
            if self.client.closed:
                raise SDKError("the agent service closed the connection")
            time.sleep(0.05)

    def run(self, prompt: str, *, unattended: bool = False,
            timeout_s: float | None = None) -> Result:
        """One whole turn over the service, collected into a ``Result``.

        A synchronous call has nobody to answer a question, so this always
        streams unattended -- the same contract the in-process backend keeps.
        Passing the caller's ``unattended`` through (the default is False)
        asked the worker for an answer it could never receive: on a service
        that files the caller as a window -- the acting path -- the turn
        stopped at its first ``permission.asked`` and the call waited out its
        timeout, where the documented outcome is a refusal on the turn.
        """
        events = list(self.stream(prompt, unattended=True,
                                  timeout_s=timeout_s))
        return _result_from(events, self.session_id)

    # -- approvals ---------------------------------------------------------
    def approve(self, request_id: str, choice: str) -> bool:
        """Answer a ``permission.asked`` through ``permission.reply``.

        The service applies it exactly as it applies a window's answer, so a
        key the request did not offer is refused there, not here.
        """
        if not request_id:
            return False
        answer = self._request("permission.reply",
                               {"requestId": request_id, "choice": choice})
        return bool((answer or {}).get("applied"))

    # -- sessions ----------------------------------------------------------
    def resume(self, session_id: str, *, fork: bool = False) -> str:
        """Attach this backend to an existing session (or a fork of one)."""
        return self._create(resume=session_id, fork=fork)


def _result_from(events: list[Event], session_id: str) -> Result:
    """The ``Result`` the protocol's own events describe.

    Everything here is read off the events the worker sent -- the turn's
    ending carries the token counts and the cost, and the tool events carry
    what was called. Nothing is estimated.
    """
    text: list[str] = []
    calls: list[dict[str, Any]] = []
    denials: list[dict[str, Any]] = []
    usage: dict[str, Any] = {}
    error = ""
    for event in events:
        if event.type == "text.ended":
            text.append(str(event.get("text") or ""))
        elif event.type == "tool.started":
            calls.append({"name": str(event.get("name") or ""),
                          "input": event.get("input") or {}})
        elif event.type == "tool.denied":
            denials.append({"name": str(event.get("name") or ""),
                            "call": str(event.get("callId") or "")})
        elif event.type == "usage":
            usage = {"input_tokens": event.get("inputTokens", 0),
                     "output_tokens": event.get("outputTokens", 0),
                     "cost_usd": event.get("costUsd", 0.0)}
        elif event.type == "turn.ended":
            usage = {"input_tokens": event.get("inputTokens", 0),
                     "output_tokens": event.get("outputTokens", 0),
                     "cost_usd": event.get("costUsd", 0.0)}
            error = str(event.get("error") or "")
        elif event.type == "error":
            error = error or str(event.get("text") or "")
    return Result(text="".join(text).strip(), tool_calls=calls,
                  denials=denials, usage=usage, session_id=session_id,
                  error=error)

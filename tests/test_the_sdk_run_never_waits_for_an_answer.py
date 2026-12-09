"""The SDK over a service: ``run()`` never waits for an answer nobody can give.

``_service.OverService`` is the same API as the in-process backend, spoken to
a service worker. Its ``run()`` is synchronous by definition: it collects the
turn's events and returns, so there is no moment at which the caller could
answer a ``permission.asked``. It must therefore stream *unattended*, which on
this backend means declining each question as it arrives -- the worker gets
its ``permission.reply`` and the turn goes on.

What this file protects, and what each test would fail on:

* ``test_a_synchronous_run_declines_a_question_instead_of_waiting`` -- a
  question that arrives during ``run()`` is answered ``n`` on the wire and the
  call returns. Passing the caller's ``unattended`` through (the default is
  False, which is what the backend did) left the worker holding a question
  nobody would answer: on a service that files the caller as a window -- the
  acting path, the only one where a turn reaches a tool at all -- the call
  waited out its timeout and the question was never settled.
* ``test_a_streaming_turn_leaves_the_question_to_the_caller`` -- the control.
  An attended stream must NOT answer: that is the window's own job, through
  ``approve()``. A fix that declined every question would break the one path
  a caller's answer takes.

Both drive ``OverService`` against one scripted connection, so neither needs
a service, a key, or a host whose sockets cross a pid namespace. That matters:
the verdict a real service gives depends on the peer's pid, and on a host
whose sockets cross a pid namespace (a sandbox, a container) every connection
is filed as an agent child -- the acting path is then never reached, so a test
that drove a live service would prove nothing on that host.
"""

from __future__ import annotations

import pytest

try:
    from delfin.agent.sdk._service import OverService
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

    OverService = _Absent("delfin.agent.sdk._service")


class ScriptedService:
    """One client connection, scripted: records the wire, answers by method.

    The members are the whole surface ``OverService`` uses -- ``request``,
    ``events``, ``hello``, ``closed`` and ``close`` -- so a test states what
    the service answers instead of depending on a running one.
    """

    def __init__(self, *, ends_after_question: bool = True) -> None:
        self.calls: list[tuple[str, dict]] = []
        self.events: list[dict] = []
        self.hello = {"mayAct": True, "pid": 4242}
        self.closed = False
        self.ends_after_question = ends_after_question

    def request(self, method: str, params: dict | None = None, **_kw) -> dict:
        params = dict(params or {})
        self.calls.append((method, params))
        if method == "session.create":
            return {"sessionId": "s-1"}
        if method == "session.prompt":
            self.events.extend([
                {"type": "turn.started", "session": "s-1"},
                {"type": "permission.asked", "session": "s-1",
                 "requestId": "p-1", "options": ["y", "n"]},
            ])
            if self.ends_after_question:
                self.events.append({"type": "turn.ended", "session": "s-1"})
            return {"ok": True}
        if method == "permission.reply":
            # The worker settles the question and the turn moves on. A reply
            # it never receives is a turn that never ends -- which is exactly
            # what an attended run did here.
            self.events.extend([
                {"type": "permission.resolved", "session": "s-1",
                 "requestId": params.get("requestId"),
                 "choice": params.get("choice")},
                {"type": "turn.ended", "session": "s-1"},
            ])
            return {"applied": True}
        return {}

    def close(self) -> None:
        self.closed = True


@pytest.fixture
def service_client():
    """``OverService`` wired to a scripted connection instead of a socket."""
    svc = OverService(socket="<scripted>", workspace=".", backend="fake")
    scripted = ScriptedService(ends_after_question=False)
    svc._client = scripted
    return svc, scripted


def test_a_synchronous_run_declines_a_question_instead_of_waiting(service_client):
    svc, wire = service_client

    result = svc.run("hello there", timeout_s=5)

    replies = [p for m, p in wire.calls if m == "permission.reply"]
    assert replies, (
        "run() left the worker holding a question nobody could answer; the "
        f"wire saw {[m for m, _ in wire.calls]}")
    assert replies[0]["requestId"] == "p-1"
    # Declined, not granted: a synchronous call is nobody's yes.
    assert replies[0]["choice"] == "n", replies[0]
    # And the turn came back as a result instead of timing out.
    assert result.session_id == "s-1"
    assert [m for m, _ in wire.calls][:2] == ["session.create", "session.prompt"]


def test_a_streaming_turn_leaves_the_question_to_the_caller(service_client):
    """Control: an attended stream does not answer for the caller."""
    svc, wire = service_client

    stream = svc.stream("hello there", timeout_s=5)
    assert next(stream).type == "turn.started"
    asked = next(stream)
    assert asked.type == "permission.asked"
    # Read to the end of the turn without answering anything: the scripted
    # worker ends the turn on its own, so the SDK has no reason to reply.
    wire.events.append({"type": "turn.ended", "session": "s-1"})
    rest = [e.type for e in stream]

    assert not [p for m, p in wire.calls if m == "permission.reply"], (
        "an attended stream answered a question the caller should have: the "
        "window's own answer is the only path permission.reply takes there")
    assert "permission.resolved" not in rest

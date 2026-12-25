"""A window's create -> read -> apply -> end through Client, as one sequence.

This is the CONTROL for the supervisor_sessions split (step 1 of splitting
``supervisor.py``): the drive runs identically on both trees and must answer
the same way before and after the move, so it is green on both -- the change
itself is measured red-on-base by tests/
test_the_moved_session_classes_stay_one_object.py.

The drive is the product path a window takes, without a socket: the real
``Supervisor._dispatch`` of the real service (the same entry the connection
loop hands every message to) answering a real ``Client`` whose writer
collects the lines, and a real worker subprocess started with ``--fake``
over its pipes. That is the two rigs the suite already runs green: the
dispatch rig of test_sw2b_rpc_wiring.py and the direct ``Client(sup, ...)``
construction of the backlog test, with the stub/fake worker of
test_the_agent_service_stops_cleanly_and_tells_windows_the_truth.py.

Why not the subprocess service (ServiceProcess) for the drive: connecting
over the service socket and ACTING is refused to a process the admission
judges an agent's own (supervisor._from_an_agent -- a marker plus a pid
walk). On the hosts running this suite's jobs that judgement is made from
the inherited agent-session environment, so a socket window fails closed
there on BOTH trees -- measured 2026-12-25: this file, when it drove over
the socket, failed identically on the untouched base copy, and a test that
is red wherever it runs measures nothing. The in-process path consults no
peer credential at all (may_act is a constructor argument the connection
loop fills from that judgement; here the window is the caller), so the
same assertions hold on every host.

What is pinned is the sequence the moved code produces, recorded from a run
of this drive: hello, then create, then attach (the read), then setMode
(the apply), then shutdown (the end), each answered by its request id and
none answered with an error, the setMode answer exactly the worker's
approval facts, the shutdown answer {"closing": True}, and the window
hearing its session end with reason "shutdown" last. A behaviour change in
the move turns one of these red.
"""

from __future__ import annotations

import asyncio
import json
import os
from pathlib import Path

from delfin.agent.service import protocol, supervisor

REPO = Path(__file__).resolve().parents[1]


class _Collector:
    """The window's side of the wire: collects decoded lines, never stalls."""

    transport = None                      # nothing queues: send_bytes just writes

    def __init__(self) -> None:
        self.messages: list[dict] = []

    def write(self, data: bytes) -> None:
        for line in data.decode("utf-8").splitlines():
            if line.strip():
                self.messages.append(json.loads(line))

    def close(self) -> None:
        pass


def _answer(messages: list[dict], msg_id: int) -> dict:
    """The one answer to ``msg_id`` -- an error raises, so a refused step
    fails the sequence with the service's own words."""
    hits = [m for m in messages if m.get("id") == msg_id]
    assert len(hits) == 1, f"request {msg_id} answered {len(hits)} times"
    m = hits[0]
    if "error" in m:
        raise AssertionError(f"request {msg_id} refused: {m['error']}")
    return m["result"]


def test_create_read_apply_end_sequence_as_recorded_on_the_base(tmp_path,
                                                                monkeypatch):
    # The service's own sinks go under tmp (the sleep test's pattern): the
    # worker's cwd, the roster, the logs. The worker subprocess resolves
    # THIS tree's delfin, as ServiceProcess arranges with PYTHONPATH=REPO,
    # and resolves its ~/.delfin sinks under the tmp HOME the suite's
    # child_env gives every child (conftest's measured 2026-09-22 rule).
    from conftest import child_env
    child = child_env(tmp_path)
    child.update(DELFIN_RUNTIME_DIR=str(tmp_path / "rt"),
                 DELFIN_AGENT_SERVICE_DIR=str(tmp_path / "service"),
                 PYTHONPATH=os.pathsep.join(
                     [str(REPO), os.environ.get("PYTHONPATH", "")]).rstrip(os.pathsep))
    for key in list(os.environ):
        if key not in child:
            monkeypatch.delenv(key, raising=False)
    for key, value in child.items():
        monkeypatch.setenv(key, value)
    (tmp_path / "rt").mkdir()
    workspace = tmp_path / "workspace"
    workspace.mkdir()

    async def drive() -> list[dict]:
        sup = supervisor.Supervisor(idle_exit_s=10.0)
        window = supervisor.Client(sup, None, _Collector(), True, os.getpid())
        seq: list[dict] = []
        try:
            async def ask(msg_id: int, method: str, params: dict | None = None) -> dict:
                await sup._dispatch(window, {"id": msg_id, "method": method,
                                             "params": params or {}})
                return _answer(window.writer.messages, msg_id)

            hello = await ask(1, "hello", {"protocolVersion": protocol.PROTOCOL_VERSION,
                                           "client": "test"})
            assert hello["mayAct"] is True
            created = await ask(2, "session.create", {
                "cwd": str(workspace), "fake": True, "fakeDelay": 0.003})
            sid = created["sessionId"]
            assert {"sessionId", "session", "state", "pending", "events"} <= set(created)
            attached = await ask(3, "session.attach", {"sessionId": sid})
            assert {"session", "state", "pending", "events", "summary"} <= set(attached)
            applied = await ask(4, "session.setMode", {"sessionId": sid,
                                                       "mode": "plan"})
            ended = await ask(5, "session.shutdown", {"sessionId": sid})
            # The window hears its session end, with the reason shutdown says.
            deadline = asyncio.get_running_loop().time() + 60.0
            closes = []
            while not closes:
                closes = [m["params"] for m in window.writer.messages
                          if m.get("method") == "event"
                          and (m.get("params") or {}).get("type") == "session.ended"
                          and m["params"].get("session") == sid]
                if closes:
                    break
                if asyncio.get_running_loop().time() > deadline:
                    raise AssertionError("the window never heard session.ended")
                await asyncio.sleep(0.02)
            seq = [
                {"method": "hello", "mayAct": hello["mayAct"]},
                {"method": "session.create", "answered": sorted(created)},
                {"method": "session.attach", "answered": sorted(attached)},
                {"method": "session.setMode", "answer": applied},
                {"method": "session.shutdown", "answer": ended},
                {"method": "event.session.ended", "reason": closes[0]["reason"]},
            ]
            # No step answered out of order, and no other answer slipped in.
            assert [m.get("id") for m in window.writer.messages if "result" in m] \
                == [1, 2, 3, 4, 5]
            return seq
        finally:
            for sess in list(sup.sessions.values()) + list(sup.starting):
                proc = getattr(sess, "proc", None)
                if proc is not None and proc.returncode is None:
                    proc.kill()

    seq = asyncio.run(drive())

    created_keys = ["events", "pending", "session", "sessionId", "state"]
    attached_keys = ["events", "pending", "session", "state", "summary"]
    assert seq == [
        {"method": "hello", "mayAct": True},
        {"method": "session.create", "answered": created_keys},
        {"method": "session.attach", "answered": attached_keys},
        {"method": "session.setMode", "answer": {"approval": "plan"}},
        {"method": "session.shutdown", "answer": {"closing": True}},
        {"method": "event.session.ended", "reason": "shutdown"},
    ]

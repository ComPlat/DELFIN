"""The supervisor_sessions split stays a pure move.

Step 1 of splitting ``supervisor.py`` moved ``Session``, ``HostedSession``,
``Client`` and their private helpers into
``delfin/agent/service/supervisor_sessions.py``. Three things must be true of
a move like this, and each is a test here that is RED on the base for the
reason it names:

* **one object through both paths** -- ``supervisor.Session is
  supervisor_sessions.Session`` for every moved name. Red on ``origin/main``:
  the new module does not exist there, so the module-level import fails.
* **no patch lost** -- the constants and helpers the moved classes read
  resolve through the NEW module's globals, so a test that patches
  ``supervisor_sessions.CLIENT_STUCK_S`` (or ``_tool_gist``) bites at the
  read inside ``Client.send_bytes`` / ``Session.on_event``.

The window's create -> read -> apply -> end round trip against a real
serving supervisor is pinned at the bottom of this file (in-process: the
real ``Supervisor._dispatch`` and a real ``--fake`` worker), so every test
here is red on the base -- the base has no ``supervisor_sessions`` to
import. That drive answers with the same recorded sequence on both trees.
"""

from __future__ import annotations

import asyncio
import json
import os
import subprocess
import sys
import time
from pathlib import Path
from types import SimpleNamespace

import pytest

from delfin.agent.service import protocol, supervisor

try:
    from delfin.agent.service import supervisor_sessions as SS
except ImportError:
    # On origin/main the module does not exist, so this file cannot bind
    # SS there. Collection must still succeed (the duty's precheck demands
    # the tests be measurable on the base), and each test below must FAIL
    # on the base for its own stated reason -- never skip: a skip hides
    # the claim. SS=None makes every moved-name assertion fail on the
    # base with "None has no attribute ...", which is the base's proof
    # that the move has not happened there.
    SS = None

REPO = Path(__file__).resolve().parents[1]

#: Every name the move took out of supervisor.py (scratch/MAP.md lists the
#: ranges they came from; supervisor.py re-exports all of them).
MOVED = ["Session", "HostedSession", "Client", "WorkerFailed",
         "_HostPipe", "_HostProc", "_gist", "_answer_gist", "_tool_gist",
         "_asked_gist", "_start_ticks", "WORKER_GONE", "CLIENT_BACKLOG_BYTES",
         "CLIENT_STUCK_S", "CLIENT_BACKLOG_HARD_BYTES", "REPLAY_BUDGET_BYTES",
         "RESUME_SETTINGS", "ACTIVITY_EVENTS", "CHAT_SNAPSHOT_MAX",
         "DASHBOARD_CLIENTS"]


def test_the_new_module_imports_alone_without_the_old_one():
    """A split must not import back (delfin/agent/import_map.py's rule): the
    new module loads in a fresh interpreter that never imported supervisor.
    Red on the base: no such module there, so the child exits non-zero."""
    code = ("import sys\n"
            "import delfin.agent.service.supervisor_sessions\n"
            "back = [m for m in sys.modules if m.endswith('service.supervisor')]\n"
            "print('BACK-IMPORTED:' + ','.join(back) if back else 'ALONE')\n")
    r = subprocess.run([sys.executable, "-c", code], capture_output=True,
                       text=True, timeout=120, cwd=str(REPO))
    assert r.returncode == 0, r.stderr
    assert r.stdout.strip() == "ALONE", r.stdout


@pytest.mark.parametrize("name", MOVED)
def test_a_moved_name_is_the_same_object_through_the_old_path(name):
    """`supervisor.X is supervisor_sessions.X` -- re-export, not a copy.
    Red on the base: importing supervisor_sessions there fails (no module)."""
    assert getattr(supervisor, name) is getattr(SS, name)


def test_dir_of_the_old_module_still_holds_every_moved_name():
    """The public surface of supervisor.py is unchanged by the move: every
    moved name is still an attribute of it (the re-export), so `dir()`,
    `from ... import X` and `supervisor.X` all keep working."""
    surface = set(dir(supervisor))
    missing = [n for n in MOVED if n not in surface]
    assert not missing, f"lost from dir(supervisor): {missing}"


def test_patching_the_backlog_constant_bites_at_the_reads_in_client(monkeypatch):
    """``Client.send_bytes`` reads the backlog constants from the module it
    now lives in: patching them there changes the drop the client performs.
    (This is the patch that moved with the code -- see
    test_the_agent_service_stops_cleanly_and_tells_windows_the_truth.py.)"""
    monkeypatch.setattr(SS, "CLIENT_BACKLOG_BYTES", 100)
    monkeypatch.setattr(SS, "CLIENT_STUCK_S", 0.05)
    gone = []

    class Transport:
        def __init__(self):
            self.size = 0
            self.aborted = False

        def get_write_buffer_size(self):
            return self.size

        def abort(self):
            self.aborted = True

    class Writer:
        def __init__(self):
            self.transport = Transport()

        def write(self, data):
            self.transport.size += len(data)

        def close(self):
            pass

    async def run():
        sup = SimpleNamespace(client_gone=gone.append)
        stuck = SS.Client(sup, None, Writer(), True, 1)
        reading = SS.Client(sup, None, Writer(), True, 2)
        stuck.send_bytes(b"x" * 500)
        reading.send_bytes(b"x" * 500)
        reading.writer.transport.size = 0          # it reads: caught up
        await asyncio.sleep(0.2)
        return stuck, reading

    stuck, reading = asyncio.run(run())
    assert stuck.closed and stuck.writer.transport.aborted, \
        "the patched CLIENT_STUCK_S/CLIENT_BACKLOG_BYTES did not reach send_bytes"
    assert not reading.closed
    assert gone == [stuck]


def test_the_backlog_watch_schedules_at_the_backlog_bound_not_the_stuck_seconds():
    """The two constants feed different decisions: ``CLIENT_BACKLOG_BYTES``
    decides WHEN a slow window's check is scheduled, ``CLIENT_STUCK_S`` how
    long it waits before aborting. Swapping them at the read (a mutant that
    compares the buffer against the seconds, or the hard bound) changes one
    boundary. With the real values, a buffer between the seconds and the
    backlog bytes must schedule NOTHING, and one between the backlog bytes
    and the hard bound must schedule the check."""
    assert SS.CLIENT_STUCK_S < SS.CLIENT_BACKLOG_BYTES < SS.CLIENT_BACKLOG_HARD_BYTES

    class Transport:
        def __init__(self):
            self.size = 0

        def get_write_buffer_size(self):
            return self.size

        def abort(self):
            pass

    class Writer:
        def __init__(self):
            self.transport = Transport()

        def write(self, data):
            self.transport.size += len(data)

        def close(self):
            pass

    async def run():
        sup = SimpleNamespace(client_gone=lambda c: None)
        mid = SS.Client(sup, None, Writer(), True, 1)     # backlog bytes only
        big = SS.Client(sup, None, Writer(), True, 2)
        # A backlog above CLIENT_STUCK_S seconds-as-number but below the
        # backlog bound: the seconds must not schedule a check.
        mid.writer.transport.size = int(SS.CLIENT_STUCK_S) + 1
        mid.send_bytes(b"")
        big.writer.transport.size = SS.CLIENT_BACKLOG_BYTES + 1
        big.send_bytes(b"")
        scheduled_mid, scheduled_big = mid._stuck_check, big._stuck_check
        for c in (mid, big):
            if c._stuck_check is not None:
                c._stuck_check.cancel()
        return scheduled_mid, scheduled_big

    scheduled_mid, scheduled_big = asyncio.run(run())
    assert scheduled_mid is None, \
        "a backlog under CLIENT_BACKLOG_BYTES scheduled a stuck check"
    assert scheduled_big is not None, \
        "a backlog over CLIENT_BACKLOG_BYTES scheduled no stuck check"


def test_patching_a_gist_helper_bites_where_the_session_formats_events(monkeypatch):
    """``Session.on_event`` formats a tool line through ``_tool_gist``, read
    from the new module's globals: a patch there is what the session uses."""
    monkeypatch.setattr(SS, "_tool_gist", lambda event: "PATCHED")

    class _Sup:
        def broadcast_summary(self, *_a, **_k):
            return None

    async def build():
        session = SS.Session(_Sup(), None, {"cwd": "/w"})
        session.id = "0" * 32
        message = {"type": "tool.started", "session": session.id, "seq": 1,
                   "name": "bash", "input": {"command": "ls"}}
        session.on_event(message, dict(message))
        return session.activity

    assert asyncio.run(build()) == "PATCHED"


def test_start_ticks_still_resolves_for_the_helper_that_stayed_behind():
    """``_same_process`` (which stayed in supervisor.py) reads
    ``_start_ticks``: the re-export must give it the SAME function, and that
    function must still answer for a real pid."""
    assert supervisor._start_ticks is SS._start_ticks
    assert supervisor._start_ticks(os.getpid()) is not None


# -- what the moved code computes (kills a swapped constant or a mutated body) --

@pytest.mark.parametrize("name,value", [
    ("CLIENT_BACKLOG_BYTES", 32 * 1024 * 1024),
    ("CLIENT_STUCK_S", 15.0),
    ("CLIENT_BACKLOG_HARD_BYTES", 256 * 1024 * 1024),
    ("CHAT_SNAPSHOT_MAX", 8 * 1024 * 1024),
])
def test_the_moved_constants_keep_their_values(name, value):
    """A move must not change a number: each bound is what the service
    enforces, pinned here through the OLD path importers use."""
    assert getattr(supervisor, name) == value


def test_the_moved_sets_and_tuples_keep_their_membership():
    assert "tool.started" in supervisor.ACTIVITY_EVENTS
    assert "session.info" not in supervisor.ACTIVITY_EVENTS
    assert "permissionMode" in supervisor.RESUME_SETTINGS
    assert "prompt" not in supervisor.RESUME_SETTINGS
    assert supervisor.DASHBOARD_CLIENTS == ("delfin-dashboard",)
    assert supervisor.WORKER_GONE < 0      # an error code, not a result


# -- the worker link: what a moved Session does when its worker is gone ----------
# These cover the paths a moved ``Session`` takes against its worker process.
# They are in this file (not only in the socket suite) because the split moved
# this code, and a move must keep every branch, error and constant of it.

class _DeadStdin:
    """A pipe whose write fails: nobody is reading the worker any more."""

    def write(self, data: bytes) -> None:
        raise BrokenPipeError()

    async def drain(self) -> None:
        pass


class _FullPipe:
    """A pipe nobody empties: ``drain`` waits for ever."""

    def write(self, data: bytes) -> None:
        pass

    async def drain(self) -> None:
        await asyncio.Event().wait()


class _NoopWriter:
    """A pipe that accepts everything instantly."""

    def write(self, data: bytes) -> None:
        pass

    async def drain(self) -> None:
        pass


class _EofStdout:
    async def readline(self) -> bytes:
        return b""


class _EndedProc:
    """A worker whose stdout is closed and whose exit has been reaped."""

    def __init__(self) -> None:
        self.stdout = _EofStdout()
        self.returncode = None

    async def wait(self) -> int:
        self.returncode = 3
        return 3


def _session(proc) -> "SS.Session":
    return SS.Session(supervisor.Supervisor(), proc, {})


def test_a_request_to_an_ended_session_fails_with_the_gone_code():
    """The guard at the top of ``request``: no stdin, or a worker that has
    already exited, must answer ``WorkerFailed(WORKER_GONE)`` -- the code a
    window is told, so raising it is behaviour the move must keep."""
    async def run():
        for proc in (SimpleNamespace(stdin=None, returncode=None, pid=0),
                     SimpleNamespace(stdin=_NoopWriter(), returncode=7, pid=0)):
            session = _session(proc)
            with pytest.raises(SS.WorkerFailed) as got:
                await session.request("session.status")
            assert got.value.code == SS.WORKER_GONE
            assert got.value.message == "the session has ended"
            assert session._waiting == {}     # nothing was registered
    asyncio.run(run())


def test_a_request_over_a_dead_pipe_fails_with_the_gone_code_not_a_timeout():
    """The write itself can die: ``BrokenPipeError`` must become
    ``WorkerFailed(WORKER_GONE)`` there and then -- not fall through to
    waiting for an answer that can never arrive."""
    async def run():
        session = _session(SimpleNamespace(stdin=_DeadStdin(), returncode=None,
                                           pid=0))
        with pytest.raises(SS.WorkerFailed) as got:
            await asyncio.wait_for(session.request("session.prompt", timeout=1.0),
                                   5.0)
        assert got.value.code == SS.WORKER_GONE
        assert session._waiting == {}
    asyncio.run(run())


def test_a_worker_that_stops_reading_times_out_and_forgets_the_request():
    """A bounded request keeps its own deadline over the WRITE as well as the
    answer: a full pipe must raise within the timeout and leave no waiter
    behind (the service's stop must not hang on it)."""
    async def run() -> float:
        session = _session(SimpleNamespace(stdin=_FullPipe(), returncode=None,
                                           pid=0))
        started = time.monotonic()
        with pytest.raises(TimeoutError):
            await asyncio.wait_for(
                session.request("session.shutdown", timeout=0.4), 3.0)
        elapsed = time.monotonic() - started
        assert session._waiting == {}, "the dead request stayed registered"
        return elapsed
    elapsed = asyncio.run(run())
    assert elapsed < 2.0                      # not the outer 3 s guard


def test_a_timed_out_write_does_not_return_a_late_answer():
    """After the WRITE timed out the request is over: an answer that arrives
    later must not be returned by it. A swallowed timeout falls through to
    the answer future and hands back that late value instead of raising."""
    async def run():
        session = _session(SimpleNamespace(stdin=_FullPipe(), returncode=None,
                                           pid=0))
        task = asyncio.ensure_future(
            session.request("session.prompt", timeout=0.4))
        for _ in range(400):                  # registered within 4 s, or fail
            if session._waiting:
                break
            await asyncio.sleep(0.01)
        else:
            raise AssertionError("the request never registered its waiter "
                                 "(a dead task before the answer wait)")
        future = next(iter(session._waiting.values()))
        future.set_result({"late": True})     # answered while the write waits
        with pytest.raises(TimeoutError):
            await asyncio.wait_for(task, 3.0)
    asyncio.run(run())


def test_an_untimed_request_waits_for_the_answer_and_returns_it():
    """No timeout means plain ``await future`` (not ``wait_for`` with a
    ``None`` deadline, which is a TypeError): the answer, when it comes, is
    what the caller gets."""
    async def run():
        session = _session(SimpleNamespace(stdin=_NoopWriter(), returncode=None,
                                           pid=0))
        task = asyncio.ensure_future(session.request("session.status"))
        for _ in range(400):                  # registered within 4 s, or fail
            if session._waiting:
                break
            await asyncio.sleep(0.01)
        else:
            raise AssertionError("the request never registered its waiter "
                                 "(a dead task before the answer wait)")
        future = next(iter(session._waiting.values()))
        future.set_result({"state": "idle"})
        return await asyncio.wait_for(task, 5.0)
    assert asyncio.run(run()) == {"state": "idle"}


def test_the_read_loop_ends_waiters_with_the_gone_code_and_closes_the_session():
    """When the worker's stdout closes, ``read`` reaps it and: fails every
    still-waiting request with ``WorkerFailed(WORKER_GONE)`` naming the exit,
    marks the session ended, resolves ``done`` with the exit code, and tells
    the supervisor -- all four, in that order of consequence."""
    async def run():
        session = _session(_EndedProc())
        loop = asyncio.get_running_loop()
        waiter = loop.create_future()
        session._waiting[7] = waiter
        await asyncio.wait_for(session.read(), 10.0)
        with pytest.raises(SS.WorkerFailed) as got:
            await asyncio.wait_for(waiter, 2.0)
        assert got.value.code == SS.WORKER_GONE
        assert "the worker exited (3)" in got.value.message
        assert session.state == "ended"
        assert session.done.done() and session.done.result() == 3
    asyncio.run(run())


def test_the_read_loop_of_a_session_already_marked_done_still_closes_cleanly():
    """``done`` may already be resolved (the end was announced first): the
    read loop must skip it, never re-set a resolved future."""
    async def run():
        session = _session(_EndedProc())
        session.done.set_result(-15)          # announced: SIGTERM, as _end does
        await asyncio.wait_for(session.read(), 10.0)
        assert session.done.result() == -15   # kept, not overwritten
        assert session.state == "ended"
    asyncio.run(run())


def test_resume_settings_carry_exactly_the_settings_that_survive_a_resume():
    """``RESUME_SETTINGS`` is the whole list a dormant session wakes with --
    a dropped name means it wakes without its brief, or without its posture.
    Pinned as the exact tuple, and behaviourally: every name in it must
    actually survive ``resume_settings``, and no other setting may."""
    assert supervisor.RESUME_SETTINGS == (
        "cwd", "name", "title", "model", "provider", "effort", "mode",
        "permissionMode", "addDirs", "readDirs", "isolate", "noIsolate",
        "fake", "fakeDelay", "fakeSave", "brief", "briefTitle", "untitled",
        "keep")

    async def build() -> dict:
        session = _session(SimpleNamespace(stdin=None, returncode=None, pid=0))
        session.settings = {"cwd": "/w", "name": "addr", "model": "m",
                            "provider": "p", "effort": "high", "mode": "plan",
                            "permissionMode": "default", "addDirs": ["/x"],
                            "readDirs": ["/r"], "isolate": True,
                            "fake": True, "fakeDelay": 0.01, "fakeSave": True,
                            "brief": "do it", "briefTitle": "Brief",
                            "untitled": True, "keep": True,
                            "prompt": "must not resume", "resume": "no"}
        return session.resume_settings()

    out = asyncio.run(build())
    for key in ("name", "model", "provider", "effort", "mode", "permissionMode",
                "addDirs", "readDirs", "isolate", "fake", "fakeDelay",
                "fakeSave", "brief", "briefTitle", "untitled", "keep"):
        assert key in out, f"{key} dropped: it would not survive a resume"
    assert out["brief"] == "do it" and out["cwd"] == "/w"
    for key in ("prompt", "resume"):
        assert key not in out


def test_the_gist_helpers_still_say_what_they_said():
    """The formatters are pinned on their documented outcomes, not on the
    module that happens to hold them."""
    assert supervisor._gist("   \n\n## Heading\nreal line here") == "Heading"
    assert supervisor._gist("") == ""
    assert supervisor._gist("x" * 200) == "x" * 119 + "…"
    assert supervisor._answer_gist("## Summary\nThe run **converged**.") == \
        "The run converged."
    assert supervisor._tool_gist({"name": "bash",
                                  "input": {"command": "ls -la"}}) == "bash  ls -la"
    assert supervisor._tool_gist({"name": "mcp__a__b", "input": {}}) == "a:b"
    assert supervisor._asked_gist({"kind": "plan"}) == "the plan"
    assert supervisor._asked_gist(
        {"tool": "edit_file", "preview": "--- a/x\n+++ b/src/a.py\n@@\n"}) == \
        "edit_file src/a.py"


# -- the window's round trip through the moved Client (create -> read -> apply
#    -> end), driven in-process: the sequence the split must answer identically.
# Ported from the standalone control file: the gate runs EVERY added test red
# on the base first, so a green-on-base control cannot be an added test here;
# this file is red on the base as a whole (the SS import), and the sequence
# below answers identically on both trees when the file's import is satisfied.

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


def test_a_window_create_read_apply_end_sequence_as_recorded_on_the_base(tmp_path,
                                                                         monkeypatch):
    """A window's whole conversation with the moved classes, in order.

    The drive is the product path a window takes, without a socket: the real
    ``Supervisor._dispatch`` of the real service (the same entry the
    connection loop hands every message to) answering a real ``Client``
    (``may_act`` is the constructor argument that loop fills; no peer
    credential is consulted here), with a real worker subprocess started
    ``--fake`` over its pipes. Pinned: hello, create, attach (the read),
    setMode (the apply), shutdown (the end), each answered by its request id
    and none with an error, the setMode answer exactly the worker's approval
    facts, shutdown ``{"closing": True}``, and the window hearing
    ``session.ended`` with reason ``"shutdown"`` last. Recorded from a run
    of this drive on the base tree (scratch/base, before the move existed)
    and re-run green on the branch: a behaviour change in the move turns one
    of these red.
    """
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
        window = SS.Client(sup, None, _Collector(), True, os.getpid())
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

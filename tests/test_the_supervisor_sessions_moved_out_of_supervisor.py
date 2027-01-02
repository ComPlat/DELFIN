"""The supervisor's sessions and client left ``supervisor.py`` and nothing changed.

``Session``, ``HostedSession`` and ``Client`` -- with the helpers only they use
(``_HostPipe``, ``_HostProc``, ``_gist``, ``_answer_gist``, ``_tool_gist``,
``_asked_gist``, ``_start_ticks``, ``WorkerFailed``) and the limits they read
-- now live in ``delfin/agent/service/supervisor_sessions.py``.  The supervisor
re-exports every one of them so the old import path serves the same objects.

What is held here:

* every moved name read through ``supervisor`` IS the object the new module
  holds, and ``supervisor.py`` no longer defines any of them;
* the new module imports nothing from ``supervisor`` (no import-time cycle);
* the moved module imports alone in a fresh interpreter, without the old one;
* ``supervisor.py``'s own public surface (``dir()``) is unchanged;
* a full create -> read -> apply -> end through the real service socket on
  ``supervisor.Client`` and a stub worker produces the same message sequence
  on ``origin/main`` and on this branch, each tree imported from its own path;
* the two patched limits (``CLIENT_STUCK_S``, ``CLIENT_BACKLOG_BYTES``) still
  bite: patching them on the module that defines ``Client`` drops a stuck
  window.

Red on ``origin/main``: ``delfin.agent.service.supervisor_sessions`` does not
exist there, so every test below fails at the import (or, for the by-path
load, at the missing file).
"""

from __future__ import annotations

import ast
import json
import os
import subprocess
import sys
import tempfile
from pathlib import Path

import pytest

from conftest import child_env

from delfin.agent.service import supervisor

SERVICE = Path(__file__).resolve().parents[1] / "delfin" / "agent" / "service"
NEW = SERVICE / "supervisor_sessions.py"
OLD = SERVICE / "supervisor.py"

#: Top-level names the move carried, read through the old path.
MOVED = (
    "Session",
    "HostedSession",
    "Client",
    "_HostPipe",
    "_HostProc",
    "WorkerFailed",
    "_gist",
    "_answer_gist",
    "_tool_gist",
    "_asked_gist",
    "_start_ticks",
    "ACTIVITY_EVENTS",
    "CHAT_SNAPSHOT_MAX",
    "DASHBOARD_CLIENTS",
    "CLIENT_BACKLOG_BYTES",
    "CLIENT_BACKLOG_HARD_BYTES",
    "CLIENT_STUCK_S",
    "REPLAY_BUDGET_BYTES",
    "RESUME_SETTINGS",
    "WORKER_GONE",
)


def test_the_old_path_serves_the_new_objects():
    """Every moved name through ``supervisor`` is the new module's object."""
    from delfin.agent.service import supervisor_sessions as new

    for name in MOVED:
        assert getattr(supervisor, name) is getattr(new, name), name


def test_supervisor_no_longer_defines_them():
    tree = ast.parse(OLD.read_text(encoding="utf-8"))
    defined = set()
    for node in tree.body:
        if isinstance(node, (ast.ClassDef, ast.FunctionDef, ast.AsyncFunctionDef)):
            defined.add(node.name)
        elif isinstance(node, ast.Assign):
            for target in node.targets:
                if isinstance(target, ast.Name):
                    defined.add(target.id)
    assert not (defined & set(MOVED)), sorted(defined & set(MOVED))


def _runtime_nodes(tree):
    """Every node of *tree* except the body of an ``if TYPE_CHECKING`` block.

    A TYPE_CHECKING block is never executed, so a type-only import there is no
    import-time dependency (delfin/agent/dev_map.py:460 says the same).
    """
    def is_type_checking(test):
        if isinstance(test, ast.Name):
            return test.id == "TYPE_CHECKING"
        if isinstance(test, ast.Attribute):
            return test.attr == "TYPE_CHECKING"
        return False

    stack = list(tree.body)
    while stack:
        node = stack.pop()
        yield node
        for child in ast.iter_child_nodes(node):
            if isinstance(node, ast.If) and is_type_checking(node.test) \
                    and child in node.body:
                continue
            stack.append(child)


def test_the_new_module_does_not_import_supervisor():
    tree = ast.parse(NEW.read_text(encoding="utf-8"))
    for node in _runtime_nodes(tree):
        if isinstance(node, ast.ImportFrom):
            names = [node.module or ""] + [a.name for a in node.names]
        elif isinstance(node, ast.Import):
            names = [a.name for a in node.names]
        else:
            continue
        assert not any(n.endswith("supervisor") for n in names), names


def test_the_new_module_imports_alone(tmp_path):
    """A fresh interpreter imports it without the old module being loaded."""
    code = (
        "import sys\n"
        "import delfin.agent.service.supervisor_sessions as new\n"
        "assert 'delfin.agent.service.supervisor' not in sys.modules, \\\n"
        "    'supervisor was imported by the new module'\n"
        "print('alone')\n"
    )
    env = child_env(tmp_path)
    env.update(PYTHONPATH=str(_repo()))
    env.pop("DELFIN_AGENT_SESSION", None)
    done = subprocess.run([sys.executable, "-c", code], capture_output=True,
                          text=True, timeout=180, env=env)
    assert done.returncode == 0 and "alone" in done.stdout, done.stderr[-1500:]


def test_supervisors_public_surface_is_unchanged():
    """``dir(supervisor)`` is the same name set as on origin/main."""
    with tempfile.TemporaryDirectory(prefix="delfin-sup-surface-") as tmp:
        tree = _export_main(Path(tmp))
        env = {k: v for k, v in os.environ.items() if k != "PYTHONPATH"}
        env.update(PYTHONPATH="", PYTHONHASHSEED="0")
        base = subprocess.run(
            [sys.executable, "-c",
             "import json, sys; sys.path.insert(0, sys.argv[1]);"
             " import delfin.agent.service.supervisor as m;"
             " print(m.__file__);"
             " print(json.dumps(sorted(dir(m))))",
             str(tree)], capture_output=True, text=True, timeout=180, env=env)
    assert base.returncode == 0, base.stderr[-1500:]
    where, names = base.stdout.splitlines()[:2]
    assert where.startswith(str(tree)), where       # the base tree was imported
    # Runtime machinery -- the warnings module writes __warningregistry__ into
    # the globals of whatever module a warning is attributed to -- adds a key
    # to dir() of the in-process import that a fresh subprocess import never
    # carries. That key is state, not the module's authored surface; without
    # this filter the comparison flips on any suite run where a warning was
    # attributed to supervisor before this test executed.
    in_process = sorted(
        n for n in dir(supervisor) if n != "__warningregistry__")
    assert json.loads(names) == in_process


#: The moved values that are data (not callable): their VALUE must be what
#: origin/main had.  A pure move changes where they live, never what they are.
CONSTANTS = (
    "ACTIVITY_EVENTS",
    "CHAT_SNAPSHOT_MAX",
    "DASHBOARD_CLIENTS",
    "CLIENT_BACKLOG_BYTES",
    "CLIENT_BACKLOG_HARD_BYTES",
    "CLIENT_STUCK_S",
    "REPLAY_BUDGET_BYTES",
    "RESUME_SETTINGS",
    "WORKER_GONE",
)


def test_the_moved_constants_have_the_values_main_had():
    """Each moved constant equals what origin/main held, read tree by tree."""
    probe = (
        "import json, sys; sys.path.insert(0, sys.argv[1]);"
        " import delfin.agent.service.supervisor as m;"
        " out = {};\n"
        f"for n in {CONSTANTS!r}:\n"
        "    v = getattr(m, n)\n"
        "    out[n] = sorted(v) if isinstance(v, (frozenset, set, tuple)) else v\n"
        "print(json.dumps(out, sort_keys=True))"
    )
    with tempfile.TemporaryDirectory(prefix="delfin-sup-values-") as tmp:
        tree = _export_main(Path(tmp))
        env = {k: v for k, v in os.environ.items() if k != "PYTHONPATH"}
        env.update(PYTHONPATH="", PYTHONHASHSEED="0")
        base = subprocess.run([sys.executable, "-c", probe, str(tree)],
                              capture_output=True, text=True, timeout=180,
                              env=env)
    assert base.returncode == 0, base.stderr[-1500:]
    expected = json.loads(base.stdout)
    got = {}
    for name in CONSTANTS:
        value = getattr(supervisor, name)
        got[name] = sorted(value) if isinstance(value, (frozenset, set, tuple)) \
            else value
    assert got == expected


# --- the by-path comparison of the message sequence ------------------------

_PROBE = r'''
import asyncio, json, os, sys, tempfile, threading, time
from pathlib import Path

TREE = Path(sys.argv[1]).resolve()
WORK = Path(sys.argv[2]).resolve()
sys.path.insert(0, str(TREE))

from delfin.agent.service import protocol
from delfin.agent.service import supervisor

# SO_PEERCRED is the kernel's answer on CI; in a nested pid namespace or a cage
# that refuses the option it reports 0 (or another pid), which would judge this
# very process an agent.  The same patch tests/conftest.py's truthful_peer
# applies; both trees get it, so the comparison is of the moved code only.
supervisor._peer_pid = lambda sock: os.getpid()

STUB = WORK / "stub_worker.py"
STUB.write_text(
    "import json, sys\n"
    # The supervisor spawns the worker in its runtime dir with no PYTHONPATH:
    # without this the interpreter would import an installed delfin (or none
    # at all, in a cage that hides the host home), never the tree under test.
    f"sys.path.insert(0, {str(TREE)!r})\n"
    "from delfin.agent.service import protocol\n"
    "out = sys.stdout.buffer\n"
    "def send(m):\n"
    "    out.write(protocol.encode(m)); out.flush()\n"
    "seq = 0\n"
    "def event(type_, **f):\n"
    "    global seq\n"
    "    if type_ in protocol.DURABLE_EVENTS:\n"
    "        seq += 1; f['seq'] = seq\n"
    "    send(protocol.event({'type': type_, 'session': 'stub-1', 'ts': 0, **f}))\n"
    "info = {'sessionId': 'stub-1', 'workspace': '/w', 'provider': 'fake',"
    " 'model': 'm', 'mode': 'solo', 'approval': 'default', 'banner': [],"
    " 'notices': []}\n"
    "for line in sys.stdin.buffer:\n"
    "    msg = json.loads(line)\n"
    "    method = msg.get('method')\n"
    "    if method == 'initialize':\n"
    "        send(protocol.result(msg['id'], {'protocolVersion': 1, 'pid': 1,"
    " 'session': info, 'state': 'idle', 'pending': []}))\n"
    "        event('session.info', **info)\n"
    "        event('session.state', state='idle')\n"
    "    elif method == 'session.prompt':\n"
    "        send(protocol.result(msg['id'], {'accepted': True}))\n"
    "        event('user.message', text='go', source='user')\n"
    "        event('turn.started')\n"
    "        event('tool.started', name='Bash', input={'command': 'ls'})\n"
    "        event('permission.asked', requestId='q1', kind='confirm',"
    " tool='Bash', preview='$ ls', options=[], flags={})\n"
    "    elif method == 'permission.reply':\n"
    "        send(protocol.result(msg['id'], {'applied': True, 'message': ''}))\n"
    "        event('permission.resolved', requestId='q1', decision='allow',"
    " by='window')\n"
    "        event('text.ended', text='## Summary\\nAll done.')\n"
    "        event('turn.ended', reason='completed')\n"
    "    elif method == 'session.shutdown':\n"
    "        send(protocol.result(msg['id'], {'closing': True}))\n"
    "        event('session.ended', reason='shutdown', exitCode=0)\n"
    "        break\n"
)

DROP = {"ts", "pid", "createdAt", "lastActivity", "lastInput", "costUsd",
        "seq", "release", "host", "serviceVersion"}
KEEP_SUMMARY = {"sessionId", "title", "name", "workspace", "provider", "model",
                "approval", "state", "pending", "waiting", "answer", "keep",
                "activity", "firstPrompt", "lastPrompt"}


def canon(obj):
    if isinstance(obj, dict):
        out = {}
        for k, v in obj.items():
            if k in DROP:
                continue
            if k == "summary" and isinstance(v, dict):
                out[k] = {sk: canon(sv) for sk, sv in v.items()
                          if sk in KEEP_SUMMARY}
                continue
            out[k] = canon(v)
        return out
    if isinstance(obj, list):
        return [canon(x) for x in obj]
    return obj


def serve_in_thread(sup, sock):
    loop = asyncio.new_event_loop()
    asyncio.set_event_loop(loop)
    done = threading.Event()

    def run():
        try:
            loop.run_until_complete(sup.serve(sock))
        except Exception:
            pass
        finally:
            done.set()

    t = threading.Thread(target=run, daemon=True)
    t.start()
    for _ in range(400):
        if sock.exists():
            return loop, t, done
        time.sleep(0.05)
    raise RuntimeError("the supervisor socket never appeared")


def main():
    from delfin.agent.service.client import ServiceClient

    rt = Path(tempfile.mkdtemp(prefix="dpr", dir="/tmp"))
    os.environ["DELFIN_RUNTIME_DIR"] = str(rt)
    (rt / ("delfin-%d" % os.getuid())).mkdir(mode=0o700)
    sock = rt / ("delfin-%d" % os.getuid()) / "agent.sock"
    sup = supervisor.Supervisor(idle_exit_s=120,
                                worker_cmd=[sys.executable, str(STUB)])
    loop, thread, done = serve_in_thread(sup, sock)
    ws = WORK / "ws"
    ws.mkdir(exist_ok=True)
    c = ServiceClient(sock, client="delfin-dashboard", timeout=30.0)
    log = []

    def note(kind, payload):
        log.append({"kind": kind, "payload": canon(payload)})

    try:
        note("hello", c.request("hello", {
            "protocolVersion": protocol.PROTOCOL_VERSION,
            "client": "delfin-dashboard"}, timeout=10))
        out = c.request("session.create", {"cwd": str(ws)}, timeout=30)
        note("create", out)
        sid = out["sessionId"]
        c.request("session.prompt", {"sessionId": sid, "text": "go"}, timeout=30)
        c.wait_for(lambda e: e.get("type") == "permission.asked", timeout=15)
        note("sessions.list", c.request("sessions.list", timeout=10))
        c.request("permission.reply", {"sessionId": sid, "requestId": "q1",
                                       "choice": "y"}, timeout=15)
        c.wait_for(lambda e: e.get("type") == "turn.ended", timeout=15)
        c.request("session.shutdown", {"sessionId": sid}, timeout=15)
        c.wait_for(lambda e: e.get("type") == "session.ended", timeout=15)
        summaries = [e.get("summary") for e in list(c.events)
                     if e.get("type") == "session.summary"]
        note("summaries", summaries[-4:])
        types = []
        for e in list(c.events):
            t = e.get("type")
            if not types or types[-1] != t:
                types.append(t)
        note("event_types", types)
    finally:
        c.close()
        loop.call_soon_threadsafe(sup.stop, "done")
        done.wait(timeout=10)
        loop.call_soon_threadsafe(loop.stop)
        thread.join(timeout=5)
    print(json.dumps(log, sort_keys=True))


main()
'''


def _export_main(dest: Path) -> Path:
    """``origin/main`` extracted under *dest* (the caller owns the dir)."""
    from delfin.agent import quality

    tree = dest / "tree"
    quality.export_rev(_repo(), "origin/main", tree)
    return tree


def _repo() -> Path:
    return Path(__file__).resolve().parents[1]


def _run_probe(tree: Path, work: Path) -> list[dict]:
    work.mkdir(parents=True, exist_ok=True)
    probe = work / "probe.py"
    probe.write_text(_PROBE, encoding="utf-8")
    env = {k: v for k, v in os.environ.items() if k != "PYTHONPATH"}
    env.update(PYTHONPATH="", DELFIN_AGENT_SESSION="", PYTHONHASHSEED="0")
    env.pop("DELFIN_AGENT_SESSION", None)
    env["DELFIN_SCRATCH_STATE"] = str(work / "state")
    (work / "state" / ".delfin").mkdir(parents=True, exist_ok=True)
    done = subprocess.run([sys.executable, str(probe), str(tree), str(work)],
                          cwd=work, capture_output=True, text=True,
                          env=env, timeout=300)
    assert done.returncode == 0, done.stderr[-2500:]
    return json.loads(done.stdout)


def test_create_read_apply_end_through_the_socket_is_identical():
    """The message sequence the window sees is byte-identical on main and here."""
    with tempfile.TemporaryDirectory(prefix="delfin-sup-pair-") as tmp:
        base = _export_main(Path(tmp) / "base")
        left = _run_probe(base, Path(tmp) / "a")
        right = _run_probe(_repo(), Path(tmp) / "b")
    # ``service.hello`` carries the deployed build and the install root (optional
    # protocol additions, tests/fixtures/protocol_releases.json). The root names
    # the tree each probe imported, so it differs between the two trees by
    # construction; both fields are held on this tree and set aside for the
    # byte comparison of everything else.
    _tree_fields = ("build", "installRoot")
    hello = next(e["payload"] for e in right if e["kind"] == "hello")
    assert all(k in hello for k in _tree_fields), hello
    for seq in (left, right):
        for entry in seq:
            if entry["kind"] == "hello":
                for k in _tree_fields:
                    entry["payload"].pop(k, None)
    assert left == right, (json.dumps(left, sort_keys=True),
                           json.dumps(right, sort_keys=True))
    # Not an empty sequence: each stage left a message.
    kinds = [entry["kind"] for entry in left]
    assert kinds == ["hello", "create", "sessions.list", "summaries",
                     "event_types"], kinds
    types = next(e["payload"] for e in left if e["kind"] == "event_types")
    assert "permission.asked" in types and "session.ended" in types, types


# --- the patch-bites check ------------------------------------------------


def test_patching_the_limits_on_the_defining_module_drops_a_stuck_window(
        monkeypatch):
    """The two patched limits are read from the globals of Client's module."""
    import asyncio

    from types import SimpleNamespace

    owner = sys.modules[supervisor.Client.__module__]
    monkeypatch.setattr(owner, "CLIENT_STUCK_S", 0.1)
    monkeypatch.setattr(owner, "CLIENT_BACKLOG_BYTES", 100)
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
        stuck = supervisor.Client(sup, None, Writer(), True, 1)
        reading = supervisor.Client(sup, None, Writer(), True, 2)
        stuck.send_bytes(b"x" * 500)
        reading.send_bytes(b"x" * 500)
        reading.writer.transport.size = 0
        await asyncio.sleep(0.3)
        return stuck, reading

    stuck, reading = asyncio.run(run())
    assert stuck.closed and stuck.writer.transport.aborted
    assert not reading.closed
    assert gone == [stuck]


# --- the decisions of the moved bodies -------------------------------------
#
# Each test below pins one decision a one-line mutation of the moved code
# could flip; the land check picks such mutations and every one must die.


def test_the_tool_gist_names_an_mcp_tool_by_server_and_tool():
    event = {"name": "mcp__srv__tool", "input": {"path": "/a/b.py"}}
    assert supervisor._tool_gist(event) == "srv:tool  /a/b.py"
    assert supervisor._tool_gist({"name": "mcp__bare"}) == "mcp__bare"


def test_the_asked_gist_names_the_file_a_diff_plan_touches():
    asked = {"kind": "diff", "tool": "Edit",
             "preview": "--- a/old\n+++ b/x.py\n@@ -1 +1 @@"}
    assert supervisor._asked_gist(asked) == "Edit x.py"


def test_a_request_after_the_session_ended_refuses_with_worker_gone():
    import asyncio

    from types import SimpleNamespace

    async def run():
        proc = SimpleNamespace(stdin=None, returncode=None, pid=0)
        session = supervisor.Session(SimpleNamespace(), proc, {})
        with pytest.raises(supervisor.WorkerFailed) as caught:
            await session.request("ping", timeout=0.3)
        return caught.value

    err = asyncio.run(run())
    assert err.code == supervisor.WORKER_GONE, err


def test_a_request_without_a_timeout_waits_for_the_answer():
    import asyncio

    from types import SimpleNamespace

    class Stdin:
        def write(self, data):
            self.sent = data

        async def drain(self):
            pass

    async def run():
        proc = SimpleNamespace(stdin=Stdin(), stdout=None, returncode=None, pid=0)
        session = supervisor.Session(SimpleNamespace(), proc, {})

        async def answer():
            while session._waiting.get(1) is None:
                await asyncio.sleep(0)
            session._waiting[1].set_result("pong")

        task = asyncio.create_task(answer())
        try:
            return await session.request("ping")
        finally:
            task.cancel()

    assert asyncio.run(run()) == "pong"


def test_a_broken_worker_pipe_refuses_with_worker_gone():
    import asyncio

    from types import SimpleNamespace

    class Broken:
        def write(self, data):
            raise BrokenPipeError("gone")

        async def drain(self):
            pass

    async def run():
        proc = SimpleNamespace(stdin=Broken(), stdout=None, returncode=None, pid=0)
        session = supervisor.Session(SimpleNamespace(), proc, {})
        with pytest.raises(supervisor.WorkerFailed) as caught:
            await session.request("ping", timeout=0.3)
        return caught.value

    err = asyncio.run(run())
    assert err.code == supervisor.WORKER_GONE, err


def test_a_drain_that_times_out_leaves_the_answer_future_pending():
    import asyncio

    from types import SimpleNamespace

    class FullPipe:
        def write(self, data):
            pass

        async def drain(self):
            await asyncio.Event().wait()

    class RecordingDict(dict):
        def __init__(self):
            super().__init__()
            self.futures = []

        def __setitem__(self, key, value):
            self.futures.append(value)
            super().__setitem__(key, value)

    async def run():
        proc = SimpleNamespace(stdin=FullPipe(), stdout=None, returncode=None, pid=0)
        session = supervisor.Session(SimpleNamespace(), proc, {})
        session._waiting = RecordingDict()
        outcome = []

        async def one():
            try:
                await session.request("ping", timeout=0.2)
                outcome.append("returned")
            except BaseException as exc:      # noqa: BLE001 - recorded by name
                outcome.append(type(exc).__name__)

        # Bounded: a worker that ignores the request's time limit must FAIL
        # this test, never hang it.
        await asyncio.wait_for(one(), timeout=5)
        return outcome, session._waiting

    outcome, waiting = asyncio.run(run())
    assert outcome == ["TimeoutError"], outcome
    assert waiting == {}, waiting
    assert waiting.futures and not waiting.futures[0].cancelled(), (
        "a drain timeout cancelled the answer future")


def _session_with_stdout(lines):
    import asyncio

    from types import SimpleNamespace

    class Out:
        def __init__(self, lines):
            self._lines = list(lines)

        async def readline(self):
            # Yield to the loop on every call: a loop that fails to notice
            # end-of-file must still let a wait_for timer cancel it.
            await asyncio.sleep(0)
            return self._lines.pop(0) if self._lines else b""

    class Proc:
        pid = 0
        returncode = None

        def __init__(self):
            self.stdin = None
            self.stdout = Out(lines)

        async def wait(self):
            self.returncode = 0
            return 0

    return supervisor.Session(SimpleNamespace(session_ended=lambda s: None),
                              Proc(), {})


def test_read_leaves_an_already_answered_future_alone_when_the_worker_dies():
    import asyncio

    async def run():
        session = _session_with_stdout([b""])
        loop = asyncio.get_running_loop()
        answered = loop.create_future()
        answered.set_result("done")
        session._waiting[1] = answered
        # Bounded: an end-of-file that is not noticed must FAIL this test,
        # never hang it.
        await asyncio.wait_for(session.read(), timeout=5)
        return session

    session = asyncio.run(run())
    assert session.state == "ended"


def test_read_keeps_a_done_future_already_set_when_the_worker_dies():
    import asyncio

    async def run():
        session = _session_with_stdout([b""])
        session.done.set_result(0)
        await asyncio.wait_for(session.read(), timeout=5)
        return session

    session = asyncio.run(run())
    assert session.state == "ended"
    assert session.done.done()

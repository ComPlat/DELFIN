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
serving supervisor is the CONTROL that passes identically on both trees; it
lives in tests/test_a_window_create_read_apply_end_sequence_survives_the_split.py
(it imports only the OLD module, so it stays green on the base).
"""

from __future__ import annotations

import asyncio
import os
import subprocess
import sys
from pathlib import Path
from types import SimpleNamespace

import pytest

from delfin.agent.service import supervisor
from delfin.agent.service import supervisor_sessions as SS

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

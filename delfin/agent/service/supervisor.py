"""The agent service: the process the sessions live in, one per user and host.

    python -m delfin.agent.service.supervisor [--idle-exit SECONDS]

Started by ``delfin-agent tui`` when it is not running (``launcher.py``),
detached from the terminal, so a session keeps working after its window
closes and the next window attaches to it again -- the way tmux keeps a
shell, and the way agent CLIs keep their background agents.

    window ──socket── supervisor ──pipe── worker (one per session)
    window ──socket──/            \\──pipe── worker

* Every session is one worker process (``worker.py``) speaking the TUI
  protocol on its pipes. The supervisor starts it, hands it requests from
  any window, and fans its events out to every window attached to it.
* A window that attaches gets the session's last turns from its event log
  first (``eventlog.py``), then the live events; the sequence numbers drop
  what it would otherwise see twice.
* Every window hears a summary of every session whenever one changes
  (state, posture, cost, open questions) -- what the agent view draws.
* An approval is answered by whichever window answers first; the worker
  refuses a second answer, and every window hears ``permission.resolved``.
* A process an agent session started (its shell, a background job, a
  child of those) is answered watch-only: it cannot answer approvals,
  send prompts or end sessions through this socket (``_from_an_agent``).
  It is recognised by ancestry (each worker is a subreaper on Linux, so
  a detached process stays below its worker while the worker runs) or by
  the agent marker in its environment. A process that has left both --
  its worker ended, or it started outside the worker's tree and dropped
  the marker -- is not recognised; on hosts where the cage masks the
  socket (bubblewrap, the socket guard, Seatbelt) it cannot connect.

The service ends when ``delfin-agent service stop`` says so, on SIGTERM, on
an emergency stop (``stop_all``), and on its own after ``--idle-exit``
seconds with no session and no window. Sessions end with it: each worker
saves its session, so a later window can resume it.
"""

from __future__ import annotations

import argparse
import asyncio
import json
import os
import re
import signal
import socket
import sys
import threading
import time
from pathlib import Path
from typing import Any

from . import attention_feed, clusters_feed, eventlog, protocol, rundir

#: What this service does beyond its protocol, for a launcher deciding
#: what it may ask. 2: a dry-run session.shutdown only says what it would
#: cut -- a service before it ignores dryRun and would end the session.
#: 3: attention.list/answer/dismiss and attention.updated (what needs the
#: user, from every DELFIN process), and session.create's brief.
#: 4: one name for every window -- summaries carry ``name``, an empty
#: session.setTitle puts the default back, titles are cut to 50 -- and
#: permission.resolved names the window that answered (``client``).
#: 5: clusters.list, cluster.login/logout and jobs.list (delfin.remote).
#: 6: cluster.detail and job.detail (what Space on an entry shows).
#: 7: clusters.presets, cluster.add/hostkey/pin/remove (the window's add
#: form, delfin.remote.setup), and ORCA's place in a logged-in row.
#: 8: session.host (a dashboard kernel hosts its agent tab's session here;
#: summaries say ``host``), dashboard.chat to dashboard windows, and
#: session.detach's ``release``.
SERVICE_VERSION = 8

#: Requests a window sends to the service itself (the one definition is
#: protocol.SERVICE_REQUESTS, which the TUI's types are generated from).
SERVICE_REQUESTS = protocol.SERVICE_REQUESTS

#: The window name the messenger bridge says hello with (bridge.Bridge.
#: CLIENT_NAME): its prompts are a phone's.
MESSENGER_BRIDGE_CLIENT = "delfin-messenger-bridge"

#: Session requests, forwarded to the session's worker (with "sessionId").
FORWARDED = frozenset({"session.prompt", "session.cancel", "session.setMode",
                       "session.status", "session.replay", "session.shutdown",
                       "permission.reply", "session.commands",
                       "session.completePath", "session.choices",
                       "session.toggleTasks", "session.setTitle"})

#: What a watch-only connection may not do.
ACTING = frozenset({"session.create", "session.merge", "session.prompt",
                    "session.cancel", "session.host",
                    "session.setMode", "session.shutdown", "permission.reply",
                    "session.message", "service.shutdown", "session.toggleTasks",
                    "session.setTitle", "session.setKeep",
                    "attention.answer", "attention.dismiss",
                    "cluster.login", "cluster.logout", "cluster.detail",
                    "job.detail",
                    # What decides where DELFIN's ssh goes is written by a
                    # person in the window, never by an agent's process
                    # (which can only propose a cluster: cluster_propose).
                    "cluster.add", "cluster.hostkey", "cluster.pin", "cluster.remove",
                    # A swarm is created, started and answered by the
                    # user, never by an agent session: the same rule that
                    # keeps an agent from answering its own approvals
                    # (attention.answer) keeps it from launching a swarm
                    # or answering the swarm's queue for itself.
                    "swarm.start", "swarm.pause", "swarm.resume",
                    "swarm.triage.answer"})

UNKNOWN_SESSION = protocol.UNKNOWN_SESSION
WORKER_GONE = protocol.WORKER_GONE

#: A window that stays this far behind for CLIENT_STUCK_S is dropped (it
#: can attach again and replay): a stuck window must not make the service
#: hold its output. A burst -- two replays asked at once -- is not stuck:
#: a window that reads catches up within a second.
CLIENT_BACKLOG_BYTES = 32 * 1024 * 1024
CLIENT_STUCK_S = 15.0
#: Behind by this much, a window is dropped at once.
CLIENT_BACKLOG_HARD_BYTES = 256 * 1024 * 1024

#: Windows at once; more is a runaway process, not a person.
MAX_CLIENTS = 128

#: The longest line a window may send before its hello.
HELLO_LINE_BYTES = 64 * 1024

#: How long a session gets to start (MCP servers, a resumed session).
CREATE_TIMEOUT_S = 180.0

#: How long the sessions get to end and save when the service stops.
SHUTDOWN_GRACE_S = 20.0

#: How long a forwarded request may wait for its session's answer. Every
#: one is answered at once except a model list (session.choices: the
#: provider is asked) and a replay of a long log.
FORWARD_TIMEOUT_S = 120.0

#: The service keeps this much of each session in memory (the replay
#: budget), so an attach never reads the log in the event loop.
REPLAY_BUDGET_BYTES = eventlog.REPLAY_BUDGET_BYTES

#: A session no window shows, with nothing to do and nothing to ask, sleeps
#: after this long: its worker ends (the session is saved) and it wakes when
#: it is used again -- opened, answered, sent a message. 0: never.
#: DELFIN_AGENT_SLEEP_AFTER_S sets it.
SLEEP_AFTER_S = 3600.0

#: A session started new that was never asked anything ends this long after
#: its last window let it go (detached, or the window closed) -- not kept
#: running nor asleep, as Claude Code keeps no empty conversation. The
#: pause lets a prompt sent right behind a detach still reach it.
UNUSED_GRACE_S = 5.0

#: A window's "/keep", "/keep on" or "/keep off" line (session.setKeep).
_KEEP_LINE = re.compile(r"^\s*/keep(?:\s+(on|off))?\s*$", re.IGNORECASE)

#: How long a dormant session (asleep, or left by a service that stopped or
#: died) is kept to be woken; a later service forgets older ones.
DORMANT_KEEP_S = 7 * 86400.0

#: The create settings a session is resumed with -- its brief too: a
#: session about an item waits for the user, and may sleep (or move to a
#: new service) before its first prompt; the worker's log says whether
#: the brief went out already.
RESUME_SETTINGS = ("cwd", "name", "title", "model", "provider", "effort", "mode", "permissionMode",
                   "addDirs", "readDirs", "isolate", "noIsolate", "fake", "fakeDelay", "fakeSave",
                   "brief", "briefTitle", "untitled", "keep")

#: How long a wake waits for the worker of a service that died to finish
#: saving the session (it ends on its own when its pipe closes).
OLD_WORKER_WAIT_S = 30.0

#: How often the attention records are looked at (their size and age: a
#: change there means reading them); on a cluster they are on a network
#: file system, where a timed look is surer than a change notification.
ATTENTION_POLL_S = 2.0
#: Read again at least this often though nothing changed: a notice
#: expires, a session elsewhere closes.
ATTENTION_FULL_S = 60.0

#: How often the jobs DELFIN submitted to its clusters are followed
#: (delfin.remote.watch), and at once after a login.
#: DELFIN_AGENT_CLUSTER_WATCH_S sets it.
CLUSTER_WATCH_S = 60.0


def _cluster_watch_every() -> float:
    try:
        return max(0.2, float(os.environ.get("DELFIN_AGENT_CLUSTER_WATCH_S") or CLUSTER_WATCH_S))
    except ValueError:
        return CLUSTER_WATCH_S


def _on_a_daemon_thread(fn, /, *args, **kwargs) -> "asyncio.Future":
    """``fn`` on a daemon thread of its own, its answer as a future. Not
    to_thread's pool, which the process's exit waits for: a probe of a slow
    tunnel must not hold a stopping service after its run file is gone (a
    tick cut short is done again by the next service)."""
    loop = asyncio.get_running_loop()
    future = loop.create_future()

    def settle(result: Any, exc: BaseException | None) -> None:
        if not future.done():
            if exc is not None:
                future.set_exception(exc)
            else:
                future.set_result(result)

    def run() -> None:
        try:
            result, exc = fn(*args, **kwargs), None
        except BaseException as caught:        # handed to the awaiting task
            result, exc = None, caught
        try:
            loop.call_soon_threadsafe(settle, result, exc)
        except RuntimeError:
            pass                               # the loop has closed: nobody waits

    threading.Thread(target=run, name="delfin-cluster-watch", daemon=True).start()
    return future

#: Summary changes the roster may take with the next write (half a second
#: on): a turn's activity, many a second. Every other change -- state,
#: posture, name, a question -- is written at once.
ACTIVITY_EVENTS = frozenset({"turn.started", "tool.started", "text.started"})

#: How long, after a host link closed without saying it let go, the
#: service waits for the hosting kernel's process to be gone before a
#: worker takes the session over: the kernel holds the session's writer
#: lock and may still be saving (kept_agent_sessions.WAIT_PID_S).
HOST_GONE_WAIT_S = 120.0

#: The largest chat (dashboard.chat) put whole into an attach answer; a
#: replay has to stay well under protocol.MAX_LINE_BYTES.
CHAT_SNAPSHOT_MAX = 8 * 1024 * 1024

#: The hello names of dashboard windows: the only ones sent a hosted
#: session's chat HTML (live_sessions.CLIENT_NAME).
DASHBOARD_CLIENTS = ("delfin-dashboard",)


LINUX = sys.platform.startswith("linux")


def _start_ticks(pid: int) -> int | None:
    try:
        from .. import proc_identity
        return proc_identity.start_ticks(pid)
    except Exception:
        return None


def _process_guard():
    from .. import process_guard
    return process_guard


def _same_process(pid: int, ticks: int | None) -> bool:
    """Whether ``pid`` still runs as the process that had start time
    ``ticks`` (None: any process of that number counts)."""
    if pid <= 0:
        return False
    try:
        os.kill(pid, 0)
    except ProcessLookupError:
        return False
    except OSError:
        pass
    if LINUX:
        try:
            with open(f"/proc/{pid}/stat", "rb") as fh:
                if fh.read().rsplit(b") ", 1)[1][:1] == b"Z":
                    return False          # ended; not reaped yet
        except (FileNotFoundError, PermissionError):
            # hidepid=invisible hides a protected process from the others:
            # alive and ours is not ended. Its start time comes from the
            # register (proc_identity), checked below.
            if not _process_guard().hidden(pid):
                return False
        except (OSError, IndexError):
            return False
    if ticks is None:
        return True
    now = _start_ticks(pid)
    return now is None or now == ticks


def _ppid(pid: int) -> int:
    if not LINUX:
        import subprocess
        try:
            out = subprocess.run(["ps", "-o", "ppid=", "-p", str(pid)],
                                 capture_output=True, text=True, timeout=2)
            return int(out.stdout.strip() or 0)
        except (OSError, ValueError, subprocess.SubprocessError):
            return 0
    try:
        stat = Path(f"/proc/{pid}/stat").read_text()
    except OSError:
        return 0
    # The command name is in parentheses and may contain spaces.
    try:
        return int(stat.rsplit(")", 1)[1].split()[1])
    except (IndexError, ValueError):
        return 0


def _peer_pid(sock: socket.socket) -> int:
    try:
        if LINUX and hasattr(socket, "SO_PEERCRED"):
            import struct
            creds = sock.getsockopt(socket.SOL_SOCKET, socket.SO_PEERCRED,
                                    struct.calcsize("3i"))
            return struct.unpack("3i", creds)[0]
        if sys.platform == "darwin":
            # SOL_LOCAL (0), LOCAL_PEERPID (2): <sys/un.h>
            return int(sock.getsockopt(0, 2))
    except OSError:
        pass
    return 0


def _gist(text: str, limit: int = 120) -> str:
    """The first line that says something, cut to ``limit``."""
    for line in str(text or "").splitlines():
        line = " ".join(line.split()).lstrip("#*->` ").strip()
        if line:
            return line if len(line) <= limit else line[:limit - 1] + "…"
    return ""


def _answer_gist(text: str, limit: int = 120) -> str:
    """An answer in a line: its first sentence rather than its heading (an
    answer opens with "## Summary" as often as not), without the markdown
    that marks emphasis or code."""
    lines = [" ".join(line.split()) for line in str(text or "").splitlines()]
    lines = [line for line in lines if line.strip("#*->` ")]
    if not lines:
        return ""
    prose = [line for line in lines if not line.startswith("#")]
    line = re.sub(r"\*\*|__|`", "", (prose or lines)[0].lstrip("#*->` ")).strip()
    return line if len(line) <= limit else line[:limit - 1] + "…"


def _tool_gist(event: dict) -> str:
    """A tool call in a few words: its name and the argument that matters."""
    name = str(event.get("name") or "tool")
    if name.startswith("mcp__"):
        parts = name.split("__", 2)
        if len(parts) == 3:
            name = f"{parts[1]}:{parts[2]}"
    args = event.get("input") or {}
    if isinstance(args, dict):
        for key in ("command", "path", "file_path", "pattern", "query", "url", "description", "name"):
            value = args.get(key)
            if isinstance(value, str) and value.strip():
                return f"{name}  {_gist(value, 80)}"
    return name


def _asked_gist(asked: dict) -> str:
    """The question a session waits on, in a few words."""
    if asked.get("kind") == "ask":
        return _gist(str(asked.get("question") or "a question"))
    if asked.get("kind") == "plan":
        return "the plan"
    preview = str(asked.get("preview") or "")
    target = ""
    for line in preview.splitlines():
        if line.startswith("+++ "):
            target = line[4:].removeprefix("b/").strip()
            break
    return f"{asked.get('tool') or 'a tool'} {target or _gist(preview.lstrip('$ '), 70)}".strip()


def _cmdline_of(pid: int) -> bytes:
    try:
        return Path(f"/proc/{pid}/cmdline").read_bytes()
    except OSError:
        return b""


def _a_dashboard_kernel(pid: int) -> bool:
    """Whether ``pid`` is a dashboard's kernel: an IPython kernel that a
    Voila server started. Recognised by what it runs and by its parent,
    both readable for a protected process (its command line is; its
    environment is not). An agent's command runs below a kernel, never as
    the server's own child, and cannot make the server its parent; one
    that names itself a kernel under another parent stays watch-only. A
    server whose environment carries the agent marker was started by an
    agent's command; its kernels stay watch-only. The dashboard's own
    server protects itself (server_guard), so an unreadable server
    environment is the normal case and is not refused."""
    if not LINUX or pid <= 1:
        return False
    cmdline = _cmdline_of(pid)
    if not cmdline and _process_guard().hidden(pid):
        return _a_hidden_dashboard_kernel(pid)
    if b"ipykernel" not in cmdline:
        return False
    server = _ppid(pid)
    if b"voila" not in _cmdline_of(server):
        return False
    from ..approval_guard import ENV_MARKER
    environ = _environ_of(server)
    return environ is None or f"{ENV_MARKER}=".encode() not in environ


def _a_hidden_dashboard_kernel(pid: int) -> bool:
    """The same question for a kernel /proc does not show (a protected
    process where /proc is mounted ``hidepid=invisible``): its command
    line and its parent cannot be read, so they are taken from what the
    two protected processes registered about themselves. The kernel's
    record must name a live, hidden dashboard server of this user as its
    parent (JPY_PARENT_PID, which Jupyter sets for the kernels it starts),
    and both must serve the same dashboard port.

    The register is written by DELFIN's own processes. An agent's command
    in the cage cannot write it (only its repository is writable there);
    an agent run with no cage at all can, but such a run can already read
    and change everything this user owns. On a host whose /proc shows the
    kernel this branch is never reached."""
    pg = _process_guard()
    kernel = pg.hidden_record(pid, "dashboard kernel")
    if not kernel:
        return False
    try:
        server_pid = int(kernel.get("jpy_parent_pid") or 0)
    except (TypeError, ValueError):
        return False
    server = pg.hidden_record(server_pid, "dashboard server") if server_pid > 1 else None
    if not server:
        return False
    port = str(kernel.get("voila_port") or "")
    return bool(port) and port == str(server.get("voila_port") or "")


def _environ_of(pid: int) -> bytes | None:
    """The environment of ``pid`` (one of the user's own processes), or
    None when it cannot be read. Linux reads /proc; macOS asks ps, which
    shows the environment of the user's own processes (-E)."""
    if LINUX:
        try:
            return Path(f"/proc/{pid}/environ").read_bytes()
        except OSError:
            return None
    import subprocess
    try:
        out = subprocess.run(["ps", "-wwE", "-o", "command=", "-p", str(pid)],
                             capture_output=True, timeout=2)
    except (OSError, subprocess.SubprocessError):
        return None
    if out.returncode != 0 or not out.stdout.strip():
        return None
    return out.stdout


class WorkerFailed(Exception):
    def __init__(self, code: int, message: str):
        super().__init__(message)
        self.code = code
        self.message = message


class Session:
    """One worker process and what the service knows about it."""

    def __init__(self, supervisor: "Supervisor", proc: asyncio.subprocess.Process,
                 settings: dict):
        self.supervisor = supervisor
        self.proc = proc
        self.settings = settings
        self.id = ""
        self.info: dict = {}
        self.state = "starting"
        self.pending: dict[str, dict] = {}
        self.cost = 0.0
        self.created_at = time.time()
        self.last_activity = self.created_at
        self.ended_reason = ""
        #: Being put to sleep: its end makes it dormant, not gone.
        self.sleeping = False
        #: Not put to sleep before this (its worker said it was busy).
        self.sleep_not_before = 0.0
        # What the agent view's row says (SESSION_SUMMARY's last five).
        self.first_prompt = ""
        self.last_prompt = ""
        #: When someone last wrote to it (SESSION_SUMMARY.lastInput); 0: never.
        self.last_input = 0.0
        #: A prompt was forwarded to it (session.prompt): asked something,
        #: even before its worker says so (user.message).
        self.prompted = False
        self.activity = ""
        #: True for a session a dashboard hosts: its tab says its own
        #: working line (the ``activity`` event), so this side must not
        #: overwrite it with the generic words a worker's events give.
        self.host_stream = False
        #: The variant of that line and its slow-phase hint (the tab's own).
        self.activity_mode = ""
        self.activity_hint = ""
        self.answer = ""
        self.subscribers: dict["Client", int] = {}    # client -> last seq replayed
        self._next_id = 0
        self._waiting: dict[int, asyncio.Future] = {}
        self._early: list[dict] = []                  # events before it was registered
        #: The highest sequence number read from the worker. What the
        #: service knows (state, open questions) is exactly the events up
        #: to here: a replay is cut here and a window subscribed here, so
        #: what it is told and what it is shown always agree.
        self.seen_seq = 0
        #: The newest durable events, whole turns, within the replay
        #: budget: what an attach replays (see ``replay``).
        self.recent = eventlog.RecentEvents(REPLAY_BUDGET_BYTES)
        self.done = asyncio.get_running_loop().create_future()
        #: Called with every event, in the service's loop (a schedule's run
        #: follows its session this way: schedule_runner).
        self.listeners: list = []

    # -- talking to the worker ------------------------------------------------------
    async def request(self, method: str, params: dict | None = None,
                      timeout: float | None = None) -> Any:
        if self.proc.stdin is None or self.proc.returncode is not None:
            raise WorkerFailed(WORKER_GONE, "the session has ended")
        self._next_id += 1
        msg_id = self._next_id
        future = asyncio.get_running_loop().create_future()
        self._waiting[msg_id] = future
        loop = asyncio.get_running_loop()
        deadline = None if timeout is None else loop.time() + timeout
        try:
            self.proc.stdin.write(protocol.encode(
                protocol.request(msg_id, method, params or {})))
            # Under the same time limit as the answer: a worker that stops
            # reading its stdin (a full pipe) must not hold this request --
            # or the service's stop -- for ever.
            if deadline is None:
                await self.proc.stdin.drain()
            else:
                await asyncio.wait_for(self.proc.stdin.drain(), max(0.0, deadline - loop.time()))
        except (BrokenPipeError, ConnectionError, RuntimeError):
            self._waiting.pop(msg_id, None)
            raise WorkerFailed(WORKER_GONE, "the session has ended") from None
        except asyncio.TimeoutError:
            self._waiting.pop(msg_id, None)
            raise
        try:
            if deadline is None:
                return await future
            return await asyncio.wait_for(future, max(0.0, deadline - loop.time()))
        finally:
            self._waiting.pop(msg_id, None)

    async def read(self) -> None:
        """Every line the worker writes: answers and events, in order."""
        assert self.proc.stdout is not None
        try:
            while True:
                try:
                    line = await self.proc.stdout.readline()
                except ValueError:
                    # A line over the reader's limit: the worker bounds its
                    # own lines, so this is damage; skip to the next one.
                    continue
                if not line:
                    break
                try:
                    message = json.loads(line)
                except ValueError:
                    continue
                if not isinstance(message, dict):
                    continue
                if message.get("method") == "event":
                    self.on_event(message, message.get("params") or {})
                    continue
                future = self._waiting.get(message.get("id"))
                if future is None or future.done():
                    continue
                if "error" in message:
                    err = message.get("error") or {}
                    future.set_exception(WorkerFailed(
                        int(err.get("code", protocol.INTERNAL_ERROR)),
                        str(err.get("message", "error"))))
                else:
                    future.set_result(message.get("result"))
        finally:
            await self.proc.wait()
            reason = self.ended_reason or f"the worker exited ({self.proc.returncode})"
            for future in list(self._waiting.values()):
                if not future.done():
                    future.set_exception(WorkerFailed(WORKER_GONE, reason))
            self.state = "ended"
            if not self.done.done():
                self.done.set_result(self.proc.returncode)
            self.supervisor.session_ended(self)

    def apply(self, event: dict, *, count_cost: bool = True) -> bool:
        """What ``event`` changes in the service's view of the session;
        True when the summary changed."""
        kind = str(event.get("type") or "")
        if kind == "session.state":
            self.state = str(event.get("state") or self.state)
            return True
        if kind in ("session.info", "session.updated"):
            self.info.update({k: v for k, v in event.items()
                              if k not in ("type", "session", "seq", "ts")})
            return True
        if kind == "permission.asked":
            self.pending[str(event.get("requestId"))] = event
            return True
        if kind == "permission.resolved":
            return self.pending.pop(str(event.get("requestId")), None) is not None
        if kind == "user.message":
            if str(event.get("source") or "user") in ("user", "queued", "steer"):
                self.last_input = float(event.get("ts") or time.time())
            self.last_prompt = _gist(str(event.get("text") or ""))
            self.first_prompt = self.first_prompt or self.last_prompt
            return True
        if kind == "turn.started":
            if not self.host_stream:
                self.activity = "thinking…"
            return True
        if kind == "tool.started":
            if not self.host_stream:
                self.activity = _tool_gist(event)
            return True
        if kind == "text.started":
            if not self.host_stream:
                self.activity = "writing…"
            return True
        if kind == "text.ended":
            gist = _answer_gist(str(event.get("text") or ""))
            if gist:
                self.answer = gist
            return False
        if kind == "turn.ended":
            if count_cost:
                self.cost += float(event.get("costUsd") or 0.0)
            self.activity = ""
            return True
        if kind == "session.ended":
            self.ended_reason = str(event.get("reason") or "")
        return False

    def on_event(self, message: dict, event: dict) -> None:
        self.last_activity = time.time()
        changed = self.apply(event)
        for listener in list(self.listeners):
            try:
                listener(event)
            except Exception:
                pass
        seq = event.get("seq")
        if isinstance(seq, int) and seq > self.seen_seq:
            self.seen_seq = seq
            self.recent.add(event)
        if not self.id:
            # Not registered yet (still starting): the create answer
            # carries these (Supervisor._m_session_create).
            self._early.append(event)
            return
        data = protocol.encode(message)
        for client, replayed in list(self.subscribers.items()):
            if isinstance(seq, int) and seq <= replayed:
                continue                     # already in that window's replay
            client.send_bytes(data)
        if changed:
            self.supervisor.broadcast_summary(
                self, roster_now=str(event.get("type") or "") not in ACTIVITY_EVENTS)

    # -- what windows see ---------------------------------------------------------------
    def summary(self) -> dict:
        # The worker's title once it said one (a rename to the default is
        # "" and stays so); before that, what it was started with.
        if "title" in self.info:
            title = self.info.get("title") or None
        else:
            title = self.settings.get("title") or self.settings.get("name") or None
        workspace = self.info.get("workspace") or self.settings.get("cwd", "")
        return {"sessionId": self.id,
                "title": title,
                "name": protocol.display_name(title, workspace, self.id),
                "workspace": workspace,
                "provider": self.info.get("provider", ""),
                "model": self.info.get("model", ""),
                "approval": self.info.get("approval", ""),
                "state": self.state,
                "pending": len(self.pending),
                "costUsd": round(self.cost, 6),
                "createdAt": round(self.created_at, 3),
                "lastActivity": round(self.last_activity, 3),
                "pid": self.proc.pid,
                "firstPrompt": self.first_prompt or None,
                "lastPrompt": self.last_prompt or None,
                "activity": self.activity or None,
                "activityMode": self.activity_mode or None,
                "activityHint": self.activity_hint or None,
                "waiting": _asked_gist(next(iter(self.pending.values()))) if self.pending else None,
                "answer": self.answer or None,
                "lastInput": round(self.last_input, 3) or None,
                # A swarm/headless run: started --unattended (supervisor.py
                # passes it to the worker). The dashboard groups such
                # sessions apart from the person's own.
                "unattended": bool(self.settings.get("unattended")),
                # Keep session: false once a window switched it off; it
                # then ends with the windows that hold it.
                "keep": self.id not in self.supervisor.not_kept}

    def never_used(self) -> bool:
        """Started new (not resumed, continued, forked; no brief, no
        schedule's run) and never asked anything; idle, nothing open."""
        s = self.settings
        if any(s.get(k) for k in ("resume", "continue", "fork", "brief", "unattended")):
            return False
        return (not self.prompted and not self.first_prompt and not self.last_input
                and self.state == "idle" and not self.pending)

    def resume_settings(self) -> dict:
        """What resumes this session as it is now: its create settings, with
        the model and the posture it has now -- a posture only if it is one
        shift+tab reaches (plan, default, acceptEdits): a wake must not
        bypass what was asked when it started."""
        out = {k: v for k, v in self.settings.items()
               if k in RESUME_SETTINGS and v not in (None, "", [])}
        out["cwd"] = str(self.settings.get("cwd") or self.info.get("workspace") or "")
        # Renamed, or switched to another effort or agent mode since it
        # started: it wakes as it is -- under the address it started with
        # (``name``), called what it is called now (``title``).
        for key, info_key in (("title", "title"), ("effort", "effort"), ("mode", "mode")):
            if self.info.get(info_key):
                out[key] = str(self.info[info_key])
        if "title" in self.info and not self.info.get("title"):
            # Renamed back to the default: said explicitly, or a worker
            # started with -n would take that address as its title again.
            out.pop("title", None)
            out["untitled"] = True
        elif self.info.get("title"):
            out.pop("untitled", None)
        approval = str(self.info.get("approval") or "")
        if approval in ("plan", "default", "acceptEdits"):
            out["permissionMode"] = approval
        if not out.get("fake"):
            for key in ("model", "provider"):
                if self.info.get(key):
                    out[key] = str(self.info[key])
        return out

    def header(self) -> dict:
        event = {"type": "session.info", "session": self.id, "seq": 0,
                 "ts": round(time.time(), 3)}
        event.update({k: v for k, v in self.info.items() if v is not None})
        return event

    def replay(self, turns: int) -> list[dict]:
        """The last ``turns`` turns (0: all the service holds), up to the
        last event it has read -- the same point ``pending`` and ``state``
        stand at -- from memory, never from the log in the event loop."""
        events = eventlog.tail_turns(self.recent.events(), turns, header=self.header())
        if self.recent.dropped and (turns <= 0 or turns > self.recent.turns()):
            # Older turns did not fit the replay budget: say so, where they
            # would have been (right after the header).
            events.insert(1, {**eventlog.OLDER_LEFT_OUT, "session": self.id,
                              "ts": round(time.time(), 3)})
        return events

    async def load_history(self) -> None:
        """What the log already held when this service took the session
        on (a resumed session's earlier turns), merged under the events
        read live since. Read on a thread: a long log must not stall the
        service."""
        try:
            # Read from its end, cut to the budget and sized off the event
            # loop: the loop only splices what fits (a 200 MB log must not
            # stall every window, nor be held in memory whole).
            older, cut = await asyncio.to_thread(eventlog.read_newest,
                                                 eventlog.log_path(self.id),
                                                 REPLAY_BUDGET_BYTES)
        except Exception:
            return
        self.recent.merge_older_sized(older, cut)
        # A resumed session is named by what it was first asked (as far
        # back as the replay window reaches), not by the first message of
        # this run.
        first = next((e for e, _ in older if e.get("type") == "user.message"), None)
        if first is not None:
            self.first_prompt = _gist(str(first.get("text") or "")) or self.first_prompt
        if not self.last_input:
            # A woken or resumed session: when it was last written to, from
            # its log, so a quiet one does not look freshly used.
            typed = [float(e.get("ts") or 0) for e, _ in older if e.get("type") == "user.message"
                     and str(e.get("source") or "user") in ("user", "queued", "steer")]
            self.last_input = max(typed, default=0.0)


class _HostPipe:
    """A host link's writing side, in the shape of a worker's stdin."""

    def __init__(self, writer: asyncio.StreamWriter) -> None:
        self.writer = writer

    def write(self, data: bytes) -> None:
        self.writer.write(data)

    async def drain(self) -> None:
        await self.writer.drain()


class _HostProc:
    """A host link (session.host) in the shape Session expects of its
    worker process: requests are written to the link, answers and events
    read from it; the process is the hosting kernel (its pid, from the
    socket's peer credentials). Ending it closes the link -- never a
    signal to the kernel, which runs the person's other sessions too."""

    def __init__(self, client: "Client") -> None:
        self.client = client
        self.pid = client.peer_pid
        self.stdin = _HostPipe(client.writer)
        self.stdout = client.reader
        self.returncode: int | None = None

    async def wait(self) -> int:
        if self.returncode is None:
            self.returncode = 0
        return self.returncode

    def send_signal(self, _signum: int) -> None:
        self.client.close()

    def kill(self) -> None:
        self.client.close()


class HostedSession(Session):
    """A session a dashboard's kernel drives (session.host), held here.

    The kernel runs the turns -- the agent tab's own turn code, slash
    commands, uploads and dashboard mode stay where they work -- and this
    service holds what every window shares: the name, the replay, the
    state and open questions, Keep session. Requests from any window are
    forwarded to the kernel over the link as they would be to a worker.

    Differences from a worker's session: the chat HTML (``dashboard.chat``)
    is kept whole and passed on to dashboard windows only; ``host.*``
    events are the service's own; it is never put to sleep or ended as
    unused (its kernel is its window); what follows its host going away
    is ``Supervisor._host_gone``'s to decide.
    """

    def __init__(self, supervisor: "Supervisor", client: "Client", settings: dict):
        super().__init__(supervisor, _HostProc(client), settings)  # type: ignore[arg-type]
        self.host_client = client
        self.host_ticks = _start_ticks(client.peer_pid)
        #: Its own tab says its working line (the ``activity`` event); the
        #: generic words a worker's events give would replace them.
        self.host_stream = True
        #: The host said it let go on purpose (host.released): {"end": bool}.
        self.released: dict | None = None
        self.chat_html = ""
        self.chat_v = 0
        #: The session's event log: written here for a hosted session (a
        #: worker writes its own), numbered here -- the kernel never writes
        #: into the service's files.
        self.log: eventlog.EventLog | None = None

    def on_event(self, message: dict, event: dict) -> None:
        kind = str(event.get("type") or "")
        if kind in protocol.DURABLE_EVENTS:
            event.pop("seq", None)
            if self.log is not None:
                self.log.stamp(event)
        if kind == "dashboard.chat":
            self._chat(message, event)
            return
        if kind == "host.released":
            self.released = {"end": bool(event.get("end"))}
            return
        if kind == "host.keep":
            if self.id:
                self.supervisor.set_keep(None, self.id, bool(event.get("keep")))
            return
        if kind == "activity":
            # The line the hosting tab's own working indicator is on, with
            # the variant it shows (gated / queued / stale), its slow-phase
            # hint and its phase. Kept here so the session's summary says it
            # -- a window that attaches mid-turn draws it at once -- and
            # passed on to the attached windows, which is what lets a
            # second window draw the tab's own line rather than one of its
            # own. The event goes to the subscribers here because it is
            # live-only: it must not reach a later window's replay, where a
            # clock of an hour ago would be drawn as the present.
            self.activity = str(event.get("line") or "")
            self.activity_mode = str(event.get("mode") or "")
            self.activity_hint = str(event.get("hint") or "")
            data = protocol.encode(protocol.event(event))
            for client in list(self.subscribers):
                client.send_bytes(data)
            self.supervisor.broadcast_summary(self)
            return
        super().on_event(message, event)

    def _chat(self, message: dict, event: dict) -> None:
        try:
            version = int(event.get("v") or 0)
            if "html" in event:
                html = str(event.get("html") or "")
            else:
                if int(event.get("base") or 0) != self.chat_v:
                    return               # out of step; the host sends a whole one next
                keep = max(0, int(event.get("keep") or 0))
                html = self.chat_html[:keep] + str(event.get("tail") or "")
        except (TypeError, ValueError):
            return
        self.chat_html, self.chat_v = html, version
        data = protocol.encode(message)
        for client in list(self.subscribers):
            if client.name in DASHBOARD_CLIENTS:
                client.send_bytes(data)

    def chat_snapshot(self) -> list[dict]:
        """The chat as it is now, whole, for an attach answer; [] when
        there is none yet or it is too large to send in one."""
        if not self.chat_html or len(self.chat_html) > CHAT_SNAPSHOT_MAX:
            return []
        return [{"type": "dashboard.chat", "session": self.id, "ts": round(time.time(), 3),
                 "v": self.chat_v, "html": self.chat_html}]

    def summary(self) -> dict:
        out = super().summary()
        out["host"] = "dashboard"
        return out

    def never_used(self) -> bool:
        return False                     # its kernel is its window

    def resume_settings(self) -> dict:
        out = super().resume_settings()
        if out.get("mode") == "dashboard":
            # Dashboard mode drives a dashboard's own tabs; a worker has
            # none. The session goes on in its default mode there.
            out.pop("mode", None)
        return out


def _named(summary: dict) -> dict:
    """A copy of a summary with its display name (a dormant record a
    service before SERVICE_VERSION 4 wrote has none)."""
    out = dict(summary)
    if not out.get("name"):
        out["name"] = protocol.display_name(out.get("title"), out.get("workspace"),
                                            out.get("sessionId"))
    return out


def _elsewhere(ours: set[str]) -> list[dict]:
    """The other open DELFIN sessions on this machine and the cluster's
    shared home -- dashboards and terminal sessions, to watch and message --
    leaving out ``ours`` (the sessions this service runs)."""
    out = []
    try:
        import socket as _socket

        from .. import session_presence
        here = _socket.gethostname()
        for record in session_presence.open_sessions():
            sid = str(record.get("session_id") or "")
            if sid and sid in ours:
                continue
            if record.get("surface") == "dashboard" and not sid \
                    and str(record.get("host") or "") == here:
                # An agent tab of this host without a conversation yet:
                # nothing to watch or join. Once it has one, the tab hosts
                # it here (session.host) and it is one of ``ours``.
                continue
            out.append({"key": record.get("key", ""),
                        "sessionId": sid or None,
                        "title": record.get("title") or None,
                        "workspace": record.get("workspace", ""),
                        "host": record.get("host", ""),
                        "lastActivity": record.get("updated_at")})
    except Exception:
        pass
    return out


class Client:
    """One window's connection."""

    def __init__(self, supervisor: "Supervisor", reader: asyncio.StreamReader,
                 writer: asyncio.StreamWriter, may_act: bool, peer_pid: int):
        self.supervisor = supervisor
        self.reader = reader
        self.writer = writer
        self.may_act = may_act
        self.peer_pid = peer_pid
        self.greeted = False
        self.closed = False
        self.name = ""                    # what it said it is, in its hello
        self._stuck_check: asyncio.TimerHandle | None = None
        #: The session this connection hosts (session.host): from then on
        #: it is that session's pipe, not a window.
        self.hosting: "HostedSession | None" = None
        #: Its requests still being answered (a session.host waits for them).
        self.inflight: set[asyncio.Task] = set()

    def send(self, message: dict) -> None:
        self.send_bytes(protocol.encode(message))

    def send_bytes(self, data: bytes) -> None:
        if self.closed:
            return
        try:
            self.writer.write(data)
        except (ConnectionError, RuntimeError):
            self.close()
            return
        transport = self.writer.transport
        if transport is None:
            return
        behind = transport.get_write_buffer_size()
        if behind > CLIENT_BACKLOG_HARD_BYTES:
            self.close(abort=True)
        elif behind > CLIENT_BACKLOG_BYTES and self._stuck_check is None:
            self._stuck_check = asyncio.get_running_loop().call_later(
                CLIENT_STUCK_S, self._still_behind)

    def _still_behind(self) -> None:
        self._stuck_check = None
        transport = self.writer.transport
        if transport is not None and \
                transport.get_write_buffer_size() > CLIENT_BACKLOG_BYTES:
            # Dropped, backlog and all: a plain close would keep the whole
            # backlog in memory until the window read it.
            self.close(abort=True)

    def close(self, *, abort: bool = False) -> None:
        if self.closed:
            return
        self.closed = True
        if self._stuck_check is not None:
            self._stuck_check.cancel()
            self._stuck_check = None
        try:
            transport = self.writer.transport
            if abort and transport is not None:
                transport.abort()
            else:
                self.writer.close()
        except Exception:
            pass
        self.supervisor.client_gone(self)


class Supervisor:
    def __init__(self, *, idle_exit_s: float = 900.0,
                 worker_cmd: list[str] | None = None,
                 sleep_after_s: float = SLEEP_AFTER_S):
        self.sessions: dict[str, Session] = {}
        self.starting: set[Session] = set()
        self.clients: set[Client] = set()
        #: Connections that host a session (session.host): no window, so
        #: never sent what windows are sent.
        self.hosts: set[Client] = set()
        #: Sessions without a worker that wake when used: asleep, or left by
        #: a service that stopped or died. id -> {"summary", "settings",
        #: "since", "why", "oldPid"}; kept in the roster for a later service.
        self.dormant: dict[str, dict] = {}
        #: Keep session switched off: session id -> the windows that hold
        #: it (switched it off, created it so, or attached while it was
        #: off). It ends, saved, once the last of them has closed its
        #: connection; a detach does not let go. Not here: kept.
        self.not_kept: dict[str, set[Client]] = {}
        self._waking: dict[str, asyncio.Future] = {}
        self._roster_timer: asyncio.TimerHandle | None = None
        self.idle_exit_s = float(idle_exit_s)
        self.sleep_after_s = float(sleep_after_s)
        self.worker_cmd = worker_cmd or [sys.executable, "-m",
                                         "delfin.agent.service.worker"]
        self.started_at = time.time()
        self.quiet_since = time.monotonic()
        self._spawned = 0
        self.stopping: asyncio.Event | None = None
        #: Set once the service begins to stop, by any path, even before
        #: serve() runs (an emergency stop noticed while starting up): no
        #: session starts from here on and nothing acts.
        self.closing = False
        #: Why it stops (said to the windows), and whether a new one follows.
        self.stop_reason = "stop"
        self.restart = False
        self._creating = 0                # session.create calls in flight
        #: The tasks the service runs (requests, readers, connections):
        #: what has to end before it is gone.
        self._tasks: set[asyncio.Task] = set()
        self.server: asyncio.base_events.Server | None = None
        #: What needs the user (attention_feed), as last sent to the windows,
        #: and its version: a window keeps the newest of a list and an
        #: event that cross on the socket.
        self.attention_items: list[dict] = []
        #: From the service's start (seconds, times a million) on: a later
        #: service's lists are newer than any of an earlier one's.
        self.attention_version = int(time.time()) * 1_000_000
        self._attention_fp: tuple | None = None
        self._attention_at = 0.0
        self._attention_titles = attention_feed.Titles()
        self._attention_lock = asyncio.Lock()
        #: Jobs on a cluster with a live tunnel that the watcher follows: the
        #: service waits for them rather than stop for idleness.
        self.cluster_jobs_followed = 0
        self._watch_now: asyncio.Event | None = None
        #: The user's schedules of this host, run as sessions here.
        from .schedule_runner import ScheduleRunner
        self.schedules = ScheduleRunner(self)

    def spawn(self, coro) -> asyncio.Task:
        task = asyncio.create_task(coro)
        self._tasks.add(task)
        task.add_done_callback(self._tasks.discard)
        return task

    # -- the socket -----------------------------------------------------------------------
    async def serve(self, path: Path) -> None:
        self.stopping = asyncio.Event()
        if self.closing:
            self.stopping.set()
        # Before the first window can ask: what a service before this one
        # left to be woken. The roster says from the start that this one
        # runs, and what it holds (a launcher of another release reads it).
        if self._load_dormant():
            self._write_roster()
        try:
            path.unlink()                       # stale: the lock is ours
        except FileNotFoundError:
            pass
        old = os.umask(0o177)
        try:
            self.server = await asyncio.start_unix_server(
                self._accept, path=str(path), limit=protocol.MAX_LINE_BYTES + 1)
        finally:
            os.umask(old)
        os.chmod(path, 0o600)
        idle = self.spawn(self._watch_idle())
        attention = self.spawn(self._watch_attention())
        self._watch_now = asyncio.Event()
        cluster_jobs = self.spawn(self._watch_cluster_jobs())
        heartbeat = self.spawn(self._watch_heartbeat())
        timed = self.spawn(self.schedules.run())
        try:
            await self.stopping.wait()
        finally:
            self.closing = True
            idle.cancel()
            attention.cancel()
            cluster_jobs.cancel()
            heartbeat.cancel()
            timed.cancel()
            self.server.close()
            # Said before anything closes: a window leaves (or, for a
            # restart, reconnects) instead of starting a new service.
            data = protocol.encode(protocol.event({
                "type": "service.stopping", "session": "", "ts": round(time.time(), 3),
                "reason": self.stop_reason, "restart": self.restart}))
            for client in list(self.clients):
                if client.greeted:
                    client.send_bytes(data)
            # What ends with the service is saved; a later service offers
            # it again, to be woken (an update, a `service stop`).
            # Kept before the sessions end: a service killed while they
            # save loses none of them. A restart's windows are let go
            # first -- they reconnect to the next service, and the end of
            # a session that only sleeps across it is not theirs to show.
            for record in [self._dormant_record(s, "the agent service stopped")
                           for s in self.sessions.values()
                           if s.id and not isinstance(s, HostedSession)]:
                self.dormant[record["summary"]["sessionId"]] = record
            if self.restart:
                for session in self.sessions.values():
                    session.subscribers.clear()
            self._write_roster()
            await self.end_all_sessions()
            for client in list(self.clients):
                client.close()
            try:
                path.unlink()
            except FileNotFoundError:
                pass
            if self.dormant:
                self._write_roster(live=False)
            else:
                self._remove_roster()
            await self._settle_tasks()

    async def _settle_tasks(self) -> None:
        """Let what the service still runs end before the loop closes:
        requests whose window is gone, readers of ended workers."""
        others = [t for t in self._tasks if t is not asyncio.current_task()]
        if others:
            _done, pending = await asyncio.wait(others, timeout=2.0)
            for task in pending:
                task.cancel()
            if pending:
                await asyncio.wait(pending, timeout=1.0)

    async def _accept(self, reader: asyncio.StreamReader,
                      writer: asyncio.StreamWriter) -> None:
        sock = writer.get_extra_info("socket")
        uid = rundir.peer_uid(sock) if sock is not None else None
        if uid is not None and uid != os.getuid():
            writer.close()
            return
        if len(self.clients) + len(self.hosts) >= MAX_CLIENTS:
            # A runaway process opening connections must not take the
            # service -- and the sessions in it -- down with it.
            writer.close()
            return
        pid = _peer_pid(sock) if sock is not None else 0
        client = Client(self, reader, writer, not self._from_an_agent(pid), pid)
        self.clients.add(client)
        self.quiet_since = time.monotonic()
        connection = asyncio.current_task()
        if connection is not None:
            self._tasks.add(connection)
            connection.add_done_callback(self._tasks.discard)
        try:
            while not client.closed:
                try:
                    line = await reader.readline()
                except (ValueError, ConnectionError):
                    break
                if not line:
                    break
                if not client.greeted and len(line) > HELLO_LINE_BYTES:
                    break                     # nobody says hello in megabytes
                try:
                    message = json.loads(line)
                except ValueError:
                    client.send(protocol.error(None, protocol.PARSE_ERROR, "not JSON"))
                    continue
                if not isinstance(message, dict):
                    client.send(protocol.error(None, protocol.PARSE_ERROR,
                                               "not a JSON object"))
                    continue
                if message.get("method") == "session.host":
                    # Answered here, in line: from its answer on this
                    # connection's lines are the hosted session's, read by
                    # the session itself until the link closes.
                    hosted = await self._host(client, message)
                    if hosted is not None:
                        await hosted.read()
                        break
                    continue
                # Each request runs on its own, so a slow session never holds
                # a window's other requests; requests to one session still
                # reach it in the order they came (request() writes first).
                task = self.spawn(self._dispatch(client, message))
                client.inflight.add(task)
                task.add_done_callback(client.inflight.discard)
        finally:
            client.close()

    def _from_an_agent(self, pid: int) -> bool:
        """Whether ``pid`` may have been started by an agent session: a
        descendant of one of the workers, a process carrying the marker
        every agent child process gets (approval_guard.ENV_MARKER), or one
        whose environment cannot be read (a process that made itself
        unreadable is not a window).

        Best effort by nature: a process of the same user can hide where it
        came from. Each worker is a child subreaper on Linux
        (``subreaper.keep_descendants``), so a process an agent command
        detaches (``setsid -f``, a double fork) is re-parented to the
        worker and the walk below still finds it while that worker runs;
        on other platforms, or once the worker has ended, such a process
        with the marker removed is answered as a window. What keeps an
        agent's commands away from this socket is the cage they run in:
        the bubblewrap process cage, the socket guard or Seatbelt mask the
        socket's directory as a "session door" (api_client._session_doors),
        like the tmux and screen sockets."""
        if pid <= 0:
            return True                       # who it is cannot be told: watch only
        workers = {s.proc.pid for s in [*self.sessions.values(), *self.starting]
                   if not isinstance(s, HostedSession)}
        # A hosting kernel is a window (the person's dashboard); what runs
        # below it -- an agent's shell, a job it detached -- is not.
        hosts = {s.proc.pid for s in self.sessions.values() if isinstance(s, HostedSession)}
        p, hops = pid, 0
        while p > 1 and hops < 64:
            if p in workers or (hops > 0 and p in hosts):
                return True
            p, hops = _ppid(p), hops + 1
        try:
            from ..approval_guard import ENV_MARKER
        except ImportError:
            return False
        environ = _environ_of(pid)
        if environ is None:
            # Unreadable: fail closed -- except for a dashboard kernel, which
            # makes itself unreadable (process_guard) once its agent tab is
            # built and still connects later (a session that gets its id,
            # the service restarted).
            return not _a_dashboard_kernel(pid)
        return f"{ENV_MARKER}=".encode() in environ

    def client_gone(self, client: Client) -> None:
        self.clients.discard(client)
        self.hosts.discard(client)
        for session in list(self.sessions.values()):
            if session.subscribers.pop(client, None) is not None:
                self._end_if_unused(session)
        for sid, holders in list(self.not_kept.items()):
            if client in holders:
                holders.discard(client)
                if not holders:
                    self._end_not_kept(sid)
        if not self.clients:
            self.quiet_since = time.monotonic()

    # -- keep session -----------------------------------------------------------------
    def set_keep(self, client: Client | None, sid: str, keep: bool) -> None:
        """Switch Keep session for ``sid``. Off: ``client`` holds it (with
        any window that already does; None: nobody new -- the switch in a
        hosting tab, whose kernel holds the session through its host
        link). On: nobody holds it any more."""
        if keep:
            self.not_kept.pop(sid, None)
        else:
            holders = self.not_kept.setdefault(sid, set())
            if client is not None:
                holders.add(client)
        # In its settings too: asleep, or carried over to a later service
        # (a restart, a crash), it wakes not kept, held by whoever wakes it.
        session = self.sessions.get(sid)
        if session is not None:
            session.settings["keep"] = bool(keep)
            self.broadcast_summary(session, roster_now=True)
        elif sid in self.dormant:
            self.dormant[sid].setdefault("settings", {})["keep"] = bool(keep)
            self._make_dormant(self.dormant[sid])

    def _hold_if_not_kept(self, client: Client, sid: str) -> None:
        """A window that opens a session switched off holds it too."""
        holders = self.not_kept.get(sid)
        if holders is not None and not client.closed:
            holders.add(client)

    def _end_not_kept(self, sid: str) -> None:
        """The last window that held a session not kept has closed: it ends,
        saved -- not asleep, not woken again by this service."""
        hosted = self.sessions.get(sid)
        if isinstance(hosted, HostedSession) and not hosted.done.done():
            return                       # its host holds it; _host_gone decides
        waking = self._waking.get(sid)
        if waking is not None:
            # Being woken (a worker takes it over): forgotten now, the wake
            # would bring it up held by nobody. Ended once it is up, if
            # nobody has taken hold of it meanwhile.
            async def once_awake() -> None:
                try:
                    await asyncio.shield(waking)
                except Exception:
                    return
                holders = self.not_kept.get(sid)
                if holders is not None and not holders:
                    self._end_not_kept(sid)
            self.spawn(once_awake())
            return
        self.not_kept.pop(sid, None)
        if self.closing:
            return                       # the service stops: it ends with the rest
        if sid in self.dormant and sid not in self.sessions:
            self._forget_dormant(sid, "not kept: its last window closed")
            return
        session = self.sessions.get(sid)
        if session is not None:
            session.sleeping = False
            session.ended_reason = "not kept: its last window closed"
            self.spawn(self._end_session(session))

    async def _end_session(self, session: Session) -> None:
        try:
            await session.request("session.shutdown", {}, timeout=30)
        except Exception:
            pass
        try:
            await asyncio.wait_for(asyncio.shield(session.done), 60)
        except asyncio.TimeoutError:
            if session.proc.returncode is None:
                session.proc.send_signal(signal.SIGTERM)

    async def _m_session_setKeep(self, client: Client, params: dict) -> dict:
        sid = str(params["sessionId"])
        if sid not in self.sessions and sid not in self.dormant:
            raise _Refusal(protocol.UNKNOWN_SESSION, f"no session {sid!r} here")
        keep = bool(params["keep"])
        self.set_keep(client, sid, keep)
        return {"keep": keep}

    def _end_if_unused(self, session: Session) -> None:
        """A session no window shows any more that was never asked anything
        (Session.never_used): ended after UNUSED_GRACE_S, unsaved -- not
        left running with a worker, nor put to sleep."""
        if session.subscribers or self.closing or not session.never_used():
            return
        self.spawn(self._end_unused(session))

    async def _end_unused(self, session: Session) -> None:
        if self.stopping is not None:
            try:
                await asyncio.wait_for(self.stopping.wait(), UNUSED_GRACE_S)
                return                  # the service stops: it ends with the rest
            except asyncio.TimeoutError:
                pass
        else:
            await asyncio.sleep(UNUSED_GRACE_S)
        if (session.subscribers or self.closing or session.sleeping or not session.never_used()
                or self.sessions.get(session.id) is not session):
            return
        try:
            # ifIdle: a message on its way (queued) or a question keeps it.
            await session.request("session.shutdown", {"ifIdle": True}, timeout=30)
        except Exception:
            pass

    # -- requests ------------------------------------------------------------------------
    async def _dispatch(self, client: Client, message: dict) -> None:
        msg_id = message.get("id")
        method = str(message.get("method") or "")
        params = message.get("params")
        params = {} if params is None else params

        def answer(value: Any) -> None:
            if msg_id is not None:
                client.send(protocol.result(msg_id, value))

        def fail(code: int, text: str) -> None:
            if msg_id is not None:
                client.send(protocol.error(msg_id, code, text))

        if not isinstance(params, dict):
            return fail(protocol.INVALID_PARAMS, "params must be an object")
        if method != "hello" and not client.greeted:
            return fail(protocol.NOT_ALLOWED, "hello first")
        if method in ACTING and not client.may_act:
            return fail(protocol.NOT_ALLOWED,
                        "this connection comes from an agent session's own "
                        "process: it may watch, not act (only the user "
                        "answers, sends and ends)")
        # A member's feed is shown only to the user who owns the session
        # (QS ruling: owner = the may_act=True human connection). An agent
        # session's own process may watch the table overview but not read a
        # member's steps into it -- the same NOT_ALLOWED the ACTING gate
        # uses, so the refusal is uniform and never a NOT_FOUND that hides.
        # The overview stays watchable by anyone (not gated here).
        if method == "swarm.observe.feed" and not client.may_act:
            return fail(protocol.NOT_ALLOWED,
                        "a member's feed is only shown to the user who owns "
                        "the session")
        if self.closing and method in ACTING and method != "service.shutdown":
            # Its connections stay open while the sessions end and save; a
            # session started now would outlive the service.
            return fail(protocol.NOT_ALLOWED, "the agent service is stopping")
        try:
            if method in FORWARDED:
                return answer(await self._forward(client, method, params))
            if method not in SERVICE_REQUESTS:
                return fail(protocol.METHOD_NOT_FOUND, f"no method {method!r}")
            problem = protocol.params_problem(SERVICE_REQUESTS[method], params)
            if problem:
                return fail(protocol.INVALID_PARAMS, problem)
            # Package SW2b: swarm.* methods live in swarm_rpc.py, not
            # on this class -- dispatch them by module. Their handlers
            # take only params (no client, no await) and are sync, so
            # they run in a thread; every state-changing one confirms
            # inside swarm_rpc itself (swarm.start double gate).
            if method.startswith("swarm."):
                import asyncio as _asyncio
                from . import swarm_rpc as _swarm_rpc
                fn = getattr(_swarm_rpc, method.replace(".", "_"))
                return answer(await _asyncio.to_thread(fn, params))
            handler = getattr(self, "_m_" + method.replace(".", "_"))
            return answer(await handler(client, params))
        except WorkerFailed as exc:
            return fail(exc.code, exc.message)
        except _Refusal as exc:
            return fail(exc.code, str(exc))
        except Exception as exc:                    # noqa: BLE001
            return fail(protocol.INTERNAL_ERROR, f"{type(exc).__name__}: {exc}")

    async def _forward(self, client: Client, method: str, params: dict) -> Any:
        sid = str(params.get("sessionId") or "")
        rest = {k: v for k, v in params.items() if k != "sessionId"}
        if method == "session.prompt":
            # Where a prompt comes from is the service's to say, never the
            # sender's: the messenger bridge's prompts are the phone's
            # (the worker runs no window command for them).
            rest.pop("via", None)
            if str(getattr(client, "name", "") or "") == MESSENGER_BRIDGE_CLIENT:
                rest["via"] = "messenger"
        if method == "permission.reply":
            # Who answers is what this connection said in its hello, never
            # what the reply says: permission.resolved names it to every
            # window.
            rest["client"] = client.name or "window"
        if sid in self._waking and method == "session.shutdown":
            # Being woken: stop what the wake brings up, not a record.
            try:
                await asyncio.shield(self._waking[sid])
            except Exception:
                pass                     # the wake failed: whatever is left is stopped below
        if sid not in self.sessions and sid in self.dormant:
            # What a dormant session can answer without a worker; anything
            # else wakes it.
            record = self.dormant[sid]
            if method == "session.replay":
                problem = protocol.params_problem(protocol.REQUESTS[method], rest)
                if problem:
                    raise _Refusal(protocol.INVALID_PARAMS, problem)
                return {"events": await asyncio.to_thread(
                    _dormant_replay, record, int(rest.get("turns") or 0))}
            if method == "session.shutdown":
                if rest.get("dryRun"):
                    return {"closing": False, "busy": ""}     # asleep: nothing to cut
                self._forget_dormant(sid, "stopped while asleep")
                return {"closing": True}
            if method == "session.status":
                return {"state": "sleeping", "approval": record["summary"].get("approval", ""),
                        "queued": 0}
            if method == "session.setTitle":
                # Kept as the worker keeps it (its _m_session_setTitle): the
                # title changes, the address does not.
                # Nothing printable left: the default name, as a live one.
                title = protocol.clean_title(rest.get("title"))
                summary = record["summary"]
                summary["title"] = title or None
                summary["name"] = protocol.display_name(title, summary.get("workspace"), sid)
                if title:
                    record["settings"]["title"] = title
                    record["settings"].pop("untitled", None)
                else:
                    record["settings"].pop("title", None)
                    record["settings"]["untitled"] = True
                self._make_dormant(record)
                # Saved under it too: stopped before it wakes, the session
                # is still resumed by that name later.
                try:
                    from .. import session_store
                    await asyncio.to_thread(session_store.rename_session, sid, title)
                except Exception:
                    pass
                return {"title": title}
            if method == "session.setMode" and str(rest.get("mode") or "") in ("plan", "default", "acceptEdits"):
                record["summary"]["approval"] = str(rest["mode"])
                record["settings"]["permissionMode"] = str(rest["mode"])
                self._make_dormant(record)
                return {"approval": str(rest["mode"])}
            if method == "session.cancel":
                return {"stopping": False, "refused": 0}
        if method == "session.prompt":
            # "/keep [on|off]" typed in a window: the same switch as
            # session.setKeep, held by that window. The worker is still
            # sent the line (as "/keep on" or "/keep off", the state now)
            # and says what it means in the session's own words.
            asked = _KEEP_LINE.match(str(rest.get("text") or ""))
            if asked and client.may_act:
                if asked.group(1):
                    self.set_keep(client, sid, asked.group(1).lower() == "on")
                rest["text"] = "/keep " + ("off" if sid in self.not_kept else "on")
        session = await self._awake(client, sid)
        if method == "session.prompt":
            session.prompted = True
        if method == "session.replay":
            # From memory, as an attach: the service holds the replay
            # budget of every session -- what the worker's log would give --
            # cut where its state stands, and nothing reads a log (an agent
            # view peeks at a session on every key).
            problem = protocol.params_problem(protocol.REQUESTS[method], rest)
            if problem:
                raise _Refusal(protocol.INVALID_PARAMS, problem)
            return {"events": self._with_chat(client, session,
                                              session.replay(int(rest.get("turns") or 0)))}
        try:
            return await session.request(method, rest, timeout=FORWARD_TIMEOUT_S)
        except asyncio.TimeoutError:
            raise _Refusal(protocol.INTERNAL_ERROR,
                           f"the session did not answer {method} within "
                           f"{FORWARD_TIMEOUT_S:.0f} s") from None

    async def _m_hello(self, client: Client, params: dict) -> dict:
        version = int(params.get("protocolVersion", 0) or 0)
        if version != protocol.PROTOCOL_VERSION:
            raise _Refusal(protocol.VERSION_MISMATCH,
                           f"the service speaks protocol {protocol.PROTOCOL_VERSION},"
                           f" this window {version}")
        client.greeted = True
        # What it says it is, as one plain line: it is shown to every window
        # (permission.resolved.client). Said, not proven -- any process of
        # the user may say any name; windows show the known ones by role
        # and anything else as given, marked (live_sessions.client_words).
        client.name = protocol.clean_line(params.get("client"), 64)
        return {"protocolVersion": protocol.PROTOCOL_VERSION,
                "serviceVersion": SERVICE_VERSION, "release": _release(), "pid": os.getpid(),
                "host": rundir.hostname(), "mayAct": client.may_act, **rundir.build_fields(),
                "sessions": self._summaries()}

    async def _m_sessions_list(self, _client: Client, _params: dict) -> dict:
        # The presence records are files, on a cluster's shared home: read
        # on a thread (an agent view asks every few seconds).
        elsewhere = await asyncio.to_thread(_elsewhere, {s.id for s in self.sessions.values()})
        return {"sessions": self._summaries(), "elsewhere": elsewhere}

    async def _m_sessions_past(self, _client: Client, params: dict) -> dict:
        limit = max(1, min(200, int(params.get("limit") or 30)))
        rows = await asyncio.to_thread(past_sessions, str(params.get("workspace") or ""),
                                       str(params.get("query") or ""), limit)
        for row in rows:
            row["running"] = row["sessionId"] in self.sessions or row["sessionId"] in self.dormant
        return {"sessions": rows}

    async def _m_session_create(self, client: Client, params: dict) -> dict:
        # keep false is for the session this window starts. One that runs
        # here, or sleeps here, already -- woken or continued by the window
        # -- is attached as it is: a kept session stays kept.
        known = set(self.sessions) | set(self.dormant) | set(self._waking)
        out = await self._create_session(client, params)
        sid = str(out.get("sessionId") or "")
        if sid and params.get("keep") is False and sid not in known:
            self.set_keep(client, sid, False)
        elif sid and params.get("attach", True):
            self._hold_if_not_kept(client, sid)
        return out

    async def _create_session(self, client: Client, params: dict) -> dict:
        cwd = Path(str(params["cwd"])).expanduser()
        if not str(params["cwd"]).strip() or not cwd.is_absolute():
            # A relative folder would be taken relative to the service's
            # own working directory ($HOME), not the window's.
            raise _Refusal(protocol.INVALID_PARAMS, "cwd must be an absolute path")
        if not cwd.is_dir():
            raise _Refusal(protocol.INVALID_PARAMS, f"no such folder: {cwd}")
        for key in ("addDirs", "readDirs"):
            for path in params.get(key) or []:
                # As for cwd: a relative grant would be resolved against the
                # service's own folder ($HOME) and grant that.
                if not Path(str(path)).expanduser().is_absolute():
                    raise _Refusal(protocol.INVALID_PARAMS, f"{key} must be absolute paths: {path!r}")
        if self.closing:
            raise _Refusal(protocol.NOT_ALLOWED, "the agent service is stopping")
        resume = str(params.get("resume") or "")
        if params.get("continue") and not resume and not params.get("fork"):
            # The folder's latest session may be one this service runs or
            # keeps asleep (its window closed). One session, one worker: it
            # is resumed by id, which attaches below instead of starting a
            # second worker that would find the session's lock taken.
            latest = await asyncio.to_thread(past_sessions, str(cwd), "", 1)
            known = str(latest[0]["sessionId"]) if latest else ""
            if not known:
                # The store is on disk and a session's record reaches it
                # after the turn that made it. Asked in that window --
                # which is exactly what "continue right after starting" is
                # -- the listing comes back empty and this started a SECOND
                # session for a folder that already had one running. Rare,
                # silent, and from the outside it reads as the agent having
                # forgotten everything.
                #
                # The service knows what it hosts without consulting a
                # file. It is asked only when the store answered nothing,
                # so no other case changes: a store entry that names a
                # session this service does not host still starts a fresh
                # one, as before.
                known = self._hosted_latest_for(cwd)
            if known and (known in self.sessions or known in self.dormant
                          or known in self._waking):
                resume = known
                if known in self.sessions:
                    session = await self._awake(client, known)
                    if params.get("attach", True) and not client.closed:
                        session.subscribers[client] = session.seen_seq
                    return {"sessionId": session.id, "session": session.info,
                            "state": session.state, "pending": list(session.pending.values()),
                            "events": session.replay(0)[1:]}
        if resume and (resume in self.dormant or resume in self._waking):
            # Woken by the resume picker, as an attach wakes it: with the
            # settings it had. What the answer carries is its replay.
            session = await self._awake(client, resume)
            if params.get("attach", True) and not client.closed:
                session.subscribers[client] = session.seen_seq
            return {"sessionId": session.id, "session": session.info, "state": session.state,
                    "pending": list(session.pending.values()), "events": session.replay(0)[1:]}
        if resume and (resume in self.sessions or any(
                str(s.settings.get("resume") or "") == resume for s in self.starting)):
            # One session, one worker: two would append to the same log.
            raise _Refusal(protocol.NOT_ALLOWED,
                           f"session {resume} runs here already; attach to it")
        worktree: dict = {}
        if params.get("worktree") and not resume and not params.get("continue"):
            # Its own worktree and branch of cwd's repository, so sessions
            # of one person in one workspace do not edit each other's files
            # (session_worktree.py). A resumed session keeps its folder.
            from .. import session_worktree as _sw
            from .. import worktree as _wt
            try:
                worktree = await asyncio.to_thread(
                    _sw.start, cwd, init_project=bool(params.get("initProject")))
            except _sw.NeedsLocalProject as exc:
                raise _Refusal(protocol.NEEDS_LOCAL_PROJECT, exc.question) from None
            except (_wt.WorktreeError, OSError) as exc:
                raise _Refusal(protocol.NOT_ALLOWED, str(exc)) from None
            params = {**params, "cwd": worktree["path"],
                      "worktreeOf": str(cwd)}
            cwd = Path(worktree["path"])
        self._creating += 1
        try:
            out = await self._create(client, params, cwd)
        except BaseException:
            if worktree:
                # Nothing ran in it: no session, no tree left behind.
                from .. import worktree as _wt
                try:
                    await asyncio.to_thread(_wt.exit_worktree, _wt.WorktreeInfo(
                        repo_dir=Path(worktree["repo"]),
                        path=Path(worktree["worktree"]),
                        branch=worktree["branch"], base_ref=worktree["base_ref"],
                        created_at=0.0), keep_if_changed=True)
                except Exception:
                    pass
            raise
        finally:
            self._creating -= 1
        if worktree:
            out["worktree"] = worktree
        return out

    def _hosted_latest_for(self, cwd: Path) -> str:
        """The newest session this service hosts for exactly *cwd*, or "".

        For ``continue`` when the session store has not answered yet: the
        store is a file written after a turn, while this is what the
        service is holding right now. Running sessions come first and the
        newest of them wins (``started_at``); then a sleeping one, newest
        last in insertion order, since a dormant record carries no start
        time of its own.

        Exactly *cwd*, not a folder below it: ``continue`` means the
        folder's own latest session, and a session in a sub-directory is a
        different session with a different workspace.
        """
        def same(value) -> bool:
            try:
                return Path(str(value or "")).resolve() == cwd.resolve()
            except (OSError, ValueError):
                return False

        running = [(getattr(s, "started_at", 0.0), sid)
                   for sid, s in self.sessions.items()
                   if same(s.settings.get("cwd")
                           or s.info.get("workspace"))]
        if running:
            return max(running)[1]
        asleep = [sid for sid, rec in self.dormant.items()
                  if same((rec.get("settings") or {}).get("cwd"))]
        return asleep[-1] if asleep else ""

    def _sessions_in(self, path: Path) -> list[str]:
        """Ids of the running, starting and sleeping sessions whose folder
        is *path* or inside it."""
        def inside(cwd) -> bool:
            try:
                return Path(str(cwd)).resolve().is_relative_to(path)
            except (OSError, ValueError):
                return False
        ids = [sid for sid, s in self.sessions.items()
               if inside(s.settings.get("cwd"))]
        ids += ["(starting)" for s in self.starting if inside(s.settings.get("cwd"))]
        ids += [sid for sid, rec in self.dormant.items()
                if inside((rec.get("settings") or {}).get("cwd"))]
        return ids

    async def _m_session_worktrees(self, _client: Client, params: dict) -> dict:
        from .. import session_worktree as _sw
        rows = await asyncio.to_thread(_sw.listing, str(params["cwd"]))
        for row in rows:
            row["sessions"] = self._sessions_in(Path(row.get("path", "")).resolve())
        return {"worktrees": rows}

    async def _m_session_merge(self, _client: Client, params: dict) -> dict:
        from .. import session_worktree as _sw
        path = Path(str(params["path"])).expanduser()
        if not path.is_absolute() or not path.is_dir():
            raise _Refusal(protocol.INVALID_PARAMS, f"no such worktree: {path}")
        busy = self._sessions_in(path.resolve())
        if busy:
            raise _Refusal(protocol.NOT_ALLOWED, (
                f"session(s) {', '.join(busy)} work in {path}; end them "
                "first -- a clean merge removes the worktree"))
        return await asyncio.to_thread(_sw.merge, str(path))

    async def _create(self, client: Client, params: dict, cwd: Path) -> dict:
        args = [*self.worker_cmd, "--cwd", str(cwd)]
        for key, flag in (("name", "-n"), ("title", "--title"), ("model", "--model"),
                          ("provider", "--provider"), ("effort", "--effort"),
                          ("mode", "--mode"), ("permissionMode", "--permission-mode"),
                          ("resume", "--resume")):
            if params.get(key):
                args += [flag, str(params[key])]
        for key, flag in (("continue", "--continue"), ("fork", "--fork-session"),
                          ("isolate", "--isolate"), ("noIsolate", "--no-isolate"),
                          ("fake", "--fake"), ("untitled", "--untitled")):
            if params.get(key):
                args.append(flag)
        if params.get("unattended"):
            # A user schedule's run (schedule_runner): chat's ceilings.
            args.append("--unattended")
        for key, flag in (("maxBudgetUsd", "--max-budget-usd"),
                          ("maxRunSeconds", "--max-run-seconds")):
            if params.get(key):
                args += [flag, str(float(params[key]))]
        if params.get("fake") and params.get("fakeDelay") is not None:
            args += ["--fake-delay", str(float(params["fakeDelay"]))]
        if params.get("fake") and params.get("fakeSave"):
            args.append("--fake-save")
        for path in params.get("addDirs") or []:
            args += ["--add-dir", str(path)]
        for path in params.get("readDirs") or []:
            args += ["--read-dir", str(path)]
        logs = eventlog.service_dir() / "logs"
        from .. import state_paths
        state_paths.ensure_dir(logs)
        self._spawned += 1
        log_name = logs / (f"worker-{time.strftime('%Y%m%d-%H%M%S')}-"
                           f"{os.getpid()}-{self._spawned}.log")
        log_fd = os.open(log_name, os.O_WRONLY | os.O_CREAT | os.O_APPEND, 0o600)
        try:
            # Started in the runtime directory (ours alone, 0700): `-m` puts
            # the working directory first on sys.path, and a json.py of the
            # user's home would be imported instead of the standard one.
            proc = await asyncio.create_subprocess_exec(
                *args, stdin=asyncio.subprocess.PIPE,
                stdout=asyncio.subprocess.PIPE, stderr=log_fd,
                start_new_session=True, limit=protocol.MAX_LINE_BYTES + 1,
                cwd=str(rundir.ensure_runtime_dir()))
        finally:
            os.close(log_fd)
        session = Session(self, proc, dict(params))
        self.starting.add(session)
        self.spawn(session.read())
        try:
            if self.closing:
                # The service began to stop while the worker started; it
                # ends with the rest (end_all_sessions takes `starting`).
                raise _Refusal(protocol.NOT_ALLOWED, "the agent service is stopping")
            hello = {"protocolVersion": protocol.PROTOCOL_VERSION,
                     "client": "delfin-agent service"}
            if str(params.get("brief") or "").strip():
                # Handed over in the initialize request -- not in argv,
                # which every user of a login node can read.
                hello["brief"] = str(params["brief"])
                hello["briefTitle"] = str(params.get("briefTitle") or "")
            init = await session.request("initialize", hello, timeout=CREATE_TIMEOUT_S)
        except (WorkerFailed, asyncio.TimeoutError) as exc:
            self.starting.discard(session)
            if proc.returncode is None:
                proc.kill()
            reason = session.ended_reason or str(exc) or "the session did not start"
            raise _Refusal(WORKER_GONE, reason) from None
        # The worker's state at its answer, then what it said after it (read
        # since, in order): the answer is older than those events.
        session.id = str(init["session"]["sessionId"])
        session.info.update(init.get("session") or {})
        session.state = str(init.get("state") or "idle")
        session.pending = {str(a.get("requestId")): a for a in init.get("pending") or []}
        for event in session._early:
            session.apply(event, count_cost=False)
        first_live = min((int(e.get("seq", 0) or 0) for e in session._early
                          if int(e.get("seq", 0) or 0) > 0), default=0)
        session._early = []
        self.starting.discard(session)
        self.sessions[session.id] = session
        self._write_roster()
        if params.get("resume") or params.get("continue") or params.get("fork"):
            # The turns of the session before this worker: for the replay.
            await session.load_history()
        # What the worker has said since it started -- in the answer, since
        # the window cannot place an event of a session it has not heard of
        # yet -- and from there on, live.
        events = [e for e in session.recent.events()
                  if first_live and int(e.get("seq", 0) or 0) >= first_live]
        if params.get("attach", True) and not client.closed:
            session.subscribers[client] = session.seen_seq
        if self.closing:
            # Registered: end_all_sessions ends it with the others.
            raise _Refusal(protocol.NOT_ALLOWED, "the agent service is stopping")
        # Every window hears of it -- after the creator has its answer.
        asyncio.get_running_loop().call_soon(self.broadcast_summary, session)
        return {"sessionId": session.id, "session": session.info,
                "state": session.state, "pending": list(session.pending.values()),
                "events": events}

    async def _m_session_attach(self, client: Client, params: dict) -> dict:
        session = await self._awake(client, str(params["sessionId"]))
        # The replay ends at the last event the service has read, where its
        # state and open questions stand, and the window is subscribed right
        # there, in the same step of the loop: every later event arrives
        # live, none twice, and what the answer says agrees with what it
        # shows.
        events = self._with_chat(client, session, session.replay(int(params.get("turns", 0) or 0)))
        session.subscribers[client] = session.seen_seq
        self._hold_if_not_kept(client, session.id)
        return {"session": session.info, "state": session.state,
                "pending": list(session.pending.values()), "events": events,
                "summary": session.summary()}

    async def _m_session_pending(self, _client: Client, params: dict) -> dict:
        # Read the current requests without attaching, replaying or waking a worker.
        session = self.sessions.get(str(params["sessionId"]))
        return {"pending": list(session.pending.values()) if session else []}

    async def _m_session_detach(self, client: Client, params: dict) -> dict:
        sid = str(params["sessionId"])
        session = self.sessions.get(sid)
        if session is not None and session.subscribers.pop(client, None) is not None:
            self._end_if_unused(session)
        if params.get("release") and client.may_act:
            # Let go as a closed connection would: the last holder of a
            # session switched off ends it.
            holders = self.not_kept.get(sid)
            if holders is not None and client in holders:
                holders.discard(client)
                if not holders:
                    self._end_not_kept(sid)
        return {"detached": True}

    def _with_chat(self, client: Client, session: Session, events: list[dict]) -> list[dict]:
        """A hosted session's chat, whole, after its replay -- for a
        dashboard window only."""
        if isinstance(session, HostedSession) and client.name in DASHBOARD_CLIENTS:
            return events + session.chat_snapshot()
        return events

    # -- hosted sessions (session.host) -------------------------------------------------
    async def _host(self, client: Client, message: dict) -> "HostedSession | None":
        """``session.host`` on ``client``: the session it names is hosted by
        that connection from the answer on. Returns the session, or None
        (refused, said in the answer)."""
        msg_id = message.get("id")
        params = message.get("params")
        params = {} if params is None else params

        def fail(code: int, text: str) -> None:
            if msg_id is not None:
                client.send(protocol.error(msg_id, code, text))
            return None

        if client.inflight:
            # Its hello (and anything before) answered first, in order.
            await asyncio.gather(*list(client.inflight), return_exceptions=True)
        if not isinstance(params, dict):
            return fail(protocol.INVALID_PARAMS, "params must be an object")
        if not client.greeted:
            return fail(protocol.NOT_ALLOWED, "hello first")
        if not client.may_act:
            return fail(protocol.NOT_ALLOWED,
                        "this connection comes from an agent session's own process: "
                        "it may not host a session")
        if self.closing:
            return fail(protocol.NOT_ALLOWED, "the agent service is stopping")
        problem = protocol.params_problem(SERVICE_REQUESTS["session.host"], params)
        if problem:
            return fail(protocol.INVALID_PARAMS, problem)
        sid = str(params["sessionId"]).strip()
        try:
            eventlog.log_path(sid)
        except ValueError:
            return fail(protocol.INVALID_PARAMS, f"not a usable session id: {sid!r}")
        cwd = Path(str(params["cwd"])).expanduser()
        if not cwd.is_absolute() or not cwd.is_dir():
            return fail(protocol.INVALID_PARAMS, f"not an absolute folder: {cwd}")
        if sid in self.sessions or sid in self._waking \
                or any(s.id == sid for s in self.starting):
            return fail(protocol.NOT_ALLOWED,
                        f"session {sid[:8]} runs here already; it is opened, not hosted twice")
        if self.dormant.pop(sid, None) is not None:
            self._write_roster()             # the kernel has it now; nothing to wake
        info = {k: v for k, v in (params.get("info") or {}).items()
                if k in ("provider", "model", "effort", "mode", "approval", "title",
                         "banner", "notices", "tasks", "auto", "background",
                         "suggestions",
                         # The session's person, when it has one. A label,
                         # not a boundary; the header carries it along with
                         # the session id. Nothing filters on it yet.
                         "person")}
        keep = params.get("keep") is not False
        settings: dict[str, Any] = {"cwd": str(cwd), "keep": keep}
        title = protocol.clean_title(params.get("title") or info.get("title") or "")
        if title:
            settings["title"] = title
            info["title"] = title
        if params.get("fake"):
            settings["fake"] = True
        session = HostedSession(self, client, settings)
        session.id = sid
        session.state = "idle"
        session.info.update({"sessionId": sid, "workspace": str(cwd), **info})
        self.sessions[sid] = session
        self.clients.discard(client)
        self.hosts.add(client)
        client.hosting = session
        if keep:
            self.not_kept.pop(sid, None)
        else:
            self.not_kept.setdefault(sid, set())
        try:
            session.log = await asyncio.to_thread(eventlog.EventLog, eventlog.log_path(sid))
        except Exception:
            session.log = None
        await session.load_history()
        client.send(protocol.result(msg_id, {
            "hosted": True, "keep": keep,
            "history": bool(session.log is not None and not session.log.empty)}))
        self._write_roster()
        asyncio.get_running_loop().call_soon(
            lambda: self.broadcast_summary(session, roster_now=True))
        return session

    def _host_gone(self, session: HostedSession) -> None:
        """A host link closed: the kernel ended, was killed, or let go of
        the session (host.released). Keep session on, or held by another
        window: it runs on, in a worker, once the kernel is out of its way;
        the windows attached to it stay attached. Off and held by nobody,
        or ended in its dashboard ("End it"): it ends, saved by its kernel.
        The service stopping: neither -- the kernel hosts it again on the
        next service."""
        sid = session.id
        self.hosts.discard(session.host_client)
        if session.log is not None:
            session.log.close()
        if not sid or self.sessions.get(sid) is not session:
            return
        self.sessions.pop(sid, None)
        if self.closing:
            return
        released = session.released or {}
        keep = sid not in self.not_kept
        held = bool(self.not_kept.get(sid))
        if not released.get("end") and (keep or held):
            record = self._dormant_record(session, "its dashboard let go of it")
            record["summary"].pop("host", None)
            self._make_dormant(record)
            subscribers = {c: seq for c, seq in session.subscribers.items() if not c.closed}
            wait = 0 if released else session.proc.pid
            self.spawn(self._wake_after_host(sid, subscribers, wait, session.host_ticks))
            return
        self.not_kept.pop(sid, None)
        reason = ("ended in its dashboard" if released.get("end")
                  else "not kept: its last window closed")
        data = protocol.encode(protocol.event({"type": "session.removed", "session": sid,
                                               "ts": round(time.time(), 3),
                                               "reason": reason, "exitCode": 0}))
        for client in list(self.clients):
            if client.greeted:
                client.send_bytes(data)
        self._write_roster()
        if not self.sessions:
            self.quiet_since = time.monotonic()

    async def _wake_after_host(self, sid: str, subscribers: dict, wait_pid: int,
                               ticks: int | None) -> None:
        deadline = time.monotonic() + HOST_GONE_WAIT_S
        while wait_pid and _same_process(wait_pid, ticks) and time.monotonic() < deadline:
            await asyncio.sleep(0.25)
        if self.closing or sid not in self.dormant:
            return                       # let go of meanwhile, or the service stops
        try:
            session = await self._awake(None, sid)
        except Exception as exc:        # noqa: BLE001 -- said in the log; the record stays or went
            print(f"supervisor: {sid[:8]} not taken over after its dashboard: {exc}",
                  file=sys.stderr, flush=True)
            return
        for client, seq in subscribers.items():
            if client.closed or client in session.subscribers:
                continue
            for event in session.recent.events():
                if int(event.get("seq", 0) or 0) > seq:
                    client.send(protocol.event(event))
            session.subscribers[client] = session.seen_seq

    async def _m_session_message(self, _client: Client, params: dict) -> dict:
        from .. import session_messages
        text = str(params["text"]).strip()
        if not text:
            raise _Refusal(protocol.INVALID_PARAMS, "empty message")
        session_messages.send(str(params["key"]), text, from_key="tui",
                              from_title="the TUI")
        return {"sent": True}

    async def _m_service_status(self, _client: Client, _params: dict) -> dict:
        def windows(clients) -> int:
            # TUI windows, not this request or other probes.
            return sum(1 for c in clients if c.greeted and c.name == "delfin-tui")

        return {"pid": os.getpid(), "host": rundir.hostname(),
                "startedAt": round(self.started_at, 3),
                # Each with the windows attached to it, and whether its
                # worker saves it (`service status`, `service end`).
                "sessions": [{**s.summary(), "windows": windows(s.subscribers),
                              "saves": _saves(s.settings)}
                             for s in self.sessions.values()],
                "dormant": [{**r["summary"], "windows": 0, "saves": _saves(r.get("settings") or {})}
                            for sid, r in self.dormant.items() if sid not in self.sessions],
                "windows": windows(self.clients),
                "socket": str(rundir.socket_path())}

    async def _m_service_shutdown(self, _client: Client, params: dict) -> dict:
        count = len(self.sessions) + len(self.starting)
        # Closing now, so a request already on its way (a create sent right
        # behind this) is refused; stopping on the next step, after this
        # answer is out.
        self.closing = True
        self.restart = bool(params.get("restart"))
        asyncio.get_running_loop().call_soon(self.stop, "restart" if self.restart else "stop")
        return {"stopping": True, "sessions": count}

    # -- branches (delfin/agent/branch_ops.py) --------------------------------------------
    # The dashboard's branch logic, run in a workspace. Nothing here
    # switches the shared checkout; a deletion goes only through
    # branch_cleanup.delete (confirm=true), with its rules re-read at
    # deletion. Every handler runs in a thread: branch.test runs pytest in
    # a worktree, which takes minutes.

    @staticmethod
    def _branch_workspace(params: dict) -> dict:
        """branch_ops' answer for *params*, or the not-a-checkout answer."""
        workspace = Path(str(params.get("workspace") or "")).expanduser()
        if not str(params.get("workspace") or "").strip() or not workspace.is_dir():
            return {"ok": False, "text": f"no such folder: {params.get('workspace')!r}"}
        return {"workspace": workspace}

    async def _m_branch_list(self, _client: Client, params: dict) -> dict:
        from delfin.agent import branch_ops
        ws = self._branch_workspace(params)
        if "workspace" not in ws:
            return {"ok": False, "text": ws["text"], "rows": []}
        answer = await asyncio.to_thread(
            branch_ops.rows, ws["workspace"], str(params.get("view") or "mine"),
            str(params.get("text") or ""),
            refresh=bool(params.get("refresh")))
        if not isinstance(answer, dict) or not answer.get("ok"):
            # branch_ops.rows answers the refusal dict for a non-checkout;
            # a service call carries it as its own answer.
            if isinstance(answer, dict):
                return answer
            return {"ok": False, "text": "not a git checkout", "rows": []}
        return answer

    async def _m_branch_pull(self, _client: Client, params: dict) -> dict:
        from delfin.agent import branch_ops
        ws = self._branch_workspace(params)
        if "workspace" not in ws:
            return {"ok": False, "text": ws["text"]}
        return await asyncio.to_thread(branch_ops.pull_main, ws["workspace"])

    async def _m_branch_test(self, _client: Client, params: dict) -> dict:
        from delfin.agent import branch_ops
        ws = self._branch_workspace(params)
        if "workspace" not in ws:
            return {"ok": False, "text": ws["text"]}
        ref = str(params.get("ref") or "").strip()
        if not ref:
            return {"ok": False, "text": "no branch named"}
        return await asyncio.to_thread(
            branch_ops.test_branch, ws["workspace"], ref,
            keep=bool(params.get("keep")))

    async def _m_branch_cleanup(self, _client: Client, params: dict) -> dict:
        from delfin.agent import branch_ops
        ws = self._branch_workspace(params)
        if "workspace" not in ws:
            return {"ok": False, "text": ws["text"], "candidates": []}
        delete = [str(n) for n in params.get("delete") or []]
        if not delete:
            candidates, kept = await asyncio.to_thread(
                branch_ops.cleanup_candidates, ws["workspace"],
                include_unmerged=bool(params.get("includeUnmerged")),
                refresh=bool(params.get("refresh")))
            if candidates is None:
                # a non-git workspace: the refusal, not an empty list
                # (which would read as "nothing to clean up")
                return {"ok": False, "text": "not a git checkout",
                        "candidates": [], "kept": []}
            return {"ok": True, "candidates": candidates, "kept": kept}
        return await asyncio.to_thread(
            branch_ops.cleanup_delete, ws["workspace"], delete,
            confirm=bool(params.get("confirm")))

    # -- what needs the user ---------------------------------------------------------------
    async def _m_attention_list(self, _client: Client, _params: dict) -> dict:
        stale = time.monotonic() - self._attention_at >= ATTENTION_POLL_S
        await self._refresh_attention(force=stale)
        return {"items": self.attention_items, "version": self.attention_version}

    async def _m_attention_answer(self, client: Client, params: dict) -> dict:
        text = str(params["text"]).strip()
        if not text:
            raise _Refusal(protocol.INVALID_PARAMS, "an answer needs some text")
        done = await asyncio.to_thread(attention_feed.answer, str(params["id"]), text)
        await self._refresh_attention(force=True)
        # The session that asked goes on with it now, if this service runs
        # it (or keeps it asleep): an answer that only waited for the next
        # prompt left the work standing until somebody typed one.
        sid = str(done.get("sessionId") or "") if done.get("ok") else ""
        if sid and (sid in self.sessions or sid in self.dormant):
            try:
                await self._forward(client, "session.prompt", {
                    "sessionId": sid,
                    "text": attention_feed.continuation(str(done.get("kind") or ""),
                                                        str(done.get("title") or ""), text)})
            except Exception:
                pass            # answered all the same: the next prompt hands it over
        return {"ok": bool(done.get("ok")), "error": str(done.get("error") or "") or None}

    async def _m_attention_dismiss(self, _client: Client, params: dict) -> dict:
        done = await asyncio.to_thread(attention_feed.dismiss, str(params["id"]))
        await self._refresh_attention(force=True)
        return {"ok": bool(done.get("ok")), "error": str(done.get("error") or "") or None}

    # -- clusters and background work (delfin.remote, clusters_feed) ------------------------
    async def _m_clusters_list(self, _client: Client, _params: dict) -> dict:
        return await asyncio.to_thread(clusters_feed.clusters)

    async def _m_cluster_login(self, _client: Client, params: dict) -> dict:
        # The password and OTP live in this call's params only. They are not
        # in FORWARDED (no worker sees them), go into no event, and
        # clusters_feed.login returns no text that holds them; a failure is
        # answered, not raised, so _dispatch has nothing to echo.
        answer = await asyncio.to_thread(clusters_feed.login, str(params["name"]),
                                         str(params.get("password") or ""),
                                         str(params.get("otp") or ""))
        if answer.get("ok") and self._watch_now is not None:
            self._watch_now.set()     # what waited for this login is followed now
        return answer

    async def _m_cluster_logout(self, _client: Client, params: dict) -> dict:
        return await asyncio.to_thread(clusters_feed.logout, str(params["name"]))

    async def _m_clusters_presets(self, _client: Client, _params: dict) -> dict:
        from delfin.remote import setup
        return await asyncio.to_thread(setup.presets)

    async def _m_cluster_add(self, _client: Client, params: dict) -> dict:
        from delfin.remote import setup
        return await asyncio.to_thread(setup.add, dict(params))

    async def _m_cluster_hostkey(self, _client: Client, params: dict) -> dict:
        from delfin.remote import setup
        return await asyncio.to_thread(setup.host_key, str(params["name"]))

    async def _m_cluster_pin(self, _client: Client, params: dict) -> dict:
        from delfin.remote import setup
        return await asyncio.to_thread(setup.pin, str(params["name"]),
                                       str(params["fingerprint"]))

    async def _m_cluster_remove(self, _client: Client, params: dict) -> dict:
        from delfin.remote import setup
        return await asyncio.to_thread(setup.remove, str(params["name"]))

    async def _m_jobs_list(self, _client: Client, _params: dict) -> dict:
        return await asyncio.to_thread(clusters_feed.jobs, self._summaries())

    async def _m_cluster_detail(self, _client: Client, params: dict) -> dict:
        return await asyncio.to_thread(clusters_feed.cluster_detail, str(params["name"]))

    async def _m_job_detail(self, _client: Client, params: dict) -> dict:
        # An agent item's workspace comes from this service's own sessions,
        # never from the window's params.
        return await asyncio.to_thread(clusters_feed.job_detail, params, self._summaries())

    async def _watch_heartbeat(self) -> None:
        """Keep the durable supervisor heartbeat fresh.

        ``delfin-agent durable status`` (durable_host.cmd_durable) reports
        the supervisor as alive only while this record is within
        durable_host.FRESH_WINDOW_S of now -- so the record must be
        rewritten more often than that. Interval: a fraction of the
        window, never above it, so a slow tick cannot let the status go
        stale between writes. Never raises out of the loop: a heartbeat
        that cannot be written (read-only state tree, redirected store)
        must not take the service down -- status then reports "not
        fresh", which is the truthful answer.
        """
        from . import durable_host
        every = min(30.0, durable_host.FRESH_WINDOW_S / 3.0)
        while True:
            try:
                durable_host.write_supervisor_heartbeat(
                    [s.id for s in self.sessions.values() if s.id],
                    pid=os.getpid())
            except Exception:
                pass
            await asyncio.sleep(every)

    async def _watch_cluster_jobs(self) -> None:
        """The jobs DELFIN submitted to its clusters, followed every
        CLUSTER_WATCH_S and at once after a login (delfin.remote.watch, on a
        thread of its own: a slow tunnel holds no request, and no stop). The
        session of a job that ended is told: at its next look while it runs,
        woken if it sleeps."""
        assert self._watch_now is not None
        from delfin.remote import watch
        while True:
            every = _cluster_watch_every()
            try:
                tick = await _on_a_daemon_thread(
                    watch.tick, probe_every_s=min(watch.PROBE_EVERY_S, every * 0.9))
            except Exception:
                tick = None               # asked again at the next tick
            if self.closing:
                return
            if tick is not None:
                self.cluster_jobs_followed = tick.following
                for ended in tick.ended:
                    await self._cluster_job_ended(ended)
                if tick.ended:
                    try:
                        await self._refresh_attention(force=True)
                    except Exception:
                        pass
            try:
                await asyncio.wait_for(self._watch_now.wait(), every)
            except asyncio.TimeoutError:
                pass
            self._watch_now.clear()

    async def _cluster_job_ended(self, ended: dict) -> None:
        """Wake the sleeping session that submitted an ended cluster job, so
        its look at its watches tells it (job_wake). A running session looks
        by itself; one that cannot be woken reads it when next opened."""
        from delfin.agent import job_wake
        sid = str(ended.get("session_id") or "")
        if not sid or sid in self.sessions or sid not in self.dormant or self.closing:
            return
        if not job_wake.wake_enabled():
            return
        try:
            await self._awake(None, sid)
        except Exception:
            pass                          # its folder is gone, or it is not saved any more

    async def _watch_attention(self) -> None:
        """While a window is there to tell: the attention records looked at
        every ATTENTION_POLL_S, and what changed sent to every window."""
        while True:
            await asyncio.sleep(ATTENTION_POLL_S)
            if self.closing or not any(c.greeted for c in self.clients):
                continue
            try:
                await self._refresh_attention()
            except Exception:
                pass                  # a record that cannot be read now is read at the next look

    async def _refresh_attention(self, *, force: bool = False) -> None:
        """The items again when a record changed (or force, or a minute
        went by); every window hears of them when they differ."""
        async with self._attention_lock:
            # The sessions this service runs say what they need themselves;
            # one that sleeps here may be open in a dashboard by now, whose
            # questions are the list's. A session starting or ending here
            # changes what is left out: looked at again at the next poll.
            own = frozenset(self.sessions)
            fp = (await asyncio.to_thread(attention_feed.fingerprint), own)
            now = time.monotonic()
            if not force and fp == self._attention_fp and now - self._attention_at < ATTENTION_FULL_S:
                return
            items = await asyncio.to_thread(attention_feed.snapshot, own,
                                            titles=self._attention_titles)
            self._attention_fp = fp
            self._attention_at = now
            if items == self.attention_items:
                return
            self.attention_items = items
            self.attention_version += 1
            version = self.attention_version
        data = protocol.encode(protocol.event({"type": "attention.updated", "session": "",
                                               "ts": round(time.time(), 3), "items": items,
                                               "version": version}))
        for client in list(self.clients):
            if client.greeted:
                client.send_bytes(data)

    # -- sessions ---------------------------------------------------------------------------
    def broadcast_summary(self, session: Session, *, roster_now: bool = False) -> None:
        """A session's summary changed: every window hears it, and the
        roster follows -- at once when what changed is what a later
        service or launcher acts on (``roster_now``: its state, posture,
        name, a question), before any window can see it."""
        if not session.id:
            return
        if roster_now and not self.closing:
            if self._roster_timer is not None:
                self._roster_timer.cancel()
                self._roster_timer = None
            self._write_roster()
        else:
            self._roster_soon()
        message = protocol.event({"type": "session.summary", "session": session.id,
                                  "ts": round(time.time(), 3),
                                  "summary": session.summary()})
        data = protocol.encode(message)
        for client in list(self.clients):
            if client.greeted:
                client.send_bytes(data)

    def session_ended(self, session: Session) -> None:
        if isinstance(session, HostedSession):
            self._host_gone(session)
            return
        self.starting.discard(session)
        if session.id and session.sleeping and not self.closing \
                and self.sessions.get(session.id) is session:
            # Put to sleep: saved, without a worker, until it is used.
            self.sessions.pop(session.id, None)
            self._make_dormant(self._dormant_record(session, "asleep: unused for a while"))
            if not self.sessions:
                self.quiet_since = time.monotonic()
            return
        if session.id and self.sessions.pop(session.id, None) is not None:
            self.not_kept.pop(session.id, None)
            # Ended for a restart, it sleeps across it: the next service
            # offers it, and its windows reconnect to it -- for them it
            # goes on, and was never removed.
            if not (self.restart and session.id in self.dormant):
                message = protocol.event({"type": "session.removed",
                                          "session": session.id,
                                          "ts": round(time.time(), 3),
                                          "reason": session.ended_reason or _how_it_died(session.proc.returncode),
                                          "exitCode": session.proc.returncode})
                data = protocol.encode(message)
                for client in list(self.clients):
                    if client.greeted:
                        client.send_bytes(data)
            self._write_roster()
        if not self.sessions:
            self.quiet_since = time.monotonic()

    async def end_all_sessions(self) -> None:
        """Every session ends the way a window's shutdown ends it, and saves;
        what does not end in time gets SIGTERM, then SIGKILL. A session
        still starting when the service began to stop is waited for and
        ended too, so no worker outlives the service."""
        self.closing = True
        for _round in range(5):
            sessions = [*self.sessions.values(), *self.starting]
            if not sessions:
                if not self._creating:
                    return
                # A create between its checks and its worker: let it get to
                # one or the other (it sees `closing`), then look again.
                await asyncio.sleep(0.05)
                continue
            await self._end(sessions)

    async def _end(self, sessions: list[Session]) -> None:
        async def ask(session: Session) -> None:
            if isinstance(session, HostedSession):
                # Not ended: its kernel goes on and hosts it again on the
                # next service. Only the link closes.
                session.host_client.close()
                return
            if not session.id:
                # Still starting (its initialize not answered): nothing of
                # it to save, and it may not read its stdin before its
                # engine is built -- it ends at once.
                try:
                    session.proc.send_signal(signal.SIGTERM)
                except ProcessLookupError:
                    pass
                return
            try:
                await session.request("session.shutdown", timeout=5)
            except Exception:
                pass
        # All at once: each may take its time, and the grace is shared.
        await asyncio.gather(*(ask(s) for s in sessions))
        await self._wait_for(sessions, SHUTDOWN_GRACE_S)
        for session in sessions:
            if session.proc.returncode is None:
                try:
                    session.proc.send_signal(signal.SIGTERM)
                except ProcessLookupError:
                    pass
        await self._wait_for(sessions, 12.0)
        for session in sessions:
            if session.proc.returncode is None:
                try:
                    session.proc.kill()
                except ProcessLookupError:
                    pass
        await self._wait_for(sessions, 5.0)

    async def _wait_for(self, sessions: list[Session], timeout: float) -> None:
        waiting = [s.done for s in sessions if not s.done.done()]
        if waiting:
            await asyncio.wait(waiting, timeout=timeout)

    def _roster_soon(self) -> None:
        """The roster again half a second on, for what changes in bursts (a
        turn's activity). What a later service -- after a crash -- or a
        launcher of another release deciding whether a restart would cut
        anything acts on is written at once (broadcast_summary)."""
        if self._roster_timer is not None or self.closing:
            return
        try:
            loop = asyncio.get_running_loop()
        except RuntimeError:
            return

        def write() -> None:
            self._roster_timer = None
            self._write_roster()

        self._roster_timer = loop.call_later(0.5, write)

    def _write_roster(self, *, live: bool = True) -> None:
        """Which sessions run here (with what resumes them) and which are
        dormant: for `service status`, and for a later service -- after a
        crash too -- to offer them again. ``live``: this service still runs
        (a later one must not take its sessions)."""
        try:
            path = rundir.roster_file()
            from .. import state_paths
            state_paths.ensure_dir(path.parent)
            state_paths.write_text_atomic(path, json.dumps(
                {"pid": os.getpid() if live else 0, "socket": str(rundir.socket_path()),
                 "updatedAt": round(time.time(), 3),
                 "sessions": [{**s.summary(), "settings": s.resume_settings(),
                               **({"hostPid": s.proc.pid, "hostTicks": s.host_ticks}
                                  if isinstance(s, HostedSession) else {})}
                              for s in self.sessions.values() if s.id],
                 "dormant": list(self.dormant.values())},
                indent=2))
            state_paths.secure_file(path)
        except Exception:
            pass

    def _remove_roster(self) -> None:
        """Every session ended with the service and saved: nothing for a
        later service to report (a crash leaves the roster behind)."""
        try:
            rundir.roster_file().unlink()
        except OSError:
            pass

    async def _watch_idle(self) -> None:
        assert self.stopping is not None
        limits = [self.idle_exit_s] + ([self.sleep_after_s] if self.sleep_after_s > 0 else [])
        tick = min(30.0, max(0.5, min(limits) / 4))
        while True:
            await asyncio.sleep(tick)
            self._sleep_unused()
            if (self.sessions or self.starting or self.clients
                    or self.schedules.keeps_up() or self.cluster_jobs_followed):
                # A cluster job still queued or running: its results are to
                # be brought back when it ends, its session told.
                continue
            # Dormant sessions keep nothing running: they wait in the roster.
            if time.monotonic() - self.quiet_since >= self.idle_exit_s:
                self.stop("idle")
                return

    def _sleep_unused(self) -> None:
        """Put to sleep what no window shows and has nothing to do: idle,
        no question open, nothing for SLEEP_AFTER_S."""
        if self.sleep_after_s <= 0 or self.closing:
            return
        now = time.time()
        for session in list(self.sessions.values()):
            if isinstance(session, HostedSession):
                continue                 # its kernel is its window
            if (session.state == "idle" and not session.pending and not session.subscribers
                    and not session.sleeping and now >= session.sleep_not_before
                    and now - session.last_activity >= self.sleep_after_s):
                session.sleeping = True
                self.spawn(self._put_to_sleep(session))

    async def _put_to_sleep(self, session: Session) -> None:
        try:
            answer = await session.request("session.shutdown", {"ifIdle": True}, timeout=30)
        except Exception:
            answer = None
        if isinstance(answer, dict) and answer.get("closing") is False:
            # Busy after all (a background shell runs): asked again after
            # another while, never cut.
            session.sleeping = False
            session.sleep_not_before = time.time() + self.sleep_after_s
            return
        try:
            await asyncio.wait_for(asyncio.shield(session.done), 60)
        except asyncio.TimeoutError:
            if session.proc.returncode is None:
                session.proc.send_signal(signal.SIGTERM)

    # -- dormant sessions -----------------------------------------------------------------
    def _summaries(self) -> list[dict]:
        return ([s.summary() for s in self.sessions.values() if s.id]
                + [self._kept_as_now(_named(r["summary"])) for r in self.dormant.values()
                   if r["summary"]["sessionId"] not in self.sessions])

    def _kept_as_now(self, summary: dict) -> dict:
        """A dormant summary with the Keep session switch as it is now."""
        summary["keep"] = summary.get("sessionId") not in self.not_kept
        return summary

    def _dormant_record(self, session: Session, why: str) -> dict:
        summary = {**session.summary(), "state": "sleeping", "pending": 0, "pid": 0,
                   "activity": None, "waiting": None}
        return {"summary": summary, "settings": session.resume_settings(),
                "since": round(time.time(), 3), "why": why, "oldPid": 0}

    def _make_dormant(self, record: dict) -> None:
        sid = record["summary"]["sessionId"]
        self.dormant[sid] = record
        self._write_roster()
        message = protocol.event({"type": "session.summary", "session": sid,
                                  "ts": round(time.time(), 3),
                                  "summary": self._kept_as_now(dict(record["summary"]))})
        data = protocol.encode(message)
        for client in list(self.clients):
            if client.greeted:
                client.send_bytes(data)

    def _forget_dormant(self, sid: str, reason: str) -> None:
        if self.dormant.pop(sid, None) is None:
            return
        self._write_roster()
        data = protocol.encode(protocol.event({"type": "session.removed", "session": sid,
                                               "ts": round(time.time(), 3), "reason": reason}))
        for client in list(self.clients):
            if client.greeted:
                client.send_bytes(data)

    def _load_dormant(self) -> bool:
        """What a service before this one left to be woken: its dormant
        sessions, and -- when it died without saying so -- the ones it ran
        (their workers saved them when its pipes closed). False when the
        roster is another live service's (not to be taken, nor written)."""
        try:
            data = json.loads(rundir.roster_file().read_text())
        except (OSError, ValueError):
            return True
        if not isinstance(data, dict):
            return True
        try:
            old = int(data.get("pid") or 0)
        except (TypeError, ValueError):
            old = 0
        if old and old != os.getpid() and _alive_service(old):
            return False                 # another service's, alive: not ours to take
        if data.get("socket") not in (None, str(rundir.socket_path())):
            return False
        now = time.time()
        for record in data.get("dormant") or []:
            try:
                if isinstance(record, dict) and _usable_record(record) \
                        and now - float(record.get("since") or 0) < DORMANT_KEEP_S:
                    self.dormant[str(record["summary"]["sessionId"])] = record
            except (TypeError, ValueError, KeyError):
                continue                 # a damaged record costs itself only
        for entry in data.get("sessions") or []:
            try:
                if not isinstance(entry, dict) or not isinstance(entry.get("settings"), dict):
                    continue
                entry = dict(entry)
                settings = entry.pop("settings")
                host_pid = int(entry.pop("hostPid", 0) or 0)
                host_ticks = entry.pop("hostTicks", None)
                entry.pop("host", None)
                if host_pid and (_same_process(host_pid, host_ticks)
                                 or settings.get("keep") is False):
                    # A dashboard's session: its kernel runs on and hosts it
                    # again here -- or it was not kept and ended with it.
                    continue
                record = {"summary": {**entry, "state": "sleeping", "pending": 0, "pid": 0,
                                      "activity": None, "waiting": None},
                          "settings": settings, "since": round(now, 3),
                          "why": "the agent service ended unexpectedly",
                          "oldPid": int(entry.get("pid") or 0)}
                if _usable_record(record):
                    self.dormant[str(record["summary"]["sessionId"])] = record
            except (TypeError, ValueError, KeyError):
                continue
        return True

    async def _old_worker_gone(self, record: dict) -> None:
        """A worker of a service that died saves its session as its pipe
        closes: a wake before it is done would resume what is being saved."""
        pid = int(record.get("oldPid") or 0)
        deadline = time.monotonic() + OLD_WORKER_WAIT_S
        while pid and _alive_worker(pid) and time.monotonic() < deadline:
            await asyncio.sleep(0.2)

    async def _awake(self, client: Client | None, sid: str) -> Session:
        """The session ``sid`` with a worker: as it runs, or woken. ``client``
        None: woken by the service itself, for an event of the session's own
        (a cluster job of its ended)."""
        session = self.sessions.get(sid)
        if session is not None and session.sleeping:
            # Being asked to sleep right now: it either goes (then it is
            # woken) or says it is busy and stays -- never wait for an end
            # that a refusal means will not come.
            while session.sleeping and not session.done.done():
                await asyncio.sleep(0.05)
            if session.done.done():
                await asyncio.sleep(0)       # let session_ended file it as dormant
            session = self.sessions.get(sid)
        if session is not None:
            return session
        waking = self._waking.get(sid)
        if waking is not None:
            await asyncio.shield(waking)
        elif sid in self.dormant:
            waking = asyncio.get_running_loop().create_future()
            self._waking[sid] = waking
            try:
                await self._wake(client, sid)
                waking.set_result(None)
            except BaseException as exc:
                waking.set_exception(exc)
                waking.exception()       # retrieved: no "never retrieved" warning
                raise
            finally:
                self._waking.pop(sid, None)
        session = self.sessions.get(sid)
        if session is None:
            raise _Refusal(UNKNOWN_SESSION, f"no session {sid!r} here")
        if session.settings.get("keep") is False and sid not in self.not_kept \
                and client is not None and client.may_act:
            # Woken not kept -- asleep, or from a service before this one --
            # it is held by the window that woke it, as it was by its own.
            self.not_kept[sid] = {client}
            self.broadcast_summary(session, roster_now=True)
        return session

    async def _wake(self, client: Client | None, sid: str) -> None:
        if self.closing:
            raise _Refusal(protocol.NOT_ALLOWED, "the agent service is stopping")
        if client is not None and not client.may_act:
            raise _Refusal(protocol.NOT_ALLOWED, "an agent session's own process may not wake a session")
        record = self.dormant[sid]
        await self._old_worker_gone(record)
        params = {**record["settings"], "resume": sid, "attach": False}
        cwd = Path(str(params.get("cwd") or "")).expanduser()
        if not cwd.is_absolute() or not cwd.is_dir():
            raise _Refusal(protocol.INVALID_PARAMS, f"its folder is gone: {cwd}")
        self._creating += 1
        try:
            created = await self._create(client, params, cwd)
        finally:
            self._creating -= 1
        if created["sessionId"] != sid:
            # Resumed as something else (it is not in the session store any
            # more): that is no wake.
            other = self.sessions.get(created["sessionId"])
            if other is not None:
                try:
                    await other.request("session.shutdown", timeout=10)
                except Exception:
                    pass
            self._forget_dormant(sid, "it could not be resumed")
            raise _Refusal(WORKER_GONE, "the session could not be resumed: it is not saved any more")
        self.dormant.pop(sid, None)
        self._write_roster()

    def stop(self, reason: str = "") -> None:
        """Stop, from any path: a request, a signal, the emergency stop, the
        idle timer. Before serve() runs too: it stops at once then. The
        first reason given is the one windows are told."""
        if reason and not (self.stopping is not None and self.stopping.is_set()):
            self.stop_reason = reason
        self.closing = True
        if self.stopping is not None:
            self.stopping.set()


def _saves(settings: dict) -> bool:
    """Whether a session's worker saves it when it ends: every one but a
    scripted (fake) session started without fakeSave."""
    return not (settings.get("fake") and not settings.get("fakeSave"))


def _release() -> str:
    """The DELFIN release this service runs: a launcher of another one
    moves an idle service over (launcher.ensure_service)."""
    try:
        from ... import __version__
        return str(__version__)
    except Exception:
        return ""


def _usable_record(record: dict) -> bool:
    summary = record.get("summary")
    settings = record.get("settings")
    return (isinstance(summary, dict) and isinstance(settings, dict)
            and bool(summary.get("sessionId")) and bool(settings.get("cwd")))


def _dormant_replay(record: dict, turns: int) -> list[dict]:
    """A dormant session's last turns, from its log (no worker to ask)."""
    summary = record["summary"]
    sid = str(summary["sessionId"])
    header = {"type": "session.info", "session": sid, "seq": 0, "ts": round(time.time(), 3),
              **{k: summary[k] for k in ("workspace", "provider", "model", "approval", "title")
                 if summary.get(k) is not None}}
    try:
        older, cut = eventlog.read_newest(eventlog.log_path(sid), REPLAY_BUDGET_BYTES)
    except ValueError:
        return [header]
    events = eventlog.tail_turns([e for e, _ in older], turns, header=header)
    if cut and (turns <= 0 or turns > sum(1 for e, _ in older if e.get("type") == "turn.started")):
        events.insert(1, {**eventlog.OLDER_LEFT_OUT, "session": sid, "ts": round(time.time(), 3)})
    return events


def _cmdline_has(pid: int, needle: bytes) -> bool:
    if pid <= 0:
        return False
    try:
        os.kill(pid, 0)
    except (ProcessLookupError, PermissionError):
        return False
    if not LINUX:
        return True                          # alive, and probably ours: wait
    try:
        return needle in Path(f"/proc/{pid}/cmdline").read_bytes()
    except OSError:
        # A protected process /proc does not show: what it registered.
        kind = _REGISTERED_KIND.get(needle)
        return bool(kind) and _process_guard().hidden_record(pid, kind) is not None


#: The register kind each command-line needle stands for.
_REGISTERED_KIND = {b"delfin.agent.service.supervisor": "agent service",
                    b"delfin.agent.service.worker": "tui session"}


def _alive_service(pid: int) -> bool:
    return _cmdline_has(pid, b"delfin.agent.service.supervisor")


def _alive_worker(pid: int) -> bool:
    return _cmdline_has(pid, b"delfin.agent.service.worker")


def _how_it_died(code: int | None) -> str:
    """What ended a worker that said nothing about it."""
    if code is None:
        return "the worker ended"
    if code < 0:
        try:
            name = signal.Signals(-code).name
        except ValueError:
            name = f"signal {-code}"
        return f"the worker was killed ({name})"
    return f"the worker exited ({code})"


def past_sessions(workspace: str, query: str, limit: int) -> list[dict]:
    """Saved sessions to resume, newest first: the session store's own
    listing (scoped to ``workspace``) or its search (``query``)."""
    from .. import session_store

    if query:
        rows = session_store.find_sessions(query, limit=limit)
    else:
        rows = session_store.list_sessions(limit=limit, workspace=workspace or None)
    out = []
    for row in rows[:limit]:
        out.append({"sessionId": str(row.get("session_id") or ""),
                    "title": str(row.get("title") or ""),
                    "workspace": str(row.get("workspace") or ""),
                    "model": str(row.get("model") or ""),
                    "provider": str(row.get("provider") or ""),
                    "updatedAt": float(row.get("updated_at") or 0),
                    "messages": int(row.get("message_count") or 0),
                    "costUsd": float(row.get("cost_usd") or 0.0)})
    return out


class _Refusal(Exception):
    def __init__(self, code: int, message: str):
        super().__init__(message)
        self.code = code


def parse_args(argv: list[str] | None = None) -> argparse.Namespace:
    p = argparse.ArgumentParser(prog="python -m delfin.agent.service.supervisor",
                                description="The agent service (one per user and host)")
    p.add_argument("--idle-exit", type=float, default=900.0,
                   help="end after this many seconds with no session and no window")
    p.add_argument("--sleep-after", type=float, default=None,
                   help="put a session no window shows to sleep after this many idle "
                        "seconds (0: never; default DELFIN_AGENT_SLEEP_AFTER_S or 3600)")
    return p.parse_args(argv)


def main(argv: list[str] | None = None) -> int:
    from .. import install_env, state_paths

    # A systemd unit or an sbatch script starts this process without
    # cli.main: the box's security environment is read here as there.
    install_env.shared_install_env()
    state_paths.scratch_state_from_environment()
    args = parse_args(argv)
    # The service runs every session's turns: never on a shared login node
    # (issue #640). launcher.start_service refuses first; this holds for a
    # service started by hand.
    from ...hpc_guard import exit_on_login_node
    exit_on_login_node("the agent service",
                       "run delfin-agent tui or chat inside a SLURM job")
    from .. import cli as _cli
    from .. import lifeline as _lifeline
    from .. import process_guard as _process_guard

    _cli.guard_principles_or_exit()
    lock = rundir.ServiceLock()
    try:
        lock.acquire()
    except rundir.ServiceBusy:
        print("the agent service already runs on this host", file=sys.stderr)
        return 0
    # This process starts the sessions that hold the model's key, and
    # answers for them: unreadable by the commands they run, and on the
    # register the emergency stop reads.
    _process_guard.protect("agent service")
    sleep_after = args.sleep_after
    if sleep_after is None:
        try:
            sleep_after = float(os.environ.get("DELFIN_AGENT_SLEEP_AFTER_S") or SLEEP_AFTER_S)
        except ValueError:
            sleep_after = SLEEP_AFTER_S
    supervisor = Supervisor(idle_exit_s=args.idle_exit, sleep_after_s=sleep_after)
    loop = asyncio.new_event_loop()
    asyncio.set_event_loop(loop)
    for sig in (signal.SIGTERM, signal.SIGINT, signal.SIGHUP):
        try:
            loop.add_signal_handler(sig, supervisor.stop, f"signal {sig.name}")
        except (NotImplementedError, RuntimeError, ValueError):
            pass
    # An emergency stop (`delfin-agent stop-all`) ends the sessions -- each
    # worker watches it too -- and then this service.
    _lifeline.watch(lambda: loop.call_soon_threadsafe(supervisor.stop, "emergency stop"))
    path = rundir.socket_path()
    rundir.write_run_file({"pid": os.getpid(), "host": rundir.hostname(),
                           "socket": str(path), "startedAt": rundir.started_at(),
                           "protocolVersion": protocol.PROTOCOL_VERSION,
                           "serviceVersion": SERVICE_VERSION, **rundir.build_fields()})
    try:
        loop.run_until_complete(supervisor.serve(path))
    finally:
        rundir.remove_run_file(os.getpid())
        lock.release()
        loop.close()
    return 0


if __name__ == "__main__":
    sys.exit(main())

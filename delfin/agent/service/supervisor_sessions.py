"""The agent service's sessions and window connections.

Moved unchanged out of :mod:`delfin.agent.service.supervisor`, which
re-exports every name here (supervisor split, 2026-12): the worker-backed
``Session``, the dashboard-hosted ``HostedSession``, the window connection
``Client``, the host pipe adapter (``_HostPipe``, ``_HostProc``), the
one-line gist helpers of the summary, ``WorkerFailed``, the start-time
helper and the limits those classes read.
"""

from __future__ import annotations

import asyncio
import json
import re
import time
from typing import TYPE_CHECKING, Any

from . import eventlog, protocol

if TYPE_CHECKING:  # type-only: a runtime import here would be circular
    from .supervisor import Supervisor

WORKER_GONE = protocol.WORKER_GONE


#: A window that stays this far behind for CLIENT_STUCK_S is dropped (it
#: can attach again and replay): a stuck window must not make the service
#: hold its output. A burst -- two replays asked at once -- is not stuck:
#: a window that reads catches up within a second.
CLIENT_BACKLOG_BYTES = 32 * 1024 * 1024
CLIENT_STUCK_S = 15.0
#: Behind by this much, a window is dropped at once.
CLIENT_BACKLOG_HARD_BYTES = 256 * 1024 * 1024


#: The service keeps this much of each session in memory (the replay
#: budget), so an attach never reads the log in the event loop.
REPLAY_BUDGET_BYTES = eventlog.REPLAY_BUDGET_BYTES


#: The create settings a session is resumed with -- its brief too: a
#: session about an item waits for the user, and may sleep (or move to a
#: new service) before its first prompt; the worker's log says whether
#: the brief went out already.
RESUME_SETTINGS = ("cwd", "name", "title", "model", "provider", "effort", "mode", "permissionMode",
                   "addDirs", "readDirs", "isolate", "noIsolate", "fake", "fakeDelay", "fakeSave",
                   "brief", "briefTitle", "untitled", "keep")


#: Summary changes the roster may take with the next write (half a second
#: on): a turn's activity, many a second. Every other change -- state,
#: posture, name, a question -- is written at once.
ACTIVITY_EVENTS = frozenset({"turn.started", "tool.started", "text.started"})


#: The largest chat (dashboard.chat) put whole into an attach answer; a
#: replay has to stay well under protocol.MAX_LINE_BYTES.
CHAT_SNAPSHOT_MAX = 8 * 1024 * 1024


#: The hello names of dashboard windows: the only ones sent a hosted
#: session's chat HTML (live_sessions.CLIENT_NAME).
DASHBOARD_CLIENTS = ("delfin-dashboard",)


def _start_ticks(pid: int) -> int | None:
    try:
        from .. import proc_identity
        return proc_identity.start_ticks(pid)
    except Exception:
        return None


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

"""Asking the person at the terminal, from the thread doing the work.

Without a confirm callback the gate does NOT simply refuse. Writes inside
the workspace are allowed silently, and `exit_plan_mode` approves itself —
so a terminal agent with no broker is not "no prompts", it is unattended
editing. This module is what makes the terminal attended.

**The callback must stay a bound method.** ``_confirm_timed_out`` reads
``perms.confirm_callback.__self__.last_timed_out`` to tell an expired
dialog from a refusal. Wrapping it in a lambda destroys that distinction
silently, and the gate then records every timeout as a real denial in
``denied_actions`` — permanently closing paths the user never saw.

**Threading.** Requests arrive on whatever thread is executing tools: the
turn worker, a subagent, a background job. They queue here and block on
their own Event. Exactly one consumer — the main thread, which owns the
terminal — renders and answers. The lock is never held across a read or
across ``event.set()``, and an answer arriving after its request expired
is discarded rather than applied to whatever the agent has moved on to.

**No timeout by default.** ``KitConfirmBroker`` waits 300 s because a
browser tab can be abandoned; a blinking terminal prompt is attended by
definition. Worse, an expiry sets ``last_timed_out``, which makes the gate
NOT record the refusal — so the model retries and blocks again.
"""

from __future__ import annotations

import itertools
import json
import os
import socket
import threading
import time
import uuid
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any, Callable

from . import activity as _activity
from . import repl_render as rr
from . import session_allow as _session_allow

__all__ = [
    "ConfirmRequest", "TerminalConfirmBroker", "Option",
    "options_for", "render_request", "CONFIRM", "ASK", "PLAN",
    "pending_at_terminals",
]

#: Where a question waiting at a terminal is published, whole, for
#: whoever is supervising -- and where an answer for it may be left. The
#: room is file_confirm's, so its checks apply unchanged and the terminal
#: still wins a race: resolve() is the single point that decides.
#: Where a session parks a question a supervisor can answer. The name
#: is the terminal's because the terminal was the first surface to
#: publish here; the dashboard broker publishes into the same room, so
#: one `delfin-agent approvals ls` sees every waiting approval and one
#: checked reader answers them all. The path does not move: a record
#: written by an older version is still in flight, and state_paths maps
#: this directory by name.
_PENDING_DIR = Path.home() / ".delfin" / "terminal_confirmations"

#: Which surface asked. Read with a default of "terminal", so a record
#: written before this field existed keeps its meaning.
TERMINAL = "terminal"
DASHBOARD = "dashboard"

CONFIRM = "confirm"
ASK = "ask"
PLAN = "plan"

#: Why a question ended without an answer (``unanswered`` in its result):
#: the run was stopped, or its one-time code was spent by wrong answers.
#: An expiry names the seconds waited (TerminalConfirmBroker._wait).
STOPPED = "no answer (the question was stopped)"
EXPIRED = "no answer (the question expired)"

_WRITE_TOOLS = frozenset({
    "write_file", "edit_file", "multi_edit", "apply_patch", "notebook_edit",
    "edit_sheet", "create_docx", "create_pdf", "fill_pdf_form",
    "fill_docx_template", "fill_series", "merge_pdfs", "split_pdf",
})
_SHELL_TOOLS = frozenset({"bash", "bash_background"})

# Markers the gate puts at the head of its own preview. They decide which
# options may be offered, so they are read rather than re-derived.
_GUARD_MARKER = "[SELF-MODIFICATION GUARD]"
_CALC_MARKER = "[CALC EDIT]"
_OUTSIDE_MARKER = "[OUTSIDE-WORKSPACE READ]"

#: How long a command the user changed in a dialog stays approved for the
#: model's next call with it: once, exactly as written. Long enough for a
#: slow model round, short enough that a forgotten grant does not wait
#: for a later turn.
CHANGE_GRANT_S = 600.0
#: The longest changed command accepted (a bridge line is 8 KiB).
CHANGE_MAX_CHARS = 4000


def editable_command(req: "ConfirmRequest") -> str:
    """The command a dialog offers to change, or "" when it carries
    something the preview masks: a secret is neither shown to be edited
    nor replaced by its mask (which would then run). The user types the
    whole command then.

    The mask is detected against the command's escaped rendering, not the
    raw text: the preview escapes a backslash, a TAB or a NO-BREAK SPACE,
    so ``printf "a\\nb"`` renders differently from its raw form while
    nothing in it is masked."""
    if req.kind != CONFIRM or not req.is_shell or not req.command:
        return ""
    try:
        from . import repl_render as rr
        from .cli_approve import redact_preview
        masked = redact_preview(req.command)
        shown = rr.render_run_command(req.command)
    except Exception:
        return ""
    return req.command if masked == shown else ""


class ChangeGrants:
    """Commands the user changed a dialog to, each approved once.

    One per broker (so per session): a grant answers the next PLAIN
    question for exactly that tool and command, within CHANGE_GRANT_S,
    and is spent by it. A preview with a guard, calculation, outside-read
    or widening marker asks for more than the dialog the user changed, and
    is asked as usual. Shared by the terminal's and the dashboard's broker
    so the two cannot come to disagree about what a change permits.
    """

    def __init__(self) -> None:
        self._lock = threading.Lock()
        self._grants: list[tuple[str, str, float]] = []

    def __len__(self) -> int:
        now = time.monotonic()
        with self._lock:
            return sum(1 for g in self._grants if g[2] > now)

    def add(self, tool: str, command: str) -> tuple[str, str, float]:
        entry = (str(tool), str(command), time.monotonic() + CHANGE_GRANT_S)
        with self._lock:
            self._grants.append(entry)
        return entry

    def discard(self, entry: tuple[str, str, float]) -> None:
        with self._lock:
            if entry in self._grants:
                self._grants.remove(entry)

    def take(self, tool_name: str, args: dict, preview: str) -> bool:
        """Spend the grant for exactly this call, if there is one."""
        probe = ConfirmRequest(kind=CONFIRM, tool=str(tool_name or ""),
                               args=dict(args or {}), preview=str(preview or ""))
        if (not probe.is_shell or probe.is_protected or probe.is_outside_read
                or any(line.startswith("\u26a0") for line in probe.preview.splitlines())):
            return False
        now = time.monotonic()
        with self._lock:
            self._grants = [g for g in self._grants if g[2] > now]
            for grant in self._grants:
                if grant[0] == probe.tool and grant[1] == probe.command:
                    self._grants.remove(grant)
                    return True
        return False


def audit_changed_run(tool: str, args: dict, *, session_id: str = "",
                      session_key: str = "") -> None:
    """The dialog record of a changed command run without a new question
    (by=changed). Never raises."""
    try:
        from . import audit_log as _audit
        subject = str((args or {}).get("command") or "")
        _audit.append({
            "subject": " ".join(subject.split())[:200], "reason": "",
            "event": "dialog", "session_id": session_id,
            "session_key": session_key, "tool": str(tool or ""),
            "answer": "approved", "by": "changed",
        })
    except Exception:
        pass


def checked_change(req: "ConfirmRequest", command: str) -> str:
    """``command`` as the user's change of ``req``, or ValueError.

    A change answers a shell approval with a command of its own. It must
    be one: not empty, not the command as asked (that is "y"), at most
    CHANGE_MAX_CHARS, and free of control characters other than newline
    and tab -- an escape sequence would show the user one command and
    run another.
    """
    if req.kind != CONFIRM or not req.is_shell or not req.command:
        raise ValueError("only a shell command can be changed")
    text = str(command or "")
    if not text.strip():
        raise ValueError("the changed command is empty")
    if len(text) > CHANGE_MAX_CHARS:
        raise ValueError(f"the changed command is longer than {CHANGE_MAX_CHARS} characters")
    if any(ord(ch) < 32 and ch not in "\n\t" or ord(ch) == 127 for ch in text):
        raise ValueError("the changed command contains control characters")
    if text.strip() == req.command.strip():
        raise ValueError("the command is unchanged; answer y to run it")
    return text.strip()


@dataclass(frozen=True)
class Option:
    key: str
    label: str
    detail: str = ""


@dataclass
class ConfirmRequest:
    kind: str
    tool: str = ""
    args: dict = field(default_factory=dict)
    preview: str = ""
    payload: dict = field(default_factory=dict)
    seq: int = 0
    event: threading.Event = field(default_factory=threading.Event)
    decision: Any = None
    resolved: bool = False
    expired: bool = False
    #: Where this question was published for a supervisor to read, or
    #: None. Carried on the request so the answer can take it away again.
    published: Any = None

    @property
    def command(self) -> str:
        return str(self.args.get("command", "") or "")

    @property
    def is_shell(self) -> bool:
        return self.tool in _SHELL_TOOLS

    @property
    def is_write(self) -> bool:
        return self.tool in _WRITE_TOOLS

    @property
    def is_protected(self) -> bool:
        return (_GUARD_MARKER in self.preview) or (_CALC_MARKER in self.preview)

    @property
    def is_outside_read(self) -> bool:
        return _OUTSIDE_MARKER in self.preview

    @property
    def is_shell_write(self) -> bool:
        """The files a shell command writes (write_dialog), not the
        command: what stops this dialog is acceptEdits, not a rule."""
        from .write_dialog import SHELL_WRITE_MARKER
        return self.is_shell and SHELL_WRITE_MARKER in self.preview

    @property
    def is_irreversible(self) -> bool:
        """The gate's statement says it cannot be undone (irreversible)."""
        from . import irreversible
        return irreversible.is_irreversible(self.preview)


def _publish_pending(req: ConfirmRequest, session_id: str,
                     session_key: str) -> "Path | None":
    """Write the whole question where a supervisor can read it.

    The pane renders it capped at 24 lines and cut to the pane's width,
    which is how an operator came to face a compound command with its
    middle missing and a guard diff saying "… 30 more lines". The comment
    above ``render_request`` gives the rule this restores: an approval you
    cannot read is one you cannot give. Here the preview goes out whole.

    Written under a temporary name and moved into place, so a reader
    never sees half a question.
    """
    return publish_waiting(
        surface=TERMINAL,
        session_id=session_id,
        session_key=session_key,
        kind=str(req.kind or ""),
        tool=str(req.tool or ""),
        command=req.command,
        # Only a question's payload (its text and options) is published;
        # other kinds may carry file contents that must stay in-process.
        payload=dict(req.payload or {}) if req.kind == ASK else {},
        preview=str(req.preview or ""),
        protected=bool(req.is_protected),
        outside_read=bool(req.is_outside_read),
        answer_at="terminal or supervisor",
    )


def publish_waiting(*, surface: str, session_id: str = "",
                    session_key: str = "", kind: str = "",
                    tool: str = "", command=None, payload=None,
                    preview: str = "", protected: bool = False,
                    outside_read: bool = False,
                    answer_at: str = "") -> "Path | None":
    """Park a question in the room, whichever surface is asking.

    Input: what the question is. Output: the path of the published
    record, or None where the room cannot be written. Semantics: exactly
    the record `_publish_pending` has always written, plus a ``surface``
    field saying who is waiting.

    Extracted rather than copied because the record's shape is a
    contract with three readers -- file_confirm's checked reader, the
    lister, and the answer writer -- and a second writer with its own
    idea of the shape is how two of them come to disagree.

    Never raises: a session must ask its question even where no
    supervisor can be reached.
    """
    room = _PENDING_DIR
    room.mkdir(parents=True, exist_ok=True)
    try:
        os.chmod(room, 0o700)
    except OSError:
        pass
    record = {
        "id": f"{int(time.time())}-{uuid.uuid4().hex[:8]}",
        "surface": str(surface or TERMINAL),
        "session_id": str(session_id or ""),
        "session_key": str(session_key or ""),
        "kind": str(kind or ""),
        "tool": str(tool or ""),
        "command": command,
        "payload": dict(payload or {}),
        "preview": str(preview or ""),
        "protected": bool(protected),
        "outside_read": bool(outside_read),
        "asked_at": time.time(),
        "pid": os.getpid(),
        # A pid is a number the system hands out again. The start settles
        # which process it was -- one reader for that fact, the one
        # extracted for exactly this class of mistake.
        "proc_start": _proc_start_of_this_process(),
        "host": socket.gethostname(),
        # Answerable from both ends now. The asking surface still wins a
        # race: its own resolve() is the single point that decides, and
        # the first answer takes it.
        "answer_at": str(answer_at or f"{surface} or supervisor"),
        # An answer from outside must be signed with the code this
        # process shows on its own surface (approval_code); the code
        # itself is never in the record.
        "needs_code": True,
    }
    from . import approval_code as _code
    code = _code.issue(record["id"])
    # The code also goes to the durable code file (0600 under the
    # approval_codes dir), so the dialog's "--code" line can be rebuilt
    # after THIS process dies: outside_answer_line reads the in-process
    # map only, and a restart emptied it while the published record kept
    # waiting (FX1: request 1792774523-ff10a3a0 showed no --code line).
    # The file is the same channel file_confirm.show_code_on_terminal
    # already uses for the person's `delfin-agent approvals` run.
    _code.write_code_file(record["id"], code)
    # The same filename file_confirm uses, so its reader, its lister and
    # its answer writer apply here unchanged -- with every careful part
    # they carry: not a symlink, this user's, not group-writable, naming
    # this very question, not older than it.
    path = room / f"{record['id']}.request.json"
    tmp = room / f".{record['id']}.partial"
    tmp.write_text(json.dumps(record, indent=2), encoding="utf-8")
    try:
        os.chmod(tmp, 0o600)
    except OSError:
        pass
    tmp.replace(path)
    return path


def _proc_start_of_this_process() -> str:
    """When this process began, or "". Never raises."""
    try:
        from . import proc_identity
        return proc_identity.process_start(os.getpid())
    except Exception:
        return ""


def _asker_is_gone(record: dict) -> bool:
    """True only when the asking process is provably no longer there.

    Where it cannot be asked -- another machine, a kernel that will not
    say, a record with no pid -- the question STAYS. Guessing a session
    dead costs somebody their running work, and that is the expensive
    direction to be wrong in.
    """
    try:
        pid = int(record.get("pid") or 0)
    except (TypeError, ValueError):
        return False
    if pid <= 0:
        # No pid is not a dead pid. ``alive`` answers False for a number
        # it cannot use, which is the right answer to ITS question and
        # the wrong one to this one.
        return False
    try:
        from . import proc_identity
        return proc_identity.alive(pid,
                                   str(record.get("proc_start") or ""),
                                   str(record.get("host") or "")) is False
    except Exception:
        return False


def _withdraw_pending(path) -> None:
    """Take a published question away once it has been answered, and its
    code with it."""
    if not path:
        return
    try:
        from . import approval_code as _code
        _code.forget(request_id_of(path))
    except Exception:
        pass
    try:
        Path(path).unlink()
    except OSError:
        pass


def request_id_of(published) -> str:
    """The request id of a published record's path, or ""."""
    name = Path(str(published or "")).name
    suffix = ".request.json"
    return name[:-len(suffix)] if name.endswith(suffix) else ""


def code_spent(published) -> bool:
    """True once the published request has seen three unsigned answers."""
    try:
        from . import approval_code as _code
        return _code.spent(request_id_of(published))
    except Exception:
        return False


def outside_answer_line(published, *, choice: bool = False) -> str:
    """The line that tells the person how to answer from another terminal,
    with the code. For the asking surface only (the terminal frame, the
    dashboard row): it is the human channel. "" when not published.
    *choice* names the ``answer <id> <n>`` form of a choice question."""
    rid = request_id_of(published)
    if not rid:
        return ""
    try:
        from . import approval_code as _code
        code = _code.code_for(rid)
        if not code:
            # This process did not issue the code (a restart published it
            # before): the durable code file carries it, 0600, this uid.
            code = _code.read_code_file(rid)
    except Exception:
        code = ""
    if not code:
        return ""
    verb = f"answer {rid} <n>" if choice else f"approve|deny {rid}"
    return (f"from another terminal: delfin-agent approvals {verb} "
            f"--code {_code.display(code)}")


def pending_for_supervisors() -> list[dict]:
    """Every question any session is waiting on, read whole.

    Never raises: a supervisor's view of the world must not be the thing
    that ends the supervisor.
    """
    try:
        from . import file_confirm as _fc
        rows = list(_fc.pending(_PENDING_DIR))
    except Exception:
        return []
    out: list[dict] = []
    for record in rows:
        if _asker_is_gone(record):
            # Nobody will ever answer it, and read as open it is worse
            # than not published at all -- eight of these stood in the
            # list within minutes of the watch going live, the oldest
            # for 3190 seconds.
            _withdraw_pending(record.get("_file"))
            continue
        out.append(record)
    return out


def surface_of(record: dict) -> str:
    """Which surface published *record*.

    "terminal" for a record with no ``surface`` field: that is what every
    record in the room was before the field existed, and one may still be
    in flight while this version starts reading.
    """
    value = str((record or {}).get("surface") or "").strip().lower()
    return value or TERMINAL


def pending_at_terminals() -> list[dict]:
    """The terminal sessions' questions, which is what the name says.

    Kept as its own view rather than widened in place: `cli_resume` uses
    it to decide whether a TERMINAL session can be resumed, and
    `approval_answers` to find the question a typed choice belongs to.
    Handing either of them a dashboard row would be a different answer
    under the same name.
    """
    return [row for row in pending_for_supervisors()
            if surface_of(row) == TERMINAL]


def pending_in_dashboards() -> list[dict]:
    """The dashboard sessions' questions. The other half of the room."""
    return [row for row in pending_for_supervisors()
            if surface_of(row) == DASHBOARD]


def withdraw(path) -> None:
    """Take a published question away. Public name for one line, because
    the surface that published a record is the one that has to retire it
    and `kit_confirm` is not inside this module."""
    _withdraw_pending(path)


def answer_left_for(published) -> "tuple[bool, str] | None":
    """The answer somebody left for the record at *published*, or None.

    Input: the path `publish_waiting` returned. Output: (decision,
    reason) or None when nothing has been answered yet. Semantics:
    file_confirm's single checked reader decides -- not a symlink, this
    user's, not group-writable, naming this very question, not older than
    it -- and there is deliberately no laxer second path.

    Never raises.
    """
    if not published:
        return None
    try:
        from . import file_confirm as _fc
        path = Path(published)
        request_id = path.name[:-len(".request.json")]
        answer_path = path.with_name(f"{request_id}.answer.json")
        return _fc._read_answer(answer_path, request_id,
                                path.stat().st_mtime)
    except Exception:
        return None


def _note_outside_answer(req: ConfirmRequest, session_key: str,
                         decision) -> None:
    """Record that this one was answered from outside the pane.

    An approval given where nobody at the terminal saw it is exactly the
    kind of thing the containment panel exists to show.
    """
    try:
        from .api_client import _record_security_event
        _record_security_event(
            "approval_from_outside", req.tool or "?",
            f"{session_key or '?'}: {'approved' if decision else 'refused'} "
            f"{'(PROTECTED) ' if req.is_protected else ''}from outside the "
            f"terminal", blocked=False)
    except Exception:
        pass


def answer_waiting(request_id: str, decision: bool, *, by: str = "",
                   reason: str = "", code: "str | None" = None) -> bool:
    """Answer a question a terminal session is stuck on. Never raises.

    The decision this reverses is the one the first published record
    stated in itself -- "answer_at: terminal" -- which was right while
    there was no checked way in. There is one now, and it is not new:
    file_confirm answers headless sessions with exactly these checks.

    Reading beats guessing. The supervisor decides on the WHOLE preview,
    which is more than the pane was ever able to show. A refusal may say
    what to do instead; the reason reaches the model in the same turn as
    the refusal, so it does not have to guess the same file differently.
    """
    try:
        from . import file_confirm as _fc
        # file_confirm.answer refuses inside an agent session
        # (approval_guard); this goes through it, not around it.
        return bool(_fc.answer(str(request_id), bool(decision),
                               room=_PENDING_DIR, by=str(by or ""),
                               reason=str(reason or ""), code=code))
    except Exception:
        return False


def _answer_from_outside(req: ConfirmRequest) -> "tuple[bool, str] | None":
    """The answer somebody left for *req*, with a refusal reason, or None.

    Never raises. The reason comes from file_confirm's single checked
    reader -- there is deliberately no laxer second path for text, and
    this is one caller of the one reader rather than a second copy of it.
    """
    return answer_left_for(getattr(req, "published", None))


def _choice_from_outside(req: ConfirmRequest) -> "list[str] | None":
    """The options somebody chose from outside for a CHOICE question, or
    None. Only for ASK requests; only labels the question offered (the
    checked reader in file_confirm enforces both). Never raises."""
    published = getattr(req, "published", None)
    if not published or req.kind != ASK:
        return None
    try:
        from . import file_confirm as _fc
        path = Path(published)
        request_id = path.name[:-len(".request.json")]
        offered = [o.get("label") for o in
                   ((req.payload or {}).get("options") or [])
                   if isinstance(o, dict)]
        return _fc._read_choice(path.with_name(f"{request_id}.answer.json"),
                                request_id, path.stat().st_mtime, offered)
    except Exception:
        return None


def options_for(req: ConfirmRequest, *, suggestion: str = "") -> list[Option]:
    """What may be offered for this request, and nothing more.

    Two absences are the point rather than an oversight.

    An outside-workspace READ gets an "always" that saves READING only:
    the directory is read in every later session and never written. It
    used to get none, because the only thing that could be saved was an
    extra workspace directory, which is writable -- and one keystroke on
    a read prompt must not hand over write access. Home, system and key
    directories get no "always" at all.

    An unknown MCP tool gets no "always" either: there is no persist kind
    for one. ``allow_patterns`` are shell regexes, so an "always" here
    would have to be a session allowlist this module invented — new state,
    new bypass, and nothing asking for it.
    """
    if req.kind == PLAN:
        return [
            Option("d", "approve → default",
                   "ask before each write and each command"),
            Option("e", "approve → acceptEdits",
                   "writes go through; shell still asked"),
            Option("n", "reject", "stay in plan and say why"),
        ]

    if req.kind == CONFIRM and req.is_irreversible:
        # What cannot be undone is approved one action at a time: no key
        # here outlives this answer, and Enter is no.
        opts = [Option("y", "yes", "this one action; it cannot be undone"),
                Option("n", "no (Enter)",
                       "refused, and the model is told not to retry")]
        if req.is_shell and req.command:
            opts.append(Option("c", "change the command",
                               "your version runs instead, once, exactly as "
                               "typed"))
        opts.append(Option("a", "abort", "deny this and end the turn"))
        opts.append(Option("?", "explain", "what each option does here"))
        return opts

    opts = [Option("y", "yes", "this one action"),
            Option("n", "no", "refused, and the model is told not to retry")]

    if req.is_shell and req.command and not req.is_shell_write:
        session = session_pattern(req, suggestion)
        if session:
            opts.append(Option("s", "yes, this session",
                               f"allows {session} until this session ends"))
        if _session_allow.offerable(_exact_pattern(req.command)):
            opts.append(Option("A", "always this exact command",
                               "persisted, globally, for every future "
                               "session"))
        if (_session_allow.offerable(suggestion)
                and suggestion != _exact_pattern(req.command)):
            opts.append(Option("k", "always commands like this",
                               f"persists {suggestion}"))
        # Not on a shell-write dialog: the command was already admitted,
        # and a changed one would be read there as a refusal of the files.
        opts.append(Option("c", "change the command",
                           "your version runs instead, once, exactly as typed"))
    if req.is_outside_read and read_dir_for(req):
        opts.append(Option("R", "always read here",
                           f"{read_dir_for(req)} readable (never writable) "
                           "in every future session"))
    if (req.is_write or req.is_shell_write) and not req.is_protected:
        opts.append(Option("e", "stop asking about writes this session",
                           "acceptEdits until this session ends"))

    opts.append(Option("a", "abort", "deny this and end the turn"))
    opts.append(Option("?", "explain", "what each option does here"))
    return opts


def session_pattern(req: ConfirmRequest, suggestion: str = "") -> str:
    """The pattern "yes, this session" allows: the suggestion, else the
    exact command; "" when neither may be offered (session_allow)."""
    return (_session_allow.offerable(suggestion)
            or _session_allow.offerable(_exact_pattern(req.command)))


def read_dir_for(req: ConfirmRequest) -> str:
    """The directory "always read here" would save for ``req``, or ""."""
    try:
        from . import kit_settings
        return kit_settings.read_grant_dir(str(req.args.get("path", "") or ""))
    except Exception:
        return ""


def _exact_pattern(command: str) -> str:
    import re
    return r"^\s*" + re.escape(command.strip()) + r"\s*$"


def render_request(req: ConfirmRequest, *, theme: rr.Theme | None = None,
                   width: int = 100, options: list[Option] | None = None,
                   body_lines: int = 24) -> str:
    """The frame the user reads before deciding.

    Everything from the tool is stripped of control characters first. A
    file whose contents draw a convincing approval prompt, or clear the
    screen and print "Approved.", must be text and nothing else.
    """
    theme = theme or rr.Theme()
    options = options if options is not None else options_for(req)
    name = rr.short_tool_name(req.tool) or req.tool or "?"

    from . import irreversible as _irr
    said, rest = _irr.split(req.preview or "")

    head = f"┌─ {theme.bold(name)}"
    if req.is_protected:
        head = theme.red(f"┌─ {name}  PROTECTED PATH")
    elif said is not None and said.irreversible:
        head = theme.red(f"┌─ {name}  CANNOT BE UNDONE")
    elif req.is_outside_read:
        head = theme.yellow(f"┌─ {name}  OUTSIDE the workspace")

    # Masked before anything reaches the screen: this broker printed the
    # command whole, so a line carrying a token showed it to the terminal
    # and to the scrollback behind it. The value goes, the command stays
    # readable -- an approval you cannot read is one you cannot give.
    def _shown(text: str) -> str:
        try:
            from .cli_approve import redact_preview as _redact_preview
            return _redact_preview(text)
        except Exception:
            return rr.visible_escapes(text)

    lines = [head]
    # What cannot be undone is said first and whole: wrapped, never cut,
    # and above the command, so it is read before any key is pressed.
    if said is not None:
        import textwrap
        room = max(20, width - 6)
        colour = theme.red if said.irreversible else theme.yellow
        lines.append("│  " + colour(theme.bold(said.head)))
        for sentence in said.sentences():
            wrapped = textwrap.wrap(_shown(sentence), room) or [""]
            lines.append("│  " + _irr.BULLET + wrapped[0])
            lines.extend("│    " + w for w in wrapped[1:])
        if said.irreversible:
            lines.append(theme.dim("│  Enter answers no."))
        lines.append("│")
    body = _shown(rest).splitlines()
    shown, hidden = body[:body_lines], max(0, len(body) - body_lines)
    for line in shown:
        # Counted, not a bare middle cut: a cut that says nothing reads as
        # the whole command (repl_render.cut_line keeps both ends).
        lines.append("│  " + rr.cut_line(line, max(20, width - 4)))
    if hidden:
        lines.append(theme.dim(f"│  … {hidden} more lines"))

    if req.is_outside_read:
        lines.append("│")
        lines.append(theme.dim(
            "│  [y] reads it and opens its directory for READS for the rest "
            "of this session; [R] keeps that for every session. Neither "
            "grants writing."))

    # One short line under the body: how to answer from elsewhere, and
    # what a remembering key covers -- [k]'s and [s]'s pattern is the one
    # thing about those answers the person cannot guess from the label.
    notes = []
    outside = outside_answer_line(getattr(req, "published", None))
    if outside:
        notes.append(outside.replace("from another terminal: ", "elsewhere: "))
    keys = {o.key: o for o in options}
    if "k" in keys or "A" in keys:
        scope = "[s] this session, " if "s" in keys else ""
        what = (keys["k"].detail.removeprefix("persists ") if "k" in keys
                else "this exact command")
        notes.append(f"{scope}[{'k' if 'k' in keys else 'A'}] every future "
                     f"session: {what}")
    room = max(20, width - 4)
    if notes and len("  ·  ".join(notes)) <= room:
        lines.append(theme.dim("│  " + "  ·  ".join(notes)))
    else:
        lines.extend(theme.dim("│  " + rr.truncate_middle(n, room))
                     for n in notes)

    lines.extend(_key_rows(options, width))
    return "\n".join(lines)


def _key_rows(options: list[Option], width: int) -> list[str]:
    """The answer keys, wrapped between options and never cut inside one.

    One row cut in the middle used to hold them all; at 100 columns a
    shell request lost "[k]" and half its label to the ellipsis, so the
    key that persists a pattern was the one not on screen. Rows stay
    below ``width`` so no terminal wraps them on its own. The first row
    carries the frame corner; continuation rows are indented under it.
    """
    room = max(20, width - 4)
    rows: list[str] = []
    current = ""
    for o in options:
        item = rr.truncate_middle(f"[{o.key}] {o.label}", room)
        if current and len(current) + 2 + len(item) > room:
            rows.append(current)
            current = item
        else:
            current = f"{current}  {item}" if current else item
    if current:
        rows.append(current)
    return ["└─ " + rows[0]] + ["   " + r for r in rows[1:]] if rows else []


def render_help(req: ConfirmRequest, options: list[Option]) -> str:
    out = [f"  [{o.key}] {o.label}" + (f" — {o.detail}" if o.detail else "")
           for o in options]
    if req.is_outside_read and not read_dir_for(req):
        out.append("  no 'always' here: a home, system or key directory is "
                   "approved one read at a time.")
    if req.kind == CONFIRM and req.is_irreversible:
        out.append("  no 'always' here: what cannot be undone is approved one "
                   "action at a time, and Enter answers no.")
    return "\n".join(out)


class TerminalConfirmBroker:
    """The three UI callbacks, answered by whoever is at the terminal."""

    def __init__(self, *, timeout_s: float = 0.0,
                 persist: Callable[[str], tuple[bool, str]] | None = None,
                 persist_read: Callable[[str], tuple[bool, str]] | None = None,
                 set_mode: Callable[[str], Any] | None = None,
                 on_abort: Callable[[], None] | None = None,
                 session_id: str = "", session_key: str = "",
                 poll_s: float = 0.25,
                 on_activity: "Callable[[], Any] | None" = None) -> None:
        self.timeout_s = float(timeout_s or 0.0)
        # How often the waiting thread looks for an answer left outside
        # the pane. It is the tool thread that waits, so the look costs
        # nothing the terminal would otherwise be doing.
        self.poll_s = max(0.01, float(poll_s or 0.25))
        # Asking is proof of life. Presence was refreshed only from the
        # idle poll, and a session going from one approval into the next
        # never reaches it -- so it aged out of the overview exactly
        # while it was waiting for the supervisor. The broker does not
        # learn about presence for this: it calls back.
        self.on_activity = on_activity
        # Only so a published question can name the session it belongs
        # to. Empty is fine: the record is then anonymous, not absent.
        self.session_id = str(session_id or "")
        self.session_key = str(session_key or "")
        self._persist = persist
        self._persist_read = persist_read
        #: The session's KitToolPermissions, for [s] and the dialog record;
        #: None reads them from the engine ``set_mode`` belongs to.
        self.session_perms: Any = None
        self._set_mode = set_mode
        self._on_abort = on_abort
        self._lock = threading.Lock()
        self._queue: list[ConfirmRequest] = []
        self._seq = itertools.count(1)
        # Per THREAD, not per broker. Requests arrive on whichever
        # thread is running tools -- the turn worker, a subagent, a
        # background job -- and they overlap. With one flag for all of
        # them, an answer to one request cleared the expiry of another,
        # and the expired one was then recorded as a REFUSAL: a path
        # permanently closed that the user never saw. The flag is read
        # off ``__self__`` by the gate, so it stays an attribute and
        # keeps its name; only its storage moved.
        self._timed_out = threading.local()
        # Per thread for the same reason as _timed_out: requests overlap
        # across the turn worker, subagents and background jobs, and a
        # reason from one thread's refusal must not land on another's.
        self._refusal_reason = threading.local()
        # Per thread, like the reason: the command a refusal changed to.
        self._changed_to = threading.local()
        # Commands the user changed a dialog to (ChangeGrants).
        self._changed = ChangeGrants()
        self.aborted = False
        # Where the wait for the person is marked: an activity.Activity,
        # a callable returning one, or None. The REPL binds the engine's.
        self.activity: Any = None

    # -- the three bindings ----------------------------------------------
    @property
    def last_timed_out(self) -> bool:
        """Whether THIS thread's last dialog expired rather than being
        refused. See the note in __init__ for why it is per thread."""
        return bool(getattr(self._timed_out, "value", False))

    @last_timed_out.setter
    def last_timed_out(self, value: bool) -> None:
        self._timed_out.value = bool(value)

    @property
    def last_refusal_reason(self) -> str:
        """Why THIS thread's last dialog was refused, if it said why.
        Set by the thread that asked, read by the gate in the same turn,
        and cleared by every new dialog -- a reason never outlives its
        refusal. Per thread like last_timed_out, and for the same reason."""
        return str(getattr(self._refusal_reason, "value", "") or "")

    @last_refusal_reason.setter
    def last_refusal_reason(self, value: str) -> None:
        self._refusal_reason.value = str(value or "")

    @property
    def last_changed_to(self) -> str:
        """The command THIS thread's last dialog was changed to, or "".
        Set and cleared like last_refusal_reason; the gate reads it to
        tell the model which command to run instead."""
        return str(getattr(self._changed_to, "value", "") or "")

    @last_changed_to.setter
    def last_changed_to(self, value: str) -> None:
        self._changed_to.value = str(value or "")

    # -- a changed command --------------------------------------------------
    def change(self, req: ConfirmRequest, command: str) -> bool:
        """Refuse ``req`` as asked and approve ``command`` once instead.

        Raises ValueError for a change ``checked_change`` refuses; nothing
        is applied then. Returns False when the request ended some other
        way first, and then no grant stays behind.
        """
        text = checked_change(req, command)
        req.changed_to = text
        entry = self._changed.add(req.tool, text)
        if self.resolve(req, False):
            return True
        self._changed.discard(entry)
        req.changed_to = ""
        return False

    def callback(self, tool_name: str, args: dict, preview: str) -> bool:
        """Bound on purpose: the gate reads last_timed_out off __self__."""
        if self._changed.take(tool_name, args, preview):
            self.last_timed_out = False
            self.last_refusal_reason = ""
            self.last_changed_to = ""
            audit_changed_run(tool_name, args, session_id=self.session_id,
                              session_key=self.session_key)
            return True
        with _activity.awaiting_person(self.activity, _activity.APPROVAL):
            req = self._enqueue(ConfirmRequest(
                kind=CONFIRM, tool=str(tool_name or ""),
                args=dict(args or {}), preview=str(preview or "")))
            return bool(self._wait(req))

    def ask_user(self, payload: dict) -> dict:
        with _activity.awaiting_person(self.activity, _activity.ANSWER):
            req = self._enqueue(ConfirmRequest(
                kind=ASK, tool="ask_user_question",
                payload=dict(payload or {})))
            answer = self._wait(req)
        return answer if isinstance(answer, dict) else {"answers": [], "unanswered": STOPPED}

    def approve_plan(self, plan: str) -> dict:
        with _activity.awaiting_person(self.activity, _activity.APPROVAL):
            req = self._enqueue(ConfirmRequest(kind=PLAN,
                                               preview=str(plan or "")))
            answer = self._wait(req)
        if isinstance(answer, dict):
            return answer
        return {"approved": False, "new_mode": "plan"}

    # -- producer side ----------------------------------------------------
    def _enqueue(self, req: ConfirmRequest) -> ConfirmRequest:
        req.seq = next(self._seq)
        with self._lock:
            if self.aborted:
                req.resolved = True
                req.decision = self._refusal_for(req, STOPPED)
                return req
            self._queue.append(req)
        try:
            req.published = _publish_pending(req, self.session_id,
                                             self.session_key)
        except Exception:
            # A supervisor's convenience does not get to fail an
            # approval: the prompt is asked either way.
            req.published = None
        if self.on_activity is not None:
            try:
                self.on_activity()
            except Exception:
                pass            # a heartbeat may never cost a question
        return req

    def _wait(self, req: ConfirmRequest) -> Any:
        # A reason never outlives its refusal: every new dialog starts
        # from none, whatever the last one carried -- also when it was
        # resolved before waiting, by an abort.
        self.last_refusal_reason = ""
        self.last_changed_to = ""
        if req.resolved:
            self.last_changed_to = self._changed_for(req)
            return req.decision
        import time as _time
        deadline = (_time.monotonic() + self.timeout_s) if self.timeout_s else None
        got = False
        spent = False
        while True:
            slice_s = self.poll_s
            if deadline is not None:
                slice_s = min(slice_s, max(0.0, deadline - _time.monotonic()))
            got = req.event.wait(slice_s if slice_s > 0 else 0.001)
            if got or req.resolved:
                got = True
                break
            chosen = _choice_from_outside(req)
            if chosen is not None and self.resolve(req, {"answers": chosen}):
                _note_outside_answer(req, self.session_key, True)
                self._audit_dialog(req, by="outside")
                return req.decision
            outside = _answer_from_outside(req)
            if outside is not None and self.resolve(req, outside[0]):
                if outside[0] is False and outside[1]:
                    self.last_refusal_reason = outside[1]
                _note_outside_answer(req, self.session_key, outside[0])
                self._audit_dialog(req, by="outside")
                return req.decision
            if code_spent(req.published):
                spent = True
                break           # three unsigned answers: expired
            if deadline is not None and _time.monotonic() >= deadline:
                break
        with self._lock:
            if not got and not req.resolved:
                req.expired = True
                req.resolved = True
                req.decision = self._refusal_for(
                    req, EXPIRED if spent else
                    f"no answer (timed out after {int(self.timeout_s or 0)} s)",
                    timed_out=not spent)
                self.last_timed_out = True
                if req in self._queue:
                    self._queue.remove(req)
                try:
                    _withdraw_pending(req.published)
                except Exception:
                    pass
                req.published = None
            else:
                self.last_timed_out = False
        self.last_changed_to = self._changed_for(req)
        self._audit_dialog(req, by="expired" if req.expired else "terminal")
        return req.decision

    @staticmethod
    def _changed_for(req: ConfirmRequest) -> str:
        """The command ``req`` was changed to, when it was refused for it."""
        if req.decision is False and not req.expired:
            return str(getattr(req, "changed_to", "") or "")
        return ""

    def _audit_dialog(self, req: ConfirmRequest, *, by: str) -> None:
        """One audit record per dialog a person had to answer.

        The audit log recorded what ran and what was refused, never that
        someone was ASKED: a round's operator load could only be counted
        by hand (night run 2026-09-25). Carries the session name (-n),
        so a report can filter by it. Never raises.

        It also says what was asked -- the command or the path, clipped --
        and the reason a refusal gave: the first analysis of a round's
        dialogs (2026-09-26) could match 4 of 12 records to their command
        only by timestamps, and 4 not at all.
        """
        try:
            from . import audit_log as _audit
            decision = req.decision
            args = req.args if isinstance(getattr(req, "args", None), dict) else {}
            subject = str(args.get("command") or args.get("path")
                          or args.get("file") or "")
            reason = ""
            if decision is False:
                reason = str(getattr(self, "last_refusal_reason", "") or "")
            _audit.append({
                "subject": " ".join(subject.split())[:200],
                "reason": reason[:200],
                "event": "dialog",
                "session_id": self.session_id,
                "session_key": self.session_key,
                "tool": str(getattr(req, "tool", "") or ""),
                "answer": ("expired" if req.expired else
                           "approved" if decision is True else
                           "denied" if decision is False else "answered"),
                "by": by,
            })
        except Exception:
            pass

    @staticmethod
    def _refusal_for(req: ConfirmRequest, why: str = STOPPED,
                     timed_out: bool = False) -> Any:
        """The decision of a request that ended without an answer. A
        question says why (``unanswered``): an empty answer list alone is
        what a dismissal returns, and the model cannot tell them apart."""
        if req.kind == PLAN:
            return {"approved": False, "new_mode": "plan"}
        if req.kind == ASK:
            out: dict = {"answers": [], "unanswered": why}
            if timed_out:
                out["timed_out"] = True
            return out
        return False

    # -- consumer side (the main thread, and only it) ---------------------
    def take(self) -> ConfirmRequest | None:
        with self._lock:
            for req in self._queue:
                if not req.resolved:
                    return req
        return None

    def resolve(self, req: ConfirmRequest, decision: Any) -> bool:
        """Apply an answer. False when the request had already expired."""
        with self._lock:
            if req.resolved:
                return False
            req.resolved = True
            req.decision = decision
            if req in self._queue:
                self._queue.remove(req)
        try:
            _withdraw_pending(req.published)
        except Exception:
            pass        # a stale record is a nuisance; a raise here is a bug
        req.published = None
        req.event.set()
        return True

    def answer_question_with_text(self, text: str) -> bool:
        """Resolve the oldest waiting ask_user_question with a typed line.

        Input: a line the user typed while the question was open. Output:
        True when a question took it (the line is then the answer and must
        not also be sent as a message), False when none was waiting. The
        decision is ``approval_answers.typed_answer``: an option when the
        line names one, free text otherwise. Approvals (CONFIRM) and plan
        approvals are never answered this way -- a typed sentence is not
        a yes.
        """
        from .approval_answers import typed_answer
        with self._lock:
            req = next((r for r in self._queue
                        if r.kind == ASK and not r.resolved), None)
        if req is None or not str(text or "").strip():
            return False
        # The waiting thread writes the dialog's audit record when it wakes.
        return self.resolve(req, typed_answer(text, req.payload))

    def abort_all(self) -> list[ConfirmRequest]:
        """Deny everything in flight, and everything that arrives after."""
        with self._lock:
            self.aborted = True
            pending = [r for r in self._queue if not r.resolved]
            for req in pending:
                req.resolved = True
                req.decision = self._refusal_for(req, STOPPED)
            self._queue.clear()
        for req in pending:
            try:
                _withdraw_pending(req.published)
            except Exception:
                pass
            req.published = None
            req.event.set()
        if self._on_abort:
            try:
                self._on_abort()
            except Exception:
                pass
        return pending

    def reset_abort(self) -> None:
        with self._lock:
            self.aborted = False

    # -- the two side effects an answer can have --------------------------
    def suggest_pattern(self, command: str) -> str:
        """Never invents one: kit_settings already encodes the policy.

        Its rules are what stop `git push -u origin feature` persisting as
        `^\\s*git\\s+push\\b`, which would also cover
        `git push --force-with-lease origin main`.
        """
        try:
            from . import kit_settings
            return str(kit_settings.suggest_pattern_for_command(command) or "")
        except Exception:
            return ""

    def exact_pattern(self, command: str) -> str:
        return _exact_pattern(command)

    def permissions(self) -> Any:
        """The session's KitToolPermissions, or None."""
        if self.session_perms is not None:
            return self.session_perms
        engine = getattr(self._set_mode, "__self__", None)
        return getattr(engine, "kit_permissions", None)

    def allow_for_session(self, pattern: str) -> tuple[bool, str]:
        """Key s: the pattern for this session only (session_allow)."""
        return _session_allow.allow(self.permissions(), pattern)

    def persist(self, pattern: str) -> tuple[bool, str]:
        if not self._persist:
            return False, "nothing to persist through"
        try:
            return self._persist(pattern)
        except Exception as exc:
            return False, f"persist failed: {exc}"

    def persist_read(self, directory: str) -> tuple[bool, str]:
        if not self._persist_read:
            return False, "nothing to persist through"
        try:
            return self._persist_read(directory)
        except Exception as exc:
            return False, f"persist failed: {exc}"

    def accept_edits(self) -> tuple[bool, str]:
        if not self._set_mode:
            return False, "this backend has no permission gate"
        try:
            self._set_mode("acceptEdits")
        except Exception as exc:
            return False, f"could not switch mode: {exc}"
        return True, "writes go through for the rest of this session"

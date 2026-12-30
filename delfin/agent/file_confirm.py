"""Approvals for a session with nobody at its terminal.

The terminal broker is bound only when ``stdin`` is a tty. A session
driven headlessly -- ``delfin-agent chat -p ...``, a supervisor running
several at once -- therefore has no callback at all, and the one thing
that always needs a human answer, the Self-Modification Guard, comes back
as "no confirm_callback is configured, so it is refused". That is honest,
and it means such a session cannot touch the agent's own safety layer:
the most valuable work there is exactly what it cannot do.

This broker gives that session somebody to ask. The request is written to
a directory; whoever is watching writes the answer beside it; the waiting
thread reads it and carries on. Same contract as the other two brokers --
a bound ``callback`` the gate can reach ``last_timed_out`` through, and
that flag per THREAD, because requests overlap.

It is a security boundary, so it is built to refuse rather than to guess:

* Nothing is approved that was not asked. The answer must name the
  request's id, and an answer whose file is older than the request is
  ignored -- otherwise a pre-written file would approve the next thing
  that happens to come along.
* The answer must come from this user. A file owned by somebody else, or
  writable by group or world, is not read. Nor is a symlink: the target
  of one is not what the directory listing showed.
* Anything unreadable, malformed, or unrecognised is NOT an approval. The
  only value that approves is the exact string.
* Silence is not a refusal. On timeout the flag goes up and the gate
  says the user is away, so that a path nobody looked at does not close
  for the rest of the session.
* The answer must carry the request's one-time code. Owner and mode say
  only "this account", which the agent's shell is too; the code is held
  in the waiting process and shown on its terminal, and an answer is
  signed with it (``approval_code``). Three answers without a valid
  signature expire the request.

The directory is the whole interface. A supervisor is any process that
can read it -- the CLI in ``delfin-agent approvals``, or a person with an
editor.
"""

from __future__ import annotations

import json
import os
import stat as _stat
import sys
import threading
import time
import uuid
from pathlib import Path
from typing import Callable, Optional

from . import approval_code as _code
from . import state_file as _state_file

#: The one value that approves. Anything else -- including True, 1, "yes"
#: and a missing field -- does not.
APPROVE = "approve"
DENY = "deny"

#: How long a request waits before it is called absent rather than answered.
#: The same 300 s the dashboard has always used.
DEFAULT_TIMEOUT_S = 300.0

#: A refusal may say why, and the reason is operator text that the model
#: will read verbatim. Capped so one answer file cannot smuggle a whole
#: prompt, and stripped to printable characters so it cannot carry escape
#: sequences either.
REASON_MAX = 512

_POLL_S = 0.25


def requests_dir() -> Path:
    """Where requests and answers live.

    Resolved per call rather than at import, so the state-path table can
    redirect it: a test that approved something must not leave an answer
    in the user's real directory, where a later session would read it.
    """
    return Path.home() / ".delfin" / "approvals"


class FileConfirmBroker:
    """Ask over the filesystem; block until answered, refused, or absent."""

    def __init__(self, *, session_id: str = "", timeout_s: float = 0.0,
                 poll_s: float = _POLL_S,
                 on_code: "Optional[Callable[[str, str], None]]" = None,
                 require_code: bool = True) -> None:
        """*on_code(request_id, code)* is the human channel; the default
        writes to this process's controlling terminal. *require_code*
        False is for the CLI backend's hook only, whose answers come from
        DELFIN's relay (see ``approval_code``)."""
        self.session_id = str(session_id or "") or uuid.uuid4().hex[:8]
        self.timeout_s = float(timeout_s or DEFAULT_TIMEOUT_S)
        self.poll_s = float(poll_s or _POLL_S)
        self.on_code = on_code or show_code_on_terminal
        self.require_code = bool(require_code)
        self._timed_out = threading.local()
        self._refusal_reason = threading.local()
        self._changed_to = threading.local()

    @property
    def last_changed_to(self) -> str:
        """The command THIS thread's last dialog was changed to, or ""
        (the answer's ``changed_to``); read by the gate like the reason."""
        return str(getattr(self._changed_to, "value", "") or "")

    @last_changed_to.setter
    def last_changed_to(self, value: str) -> None:
        self._changed_to.value = str(value or "")

    # -- the contract the gate reads -------------------------------------
    @property
    def last_timed_out(self) -> bool:
        """Whether THIS thread's last request expired rather than being
        refused. Per thread because requests arrive on whichever thread
        is running tools and they overlap; one flag for all of them
        recorded an expiry as a refusal and closed a path for good."""
        return bool(getattr(self._timed_out, "value", False))

    @last_timed_out.setter
    def last_timed_out(self, value: bool) -> None:
        self._timed_out.value = bool(value)

    def callback(self, tool_name: str, args: dict, preview: str) -> bool:
        """Bound on purpose: the gate reads last_timed_out off __self__."""
        self.last_timed_out = False
        self.last_refusal_reason = ""
        self.last_changed_to = ""
        try:
            request_id, path = self._write_request(tool_name, args, preview)
        except OSError:
            # No way to ask is not permission to act.
            return False
        # The question exists now, under this id: the moment a headless
        # run's stream-json reader is told a human is being asked.
        try:
            from . import turn_outcome
            turn_outcome.requested(request_id=request_id, tool=tool_name,
                                   args=args, preview=preview,
                                   approvals_dir=True)
        except Exception:
            pass
        try:
            answer = self._wait_for(request_id, path)
        finally:
            _code.forget(request_id)
        if answer is None:
            self.last_timed_out = True
            return False
        decision, reason = answer
        if decision is False and reason:
            self.last_refusal_reason = reason
        return decision

    @property
    def last_refusal_reason(self) -> str:
        """Why THIS thread's last dialog was refused, if it said. See
        ``last_timed_out`` for why it is per thread."""
        return str(getattr(self._refusal_reason, "value", "") or "")

    @last_refusal_reason.setter
    def last_refusal_reason(self, value: str) -> None:
        self._refusal_reason.value = str(value or "")

    # -- writing the question --------------------------------------------
    def _write_request(self, tool_name, args, preview) -> tuple[str, Path]:
        room = _own_dir(requests_dir())
        request_id = f"{int(time.time())}-{uuid.uuid4().hex[:8]}"
        record = {
            "id": request_id,
            "session_id": self.session_id,
            "tool": str(tool_name or ""),
            "path": str((args or {}).get("path") or ""),
            # A shell request's command, so the dialog can offer to change
            # it (terminal_confirm.checked_change caps a change at 4000).
            "command": str((args or {}).get("command") or "")[:20000],
            "preview": str(preview or "")[:20000],
            "pid": os.getpid(),
            "host": _hostname(),
            "asked_at": time.time(),
            "timeout_s": self.timeout_s,
            # Whether an answer must be signed -- never the code itself.
            "needs_code": self.require_code,
        }
        code = ""
        if self.require_code:
            code = _code.issue(request_id)
        else:
            _code.exempt(request_id)
        path = room / f"{request_id}.request.json"
        # Written whole and then moved into place, so a watcher never
        # reads half a question and answers it.
        tmp = room / f".{request_id}.partial"
        tmp.write_text(json.dumps(record, indent=2), encoding="utf-8")
        os.chmod(tmp, 0o600)
        tmp.replace(path)
        if code:
            try:
                self.on_code(request_id, code)
            except Exception:
                pass            # unshown, the request can still time out
        return request_id, path

    # -- waiting for the answer ------------------------------------------
    def _wait_for(self, request_id: str, request_path: Path) -> "Optional[tuple[bool, str]]":
        """(decision, refusal_reason) once answered, None when time runs out.

        The refusal reason is stored per THREAD, exactly like the expiry
        flag: the gate reads it off ``__self__`` in the same turn as the
        refusal, and requests arrive on overlapping threads.
        """
        answer_path = request_path.with_name(f"{request_id}.answer.json")
        deadline = time.monotonic() + self.timeout_s
        asked_at = _mtime(request_path)
        while True:
            answer = _read_answer(answer_path, request_id, asked_at)
            if answer is not None:
                # Read before the answer is retired, under the same checks;
                # on the asking thread, so per thread like the reason.
                self.last_changed_to = (
                    _read_changed(answer_path, request_id, asked_at)
                    if answer[0] is False else "")
                _retire(request_path, answer_path, answer[0])
                return answer
            if _code.spent(request_id) or time.monotonic() >= deadline:
                _retire(request_path, answer_path, None)
                return None
            time.sleep(self.poll_s)


# -- answering, from the other side -----------------------------------------

def pending(room: Optional[Path] = None) -> list:
    """Every question waiting for an answer, oldest first."""
    room = Path(room) if room else requests_dir()
    out = []
    try:
        entries = sorted(room.glob("*.request.json"))
    except OSError:
        return out
    for path in entries:
        record = _read_json(path)
        if not record:
            continue
        if path.with_name(f"{record.get('id')}.answer.json").exists():
            continue
        record["_file"] = str(path)
        out.append(record)
    return out


def _sanitize_reason(text: str) -> str:
    """Operator text made safe to hand to a model: printable only, capped."""
    return "".join(c for c in str(text or "") if c.isprintable())[:REASON_MAX].strip()


def answer(request_id: str, decision: bool, *, room: Optional[Path] = None,
           by: str = "", reason: str = "",
           code: Optional[str] = None) -> bool:
    """Write the answer to *request_id*. True when it was written.

    A refusal may carry a reason; an approval never does. The reason is
    what the refusing person wants the agent to do instead, and it reaches
    the model in the same turn as the refusal -- see ``_read_answer`` for
    the checks it is read under.

    *code* is the one the waiting session showed; the answer carries a
    signature made with it, never the code. ``None`` takes the code this
    process issued itself (an in-process caller); a request that needs a
    code and has none is not answered (False, nothing written). Whether
    the code is RIGHT is decided by the waiting process, not here.

    False, and nothing written, when this process was started by an agent
    session (``approval_guard.ENV_MARKER``): the person answers, not the
    session that waits nor another one.
    """
    from .approval_guard import inside_agent_session
    if inside_agent_session():
        return False
    room = Path(room) if room else requests_dir()
    if code is None:
        code = _code.code_for(request_id)
    if needs_code(room / f"{request_id}.request.json") \
            and not _code.normalize(code):
        return False
    return _write_answer(request_id, decision, room=room, by=by,
                         reason=reason, code=code or "")


def needs_code(request_path: Path) -> bool:
    """Whether the request at *request_path* asks for a signed answer.

    Read from the request file, which the agent can rewrite: this only
    decides whether the ANSWERING side asks for a code. The waiting
    process checks the signature from its own memory either way.
    """
    return bool(_read_json(Path(request_path)).get("needs_code"))


def _write_answer(request_id: str, decision: bool, *,
                  room: Optional[Path] = None, by: str = "",
                  reason: str = "", code: str = "",
                  changed_to: str = "") -> bool:
    """``answer`` without the agent-session check, for the CLI backend's
    Relay: it writes what the person clicked in this process's own dialog,
    and a DELFIN started from an agent's shell must still be able to.
    Signed with *code* when one is given."""
    room = Path(room) if room else requests_dir()
    request_path = room / f"{request_id}.request.json"
    if not request_path.is_file():
        return False
    record = {"id": str(request_id),
              "decision": APPROVE if decision else DENY,
              "by": str(by or ""), "at": time.time()}
    if not decision:
        reason = _sanitize_reason(reason)
        if reason:
            record["reason"] = reason
        changed = _sanitize_command(changed_to)
        if changed:
            record["changed_to"] = changed
    if _code.normalize(code):
        _code.sign(record, code)
    path = room / f"{request_id}.answer.json"
    tmp = room / f".{request_id}.answer.partial"
    try:
        _own_dir(room)
        tmp.write_text(json.dumps(record), encoding="utf-8")
        os.chmod(tmp, 0o600)
        tmp.replace(path)
    except OSError:
        return False
    return True


# -- the careful parts ------------------------------------------------------

def _checked_record(path: Path, request_id: str,
                    asked_at: float) -> Optional[dict]:
    """The answer record in *path* if it passes every check, else None.

    Every reason to doubt the file returns None: doubt is not approval,
    and it is not refusal either -- the question simply stays open. The
    one place both readers below take their record from, so an answer
    of any kind rides under the same checks.
    """
    try:
        info = path.lstat()
    except OSError:
        return None
    if _stat.S_ISLNK(info.st_mode):
        return None                      # not what the listing showed
    if info.st_uid != os.getuid():
        return None                      # somebody else wrote it
    if info.st_mode & (_stat.S_IWGRP | _stat.S_IWOTH):
        return None                      # anyone could have written it
    if asked_at and info.st_mtime < asked_at - 1.0:
        return None                      # written before the question
    record = _read_json(path)
    if not record or str(record.get("id") or "") != str(request_id):
        return None                      # an answer to something else
    if _code.check(request_id, record) != _code.OK:
        _refuse_unsigned(path, request_id)
        return None                      # not signed with the code shown
    return record


def _refuse_unsigned(path: Path, request_id: str) -> None:
    """An answer without a valid signature: moved aside, counted, recorded.

    Moved so it is counted once and the person can answer again; kept in
    ``answered/`` because a forged answer is evidence. The event names the
    request and the count, never the code.
    """
    count = _code.note_wrong(request_id)
    done = path.parent / "answered"
    try:
        done.mkdir(parents=True, exist_ok=True)
        os.chmod(done, 0o700)
        path.replace(done / f"{request_id}.wrong-code-{time.time_ns()}.json")
    except OSError:
        try:
            path.unlink()
        except OSError:
            pass
    try:
        from .api_client import _record_security_event
        _record_security_event(
            "approval_code_refused", "approvals",
            f"{request_id}: an answer without the code the session showed "
            f"({min(count, _code.MAX_WRONG)} of {_code.MAX_WRONG}"
            + ("; the request expired)" if count >= _code.MAX_WRONG
               else ")"), blocked=True)
    except Exception:
        pass


def show_code_on_terminal(request_id: str, code: str) -> None:
    """The headless broker's human channel: this process's controlling
    terminal (``/dev/tty``), never stdout or stderr, which a supervisor or
    an agent may have redirected into a file.

    Without a terminal (a batch or cluster job) the code goes to its
    deny-read code file (``approval_code.write_code_file``), where
    ``delfin-agent approvals`` run by the person finds it; stderr names the
    request, never the code.

    Withheld entirely when an agent session started this process: its
    terminal and its stderr are that agent's. The request then times out.
    """
    from .approval_guard import inside_agent_session
    line = (f"[approval {request_id}] code {_code.display(code)} -- answer "
            f"with: delfin-agent approvals approve|deny {request_id} "
            f"--code {_code.display(code)}\n")
    if inside_agent_session():
        note = ("started by an agent session, so its code is shown nowhere "
                "and it will time out")
    else:
        try:
            with open(_TTY, "w", encoding="utf-8") as tty:
                tty.write(line)
            return
        except OSError:
            pass
        if _code.write_code_file(request_id, code) is not None:
            note = ("no terminal to show its code on; answer it from your "
                    f"shell: delfin-agent approvals approve|deny {request_id}")
        else:
            note = ("no terminal and no code file, so it cannot be answered "
                    "from outside and will time out")
    try:
        sys.stderr.write(f"[approval {request_id}] waiting; {note}\n")
    except Exception:
        pass


#: The controlling terminal. A module attribute so a test can stand in a
#: run that has none.
_TTY = "/dev/tty"


def _read_answer(path: Path, request_id: str,
                 asked_at: float) -> Optional[tuple[bool, str]]:
    """The decision in *path*, with its refusal reason, or None.

    The reason rides along under the SAME checks as the decision, not a
    laxer set of its own: it is operator text the model will read, so a
    file that fails any check (wrong owner, group-writable, older than
    the question, another id) must not deliver text either.
    """
    record = _checked_record(path, request_id, asked_at)
    if record is None:
        return None
    decision = record.get("decision")
    if decision == APPROVE:
        return (True, "")
    if decision == DENY:
        # Only printable, only capped -- and even then it went through the
        # checks above, because there is no other path that reads it.
        reason = _sanitize_reason(record.get("reason"))
        return (False, reason)
    return None                          # unrecognised is not an answer


#: The longest changed command an answer carries (checked_change's cap).
CHANGED_MAX = 4000


def _sanitize_command(text) -> str:
    """A changed command as an answer carries it: newline and tab kept,
    every other control character refusing the whole command (it was
    checked before it was written; this is the reader's own check)."""
    value = str(text or "").strip()
    if not value or len(value) > CHANGED_MAX:
        return ""
    if any((ord(ch) < 32 and ch not in "\n\t") or ord(ch) == 127 for ch in value):
        return ""
    return value


def _read_changed(path: Path, request_id: str, asked_at: float) -> str:
    """The changed command a refusal in *path* carries, or "". Under the
    same checks as the decision: the model is told to run it."""
    record = _checked_record(path, request_id, asked_at)
    if record is None or record.get("decision") != DENY:
        return ""
    return _sanitize_command(record.get("changed_to"))


def _read_choice(path: Path, request_id: str, asked_at: float,
                 offered: list) -> Optional[list[str]]:
    """The options an operator chose from outside for a CHOICE question
    (`delfin-agent approvals answer`), or None.

    Same checks as every other answer (_checked_record). Only labels the
    question itself offered are passed on -- the model reads them as the
    user's answer, so an answer file cannot put new text in its mouth.
    """
    record = _checked_record(path, request_id, asked_at)
    if record is None or record.get("decision") != "choose":
        return None
    labels = {str(o) for o in (offered or [])}
    picked = [str(a) for a in (record.get("answers") or [])
              if isinstance(a, str) and str(a) in labels]
    return picked or None


def _own_dir(room: Path) -> Path:
    room.mkdir(parents=True, exist_ok=True)
    try:
        os.chmod(room, 0o700)
    except OSError:
        pass
    return room


def _read_json(path: Path) -> dict:
    """One exchange file, leniently: an unreadable or damaged question or
    answer reads as "nothing there", which every caller here already
    treats as "skip / fail closed" -- this module never rebuilds a file
    it could not read: each writer here writes a WHOLE record it just
    composed to its own new path. ``state_file.read_json`` is the owner
    of the lenient answer.
    """
    data = _state_file.read_json(path, default={})
    return data if isinstance(data, dict) else {}


def _mtime(path: Path) -> float:
    try:
        return path.stat().st_mtime
    except OSError:
        return 0.0


def _retire(request_path: Path, answer_path: Path,
            decision: Optional[bool]) -> None:
    """Move the finished exchange out of the pending listing.

    Kept, not deleted: what was approved and by whom is the record of how
    the agent's own safety layer came to be changed.
    """
    room = request_path.parent
    done = room / "answered"
    try:
        done.mkdir(parents=True, exist_ok=True)
        os.chmod(done, 0o700)
        stamp = "timeout" if decision is None else (
            APPROVE if decision else DENY)
        if request_path.exists():
            request_path.replace(done / f"{request_path.stem}.{stamp}.json")
        if answer_path.exists():
            answer_path.replace(done / answer_path.name)
    except OSError:
        pass


def _hostname() -> str:
    import socket
    try:
        return socket.gethostname()
    except OSError:
        return ""


__all__ = ["APPROVE", "DENY", "DEFAULT_TIMEOUT_S", "REASON_MAX",
           "FileConfirmBroker", "answer", "needs_code", "pending",
           "requests_dir", "show_code_on_terminal"]

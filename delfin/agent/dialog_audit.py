"""One audit line per approval dialog, and the yes behind a "confirmed" call.

The one writer of ``event: dialog`` records. Two callers:

* ``api_client._ask_confirm`` -- every gate question, whatever broker
  answers it (terminal, TUI window, dashboard, a supervisor's file room):
  it opens an ``asking`` context with the approval kind, the mode and the
  tool, and writes the record itself when no broker did;
* ``TerminalConfirmBroker._audit_dialog`` -- the terminal and TUI broker,
  which also asks plan approvals and questions and knows who answered
  (``by``: terminal / outside / expired) and the session's ``-n`` name.
  Called on the asking thread, inside the gate's context, so its record
  carries the gate's fields too and the gate writes no second one.

Record (through ``audit_log.append``: 0600 file, hash chain): ``event``
and ``decision`` "dialog", ``tool`` (the tool asked about), ``answer``
(approved / denied / timeout / asked -- asked: the dialog raised before
it had an answer), ``kind`` (write / bash / read / the tool's own name,
or plan / ask), ``mode``, ``by``, ``subject`` (the command or path,
credentials masked, cut to 200 characters), ``reason`` (a refusal's),
``session_id``, ``session_key``, ``workspace``.

The record names neither a written file nor a command that ran, so the
changes report does not list it; its decision is not ``denied``, so a
refusal is not counted twice (the refused call writes its own). On a yes,
``take_confirmed`` lets ``_audit_call`` record the approved call as
``confirmed`` instead of ``ok``. ``friction_report`` counts the records by
mode and kind; ``round_report`` counts them per session.

Before: ``_ask_confirm`` wrote nothing, so a dashboard or supervisor
dialog left no record, and the terminal's records carried neither mode
nor kind; an approved call was recorded ``ok``, like one nobody was asked
about.
"""
from __future__ import annotations

import contextlib
import threading
from pathlib import Path
from typing import Any, Iterator, Optional

_LOCAL = threading.local()

#: Characters of the subject kept in a record.
SUBJECT_CHARS = 200


def _subject(args: dict) -> str:
    raw = str(args.get("command") or args.get("path")
              or args.get("file_path") or args.get("file") or "")
    raw = " ".join(raw.split())
    try:
        from . import scrub as _scrub
        raw = _scrub._redact_tool_result(raw)
    except Exception:
        pass
    return raw[:SUBJECT_CHARS]


def record(*, answer: str, tool: str = "", args: Optional[dict] = None,
           by: str = "", kind: str = "", session_id: str = "",
           session_key: str = "", reason: str = "", perms: Any = None) -> None:
    """Write one dialog record. Inside an ``asking`` context the gate's
    fields (kind, mode, tool, workspace) are added and the context is
    marked written. Never raises."""
    ctx = getattr(_LOCAL, "asking", None)
    if answer == "approved":
        _LOCAL.confirmed = True
    try:
        from . import audit_log as _al
        if ctx is not None:
            ctx["written"] = True
            perms = ctx["perms"] if perms is None else perms
            kind = ctx["kind"]
            tool = ctx["tool"]
            args = ctx["args"] if args is None else args
        rec: dict = {
            "event": "dialog", "decision": "dialog", "tool": str(tool or ""),
            "answer": answer, "kind": str(kind or ""),
            "mode": str(getattr(perms, "mode", "") or ""),
            "subject": _subject(args or {}),
            "reason": str(reason or "")[:200],
            "session_id": str(session_id or getattr(
                perms, "task_session_id", "") or ""),
        }
        # The reason the CALL arrived with (the catalog-level reason field),
        # distinct from ``reason`` above, which is a refusal's. Empty stays
        # absent, so a record without one looks exactly as before.
        if ctx is not None and ctx.get("call_reason"):
            rec["call_reason"] = str(ctx["call_reason"])[:300]
        for key, value in (("by", by), ("session_key", session_key)):
            if value:
                rec[key] = value
        ws = getattr(perms, "workspace", None)
        if ws:
            try:
                rec["workspace"] = str(Path(ws).expanduser().resolve())
            except Exception:
                rec["workspace"] = str(ws)
        _al.append(rec)
    except Exception:  # best-effort: the dialog's answer stands without its record
        pass


@contextlib.contextmanager
def asking(perms, name: str, args: dict, kind: str) -> Iterator[dict]:
    """The gate's side of one question. The caller sets ``ctx["answer"]``;
    the record is written on exit unless a broker already wrote it."""
    from .api_client import _bare_tool_name
    from .reason_field import current_reason
    ctx = {"perms": perms, "tool": _bare_tool_name(name), "args": args or {},
           "kind": kind, "answer": "asked", "written": False,
           "call_reason": current_reason() or ""}
    outer = getattr(_LOCAL, "asking", None)
    _LOCAL.asking = ctx
    try:
        yield ctx
    finally:
        _LOCAL.asking = outer
        if not ctx["written"]:
            _LOCAL.asking = ctx
            try:
                record(answer=ctx["answer"])
            finally:
                _LOCAL.asking = outer


def take_confirmed() -> bool:
    """True when a dialog on this thread was approved since the last call;
    clears the flag. Read once per tool call, by ``_audit_call``."""
    confirmed = bool(getattr(_LOCAL, "confirmed", False))
    _LOCAL.confirmed = False
    return confirmed

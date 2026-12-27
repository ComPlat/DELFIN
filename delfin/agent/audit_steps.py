"""The audit log as a stream of steps, for a follower (``delfin-agent watch``,
the ops view, the swarm observer).

Input: a byte offset into the active audit log. Output: the records written
after it and the offset to pass next time; ``render_step`` prints one of them
as a supervisor reads it. Split from ``audit_log`` (which re-exports both
names) so the chain writer and verifier stay one module under its budget.
The log path is resolved through ``audit_log._default_log_path`` at call
time, so a caller (or a test) that moves it moves this reader too.
"""
from __future__ import annotations

import json
from pathlib import Path
from typing import Optional


def steps_since(offset: int = 0, *, log_path: Optional[Path] = None,
                session: str = "", denied_only: bool = False
                ) -> "tuple[list[dict], int]":
    """Records written after *offset*, and the offset to pass next time.

    An offset rather than a count, because a follower that asks for "the
    last 50" prints some records twice and misses others when a burst
    arrives between two looks. The offset is a byte position in the log:
    what has been read is read.

    ``denied_only`` keeps what the gate REFUSED, which is the line a
    supervisor stops on. ``error`` is deliberately not that -- a grep
    that finds nothing exits 1, and reading those as refusals is how a
    first draft of the watcher reported 46 false alarms in one session.

    Never raises: a supervisor's view of the world must not be the thing
    that ends the supervisor.
    """
    from . import audit_log
    path = log_path or audit_log._default_log_path()
    out: list[dict] = []
    try:
        size = path.stat().st_size
    except OSError:
        return out, 0
    start = int(offset or 0)
    if start > size:
        start = 0            # rotated out from under us: begin again
    # Read as BYTES: the offset is a byte position, and it must be counted
    # in the file's own bytes. Decoding first and re-encoding the kept text
    # counted an invalid byte (shown as U+FFFD) as three bytes, so the next
    # read began inside the unfinished line and the record completing it
    # was lost.
    try:
        with path.open("rb") as fh:
            fh.seek(start)
            data = fh.read()
    except OSError:
        return out, start
    # A line still being written has no newline yet; leave it for next time.
    if data and not data.endswith(b"\n"):
        keep = data.rfind(b"\n")
        if keep < 0:
            return out, start
        data = data[:keep + 1]
    end = start + len(data)
    text = data.decode("utf-8", "replace")
    for line in text.splitlines():
        line = line.strip()
        if not line:
            continue
        try:
            record = json.loads(line)
        except Exception:
            continue
        if not isinstance(record, dict):
            continue
        if session and not str(record.get("session_id") or "").startswith(session):
            continue
        if denied_only and str(record.get("decision") or "") != "denied":
            continue
        out.append(record)
    return out, end


def render_step(record: dict) -> str:
    """One step, as a supervisor reads it. Never raises."""
    try:
        record = record or {}
        ts = str(record.get("ts") or "")[11:19] or "--:--:--"
        session = str(record.get("session_id") or "")[:8] or "--------"
        tool = str(record.get("tool") or "?")[:22]
        what = str(record.get("command") or record.get("path") or "")
        what = " ".join(what.split())[:96]
        decision = str(record.get("decision") or "")
        if decision == "denied":
            reason = " ".join(str(record.get("reason") or "").split())[:120]
            return f"{ts} {session} DENIED {tool}: {what}\n         └─ {reason}"
        mark = "!" if decision == "error" else " "
        return f"{ts} {session} {mark}      {tool}: {what}"
    except Exception:  # best-effort: one record renders as no line; the count line above still counts it
        return ""

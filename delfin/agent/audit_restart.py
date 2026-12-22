"""A person restarts the audit hash chain after a known break.

``delfin-agent audit restart --reason TEXT [--continues PATH] [--force]
[--yes]``. The chain (``audit_log``) reports a break -- a log renamed or
cut by hand, a head file out of step (``head_at_write``) -- and keeps
reporting it on every verify, which is the point: an unattended start is
refused until somebody accounts for it. This module is how a person does
that without editing anything.

Under the same thread lock and ``flock`` an append takes
(``audit_log._chain_lock``), a restart:

1. verifies the active log (full read) and, when given, the ``--continues``
   log -- the one moved away by hand;
2. moves the active log aside to ``audit-YYYY-Www-closed-<UTC stamp>.log``
   with its head file, and re-signs the trust-store anchor it had under the
   new name, so the moved log still shows where the store last saw it end.
   A head file whose log is gone is moved aside the same way, and the
   anchor of the gone log is kept under the ``--continues`` name. Nothing
   is deleted;
3. where the closed log says where the previous log ended (``chain_break``
   of its first line, or the head file left behind) and the ``--continues``
   log has no head file, writes that head beside it: verify then keeps
   reporting a cut tail FOR THAT FILE instead of losing the evidence;
4. writes the first record of a fresh log through ``audit_log._append_locked``
   -- the one append path: same signature, head file, anchor and checkpoint.
   Its ``tool`` is ``audit_chain_restarted``; it carries the reason, who and
   when, and for each closed log its path, size, last-line hash and verify
   report. Its ``prev`` is the closed active log's last line (else the
   ``--continues`` log's), so verify follows the link.

What a restart proves: from its record on, the chain is intact again, and
the record says -- signed, when the account key is here -- which logs were
closed, in what state, by whom and why. What it does not prove: that the
closed logs are intact. They keep every problem they had (verify reports
them for their own file), and the record repeats them. A restart is refused
inside an agent session or a process a person did not start, without a
reason, without the account key (an unsigned restart record proves
nothing), and when the active log is intact (unless ``--force``).
"""
from __future__ import annotations

import getpass
import os
import sys
from pathlib import Path
from typing import Optional

from . import audit_log as _al

#: The ``tool`` of the record that starts a restarted chain.
KIND = "audit_chain_restarted"
_SHOWN = 20


class RestartRefused(Exception):
    """Nothing was changed; the message says why and what to do instead."""


def who_refuses() -> str:
    """"" when a person runs this process; otherwise why it is not one.

    The two checks DELFIN uses everywhere else: the agent-session marker
    (``approval_guard.inside_agent_session``) and who started the process
    (``security_posture.source_of_this_process``: a swarm member, the
    remote door)."""
    from .approval_guard import inside_agent_session
    from .security_posture import source_of_this_process
    if inside_agent_session():
        return "this process runs inside an agent session"
    source = source_of_this_process()
    return "" if source == "person" else f"this process was started by {source}"


def _closed_name(path: Path, now) -> Path:
    stamp = now.strftime("%Y%m%dT%H%M%SZ")
    base = f"audit-{_al._isocalendar_key(now)}-closed-{stamp}"
    target, n = path.with_name(base + ".log"), 2
    while os.path.lexists(target) or os.path.lexists(_al.head_path(target)):
        target, n = path.with_name(f"{base}-{n}.log"), n + 1
    return target


def _describe(path: Path, report: dict, role: str, **extra) -> dict:
    """One closed log as the restart record states it."""
    try:
        size = _al._private_size(path)
        last = _al._last_line_before(path, size)[0]
    except OSError:
        size, last = None, None
    problems = list(report.get("problems") or [])
    return {"role": role, "path": str(path), "size": size,
            "last": _al._line_hash(last) if last is not None else None,
            "ok": bool(report.get("ok")),
            "records": int(report.get("records") or 0),
            "problem_count": len(problems), "problems": problems[:_SHOWN],
            "notes": list(report.get("notes") or [])[:_SHOWN], **extra}


def _evidence(records: list, exists: bool, stale_head: Optional[dict]
              ) -> Optional[dict]:
    """Where the log before the active one was last seen to end, or None.

    A log renamed by hand leaves it in two places: the head file, while no
    write has happened since, and after one the ``chain_break`` of the new
    log's first line (written into an empty log: ``found_size`` 0)."""
    first = records[0] if exists and records else {}
    cb = first.get("chain_break") if isinstance(first, dict) else None
    if isinstance(cb, dict) and cb.get("found_size") == 0 \
            and cb.get("head_size"):
        return {"last": cb.get("head_last"), "size": cb.get("head_size"),
                "source": "chain_break of line 1 of the closed active log"}
    if not exists and stale_head and stale_head.get("size"):
        return {"last": stale_head.get("last"), "size": stale_head.get("size"),
                "source": "the head file left beside the missing log"}
    return None


def _keep_anchor(path: Path, target: Path) -> bool:
    """Re-sign under ``target`` the anchor the store holds for ``path`` --
    only one whose signature checks: a moved log keeps showing where the
    store last saw it end, and a forged anchor is not laundered."""
    from . import trust_store
    anchor, why = _al._read_anchor(path)
    if why or not anchor:
        return False
    last, size = anchor.get("last"), anchor.get("size") or 0
    if trust_store.check_mac(_al._PURPOSE, _al._anchor_bytes(path, last, size),
                             anchor.get("mac")) is not True:
        return False
    return _al._write_anchor(target, last, size)


def restart(reason: str, *, continues: Optional[str] = None,
            force: bool = False, log_path: Optional[Path] = None) -> dict:
    """Close the broken chain and start a new one. Raises ``RestartRefused``.

    Output: ``{"path", "record", "closed", "report"}`` -- the new log, the
    restart record as written, the closed logs as it states them, and the
    new log's verify report."""
    reason = " ".join(str(reason or "").split())
    if not reason:
        raise RestartRefused("a restart needs --reason: what broke the chain, "
                             "in words a reviewer can check")
    why = who_refuses()
    if why:
        raise RestartRefused(f"{why}; restarting the audit chain is a "
                             "person's act, run from their own terminal")
    path = Path(log_path or _al._default_log_path())
    from .audit_ownership import refusal_note
    if note := refusal_note(path):
        raise RestartRefused(note)
    if _al._audit_key() is None:
        # Unsigned, a restart record is one any process of the account can
        # write: edit the log, restart, delete the closed log, and the new
        # chain verifies intact. The signature is what makes it a record.
        raise RestartRefused("the account key is not available here (the "
                             "trust store is refused or unreadable), so the "
                             "restart record could not be signed; fix the "
                             "trust store first (`delfin-agent doctor`)")
    cont = Path(continues).expanduser() if continues else None
    if cont is not None:
        if os.path.realpath(cont) == os.path.realpath(path):
            raise RestartRefused("--continues names the active log itself")
        try:
            _al._private_size(cont)
        except OSError as exc:
            raise RestartRefused(f"--continues {cont}: {exc}") from None
    from .state_paths import ensure_dir
    ensure_dir(path.parent)
    now = _al._now()
    with _al._LOG_LOCK, _al._chain_lock(path):
        records, active_rep = _al._scan(path)
        exists = os.path.lexists(path)
        stale_head = _al._read_head(path)
        if active_rep["ok"] and not force:
            raise RestartRefused(
                f"{path} is intact ({active_rep['records']} records): nothing "
                "to restart. --force restarts it anyway, with the reason "
                "recorded")
        evidence = _evidence(records, exists, stale_head)
        target = _closed_name(path, now)
        closed, link = [], None
        if exists:
            kept = _keep_anchor(path, target)
            os.rename(path, target)
            if os.path.lexists(_al.head_path(path)):
                os.rename(_al.head_path(path), _al.head_path(target))
            entry = _describe(target, active_rep, "active", moved_from=str(path),
                              anchor_kept=kept)
            closed.append(entry)
            link = entry["last"]
        elif stale_head is not None:
            os.rename(_al.head_path(path), _al.head_path(target))
        if cont is not None:
            restored = bool(evidence) and not os.path.lexists(_al.head_path(cont))
            if restored:
                _al._write_head(cont, str(evidence["last"]), int(evidence["size"]))
            # The log is gone, so the store's anchor for this path still
            # describes the log moved away: keep it, signed, under its name.
            anchored = (not exists and _al._read_anchor(cont) == (None, "")
                        and _keep_anchor(path, cont))
            entry = _describe(cont, _al.verify(cont), "continues",
                              head_restored=restored, anchor_kept=anchored)
            if evidence and entry["size"] is not None:
                entry["cut_bytes"] = max(0, int(evidence["size"]) - entry["size"])
                entry["ends_where_head_said"] = entry["last"] == evidence["last"]
            closed.append(entry)
            link = link or entry["last"]
        rec = {"ts": _al._iso(now), "tool": KIND, "decision": "restart",
               "reason": reason[:500], "force": bool(force),
               "by": {"user": _user(), "uid": os.getuid(), "pid": os.getpid()},
               "closed": closed, "evidence": evidence}
        line, written, _size = _al._append_locked(path, rec, link)
    _after(path, line, written)
    return {"path": str(path), "record": written, "closed": closed,
            "report": _al.verify(path)}


def _user() -> str:
    try:
        return getpass.getuser()
    except Exception:  # best-effort: the uid beside it still names the account
        return ""


def _after(path: Path, line: str, rec: dict) -> None:
    """The security event, and the administrator's copy. Never raises."""
    try:
        from . import security_events
        security_events.record(KIND, "audit", restart_note(1, rec)[:300],
                               blocked=False)
    except Exception:  # best-effort: the restart record in the log is the durable account
        pass
    try:
        from .managed_policy import append_audit_line
        append_audit_line(line + "\n")
    except Exception:  # best-effort: as audit_log.append, which names a failed destination
        pass


def restart_note(line: int, rec: dict) -> str:
    """The verify note for a restart record: who, why, what it closed."""
    by = rec.get("by") if isinstance(rec.get("by"), dict) else {}
    parts = []
    for c in rec.get("closed") or []:
        if not isinstance(c, dict):
            continue
        state = "intact" if c.get("ok") else (
            f"NOT intact, {c.get('problem_count', 0)} problem(s): "
            + ", ".join(sorted({str(p.get('kind')) for p in c.get('problems')
                                or [] if isinstance(p, dict)})))
        cut = f", {c['cut_bytes']} bytes cut" if c.get("cut_bytes") else ""
        parts.append(f"{os.path.basename(str(c.get('path')))} ({state}{cut})")
    return (f"line {line}: audit chain restarted by {by.get('user') or '?'} "
            f"at {rec.get('ts', '?')}: {rec.get('reason', '')}; closes "
            + ("; ".join(parts) or "no log") + " -- the closed logs keep "
            "their own verdicts")


def add_arguments(p) -> None:
    """The options of ``audit restart`` (registered in ``cli.build_parser``)."""
    p.add_argument("--reason", default="",
                   help="Why the chain broke (required; recorded)")
    p.add_argument("--continues", default="",
                   help="The log moved or cut by hand that the new chain "
                        "continues (its verdict is recorded)")
    p.add_argument("--force", action="store_true",
                   help="Restart an intact log too")
    p.add_argument("--yes", action="store_true",
                   help="Do not ask at the terminal")
    p.set_defaults(func=cmd_restart)


def cmd_restart(args) -> int:
    """0 restarted, 1 refused or not confirmed, 2 without --reason."""
    reason = str(getattr(args, "reason", "") or "").strip()
    continues = str(getattr(args, "continues", "") or "") or None
    force = bool(getattr(args, "force", False))
    if not reason:
        print("REFUSED: a restart needs --reason \"...\": what broke the chain",
              file=sys.stderr)
        return 2
    why = who_refuses()
    if why:
        print(f"REFUSED: {why}; restarting the audit chain is a person's act",
              file=sys.stderr)
        return 1
    if not getattr(args, "yes", False):
        if not sys.stdin.isatty():
            print("REFUSED: no terminal to confirm at; run it in a terminal, "
                  "or pass --yes yourself", file=sys.stderr)
            return 1
        reports = [_al.verify()] + ([_al.verify(Path(continues).expanduser())]
                                    if continues else [])
        print(_al.format_verify(reports))
        print("The active log is moved aside (nothing is deleted) and a new "
              f"chain starts with a signed record of: {reason}")
        try:
            answer = input("Type 'restart' to go ahead: ")
        except (EOFError, KeyboardInterrupt):
            answer = ""
        if answer.strip() != "restart":
            print("Nothing was changed.")
            return 1
    try:
        result = restart(reason, continues=continues, force=force)
    except (RestartRefused, OSError) as exc:
        print(f"REFUSED: {exc}", file=sys.stderr)
        return 1
    for c in result["closed"]:
        print(f"closed: {c['path']} ({'intact' if c['ok'] else 'NOT intact'}"
              f", {c['problem_count']} problem(s))")
    print(_al.format_verify([result["report"]]))
    return 0 if result["report"].get("ok") else 1

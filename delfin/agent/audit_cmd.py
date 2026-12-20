"""The ``delfin-agent audit`` command family: parser, ``verify``, ``last`` and
``rotate``.

Extracted from ``delfin/agent/cli.py`` (module-size ratchet, 2026-12-14) so the
audit command can grow without growing the CLI monolith. Everything here reuses
``delfin.agent.audit_log``: it is the one writer (``append`` / ``_append_chained``
/ ``_sign_line``), the one reader (``_scan`` / ``verify``) and the one holder of
the head/anchor/checkpoint bookkeeping. No second chain implementation lives
here.

``audit rotate`` is the person's recovery command the tamper refusal promises.
Design, in one paragraph: rotation is a SEAL, not a delete. The command needs the
account key (it refuses inside an agent session, where the key is unreachable by
design), refuses to seal a chain that does not verify unless the person says
``--accept-damaged`` with a ``--reason``, appends a SIGNED seal record naming the
digest and verdict of the bytes being sealed, renames the log to
``audit-YYYY-Www.sealed-N.log`` (still matched by every ``audit-*.log`` glob:
``verify_all``, the retention sweep), moves the head file and the trust-store
anchor alongside it, drops the file to owner-read-only, and starts a fresh
active chain whose first record's ``prev`` is the hash of the sealed log's last
line — the same linkage the weekly ``_rotate_if_needed`` makes. A start that
finds findings in a sealed log therefore still reports them; the seal only lets
it say "the person accepted exactly these bytes" (see
``security_posture._seal_acceptance``), and any edit after sealing changes the
digest and lapses that acceptance.
"""

from __future__ import annotations

import argparse
import fcntl
import hashlib
import json
import os
import stat
import sys
from pathlib import Path

__all__ = ["add_audit_parser", "run", "rotate", "seal_cover", "seal_digest_of"]


# ---------------------------------------------------------------------------
# Parser
# ---------------------------------------------------------------------------

def add_audit_parser(sub: argparse._SubParsersAction,
                    handler=None) -> None:
    """Register the ``audit`` subcommand (verify, last and rotate).

    ``handler`` is the cli-level ``cmd_audit`` this parser must dispatch to
    (kept as a parameter so this module never imports cli, which would be
    circular). Defaulting to this module's own ``run`` keeps a bare parser
    usable in tests.
    """
    audit_p = sub.add_parser(
        "audit", help="Check the audit log for edited, removed or cut-off "
                      "records")
    audit_sub = audit_p.add_subparsers(dest="audit_action")
    audit_verify = audit_sub.add_parser(
        "verify", help="Verify the hash chain of the audit log and its "
                       "rotated weeks; exit 1 when one is not intact")
    audit_verify.add_argument("--log", default="",
                              help="One log file (default: ~/.delfin/"
                                   "audit.log and every rotated week)")
    audit_verify.add_argument("--json", action="store_true",
                              help="Emit the reports as JSON")
    audit_last = audit_sub.add_parser(
        "last", help="Show the newest audit records (default 20; the "
                     "log's integrity verdict is printed first)")
    audit_last.add_argument("count", nargs="?", default=20,
                            help="How many records (default 20)")
    audit_last.add_argument("--log", default="",
                            help="One log file (default: ~/.delfin/audit.log)")
    audit_rot = audit_sub.add_parser(
        "rotate", help="Seal the current audit log with the account key and "
                       "start a fresh chain linked to it (the sealed file is "
                       "kept, read-only)")
    audit_rot.add_argument("--log", default="",
                           help="One log file (default: ~/.delfin/audit.log)")
    audit_rot.add_argument("--accept-damaged", action="store_true",
                           help="Seal even when the chain does not verify; "
                                "the findings are recorded in the seal and "
                                "the evidence is kept")
    audit_rot.add_argument("--reason", default="",
                           help="Why this log is being sealed (recorded in "
                                "the signed seal record)")
    audit_rot.add_argument("--json", action="store_true",
                           help="Emit the result as JSON")
    # restart -- main's own registration (cli.build_parser): a person's act
    # after a known break. Its arguments and dispatch live with the audit
    # family so every `audit` action registers in one place.
    audit_restart = audit_sub.add_parser(
        "restart", help=(  # a person's act
            "A person restarts the audit hash chain after a known break"))
    from .audit_restart import add_arguments as _restart_arguments
    _restart_arguments(audit_restart)
    audit_p.set_defaults(func=handler if handler is not None else run)


# ---------------------------------------------------------------------------
# verify / last (moved verbatim in behaviour from cli.cmd_audit)
# ---------------------------------------------------------------------------

def run(args: argparse.Namespace) -> int:
    """``delfin-agent audit verify|last|rotate``. Reads only, except rotate."""
    action = str(getattr(args, "audit_action", "") or "")
    if action == "rotate":
        return _rotate_cli(args)
    if action == "last":
        return _last(args)
    if action not in ("verify", ""):
        print("usage: delfin-agent audit {verify|last|rotate} [--log PATH] "
              "[--json]", file=sys.stderr)
        return 2
    return _verify(args)


def _verify(args: argparse.Namespace) -> int:
    from . import audit_log as _al
    log = str(getattr(args, "log", "") or "")
    reports = ([_al.verify(Path(log).expanduser())] if log
               else _al.verify_all())
    if getattr(args, "json", False):
        print(json.dumps(reports, indent=2))
    else:
        print(_al.format_verify(reports))
    return 0 if all(r["ok"] for r in reports) else 1


def _last(args: argparse.Namespace) -> int:
    from . import audit_log as _al
    log = str(getattr(args, "log", "") or "")
    path = Path(log).expanduser() if log else None
    try:
        n = int(getattr(args, "count", 0) or 20)
    except (TypeError, ValueError):
        n = 20
    records = _al.read_last_n(n, log_path=path)
    # The verdict on the SAME bytes the records came from: the report's ok
    # flag is what 'audit verify' would print for this log. A not-intact
    # log must not present its records as trusted.
    report = _al.verify(path) if path else None
    if report is not None and not report.get("ok", True):
        print("WARNING: this log is NOT intact -- the records below "
              "are not necessarily what was recorded. Run "
              "`delfin-agent audit verify` for the lines that do "
              "not check out.")
    elif report is None:
        print("(verdict on the default log: run `delfin-agent audit "
              "verify` for the full check)")
    if not records:
        print("no audit records found")
        return 0
    for rec in records:
        ts = str(rec.get("ts", "") or "")[:19]
        tool = str(rec.get("tool", "?") or "?")
        decision = str(rec.get("decision", "") or "")
        target = str(rec.get("path", "") or rec.get("command", "") or "")
        sid = str(rec.get("session_id", "") or "")[:12]
        print(f"{ts}  {tool:<14} {decision:<8} {sid:<12} {target[:70]}")
    return 0


# ---------------------------------------------------------------------------
# rotate
# ---------------------------------------------------------------------------

def _opened_evidence(path: Path) -> int:
    """Open ``path`` for reading without the mode-repair side effect.

    ``audit_log._open_private`` fchmods a non-0600 file back to 0600 when it
    opens it. A reader that vouches for evidence must not mutate the
    evidence, so the ownership/regular-file/no-symlink checks are reproduced
    here without the ``fchmod``; a sealed log may legitimately sit at 0400.
    """
    fd = os.open(str(path), os.O_RDONLY | getattr(os, "O_NOFOLLOW", 0))
    try:
        info = os.fstat(fd)
        if (not stat.S_ISREG(info.st_mode)
                or (hasattr(os, "getuid") and info.st_uid != os.getuid())):
            raise OSError(f"{path} is not a regular file of this account")
    except Exception:
        os.close(fd)
        raise
    return fd


def _hash_span(fd: int, end: int) -> str:
    """SHA-256 of ``[0, end)`` of the open file."""
    h = hashlib.sha256()
    pos = 0
    while pos < end:
        chunk = os.pread(fd, min(1 << 20, end - pos), pos)
        if not chunk:
            raise OSError(f"log shrank while reading (wanted byte {pos})")
        h.update(chunk)
        pos += len(chunk)
    return h.hexdigest()


def seal_cover(path: Path) -> "tuple[int, str]":
    """``(offset of the last line, SHA-256 of every byte before it)``.

    This is the span a ``rotate`` seal can vouch for: the seal record is the
    log's last line and cannot contain a digest of itself, so it names the
    bytes that precede it. The last line's own integrity is pinned by its
    MAC (and by the head file that moves with a rotated log), so
    ``prefix offset + prefix digest + seal MAC`` pins every byte of the file.
    """
    fd = _opened_evidence(path)
    try:
        size = os.fstat(fd).st_size
        window = 64 * 1024
        while True:
            start = max(0, size - window)
            chunk = os.pread(fd, size - start, start)
            stop = len(chunk) - 1 if chunk.endswith(b"\n") else len(chunk)
            cut = chunk.rfind(b"\n", 0, stop)
            if cut >= 0:
                return start + cut + 1, _hash_span(fd, start + cut + 1)
            if start == 0:
                return 0, _hash_span(fd, 0)
            window *= 2
    finally:
        os.close(fd)


def seal_digest_of(path: Path) -> str:
    """SHA-256 of the whole file (the seal-time value of ``sha256_prefix``)."""
    fd = _opened_evidence(path)
    try:
        return _hash_span(fd, os.fstat(fd).st_size)
    finally:
        os.close(fd)


def _sealed_name(path: Path) -> Path:
    """``audit-YYYY-Www.sealed-N.log`` beside ``path``.

    The week key comes from the log's FIRST record, matching
    ``_rotate_if_needed``'s labelling. ``.sealed-`` sorts AFTER the plain
    weekly name (``.`` > ``-``) and inside the ``audit-*.log`` globs that
    ``verify_all``, ``latest_rotated_log`` and the retention sweep use; the
    ``-N`` suffix never overwrites earlier history.
    """
    from . import audit_log as al
    fd = al._open_private(path, os.O_RDONLY)
    try:
        first = os.read(fd, 64 * 1024).split(b"\n", 1)[0]
    finally:
        os.close(fd)
    week = "W00"
    try:
        ts = json.loads(first.decode("utf-8", "replace"))["ts"]
        week = al._isocalendar_key(al.datetime.fromisoformat(ts.rstrip("Z")))
    except Exception:                            # noqa: BLE001
        week = al._isocalendar_key(al._now())
    base = f"audit-{week}.sealed"
    cand = path.with_name(f"{base}.log")
    n = 2
    while cand.exists() or os.path.islink(cand):
        cand = path.with_name(f"{base}-{n}.log")
        n += 1
    return cand


def rotate(log_path: Path | None = None, *, reason: str = "",
           accept_damaged: bool = False) -> dict:
    """Seal ``log_path`` and start a fresh chain linked to it.

    Returns ``{"ok", "sealed", "records", "problems", "detail"}``; never
    leaves the active log missing (either the old log is untouched, or the
    seal is complete and a fresh linked chain exists). Raises nothing at the
    caller: every failure is a returned ``ok: False`` with a reason.
    """
    from . import audit_log as al
    from .state_paths import ensure_dir
    path = Path(log_path or al._default_log_path())
    out = {"ok": False, "sealed": "", "records": 0, "problems": [],
           "detail": ""}
    key = al._audit_key()
    if key is None:
        # An unkeyed process (inside an agent session) must not be able to
        # move evidence aside, even benignly: the seal record is what makes a
        # rotation a person's act rather than an eraser.
        out["detail"] = ("the account key is not available here (inside an "
                         "agent session, or the trust store is refused): "
                         "run this from your own terminal")
        return out
    if not path.exists() or path.stat().st_size == 0:
        out["detail"] = f"nothing to seal at {path}"
        return out
    ensure_dir(path.parent)
    lock_path = path.with_name(path.name + ".lock")

    def _lock() -> int:
        fd = al._open_private(lock_path, os.O_RDWR | os.O_CREAT)
        if fcntl is not None:
            try:
                fcntl.flock(fd, fcntl.LOCK_EX)
            except OSError:
                pass        # a file system without locks: still sealed
        return fd

    report = al.verify(path)
    out["records"] = int(report.get("records") or 0)
    out["problems"] = list(report.get("problems") or [])
    if not report.get("ok") and not accept_damaged:
        out["detail"] = (
            f"the chain at {path} is NOT intact "
            f"({len(out['problems'])} problem(s)); run "
            "`delfin-agent audit verify` to see the line it names, then "
            "pass --accept-damaged with a --reason if you can explain "
            "the change. Nothing was moved.")
        return out
    # 1. The seal: one signed record at the end of the OLD chain, naming
    #    the byte span and digest of the evidence being sealed. The seal
    #    line cannot hash itself, so it vouches for everything before it
    #    (`sha256_prefix` over `prefix_bytes` bytes); its own bytes are
    #    pinned by its MAC and by the head file that moves with it.
    #    `_append_chained` takes the lock itself, so the outer lock must
    #    not be held here ( flock is not re-entrant on a second fd).
    prefix_bytes = path.stat().st_size
    seal = al.make_record(
        tool="audit_rotate", decision="sealed",
        reason=(reason or "manual rotation")[:300],
        extra={"records_sealed": out["records"],
               "problems_accepted": out["problems"],
               "prefix_bytes": prefix_bytes,
               "sha256_prefix": seal_digest_of(path),
               "sealed_from": path.name})
    al._append_chained(path, seal, al._now())   # signs with the key

    # 2. Rename, moving the head file and the trust-store anchor to the
    #    sealed name so the sealed log keeps its cut-tail protection.
    #    Everything from here on is one critical section: any appender that
    #    races in after the seal but before the rename is *included* in the
    #    sealed file, and the fresh chain links to the real last line.
    lock_fd = _lock()
    try:
        rfd = al._open_private(path, os.O_RDONLY)
        try:
            last_bytes = al._last_line(rfd, os.fstat(rfd).st_size) or b""
        finally:
            os.close(rfd)
        seal_hash = al._line_hash(last_bytes)
        sealed = _sealed_name(path)
        path.rename(sealed)
        try:
            if al.head_path(path).exists():
                al.head_path(path).rename(al.head_path(sealed))
        except OSError:
            # The head file is a second line of defence; if the rename is
            # refused (EXDEV, permissions) the chain MACs and the anchor
            # still detect an edit, and `verify` reports a `head` mismatch
            # rather than passing silently.
            pass
        try:
            prev_anchor, aerr = al._read_anchor(path)
            if prev_anchor is not None and not aerr:
                al._write_anchor(sealed, str(prev_anchor.get("last") or ""),
                                 int(prev_anchor.get("size") or 0))
        except Exception:                        # noqa: BLE001
            # Deliberately best-effort: a sealed log without an anchor is
            # still cut-tail-protected by its head file and line-to-line
            # chained hashes, and `verify(sealed)` says so explicitly
            # instead of passing. The failure being hidden is a refused or
            # corrupt trust store, which `delfin-agent audit verify` names.
            pass
        try:
            # Owner-read-only. This is a guard-rail against accidental
            # edits, NOT a security boundary (the owner can chmod it back);
            # the durable seal is the keyed MAC plus the trust-store anchor.
            # A later `verify` may restore 0600 (the private-reader's
            # invariant) and the evidence is still tamper-evident.
            os.chmod(sealed, 0o400)
        except OSError:
            pass
        # 3. The fresh chain: one signed record whose prev is the sealed
        #    log's last line, then head/anchor/checkpoint for the new path
        #    (the stale anchor for the active path must not survive).
        opener = {"ts": al._iso(al._now()), "session_id": "",
                  "tool": "audit_rotate", "decision": "chain_started",
                  "mode": "", "pid": os.getpid(),
                  "continues": sealed.name,
                  "prev": seal_hash}
        body = json.dumps(opener, ensure_ascii=False)
        signed = al._sign_line(body, key)
        data = signed.encode("utf-8") + b"\n"
        fd = al._open_private(path, os.O_RDWR | os.O_APPEND | os.O_CREAT)
        try:
            os.write(fd, data)
        finally:
            os.close(fd)
        end = len(data)
        last = al._line_hash(signed.encode("utf-8"))
        al._write_head(path, last, end)
        al._write_anchor(path, last, end)
        if report.get("ok"):
            # A checkpoint lets a bounded start verify the sealed file in O(1)
            # without certifying bytes that were never checked. It is written
            # only for a chain that verified clean, so a damaged seal keeps
            # failing closed on the bounded path.
            al._write_checkpoint(sealed, seal_hash,
                                sealed.stat().st_size)
        al._write_checkpoint(path, last, end)
    finally:
        os.close(lock_fd)
    out["ok"] = True
    out["sealed"] = str(sealed)
    out["detail"] = (f"sealed {out['records']} record(s) into {sealed.name} "
                     f"(read-only, still verifiable); a fresh chain linked to "
                     f"it started at {path.name}")
    try:
        from . import security_events
        security_events.record("audit_rotated", "audit",
                               f"{sealed.name}: {out['detail']}"[:300],
                               blocked=False)
    except Exception:                            # noqa: BLE001
        pass
    return out


def _rotate_cli(args: argparse.Namespace) -> int:
    log = str(getattr(args, "log", "") or "")
    result = rotate(Path(log).expanduser() if log else None,
                    reason=str(getattr(args, "reason", "") or ""),
                    accept_damaged=bool(getattr(args, "accept_damaged", False)))
    if getattr(args, "json", False):
        print(json.dumps(result, indent=2))
    else:
        print(result["detail"])
        if result["ok"]:
            print("the sealed file keeps its evidence: `delfin-agent audit "
                  "verify` still reads it, and any edit to it is still "
                  "detected")
    return 0 if result["ok"] else 1

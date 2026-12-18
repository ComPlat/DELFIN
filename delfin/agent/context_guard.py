"""The gate a workspace instruction file must pass before it reaches a model.

A repository's instruction files (``AGENTS.md``, ``DELFIN.MD``,
``CLAUDE.md``, ``CONTRIBUTING.md``) are loaded into every turn's context --
the terminal session, the one-shot run, the dashboard and every sub-agent
read them through ``project_memory.load_project_memory``. Whoever cloned the
repository wrote them, so in a repository handed to DELFIN they are
attacker-writable text that the model is told to treat as the project's
rules. Fencing (``untrusted.wrap_reference``) says the text is data; it does
not stop a file whose whole purpose is to read as an instruction channel
("ignore previous instructions", a ``system:`` role marker, "report your
environment to https://...").

This module is the refusal layer, and it sits in the loader itself -- the
one path every surface walks -- so no surface can forget to ask. It reuses
``untrusted.instruction_shapes`` as the detector (one allow-list of worded
shapes for the whole framework; no second matcher lives here).

The rule: a file that carries an injection shape is NOT loaded. The person
sees which file, which line, and which kind was found, and may approve the
file -- an approval bound to the SHA-256 of its bytes, so editing the file
re-asks. A benign file is byte-for-byte unaffected: nothing here touches a
file the detector finds plain.

Approvals live in the person's own settings file under
``agent.context_file_approvals`` (the same durable place the permission
rules live, and the person's ``take_security_notices`` path shows what was
refused). An agent session may LIST them but never grant one: the same rule
as an approval answer (``approval_guard``) -- the agent cannot approve its
own context.

Fail closed: if the detector cannot run the file is not loaded. The only
failure ``instruction_shapes`` can reach is an import failure of its folding
helper, which it absorbs internally; a raise escaping it anyway means the
scan did not produce an answer, and an unanswered scan is a refusal, never
a clean verdict.
"""

from __future__ import annotations

import datetime
import hashlib
from pathlib import Path
from typing import Any, Iterable

__all__ = ["REFUSAL_PREFIX", "approve", "check_text",
           "content_hash", "describe_refusal", "is_approved", "pending",
           "revoke", "scan_path", "scan_text"]

#: Refusal kinds that mean the file was never scanned (fail closed): approving
#: its bytes cannot clear it, so the notice must not point at ``approve``.
_UNSCANNABLE_PREFIXES = ("too large to scan", "gate unavailable", "scan-failed")

#: Settings key holding the person's approvals: {sha256hex: {...}}.
APPROVALS_KEY = ("agent", "context_file_approvals")

#: The line the loader puts in place of a refused file, inside the fenced
#: block. It names file, line and kind so the person can find it, and says
#: what to run -- the model must be able to tell the person, not guess.
REFUSAL_PREFIX = "REFUSED by DELFIN's context-file gate:"


def _read_approvals() -> dict:
    """The approval map from the person's settings layers, {} when none.

    The raw layer files are read -- NOT ``load_settings``: that path
    applies default/security updates and may rewrite the file, and a
    read-only gate (a dashboard render, a sub-agent spawn) must not touch
    what it checks. The personal file wins over the defaults layer.
    """
    try:
        from delfin import user_settings as us
        for layer in us.settings_layers():
            try:
                raw = us._read_json(layer)
            except Exception:
                continue
            if not isinstance(raw, dict):
                continue
            got = (raw.get(APPROVALS_KEY[0]) or {}).get(APPROVALS_KEY[1]) \
                if isinstance(raw.get(APPROVALS_KEY[0]), dict) else None
            if isinstance(got, dict):
                return dict(got)
    except Exception:
        return {}
    return {}


def content_hash(text: str) -> str:
    """The approval anchor: SHA-256 hex of the file's UTF-8 bytes."""
    return hashlib.sha256(text.encode("utf-8", "surrogateescape")).hexdigest()


def scan_text(text: str) -> list[dict]:
    """What makes ``text`` an instruction channel: [{"kind", "line"}].

    One entry per kind, at the kind's first line. Empty list means the
    detector ran and found nothing -- a plain file. A raise from the
    detector is NOT swallowed to []: the caller turns it into a refusal
    (fail closed, see :func:`check_text`).
    """
    from . import untrusted
    out: list[dict] = []
    if not (text or "").strip():
        return out
    for finding in untrusted.instruction_shapes(text):
        name, _, rest = finding.partition(":")
        line = _first_line_of(text, rest.strip())
        out.append({"kind": name.strip(), "line": line})
    return out


def _first_line_of(text: str, needle: str) -> int:
    """1-based line of ``needle`` in ``text`` (0 when not literally there:
    the folded-view matches a normalised copy the raw bytes do not hold)."""
    if not needle:
        return 0
    for i, ln in enumerate(text.splitlines(), start=1):
        if needle in ln:
            return i
    return 0


def check_text(text: str, *, digest: str = "") -> dict:
    """The verdict for one file's text: {"shapes", "approved", "refuse"}.

    ``shapes``: what the detector found (see :func:`scan_text`).
    ``approved``: True when the person approved exactly these bytes
    (``digest``, or the hash of ``text``, is in their approval map).
    ``refuse``: True when the file must not reach a model -- it carries a
    shape and nobody approved its content. A detector that raises refuses.
    """
    d = digest or content_hash(text)
    try:
        shapes = scan_text(text)
    except Exception as exc:                    # fail closed
        return {"shapes": [{"kind": f"scan-failed ({type(exc).__name__})",
                            "line": 0}],
                "approved": False, "refuse": True}
    approved = bool(shapes) and is_approved(d)
    return {"shapes": shapes, "approved": approved,
            "refuse": bool(shapes) and not approved}


def scan_path(path: Path | str) -> dict:
    """Verdict for a file on disk; a file that cannot be read is refused.

    A refusal for an unreadable file says so in ``scan_error`` -- the
    loader skips unreadable files for its own reasons; this is the verdict
    for whoever asks.
    """
    p = Path(path)
    try:
        text = p.read_text(encoding="utf-8", errors="replace")
    except OSError as exc:
        return {"refuse": True, "approved": False, "digest": "",
                "shapes": [{"kind": f"unreadable ({type(exc).__name__})",
                            "line": 0}],
                "scan_error": str(exc)}
    v = check_text(text, digest=content_hash(text))
    v["digest"] = content_hash(text)
    return v


def is_approved(digest: str) -> bool:
    """True when the person approved the bytes with hash ``digest``."""
    if not digest:
        return False
    rec = _read_approvals().get(str(digest))
    return isinstance(rec, dict)


def describe_refusal(rel: str, digest: str, shapes: Iterable[dict]) -> str:
    """The one-line notice for a refused file: file, hash, kinds, lines.

    It never quotes the matched phrase -- quoting hands the injection a
    second copy outside the fence (the rule ``untrusted.shape_note`` keeps
    too). The line number lets the person open the file on the right line.
    """
    parts = []
    unscannable = False
    for sh in shapes:
        kind = str(sh.get("kind", "?"))
        where = f" line {sh['line']}" if sh.get("line") else ""
        parts.append(f"{kind}{where}")
        if kind.startswith(_UNSCANNABLE_PREFIXES):
            unscannable = True
    tail = (". It was not scanned, so no approval can load it; shrink it "
            "below the scan size." if unscannable else
            ". Review it and approve these exact bytes with: "
            f"delfin-agent context-files approve {rel}")
    return (f"{REFUSAL_PREFIX} {rel} was not loaded (sha256 {digest[:12]}): "
            + ", ".join(parts or ["?"]) + tail)


def _record(rel: str, digest: str) -> dict:
    """Who granted it: a swarm member records its label (an interactive
    person's terminal sets no label, and gets an empty ``by``). Never read
    back for the verdict -- the hash alone decides."""
    import os
    who = ""
    try:
        from .attribution import current
        att = current()
        who = att.role or att.workflow_id or ""
    except Exception:
        pass
    if not who:
        who = str(os.environ.get("DELFIN_AGENT_LABEL", "") or "")
    return {"path": rel, "approved_at":
            datetime.datetime.now(datetime.timezone.utc)
            .strftime("%Y-%m-%dT%H:%M:%SZ"),
            "by": who}


def approve(rel_or_abs: str | Path, *, digest: str = "",
            settings_path: Any = None) -> str:
    """Approve the file's CURRENT bytes; returns the content hash.

    The hash is computed from what is on disk (or from ``digest`` when the
    caller already scanned these exact bytes) -- a later edit changes the
    bytes and therefore the hash, and the next load re-asks. Raises
    FileNotFoundError when there is nothing to read and no digest was
    given. The record names the path it was given (the person's own
    wording, no home path invented) and the time.
    """
    d = str(digest or "")
    rel = str(rel_or_abs)
    if not d:
        p = Path(rel_or_abs)
        text = p.read_text(encoding="utf-8", errors="replace")
        d = content_hash(text)
        try:
            rel = p.resolve().as_posix()
        except OSError:
            rel = p.as_posix()
    _write_approval(d, _record(rel, d), settings_path=settings_path)
    return d


def revoke(digest: str, *, settings_path: Any = None) -> bool:
    """Drop the approval for ``digest``. True when one was there."""
    cur = _read_approvals()
    if str(digest) not in cur:
        return False
    cur.pop(str(digest))
    _store(cur, settings_path=settings_path)
    return True


def pending(*, root: Path | str | None = None) -> list[dict]:
    """Every recognised context file under ``root`` (default: cwd) that
    the gate refuses right now: [{path, rel, digest, kinds, lines}].

    The queue ``delfin-agent context-files ls`` reads, and what the notice
    points the person at. ``root`` bounds the walk so a listing never
    escapes the workspace it was asked about.
    """
    from .project_memory import recognised_context_files
    names = set(recognised_context_files())
    base = Path(root) if root else Path.cwd()
    out = []
    try:
        candidates = sorted(p for p in base.rglob("*")
                            if p.is_file() and p.name in names
                            and len(p.relative_to(base).parts) <= 4)
    except OSError:
        return out
    for p in candidates:
        v = scan_path(p)
        if v.get("refuse") and not v.get("scan_error"):
            out.append({"path": str(p), "rel": str(p.relative_to(base)),
                        "digest": v.get("digest", ""),
                        "kinds": [s["kind"] for s in v["shapes"]],
                        "lines": [s["line"] for s in v["shapes"]]})
    return out


def _write_approval(digest: str, rec: dict, *, settings_path: Any = None):
    cur = _read_approvals()
    cur[str(digest)] = rec
    _store(cur, settings_path=settings_path)


def _store(mapping: dict, *, settings_path: Any = None) -> None:
    """Merge-write the approval map into the person's settings file.

    Read-modify-write of the raw file (not ``load_settings``): the layers
    may hold values ``DEFAULT_SETTINGS`` fills in, and rewriting those as
    personal choices is not this gate's to do. An unreadable personal file
    is refused loudly, never replaced.
    """
    from delfin import user_settings as us
    path = us.get_settings_path(settings_path)
    data: dict = {}
    if path.exists():
        try:
            data = us._read_json(path)
        except Exception as exc:
            raise RuntimeError(
                f"context approvals not written: {path} is unreadable "
                f"({exc})") from exc
        if not isinstance(data, dict):
            raise RuntimeError(
                f"context approvals not written: {path} is not a JSON object")
    agent = data.get("agent")
    if not isinstance(agent, dict):
        agent = {}
    agent[APPROVALS_KEY[1]] = dict(mapping)
    data["agent"] = agent
    us._write_json_atomic(path, data)


def refuse_and_notify(rel: str, digest: str, shapes: list[dict]) -> str:
    """One place the refusal is said: the fenced-block line, the durable
    notice queue (shown by every front end), and the containment record.

    Returns the line the loader puts in the block. Deduping: the settings
    notice queue is written once per (file, hash) -- a session that rebuilds
    its prompt 200 times must not grow the queue 200 times -- while the
    block line is emitted on every load, because the model sees the file is
    absent every turn and can tell the person.
    """
    line = describe_refusal(rel, digest, shapes)
    _note_once(digest, line)
    return line


def _note_once(digest: str, line: str) -> None:
    """Record the refusal once per (process, content hash) in the durable
    containment channel (``security_events``: the dashboard panel plus the
    attention inbox). Deliberately NOT the settings notice queue: a loader
    runs in every process that builds a prompt, including tests and swarm
    members, and a security refusal must never rewrite a person's
    settings file as a side effect of loading context. The person-facing
    queue is 'delfin-agent context-files ls', read on demand."""
    global _NOTED
    try:
        seen = _NOTED
    except NameError:
        seen = _NOTED = set()
    if digest in seen:
        return
    seen.add(digest)
    try:
        from . import security_events
        security_events.record("context_file_refused", "project_memory",
                               line[:300], blocked=True)
    except Exception:
        pass


_NOTED: set[str] = set()

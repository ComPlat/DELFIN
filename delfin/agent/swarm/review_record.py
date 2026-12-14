"""Durable recording of independent-review verdicts, with one cause vocabulary.

Audit 13 (2026-12-14): ``land.py`` appended the review record to
``review_log.jsonl`` inside ``except Exception: pass``. A verdict that could
not be recorded simply did not exist: the row a person reads to ask "what did
the review of this branch say?" (``swarm.inspect._verdict``) was silently
absent while the landing proceeded as if the review had been held. This module
is the writer that replaces that block. It lives outside the protected module
and is wired in by the patch in ``tests/fixtures/land_review_record.patch``
(copied into ``scratch/PR.md``).

Two properties, both testable:

* **Record or refuse.** :func:`record_review_verdict` never raises and never
  swallows. It returns a :class:`Recorded` carrying ``ok`` and, when ``ok`` is
  false, a ``cause`` from the closed vocabulary and a redacted ``detail``. The
  caller refuses the landing when ``ok`` is false (fail closed), which turns
  "100 % of ``review_gate`` calls leave one parseable line" from a hope into
  an invariant enforced at the layer that runs.
* **One cause vocabulary.** A cause is a ``kind:code`` string -- the grammar
  :mod:`delfin.agent.swarm.friction` already uses for denials
  (``f"{tool}:{reason_code}"``). There is exactly one list,
  :data:`CAUSES`; the write-error and place classifiers reuse friction's
  ``_classify`` table walker and ``_redact`` rather than a second mechanism.
  Anything the code cannot classify maps to a member that says so
  (``write:unknown``, ``place:unconfirmed``, ``verdict:unknown``) -- a new
  word can never reach the log.

The record's shape is unchanged except for the added ``cause`` fields, so
existing readers (``swarm.inspect``) keep working.
"""
from __future__ import annotations

import errno
import json
import os
import re
import stat
from dataclasses import dataclass
from pathlib import Path
from typing import Any, Mapping

from .friction import _classify, _redact

#: The grammar every cause obeys -- friction's ``tool:reason_code`` shape.
CAUSE_RE = re.compile(r"^[a-z][a-z0-9_]*:[a-z][a-z0-9_]*$")

#: THE closed vocabulary. Every ``cause`` this module can emit is a member;
#: nothing else is ever written to the log.
CAUSES: tuple[str, ...] = (
    # -- why the verdict is what it is (record level) ------------------------
    "verdict:pass", "verdict:refuse", "verdict:split", "verdict:no_answer",
    "verdict:unverified", "verdict:unusable", "verdict:no_diff",
    "verdict:diff_too_large", "verdict:no_brief", "verdict:no_reviewer",
    "verdict:not_calibrated", "verdict:unknown",
    # -- why a finding counts (or is held apart) as a finding ----------------
    "place:confirmed", "place:outside_hunk", "place:file_not_in_diff",
    "place:past_end_of_added_file", "place:unconfirmed", "place:not_checkable",
    # -- why a verdict line did not reach the log ----------------------------
    "write:recorded", "write:permission", "write:read_only", "write:full",
    "write:no_dir", "write:symlink", "write:not_regular", "write:io",
    "write:not_serializable", "write:bad_record", "write:verify_failed",
    "write:unknown",
)

CAUSE_SET = frozenset(CAUSES)

#: ``rec["verdict"]`` (land.py's own words) -> a cause. Hyphens become
#: underscores so every code satisfies :data:`CAUSE_RE` the way friction's
#: codes (``plan_mode``, ``run_budget``) do.
_VERDICT_CAUSES: dict[str, str] = {
    "pass": "verdict:pass",
    "refuse": "verdict:refuse",
    "split": "verdict:split",
    "no_answer": "verdict:no_answer",
    "unverified": "verdict:unverified",
    "unusable": "verdict:unusable",
    "no-diff": "verdict:no_diff",
    "diff-too-large": "verdict:diff_too_large",
    "no-brief": "verdict:no_brief",
    "no-reviewer": "verdict:no_reviewer",
    "not-calibrated": "verdict:not_calibrated",
}

#: The two refutations ``land.verified_findings`` writes into
#: ``why_unconfirmed`` (land.py:3164 and :3175). Matched with friction's own
#: ``_classify`` so there is one classifier, not two. The word strings are
#: load-bearing: they are the only permanent part of those messages.
_PLACE_TABLE = [
    (r"the diff touches no file named", ("place", "file_not_in_diff")),
    (r"the branch adds", ("place", "past_end_of_added_file")),
]

#: Locale-language fallback for an ``OSError`` whose ``errno`` is not in
#: :data:`_ERRNO_CAUSES`. Same codes, same walker.
_WRITE_TABLE = [
    (r"Permission denied|Operation not permitted", ("write", "permission")),
    (r"Read-only file system", ("write", "read_only")),
    (r"No space left|Quota exceeded|File too large", ("write", "full")),
    (r"No such file or directory|Not a directory", ("write", "no_dir")),
    (r"too many levels of symbolic links|Too many symbolic links",
     ("write", "symlink")),
    (r"Is a directory", ("write", "not_regular")),
]

_ERRNO_CAUSES: dict[int, str] = {
    errno.EACCES: "write:permission", errno.EPERM: "write:permission",
    errno.EROFS: "write:read_only",
    errno.ENOSPC: "write:full", errno.EDQUOT: "write:full", errno.EFBIG: "write:full",
    errno.ENOENT: "write:no_dir", errno.ENOTDIR: "write:no_dir",
    # EEXIST only reaches the classifier from ``target.parent.mkdir``:
    # ``exist_ok=True`` already swallows an existing DIRECTORY, so EEXIST here
    # means a path component exists as a non-directory.
    errno.EEXIST: "write:no_dir",
    errno.ELOOP: "write:symlink",
    errno.EISDIR: "write:not_regular",
}

#: Free-text fields that can carry an endpoint's error text or a reviewer's
#: prose. These are the only places a home path, an account name or a key
#: shape can reach the log, so they go through friction's redactor (which
#: itself uses ``bug_report.redact_for_report``).
_REDACT_KEYS = frozenset({
    "notes", "pair_why", "patch_coverage_why", "claim", "why_it_matters",
    "why_unconfirmed", "why",
})


@dataclass(frozen=True)
class Recorded:
    """What :func:`record_review_verdict` did. Never an exception.

    ``ok`` is True only when one complete, parseable line is on disk. ``cause``
    is always a member of :data:`CAUSES`. ``detail`` is redacted and safe to
    print into a landing refusal. ``line`` is the text written (empty on
    failure), for tests and for the caller that wants to echo it elsewhere.
    """

    ok: bool
    cause: str
    detail: str = ""
    line: str = ""


# --- causes -----------------------------------------------------------------


def record_cause(verdict: Any) -> str:
    """The closed-vocabulary cause for a record with this ``verdict``."""
    key = str(verdict or "").strip().lower()
    return _VERDICT_CAUSES.get(key, "verdict:unknown")


def finding_cause(finding: Any, *, held: bool = False) -> str:
    """The closed-vocabulary cause for one finding.

    ``held`` marks a finding from ``rec["unconfirmed"]`` -- a place the diff
    refutes. The distinction between the two refutations is read from the
    ``why_unconfirmed`` text that ``land.verified_findings`` wrote, using
    friction's classifier; an unrecognised message maps to
    ``place:unconfirmed`` rather than to a new word.
    """
    if not isinstance(finding, Mapping):
        return "place:not_checkable"
    if not (str(finding.get("file") or "").strip()
            and _positive_int(finding.get("line"))
            and str(finding.get("claim") or "").strip()):
        return "place:not_checkable"
    if held:
        kind, code = _classify(_PLACE_TABLE, str(finding.get("why_unconfirmed") or ""))
        return f"{kind}:{code}" if kind else "place:unconfirmed"
    return "place:confirmed" if finding.get("place_confirmed") is True \
        else "place:outside_hunk"


def _positive_int(value: Any) -> bool:
    return isinstance(value, int) and not isinstance(value, bool) and value > 0


def classify_write_error(exc: BaseException) -> str:
    """The closed-vocabulary cause for a write failure, from errno or text."""
    errno_val = getattr(exc, "errno", None)
    if isinstance(errno_val, int) and errno_val in _ERRNO_CAUSES:
        return _ERRNO_CAUSES[errno_val]
    kind, code = _classify(_WRITE_TABLE, str(exc))
    return f"{kind}:{code}" if kind else "write:io"


# --- record preparation -----------------------------------------------------


def _redact_value(key: str, value: Any) -> Any:
    if key in _REDACT_KEYS:
        if isinstance(value, str):
            return _redact(value)
        if isinstance(value, (list, tuple)):
            return [_redact_value(key, v) for v in value]
    return value


def prepare_record(record: Any) -> dict:
    """``record`` with a ``cause`` on itself and on every finding, redacted.

    A non-mapping input yields ``{}``; :func:`record_review_verdict` has already
    refused it with ``write:bad_record`` by then (a direct caller still gets a
    well-formed, cause-carrying object rather than an exception). Existing keys
    keep their order and meaning; ``cause`` fields are added, nothing is renamed
    or removed, so ``swarm.inspect`` and older logs stay readable.
    """
    rec = dict(record) if isinstance(record, Mapping) else {}
    out: dict[str, Any] = {}
    for key, value in rec.items():
        if key == "cause":
            continue  # always derived, never trusted from the caller
        out[key] = _redact_value(key, value)
    out["cause"] = record_cause(out.get("verdict"))
    for holder, held in (("findings", False), ("unconfirmed", True)):
        items = out.get(holder)
        if isinstance(items, list):
            out[holder] = [
                dict(_redact_value_holder(f), cause=finding_cause(f, held=held))
                if isinstance(f, Mapping) else f
                for f in items
            ]
    return out


def _redact_value_holder(finding: Mapping) -> dict:
    return {k: _redact_value(k, v) for k, v in finding.items()}


def encode_record(record: Any) -> str:
    """One JSON line with a trailing newline, or raise :class:`_Unserializable`.

    Serialization is done BEFORE the file is opened, so an unserializable
    record can never leave a half-written line in the log. There is no
    ``default=str`` fallback on purpose: silently stringifying a value the
    reviewer produced is the same class of quiet corruption this module
    exists to remove, so the record is refused and named instead.
    """
    try:
        return json.dumps(prepare_record(record), ensure_ascii=True) + "\n"
    except (TypeError, ValueError) as exc:
        raise _Unserializable(f"{type(exc).__name__}: {exc}") from exc


class _Unserializable(Exception):
    """Internal signal: the record cannot become JSON. Never escapes."""


# --- the write --------------------------------------------------------------


def record_review_verdict(record: Any, path: "Path | str",
                          *, fsync: bool = True, verify: bool = True) -> Recorded:
    """Append one review verdict to ``path`` as a single parseable JSON line.

    Returns :class:`Recorded`; never raises. Fails closed: any failure --
    permissions, a full disk, a missing parent, a symlink or non-regular file
    at the path, an unserializable record, a write that cannot be read back
    -- is reported as ``ok=False`` with a closed-vocabulary cause, and the
    caller refuses the landing on it.

    A previous run that crashed mid-line is repaired, not concatenated onto:
    the incomplete trailing line is closed off and the new line starts on its
    own line (reported in ``detail``), so this call always leaves one line
    that parses.
    """
    if not isinstance(record, Mapping):
        return Recorded(False, "write:bad_record",
                        _redact(f"the record is a {type(record).__name__}, "
                                "not a mapping with a verdict to record"))
    try:
        line = encode_record(record)
    except _Unserializable as exc:
        return Recorded(False, "write:not_serializable", _redact(str(exc)))

    target = Path(path)
    try:
        prefix, note = _leading_prefix(target)
    except _Refused as exc:
        return Recorded(False, exc.cause, exc.detail)
    except OSError as exc:
        return Recorded(False, classify_write_error(exc), _describe(exc))

    try:
        target.parent.mkdir(parents=True, exist_ok=True)
        flags = os.O_WRONLY | os.O_CREAT | os.O_APPEND
        if hasattr(os, "O_NOFOLLOW"):
            flags |= os.O_NOFOLLOW
        fd = os.open(target, flags, 0o600)
    except OSError as exc:
        return Recorded(False, classify_write_error(exc), _describe(exc))

    try:
        data = (prefix + line).encode("utf-8")
        view = memoryview(data)
        while view:
            written = os.write(fd, view)
            view = view[written:]
        if fsync:
            os.fsync(fd)
    except OSError as exc:
        return Recorded(False, classify_write_error(exc), _describe(exc))
    finally:
        os.close(fd)

    if verify:
        checked = _verify_last_line(target, len(data))
        if checked is not None:
            return Recorded(False, "write:verify_failed", _describe(checked))

    return Recorded(True, "write:recorded", note, line)


def probe(path: "Path | str") -> Recorded:
    """A pre-flight: could a verdict be appended to ``path`` right now?

    Unused by the shipped patch (which fails closed at the write itself), but
    available to a caller that prefers to refuse *before* paying for two
    reviewer calls.
    """
    target = Path(path)
    try:
        target.parent.mkdir(parents=True, exist_ok=True)
        flags = os.O_WRONLY | os.O_CREAT | os.O_APPEND
        if hasattr(os, "O_NOFOLLOW"):
            flags |= os.O_NOFOLLOW
        fd = os.open(target, flags, 0o600)
    except OSError as exc:
        return Recorded(False, classify_write_error(exc), _describe(exc))
    os.close(fd)
    return Recorded(True, "write:recorded")


class _Refused(Exception):
    def __init__(self, cause: str, detail: str):
        super().__init__(detail)
        self.cause = cause
        self.detail = detail


def _leading_prefix(target: Path) -> "tuple[str, str]":
    """What to write before the line: nothing, or a newline repairing a tear.

    Refuses (raises :class:`_Refused`) when the path is a symlink or not a
    regular file: the log is the harness's own state, and a link there is a
    redirect of the record, not a convenience.
    """
    try:
        link_stat = target.lstat()
    except FileNotFoundError:
        return "", ""
    if stat.S_ISLNK(link_stat.st_mode):
        raise _Refused("write:symlink",
                       "review_log.jsonl is a symbolic link; the verdict would "
                       "be written wherever it points")
    if not stat.S_ISREG(link_stat.st_mode):
        raise _Refused("write:not_regular",
                       f"review_log.jsonl is not a regular file "
                       f"(mode {stat.S_IFMT(link_stat.st_mode):o})")
    if link_stat.st_size == 0:
        return "", ""
    with target.open("rb") as fh:
        fh.seek(-1, os.SEEK_END)
        last = fh.read(1)
    if last == b"\n":
        return "", ""
    return "\n", ("closed an incomplete trailing line left by an earlier run "
                  "before writing this one")


def _verify_last_line(target: Path, nbytes: int) -> "OSError | None":
    """Read back what was just written; an ``OSError`` means it is not there."""
    try:
        with target.open("rb") as fh:
            size = fh.seek(0, os.SEEK_END)
            fh.seek(max(0, size - nbytes))
            back = fh.read(nbytes)
    except OSError as exc:
        return exc
    if not back.endswith(b"\n"):
        return OSError(errno.EIO, "the written line has no terminator")
    try:
        json.loads(back.decode("utf-8"))
    except (UnicodeDecodeError, ValueError) as exc:
        return OSError(errno.EIO, f"the written line does not re-parse: {exc}")
    return None


def _describe(exc: BaseException) -> str:
    return _redact(f"{type(exc).__name__}: {exc}")

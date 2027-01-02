"""Owner-only creation, repair and retention for the agent's state tree.

Every recorder under ``~/.delfin`` used to create its directory with a bare
``mkdir`` and no mode, so the tree landed at whatever the process umask
allowed.  Observed on a shared machine (umask 002): ``~/.delfin`` itself at
0700 — inherited from an older umask, set by no code — and every
subdirectory it created at 0775 with most files at 0664.  Sub-agent session
records, which carry up to 60 tool outputs plus the delegate's full report,
had no ``chmod`` at all.

Two separate defects, and the second is why write-time ``chmod`` alone was
not enough:

1. CREATION.  A new directory/file must be owner-only from the start, on
   any umask.  :func:`ensure_dir` and :func:`secure_file` are the single
   pair every state writer calls.
2. LEGACY.  The per-file ``chmod`` calls added earlier only ever touch the
   file being written *now*.  A trace from April keeps its 0664 forever,
   because nothing appends to it again.  :func:`repair_tree` is the
   one-shot sweep that fixes what is already on disk.

Retention is the third piece, and it is what turns a one-day permission
slip into a four-month archive: without it the tree only grows.  Nothing
expired — ``cleanup_old_sessions`` existed with no production caller, and
sub-agent sessions, running markers, tool traces, turn metrics, transcript
archives, handoffs and bundles had no prune at all.

:func:`run_startup_maintenance` does the repair and the prune together,
once per process, and is deliberately total: it never raises, and a failure
on one directory does not stop the next.
"""

from __future__ import annotations

import errno
import os
import stat
import time
from pathlib import Path
from typing import Any, Callable, Iterable, NamedTuple

# Owner-only, on any umask: neither value carries group/other bits, so a
# umask can only ever leave them as they are.
DIR_MODE = 0o700
FILE_MODE = 0o600

# Bits that must never be set on anything in the state tree.
_SHARED_BITS = 0o077


def state_root() -> Path:
    """The DELFIN state root shared temp directories live under.

    ``~/.delfin`` by default, overridable via the ``DELFIN_STATE``
    environment variable (used by tests and by callers that keep state
    elsewhere). Resolution errors fall back to ``~/.delfin`` -- a
    missing HOME must not turn a temp-path question into a crash.
    """
    env = os.environ.get("DELFIN_STATE", "").strip()
    if env:
        return Path(env).expanduser()
    try:
        return Path.home() / ".delfin"
    except Exception:  # pragma: no cover - HOME unset
        return Path("/.delfin")

# A walk over a state tree is bounded so a pathological directory (a user
# pointing the archive at their home, a runaway trace dir) cannot turn
# start-up into a multi-minute stat storm.
_MAX_SWEEP_PATHS = 20_000

# Defaults, overridable from settings (see :func:`_retention_settings`).
#
# Two tiers on purpose. Derived state — traces, metrics, markers, archived
# transcripts, bundles, reports — is telemetry about work that is already
# finished, and a month of it is generous. Saved sessions are RESUMABLE
# user work: deleting one silently costs the user something they might
# still want, so it keeps a longer default and its own setting.
DEFAULT_RETENTION_DAYS = 30
DEFAULT_SESSION_RETENTION_DAYS = 90


class StateDir(NamedTuple):
    """One target in the agent's state tree.

    ``kind`` picks what happens to the target:

    ``"session"``  resumable user work — pruned on the longer tier
    ``"derived"``  telemetry — pruned on the short tier, modes repaired
    ``"keep"``     modes repaired, never pruned (a running record)
    ``"prune"``    pruned, modes left alone

    ``"prune"`` exists for the bug archive. A filed report is made
    group-readable ON PURPOSE, so that a maintainer can read it; a sweep
    that tightened it back would fight the writer and leave the mode
    depending on whether a report was written before or after the last
    start-up. Its growth still needs bounding.

    ``glob`` bounds the target to matching files directly inside ``path``
    instead of the whole subtree.  That is what lets the rotated audit logs
    be swept without touching the directory they share — ``~/.delfin``
    itself, which also holds the settings file, the credential store and
    the memory store.  Recursing there would be wrong for a chmod and
    catastrophic for a prune.
    """

    path: Path
    kind: str
    glob: str | None = None


# ---------------------------------------------------------------------------
# Creation
# ---------------------------------------------------------------------------

def _chmod(path: Path, mode: int) -> bool:
    """Best-effort ``chmod``. True when the mode was changed.

    Tightening permissions must never break the thing it protects: a state
    tree on a filesystem that rejects ``chmod`` (some NFS/CIFS mounts) has
    to keep working, just less privately.
    """
    try:
        current = os.stat(path).st_mode & 0o7777
    except OSError:
        return False
    if current == mode:
        return False
    try:
        os.chmod(path, mode)
    except OSError:
        return False
    return True


def ensure_dir_strict(path: Any, *, mode: int = DIR_MODE) -> Path:
    """Create ``path`` (with parents) and make it owner-only, or raise.

    The ``chmod`` is unconditional rather than creation-only: every one of
    these directories already exists on installed machines, created by a
    bare ``mkdir`` under the process umask, so a mode applied only to fresh
    directories would fix nothing where it matters.  The ``OSError`` from a
    refused creation propagates so a caller whose contract is to report a
    directory it could not make (``trash_paths.make``,
    ``kept_agent_sessions._write``) keeps that contract.

    Strict also means the result is checked, not assumed: when the
    directory is not owned by this user, or still grants a bit ``mode``
    does not (a chmod the filesystem or another owner refused), it raises
    ``PermissionError``. A caller that is about to move originals into the
    directory must not do so into one others can read. A filesystem that
    refuses chmod on a directory that is ALREADY owner-only passes.
    :func:`ensure_dir` is the never-raising wrapper.
    """
    p = Path(path)
    _make_dir(p, mode)
    st = os.stat(p)
    geteuid = getattr(os, "geteuid", None)
    if geteuid is not None and st.st_uid != geteuid():
        raise PermissionError(
            errno.EPERM, "directory is owned by another user", str(p))
    if st.st_mode & 0o777 & ~mode:
        raise PermissionError(
            errno.EPERM, f"directory stays {oct(st.st_mode & 0o777)}, wider "
            f"than {oct(mode)} (chmod refused)", str(p))
    return p


def _make_dir(p: Path, mode: int) -> None:
    """mkdir (OSError propagates), chmod and root tightening, best effort."""
    p.mkdir(parents=True, exist_ok=True, mode=mode)
    _chmod(p, mode)
    _tighten_state_root_above(p)


def ensure_dir(path: Any, *, mode: int = DIR_MODE) -> Path:
    """Create ``path`` owner-only; on a refused creation, return anyway.

    Tightening must never break the thing it protects, so a recorder that
    only needs its file written steps over a directory it cannot make.  A
    caller that has to tell a refusal from a success uses
    :func:`ensure_dir_strict` and catches what it raises.
    """
    p = Path(path)
    try:
        _make_dir(p, mode)
    except OSError:
        pass
    return p


# ---------------------------------------------------------------------------
# Private directories others could have planted (tmux's rule)
# ---------------------------------------------------------------------------

class UnsafeDirectory(PermissionError):
    """A directory that is not safely this user's own; the message says why."""


def private_dir_problem(path: Any, *, mode_too: bool = True) -> str | None:
    """Why *path* is not a private directory of this user, or None.

    The rule tmux and ssh-agent use for a per-user directory in a place
    other users can write (CWE-377/CWE-379): ``lstat``, so a symlink is
    seen and not followed; a plain directory; owned by this uid; with
    ``mode_too``, no group or other bits. Errors from ``lstat`` (a path
    that does not exist) propagate.
    """
    st = os.lstat(path)
    if stat.S_ISLNK(st.st_mode) or not stat.S_ISDIR(st.st_mode):
        return f"{path} is not a plain directory"
    if st.st_uid != os.getuid():
        return f"{path} belongs to uid {st.st_uid}, not to you"
    if mode_too and st.st_mode & _SHARED_BITS:
        return f"{path} is open to others ({oct(stat.S_IMODE(st.st_mode))})"
    return None


def is_private_dir(path: Any) -> bool:
    """True when *path* exists and :func:`private_dir_problem` finds nothing."""
    try:
        return private_dir_problem(path) is None
    except OSError:
        return False


def ensure_private_dir(path: Any, *, tighten: bool = True) -> Path:
    """Create *path* (one level, 0700), or accept it only if it is ours.

    A symlink, a non-directory and another owner raise
    :class:`UnsafeDirectory`. Group or other bits on the user's own
    directory are tightened when ``tighten`` (a refused chmod propagates,
    a chmod that did not take raises), and refused otherwise: in a shared
    directory such as /tmp a directory that was open may already hold
    what someone else put there, which a chmod does not take out.
    """
    p = Path(path)
    try:
        os.mkdir(p, DIR_MODE)
    except FileExistsError:
        pass
    problem = private_dir_problem(p, mode_too=not tighten)
    if problem is None and tighten and os.lstat(p).st_mode & _SHARED_BITS:
        os.chmod(p, DIR_MODE)
        problem = private_dir_problem(p)
    if problem is not None:
        raise UnsafeDirectory(problem)
    return p


def _tighten_state_root_above(path: Path) -> None:
    """Make ``~/.delfin`` and every level between it and *path* 0700.

    ``mkdir(parents=True, mode=...)`` gives the mode to the LAST level
    only; the parents it creates get the umask. On a fresh home under the
    cluster's umask 002 the first state write therefore made ``~/.delfin``
    itself 0775 (bug hunt 11.11.2026, #7), and group members could reach
    everything below it, the memory notes read back into prompts among
    them. An owner-only root closes the whole tree, whatever the modes
    further down. Only ``~/.delfin`` and levels inside it: a path
    elsewhere belongs to the user or to a test. Never raises.
    """
    try:
        root = Path.home() / ".delfin"
        if path != root and root not in path.parents:
            return
        levels = [root, *[a for a in reversed(path.parents)
                          if root in a.parents]]
    except Exception:
        return
    for level in levels:
        _chmod(level, DIR_MODE)


def secure_file(path: Any, *, mode: int = FILE_MODE) -> Path:
    """Make an existing state file owner-only. Never raises."""
    p = Path(path)
    _chmod(p, mode)
    return p


def write_text(path: Any, text: str, *, encoding: str = "utf-8") -> Path:
    """Write a state file owner-only from the moment it exists.

    The file is created with 0600 by ``os.open`` before any content is
    written, so there is no window in which it sits on disk group-readable.
    On an existing file ``os.open`` ignores the mode, so the descriptor is
    narrowed with ``os.fchmod`` before the first byte is written as well.
    """
    p = Path(path)
    ensure_dir(p.parent)
    fd = os.open(str(p), os.O_WRONLY | os.O_CREAT | os.O_TRUNC, FILE_MODE)
    try:
        try:
            os.fchmod(fd, FILE_MODE)
        except OSError:
            pass
        with os.fdopen(fd, "w", encoding=encoding) as fh:
            fh.write(text)
    except Exception:
        try:
            os.close(fd)
        except OSError:
            pass
        raise
    secure_file(p)
    return p


#: How deep a store's JSON may nest before the walk REFUSES. A tree past this
#: is not scrubbed to its bottom, and handing it back unscrubbed is the
#: fail-open shape this primitive closes; the stores are JSON trees, so an
#: ordinary one is nowhere near it.
_MAX_DEPTH = 32


def without_secrets_in(value: Any, *, _depth: int = 0) -> Any:
    """``value`` with every string in it scrubbed of credentials, FAIL CLOSED.

    A store that keeps free text a person or a model wrote -- the user model,
    a private lesson -- carries text a credential can be inside: a key typed
    into a message that was also a fact about oneself, a token quoted in a
    lesson about a leak. ``memory_store.save_memory`` scrubs its text;
    these stores wrote their JSON straight to disk and the token reached
    the file.

    Two rules, both measured before this existed:

    * **Every** string is scrubbed, not only a top-level one. A store is a
      mapping of buckets of entries; a top-level-only scrub leaves the
      entry's own ``value`` and ``source_message`` untouched, which is
      exactly where the token is.
    * It fails CLOSED. ``memory_store._without_secrets`` calls
      ``output_guard.scrub_secrets``, which promises never to raise and
      therefore RETURNS ITS INPUT when a pass fails -- and a store write is
      for good, where "unchanged" must not mean "the scan did not finish".
      Measured with the shape pass raising: ``_without_secrets`` handed the
      token back (len 82 = the input, token present), so the certified
      variant is used here and anything uncertified is REFUSED with
      :class:`SecretsUnscannable` -- a placeholder written in the string's
      place was data loss that read as a successful write.

    Keys are left alone: they are field names chosen by the code (``value``,
    ``situation``), never text a person typed.

    ``_depth`` bounds the walk so a self-referencing structure raises rather
    than exhausting the stack; the stores are JSON trees, so the bound is
    never reached in use. Past :data:`_MAX_DEPTH` the walk REFUSES with
    :class:`SecretsUnscannable` rather than recursing: a tree it will not walk
    is a tree it cannot certify, and ``RecursionError`` is not a scrub that
    ran.
    """
    if _depth > _MAX_DEPTH:
        raise SecretsUnscannable(_UNSCANNABLE)
    if isinstance(value, str):
        return _certified_scrub(value)
    if isinstance(value, dict):
        return {k: without_secrets_in(v, _depth=_depth + 1)
                for k, v in value.items()}
    if isinstance(value, (list, tuple)):
        return [without_secrets_in(v, _depth=_depth + 1) for v in value]
    return value


def _certified_scrub(text: str) -> str:
    """:func:`without_secrets_in`'s one string: scrubbed, or REFUSED.

    Raises :class:`SecretsUnscannable` when the scrub did not finish. It does
    not substitute ``output_guard.WITHHELD``:

    * A placeholder in place of the string is data LOSS that reads as success.
      Measured in a real run on a host whose credential store could not be
      read: ``scrub_secrets_certified`` withholds for ANY text in that state
      (the stored values are unknown, and a KIT key has no shape for a pattern
      pass), so EVERY fact became the placeholder -- a plain "I am a
      computational chemist" included -- while the caller was told the write
      had succeeded (``returned_equals_disk=True``). Nothing leaked; the
      person's whole model was gone, silently, and a store write is for good.
    * A refusal is what the neighbouring writer already does with the same
      news: ``credentials.CredentialStoreUnreadable`` exists because "the
      store exists but cannot be read, so a writer must not replace it".

    The callers all survive the raise: the dashboard panel and the ``remember``
    tool return it as their error, and the typed-message hook wraps the call.
    """
    if not text:
        return text
    try:
        from .output_guard import scrub_secrets_certified
        scrubbed, certified = scrub_secrets_certified(text)
    except Exception as exc:  # noqa: BLE001 -- fail closed on any redactor error
        raise SecretsUnscannable(_UNSCANNABLE) from exc
    if not certified:
        raise SecretsUnscannable(_UNSCANNABLE)
    return scrubbed


class SecretsUnscannable(ValueError):
    """A value cannot be certified free of credentials, so it is not stored.

    Raised by the memory writers instead of writing a placeholder. The message
    names the STORE and never the text: the text is what could not be scanned,
    so it may hold the credential, and this message reaches a log, the
    dashboard panel and the ``remember`` tool's result.

    A ``ValueError`` because that is what a refusal to store is in this
    codebase -- ``memory_store.MemoryRefused`` and ``OfficeMemoryRejected``
    are both ``ValueError``, and the ``remember`` tool answers one with "lesson
    not stored: <reason>" instead of letting it end the turn. A
    ``RuntimeError`` here would have escaped that handler and turned a refusal
    into a crashed turn.
    """


_UNSCANNABLE = (
    "not stored: this value could not be scanned for credentials (the "
    "credential store could not be read, or the redactor failed). Nothing "
    "was written, and what the store already held is unchanged. Check that "
    "the credential store is readable, then try again.")


def write_text_atomic(path: Any, text: str, *, encoding: str = "utf-8") -> Path:
    """Write a state file whole: a reader sees the old file or the new one.

    ``write_text`` truncates first and writes second, so a reader racing
    it -- another dashboard on a login node that shares the home
    directory, a second session in this one -- can read an empty or torn
    file. For a registry that is the whole list of open sessions or the
    presence record other sessions act on, that is the list gone. Temp
    file beside the target (mkstemp: 0600 from creation), then
    ``os.replace``, atomic within a directory.
    """
    import tempfile
    p = Path(path)
    ensure_dir(p.parent)
    fd, tmp_name = tempfile.mkstemp(prefix=f".{p.name}.", suffix=".tmp",
                                    dir=str(p.parent))
    tmp = Path(tmp_name)
    try:
        with os.fdopen(fd, "w", encoding=encoding) as fh:
            fh.write(text)
        secure_file(tmp)
        os.replace(tmp, p)
    except Exception:
        try:
            tmp.unlink()
        except OSError:
            pass
        raise
    return p


def open_append(path: Any, *, encoding: str = "utf-8"):
    """Open a state file for appending, owner-only from creation.

    ``chmod`` after the first write leaves the file group-readable for the
    duration of that write; passing the mode to ``os.open`` closes that
    window.  On an existing file ``os.open`` ignores the mode, so the
    descriptor is narrowed with ``os.fchmod`` before the first appended
    byte as well.
    """
    p = Path(path)
    fd = os.open(str(p), os.O_WRONLY | os.O_CREAT | os.O_APPEND, FILE_MODE)
    try:
        os.fchmod(fd, FILE_MODE)
    except OSError:
        pass
    return os.fdopen(fd, "a", encoding=encoding)


# ---------------------------------------------------------------------------
# Repair — what is already on disk
# ---------------------------------------------------------------------------

def _iter_files(root: Path, glob: str | None, max_paths: int):
    """Yield the files a sweep may touch under ``root``.

    With ``glob`` the walk is non-recursive and limited to matching names:
    that is the mode used for a directory the agent shares with state it
    does not own.  Symlinks are never yielded — following one would let a
    link planted inside the tree redirect a ``chmod`` or an ``unlink`` at
    an arbitrary file.
    """
    seen = 0
    if glob is not None:
        try:
            entries = sorted(root.glob(glob))
        except OSError:
            return
        for p in entries:
            seen += 1
            if seen > max_paths:
                return
            try:
                if p.is_symlink() or not p.is_file():
                    continue
            except OSError:
                continue
            yield p
        return
    try:
        for dirpath, _dirnames, filenames in os.walk(str(root),
                                                     followlinks=False):
            for name in filenames:
                seen += 1
                if seen > max_paths:
                    return
                p = Path(dirpath) / name
                try:
                    if p.is_symlink():
                        continue
                except OSError:
                    continue
                yield p
    except OSError:
        return


def repair_tree(
    root: Any,
    *,
    dir_mode: int = DIR_MODE,
    file_mode: int = FILE_MODE,
    glob: str | None = None,
    max_paths: int = _MAX_SWEEP_PATHS,
) -> int:
    """Tighten every path under ``root`` that is readable beyond its owner.

    Idempotent: a second run over a repaired tree changes nothing and
    returns 0.  Only paths that actually carry group/other bits are
    touched, so the sweep costs one ``stat`` per path and a ``chmod`` only
    where it is needed.

    ``glob`` restricts the sweep to matching files directly inside ``root``
    and leaves ``root`` itself alone — for a directory the agent shares
    with state it does not own.  Returns the number of paths whose mode was
    changed.  Never raises.
    """
    root_path = Path(root)
    changed = 0
    try:
        if not root_path.is_dir():
            return 0
    except OSError:
        return 0
    if glob is None and _chmod(root_path, dir_mode):
        changed += 1
    if glob is None:
        seen = 0
        try:
            for dirpath, dirnames, _files in os.walk(str(root_path),
                                                     followlinks=False):
                for name in dirnames:
                    seen += 1
                    if seen > max_paths:
                        break
                    p = Path(dirpath) / name
                    try:
                        if p.is_symlink():
                            continue
                    except OSError:
                        continue
                    if _needs_tightening(p) and _chmod(p, dir_mode):
                        changed += 1
        except OSError:
            pass
    for p in _iter_files(root_path, glob, max_paths):
        if _needs_tightening(p) and _chmod(p, file_mode):
            changed += 1
    return changed


def _needs_tightening(path: Path) -> bool:
    try:
        return bool(os.stat(path).st_mode & _SHARED_BITS)
    except OSError:
        return False


# ---------------------------------------------------------------------------
# Retention
# ---------------------------------------------------------------------------

def prune_old(
    root: Any,
    *,
    max_age_days: float,
    glob: str | None = None,
    now: float | None = None,
    on_remove: Callable[[Path], None] | None = None,
    max_paths: int = _MAX_SWEEP_PATHS,
    dry_run: bool = False,
) -> int:
    """Delete files under ``root`` last modified more than N days ago.

    ``max_age_days <= 0`` disables pruning entirely and returns 0 — that
    is the escape hatch for anyone who wants the archive to keep growing.
    ``glob`` bounds the prune to matching files directly inside ``root``.
    ``on_remove`` is called with each path just before it is unlinked, so a
    caller can drop companion state (a job's output tempfiles, say).

    ``root`` itself is never removed — an empty ``tool_traces/`` costs
    nothing and removing it would race the writer about to use it — but
    sub-directories left empty ARE, because the bug archive stores one
    directory per report and pruning only its files would leave an
    ever-growing tree of empty shells.  Returns the number of files
    removed.  Never raises.

    ``dry_run`` counts and reports through ``on_remove`` without
    unlinking anything, so a person can be shown what a prune would
    delete before it runs. It lives here rather than in the caller
    because the age rule is here: a caller that listed candidates itself
    would be a second answer to the same question, free to drift from
    the one that does the deleting.
    """
    try:
        days = float(max_age_days)
    except (TypeError, ValueError):
        return 0
    if days <= 0:
        return 0
    root_path = Path(root)
    try:
        if not root_path.is_dir():
            return 0
    except OSError:
        return 0
    cutoff = (now if now is not None else time.time()) - days * 86400.0
    removed = 0
    for p in _iter_files(root_path, glob, max_paths):
        try:
            if p.stat().st_mtime >= cutoff:
                continue
        except OSError:
            continue
        if on_remove is not None:
            try:
                on_remove(p)
            except Exception:
                pass
        if dry_run:
            removed += 1
            continue
        try:
            p.unlink()
            removed += 1
        except OSError:
            pass
    if removed and glob is None and not dry_run:
        _drop_empty_subdirs(root_path)
    return removed


def _drop_empty_subdirs(root: Path) -> None:
    """Remove directories left empty under ``root``, deepest first.

    ``root`` itself always survives.  Best-effort: ``rmdir`` fails
    harmlessly on a directory a concurrent writer has just refilled.
    """
    try:
        walked = list(os.walk(str(root), topdown=False, followlinks=False))
    except OSError:
        return
    for dirpath, _dirnames, _filenames in walked:
        if Path(dirpath) == root:
            continue
        try:
            os.rmdir(dirpath)
        except OSError:
            continue


# ---------------------------------------------------------------------------
# The tree itself
# ---------------------------------------------------------------------------

# Each entry names the module and the attribute holding a state directory.
# Resolved LIVE on every call, never cached: the attributes are module-level
# constants, and the test suite redirects them per test. A snapshot taken at
# import time would point the sweep at the user's real home from inside a
# test run — which for a prune means deleting their sessions.
# ``file`` marks an attribute that resolves to a FILE, not a directory: the
# entry then targets that file's directory, bounded by ``glob``.
_STATE_DIR_SOURCES: tuple[tuple[str, str, str, str | None, bool], ...] = (
    ("delfin.agent.session_store", "_SESSIONS_DIR", "session", None, False),
    ("delfin.agent.session_store", "_transcript_archive_path", "derived",
     None, False),
    ("delfin.agent.session_store", "_handoffs_path", "derived", None, False),
    ("delfin.agent.session_store", "_bundles_path", "derived", None, False),
    ("delfin.agent.tool_trace", "_DIR", "derived", None, False),
    ("delfin.agent.turn_metrics", "_DIR", "derived", None, False),
    ("delfin.agent.subagents", "_SESSIONS_DIR", "derived", None, False),
    ("delfin.agent.subagents", "_RUNNING_DIR", "derived", None, False),
    ("delfin.agent.subagents", "_PENDING_DIR", "derived", None, False),
    ("delfin.agent.bug_report", "_FALLBACK_DIR", "prune", None, False),
    # Rotated audit logs: eight were observed at 0664. They sit directly in
    # ``~/.delfin`` next to the settings file and the credential store, so
    # the glob is what keeps the sweep off everything else in there.
    ("delfin.agent.audit_log", "_default_log_path", "derived",
     "audit-*.log", True),
    # The active audit log and the failure log are repaired, never pruned:
    # they are the running record, and both already self-trim.
    ("delfin.agent.audit_log", "_default_log_path", "keep",
     "audit.log", True),
    ("delfin.agent.failure_log", "_LOG_PATH", "keep",
     "failure_log.jsonl", True),
    # The agent service: every turn of every session appends to a
    # <sid>.jsonl under sessions/ and nothing removed them, so this grew
    # without bound. It was in no prune table; the only limits were in
    # memory (RecentEvents._trim, REPLAY_BUDGET_BYTES), which bound what
    # is replayed, not what is kept.
    #
    # Resolved HERE rather than by importing the service layer. The
    # resolver of this table runs on the first session write of a
    # process (session_store._startup_maintenance), and naming
    # ``service.eventlog`` would pull the service modules into that
    # path -- a coupling the session store did not have, in the one
    # place where a service test is also starting a service. The layout
    # is duplicated as a consequence, and
    # test_the_retention_sweep_is_reachable pins the two against
    # eventlog.service_dir() so they cannot drift.
    #
    # Rotated service logs only: the ACTIVE service.log is the file a
    # running supervisor holds open as its stdout, so pruning it would
    # delete the log of a live service. The rotation happens where the
    # file is opened (launcher._rotate_service_log).
    ("delfin.agent.state_paths", "_service_sessions_dir", "derived",
     "*.jsonl", False),
    ("delfin.agent.state_paths", "_service_logs_dir", "derived",
     "service.log.*", False),
)


def _service_dir() -> Path:
    """``~/.delfin/agent_service``, by the same rules the service uses.

    A copy of ``service.eventlog.service_dir`` deliberately: see the note
    in the table above. ``DELFIN_AGENT_SERVICE_DIR`` first, then
    ``DELFIN_SCRATCH_STATE``, then the home -- a test or a probe that
    redirects either must redirect this too, which is the property the
    pinning test checks.
    """
    override = os.environ.get("DELFIN_AGENT_SERVICE_DIR", "").strip()
    if override:
        return Path(override).expanduser()
    scratch = os.environ.get("DELFIN_SCRATCH_STATE", "").strip()
    home = Path(scratch).expanduser() if scratch else Path.home()
    return home / ".delfin" / "agent_service"


def _service_sessions_dir() -> Path:
    """Where the per-session event logs live."""
    return _service_dir() / "sessions"


def _service_logs_dir() -> Path:
    """Where the supervisor's stdout log and its rotated copies live."""
    return _service_dir() / "logs"


def state_dirs() -> list[StateDir]:
    """The agent's state targets, resolved from their owning modules.

    A module that cannot be imported simply drops out — this must work on a
    partial install.  Only existing directories are returned: the sweep has
    nothing to do for one that was never created.
    """
    import importlib

    out: list[StateDir] = []
    seen: set[tuple[str, str | None]] = set()
    for mod_name, attr, kind, glob, is_file in _STATE_DIR_SOURCES:
        try:
            mod = importlib.import_module(mod_name)
            raw = getattr(mod, attr, None)
        except Exception:
            continue
        if raw is None:
            continue
        if callable(raw):                 # a per-call resolver
            try:
                raw = raw()
            except Exception:
                continue
        try:
            p = Path(raw)
            if is_file:
                p = p.parent
            if not p.is_dir():
                continue
            key = (str(p.resolve()), glob)
        except (OSError, TypeError, ValueError):
            continue
        if key in seen:
            continue
        seen.add(key)
        out.append(StateDir(path=p, kind=kind, glob=glob))
    return out


def _retention_settings() -> tuple[float, float]:
    """``(derived_days, session_days)`` from settings. Never raises."""
    derived: Any = DEFAULT_RETENTION_DAYS
    sessions: Any = DEFAULT_SESSION_RETENTION_DAYS
    try:
        from delfin.user_settings import load_settings
        agent = (load_settings() or {}).get("agent") or {}
        derived = agent.get("state_retention_days", derived)
        sessions = agent.get("session_retention_days", sessions)
    except Exception:
        pass
    try:
        derived_f = float(derived)
    except (TypeError, ValueError):
        derived_f = float(DEFAULT_RETENTION_DAYS)
    try:
        sessions_f = float(sessions)
    except (TypeError, ValueError):
        sessions_f = float(DEFAULT_SESSION_RETENTION_DAYS)
    return derived_f, sessions_f


# One sweep per process. The work is idempotent, but repeating it on every
# session save would put a full tree walk on the hot path.
_MAINTENANCE_DONE = False


def run_startup_maintenance(
    *,
    dirs: Iterable[StateDir] | None = None,
    retention_days: float | None = None,
    session_retention_days: float | None = None,
    prune: bool = True,
    force: bool = False,
    now: float | None = None,
    dry_run: bool = False,
    on_remove: Callable[[Path], None] | None = None,
) -> dict:
    """Repair modes and apply retention across the state tree, once.

    Returns ``{"repaired": n, "pruned": n, "dirs": n, "ran": bool}``.
    ``ran`` is False when a previous call in this process already did the
    work — the caller can therefore be a hot path.

    ``dry_run`` reports what a prune would delete and removes nothing;
    ``on_remove`` receives each such path. Repair still runs, because
    fixing a file mode destroys nothing. A reachable prune has to be
    shown before it is applied: it deletes files past retention, and a
    person asked to approve that is owed the list.

    Never raises: start-up maintenance that can abort start-up is worse
    than the permissions it fixes.
    """
    global _MAINTENANCE_DONE
    if _MAINTENANCE_DONE and not force:
        return {"repaired": 0, "pruned": 0, "dirs": 0, "ran": False}
    _MAINTENANCE_DONE = True

    try:
        targets = list(dirs) if dirs is not None else state_dirs()
    except Exception:
        return {"repaired": 0, "pruned": 0, "dirs": 0, "ran": True}

    if retention_days is None or session_retention_days is None:
        cfg_derived, cfg_sessions = _retention_settings()
        if retention_days is None:
            retention_days = cfg_derived
        if session_retention_days is None:
            session_retention_days = cfg_sessions

    repaired = 0
    pruned = 0
    for entry in targets:
        try:
            path, kind, glob = entry.path, entry.kind, entry.glob
        except AttributeError:            # a bare path is accepted too
            path, kind, glob = Path(entry), "derived", None  # type: ignore
        if prune and kind != "keep":
            days = (session_retention_days if kind == "session"
                    else retention_days)
            try:
                pruned += prune_old(path, max_age_days=days, glob=glob,
                                    now=now, dry_run=dry_run,
                                    on_remove=on_remove)
            except Exception:
                pass
        # Repair AFTER the prune: no point chmod'ing a file about to go.
        if kind != "prune":
            try:
                repaired += repair_tree(path, glob=glob)
            except Exception:
                pass
    return {"repaired": repaired, "pruned": pruned,
            "dirs": len(targets), "ran": True}


def reset_maintenance_flag() -> None:
    """Let the one-shot run again (tests; a long-lived daemon)."""
    global _MAINTENANCE_DONE
    _MAINTENANCE_DONE = False


# ---------------------------------------------------------------------------
# Runtime state that belongs to a workspace but must not live in it
# ---------------------------------------------------------------------------

def workspace_state_root() -> Path:
    """Root of the per-workspace runtime state: ``~/.delfin/workspace_state``.

    Resolved per call, so a redirected home (USER_STATE_RESOLVERS) moves it.
    """
    return Path.home() / ".delfin" / "workspace_state"


def workspace_state_dir(workspace: Any) -> Path:
    """The state directory of one workspace, outside that workspace.

    Input: a workspace path (str or Path). Output:
    ``workspace_state_root() / "<name>-<sha256(path)[:16]>"``. An absolute
    path is resolved first, so a link and its target share one directory;
    a relative one is hashed as given and never resolved against the
    process CWD -- a mock standing in for a workspace renders as a
    relative ``MagicMock/...`` string, and resolving that against the CWD
    is how state files came to sit in the repository checkout.

    Semantics: keyed by PATH, not by repository. Two worktrees of one
    repository are two directories with separate jobs; the repository-
    keyed memory slug (memory_store._project_slug in repo mode) would
    merge them, and a worktree teardown asks which jobs run in IT.

    Rejected: ``.git/info/exclude`` for ``.delfin/`` -- hides the file
    from git but still writes into the user's repository, and hides a
    ``.delfin/settings.json`` the user may want to commit; keeping the
    state in the workspace -- a cloned repository could ship it, and the
    agent may write it.
    """
    raw = Path(str(workspace)).expanduser()
    if raw.is_absolute():
        try:
            raw = raw.resolve()
        except (OSError, RuntimeError, ValueError):
            pass
    import hashlib
    import re as _re
    key = hashlib.sha256(str(raw).encode("utf-8", "surrogateescape"))
    name = _re.sub(r"[^A-Za-z0-9._-]", "_", raw.name)[:40] or "root"
    return workspace_state_root() / f"{name}-{key.hexdigest()[:16]}"


# ---------------------------------------------------------------------------
# A run that is nobody's
# ---------------------------------------------------------------------------
#
# The agent reads its own past into every prompt: the session briefing
# quotes recent failures from ``~/.delfin/outcome_history.jsonl``, recall
# draws on the memory stores, the provider profile carries what earlier
# runs learned. That is right for a user. It is wrong for a benchmark
# attempt, a probe, or a suite: those must see nothing that an earlier
# run left, and leave nothing behind for a later one.
#
# Observed 2026-09-10. A benchmark task asking which of the user's
# calculations has the lowest energy answered about "the three runs in
# runs/" -- the wording of a DIFFERENT task, whose failed attempts sat in
# the user's history and reached the prompt as "failure lessons". Of 179
# records in that history, 59 were benchmark prompts verbatim and most of
# the rest were probes; the user's own work was a handful of lines.
#
# The table below is every module-level sink under ``~/.delfin`` that a
# run writes to. Each entry is resolved at import time in its module, so
# redirecting means setting the attribute -- which is also what the test
# suite does, per test, from this same table.
#
# Read-mostly stores are deliberately absent: the documentation index, the
# model-capability cache, credentials (isolated separately) and the
# settings files. Redirecting those would not stop a write, it would only
# hide the real content from a run that legitimately reads it.

#: ``(module, attribute, relative path under the redirected home)``.
USER_STATE_SINKS: tuple[tuple[str, str, str], ...] = (
    # What earlier runs learned about the models. It was on
    # USER_STATE_REAL_HOME as "read-mostly" until 2026-11-21, when the
    # operator's file was measured gone after a suite run: _save_disk_cache
    # REPLACES the file with this process's live entries, so one test that
    # resolves one stubbed model rewrites the whole store with its own
    # fabricated record (measured: a single entry naming
    # https://endpoint.invalid). A test has no business reading the
    # operator's model knowledge, so the suite redirects it -- and
    # KEPT_BY_A_LIVE_RUN keeps it real for a live run, which is what the
    # old "a run legitimately reads it" reason was about.
    ("delfin.agent.model_capabilities", "_CACHE_PATH",
     "model_capabilities_cache.json"),
    ("delfin.messenger.activation", "_DIR", "messenger_sessions"),
    # Phone pairing requests: a test's request would be answered by the
    # real gateway with a real invitation.
    ("delfin.messenger.pairing", "_DIR", "messenger_pairing"),
    # The user's schedules: a test's entry would run in the real service.
    ("delfin.agent.schedules", "_DIR", "user_schedules"),
    # The workspace freedom profiles share that directory: a test's "free"
    # profile would open the caged bypass for a real scheduled run.
    ("delfin.agent.workspace_profiles", "_DIR", "user_schedules"),
    ("delfin.agent.bash_jobs", "_INDEX_PATH", "bash_jobs_index.json"),
    # `delfin-agent pause <session>` flags. A test's flag would pause a real
    # session of the same name.
    ("delfin.agent.session_pause", "_DIR", "session_pause"),
    # A kept dashboard session announces itself so a later request can
    # find its kernel. A test that armed one wrote into the user's real
    # ~/.delfin and their next landing page then offered a session that
    # was a test fixture.
    ("delfin.dashboard.session", "RECORD_DIR", "kept_sessions"),
    # Kernels the server recorded as having no window. A test's record
    # would let a real reload take a conversation from a live kernel.
    ("delfin.dashboard.window_state", "RECORD_DIR", "windowless_kernels"),
    # Which agent sessions the session list had open, so the next dashboard
    # reopens them. A test's list would reopen fixtures in the real one.
    ("delfin.dashboard.agent_sessions", "_OPEN_SESSIONS_PATH",
     "agent_open_sessions.json"),
    # Where each open session works; a test's record would show a fixture
    # to a real session as another agent in its repository.
    ("delfin.agent.session_presence", "_DIR", "session_presence"),
    ("delfin.agent.session_messages", "_DIR", "session_inbox"),
    ("delfin.agent.observed_window", "_PATH", "observed_windows.json"),
    # The lifeline ledger: which detached processes a launcher ends when it
    # stops. A test's ledger in the real home would name the test's pids.
    ("delfin.agent.lifeline", "_DIR", "lifeline"),
    # The emergency stop. Every DELFIN process of the user, on every
    # machine, ends itself when this file names a time after its start: a
    # test writing it into the real home would end the user's dashboards.
    ("delfin.agent.stop_all", "_PATH", "stop_all.json"),
    # The benchmark's per-checkout run lock. It lived under tests/fixtures
    # first, where the checkout-leak guard would have caught it, and the
    # move to ~/.delfin brought it into this table's scope instead.
    ("delfin.agent.benchmark_runner", "_RUN_LOCK_DIR", "benchmark_locks"),
    ("delfin.agent.provider_profile", "_LOCAL_STATE_PATH",
     "provider_profile_state.json"),
    ("delfin.agent.job_fix", "_ATTEMPTS_PATH", "fix_attempts.json"),
    # One JSONL record per compaction event: kind, tokens before/after,
    # messages replaced, working-state section counts. A test recording a
    # compaction would leave its fixture session in the real log.
    ("delfin.agent.compaction_log", "_LOG_DIR", "compaction_log"),
    ("delfin.agent.session_store", "_SESSIONS_DIR", "agent_sessions"),
    ("delfin.agent.outcome_tracker", "_DEFAULT_PATH", "outcome_history.jsonl"),
    ("delfin.agent.agent_metrics", "_LOG_PATH", "agent_metrics.jsonl"),
    ("delfin.agent.context_tracker", "_DEFAULT_PATH", "context_usage.jsonl"),
    ("delfin.agent.failure_log", "_LOG_PATH", "failure_log.jsonl"),
    ("delfin.agent.eval_loop", "_REPORTS_DIR", "eval_reports"),
    ("delfin.agent.eval_loop", "_TASK_DRAFTS_DIR", "bug_tasks"),
    ("delfin.agent.bug_report", "_FALLBACK_DIR", "agent_bugs"),
    ("delfin.agent.bug_report", "_TASK_DRAFTS_DIR", "bug_tasks"),
    ("delfin.agent.benchmark", "_DEFAULT_RUNS_DIR", "benchmark_runs"),
    ("delfin.agent.scheduler", "_DEFAULT_PATH", "cron.json"),
    ("delfin.dashboard.schedules", "_DEFAULT_PATH", "schedules.json"),
    ("delfin.agent.memory_store", "_DEFAULT_PATH", "agent_memory.json"),
    # The retrieval fixture: questions generated once and re-used, keyed
    # to the index they were built from. Per user, not per checkout -- the
    # corpus is the user's literature folder, not this repository.
    ("delfin.doc_server.paraphrase_eval", "_DEFAULT_PATH",
     "retrieval_paraphrase.json"),
    ("delfin.agent.skill_registry", "_LOCAL_SKILLS_DIR", "skills"),
    ("delfin.agent.job_monitor", "_WATCHED_PATH", "watched_jobs.json"),
    ("delfin.agent.job_monitor", "_AGENT_WATCH_INDEX_PATH",
     "agent_watch_index.json"),
    ("delfin.agent.job_monitor", "_FINDINGS_PATH", "monitor_findings.jsonl"),
    ("delfin.agent.job_monitor", "_PID_PATH", "job_monitor.pid"),
    ("delfin.agent.bug_watcher", "_PID_PATH", "bug_watcher.pid"),
    ("delfin.agent.scheduler_daemon", "_PID_PATH", "scheduler_daemon.pid"),
    # The user's own settings file. A permission rule the agent persists on
    # approval is written here, so a test exercising that path edited the
    # real file -- and permission rules are exactly what must not be
    # granted by accident.
    ("delfin.agent.hooks_editor", "_USER_SETTINGS", "settings.json"),
    ("delfin.agent.kit_settings", "USER_SETTINGS_PATH", "settings.json"),
    # The measured case of 2026-09-21: a test asked through
    # TerminalConfirmBroker, and the question -- "$ ls", no session, the
    # host a compute node -- was published into the user's real
    # terminal_confirmations, where the operator read it as a dialog
    # waiting at a terminal. The room is the file_confirm of the terminal
    # path: an answer left beside it decides the question.
    ("delfin.agent.terminal_confirm", "_PENDING_DIR", "terminal_confirmations"),
    # The agent-process registry. A test that registered itself left a
    # record naming its host and pid in the real one, and the dashboard's
    # live panel then showed a fixture process as running.
    ("delfin.agent.process_guard", "_DIR", "agent_processes"),
    # The subagent state rooms. The suite redirected these one by one in
    # conftest before the table owned them (see the comment there); a
    # room not in the table is invisible to the benchmark's redirect,
    # which reads the same table and nothing else.
    ("delfin.agent.subagents", "_TELEMETRY_PATH",
     "subagent_telemetry.jsonl"),
    ("delfin.agent.subagents", "_RUNNING_DIR", "subagent_running"),
    ("delfin.agent.subagents", "_PENDING_DIR", "subagent_pending"),
    ("delfin.agent.subagents", "_SESSIONS_DIR", "subagent_sessions"),
    # The sidecar directory holding the write lock over the user-wide
    # memory store. The lock itself is a file (mkdir + open), so a test
    # that saved a user-wide memory left lock files in the real home.
    ("delfin.agent.memory_store", "_MEMORY_WRITE_LOCK", "memory_writes"),
    # Per-turn telemetry. The state-tree sweep already knew these two
    # (see _STATE_DIR_SOURCES above); the redirect did not, so a test
    # that recorded a turn left its trace and metrics in the real home.
    ("delfin.agent.tool_trace", "_DIR", "tool_traces"),
    ("delfin.agent.turn_metrics", "_DIR", "turn_metrics"),
    # The viewer's fallback bug directory: used only when the configured
    # transfer root is missing, which is exactly what a test setup
    # produces.
    ("delfin.dashboard.editor_journal", "_FALLBACK_DIR", "viewer_bugs"),
)

#: Sinks resolved per call rather than at import: ``(module, function,
#: relative path)``. The two project-store resolvers take the repo root
#: and land under ``projects/<slug>/<leaf>``; the rest take no argument.
USER_STATE_RESOLVERS: tuple[tuple[str, str, str], ...] = (
    ("delfin.agent.audit_log", "_default_log_path", "audit.log"),
    # Per-workspace runtime state kept OUT of the workspace (the background
    # job registry and its lock). A run's job records must not reach the
    # registry a real session re-attaches from.
    ("delfin.agent.state_paths", "workspace_state_root", "workspace_state"),
    # Which directories the user has trusted to run commands. A run that
    # granted trust must never grant it in the real store: the entry would
    # outlive the run and let a later, real session honour a workspace's
    # hooks and MCP servers on the strength of a fixture directory.
    ("delfin.agent.workspace_trust", "_trust_store_path",
     "trusted_workspaces.json"),
    # The state-tree maintenance sweep walks these three, and its prune
    # DELETES: pointed at the real home from inside a test run it would
    # remove the user's archived transcripts, handoffs and bundles.
    ("delfin.agent.session_store", "_transcript_archive_path",
     "transcript_archive"),
    ("delfin.agent.session_store", "_handoffs_path", "handoffs"),
    ("delfin.agent.session_store", "_bundles_path", "bundles"),
    ("delfin.agent.attention", "_inbox_path", "attention_inbox.jsonl"),
    # The jobs DELFIN submitted to a cluster (delfin.remote.jobs), which the
    # job watcher follows: a run's fixture jobs must not be watched for real.
    ("delfin.remote.jobs", "_records_path", "remote_jobs.jsonl"),
    # What the watcher found of each of them, and the lock of its ticks.
    ("delfin.remote.watch", "_state_path", "remote_watch.json"),
    ("delfin.remote.watch", "_lock_path", "remote_watch.lock"),
    # What the user said about themselves, loaded into every prompt. A
    # run reading the real one would test against the developer's own
    # self-description, and a run that drove the Send button would write
    # its fixture sentences into it.
    ("delfin.agent.user_model", "_default_path", "user_model.json"),
    # The private-lesson store and the knowledge load counter. Both are
    # resolved per call but spelled ``Path.home() / ".delfin"`` themselves,
    # so neither ``DELFIN_STATE`` nor this table could move them: a suite run
    # wrote the operator's real private lesson store and added its fixture
    # load counts to the real usage file.
    ("delfin.agent.knowledge_private", "store_path",
     "knowledge/private/lessons.json"),
    ("delfin.agent.knowledge", "_usage_path", "knowledge/usage.json"),
    ("delfin.agent.ops_interface", "_cursor_dir", "ops_cursors"),
    # The note that says which node the dashboard runs on, and with which
    # token. A run that drove the launcher overwrote it with its own pid,
    # and the launcher's atexit hook then deleted it on the way out --
    # leaving a dashboard that was still serving with no way back to it.
    ("delfin.agent.where", "record_path", "dashboard_here.json"),
    # This host's dashboard server record (pid, port, token), its lock
    # and a detached launcher's log. A run that drove the launcher must
    # not leave its server where a real `delfin-voila` would open it, nor
    # take the real one's lock.
    ("delfin.dashboard.server_record", "_state_dir", "dashboard_server"),
    # The header's branch list (pins and hidden entries), the log of
    # deleted branches and worktrees with their undo commands, and the
    # records of running branch previews. A run that pinned a fixture
    # branch or logged a fixture deletion must not leave it in the
    # user's list or undo log.
    ("delfin.dashboard.branch_list", "_prefs_path", "branch_list.json"),
    ("delfin.dashboard.branch_cleanup", "_log_path", "branch_cleanup.jsonl"),
    ("delfin.dashboard.branch_preview", "_registry_dir", "branch_previews"),
    # Questions a headless session asks, and the answers a supervisor
    # writes beside them. A run that approved something must not leave
    # the answer in the real directory, where the next session polling
    # there could read a decision nobody made about its own request.
    ("delfin.agent.file_confirm", "requests_dir", "approvals"),
    # One-time codes of approvals asked by a run with no terminal.
    ("delfin.agent.approval_code", "codes_dir", "approval_codes"),
    # The account key, the MCP description pins and the audit anchors. A
    # run that pinned a fixture server's tools, or anchored a fixture log,
    # must not leave that in the user's store.
    ("delfin.agent.trust_store", "store_dir", "trust_store"),
    ("delfin.agent.change_journal", "_undo_root", "undo"),
    ("delfin.agent.memory_store", "_delfin_plans_dir", "projects"),
    ("delfin.agent.memory_store", "_delfin_memory_dir", "projects"),
    ("delfin.agent.memory_store", "_delfin_global_memory_dir", "memory"),
    # Every skill hand-over appends a row here and every session end
    # resolves it: a test or a benchmark attempt that hands a skill over
    # would otherwise add uses to the record the user reads in the panel.
    ("delfin.agent.skill_usage", "_usage_dir", "skills/_usage"),
    # Saved experiment stamps are written once and never replaced: a test
    # that saved one would take that name in the real store for good.
    ("delfin.agent.paired_compare", "stamp_dir", "provenance"),
    # Skill proposals, patches included: a run that proposes one must not
    # leave it in the queue the user accepts from.
    ("delfin.agent.skill_proposals", "_proposals_dir", "skills/_proposals"),
    # The kept benchmark rounds (one JSONL per round, plus one per drawn
    # instance). A test that ran a round must not append its fixture
    # records to the history the operator reads trends from — a fabricated
    # pass rate there is indistinguishable from a real one, and the store
    # is append-only, so nothing later removes it.
    ("delfin.agent.bench_history", "default_root", "bench_history"),
    # The manual indexes a search downloaded, kept between agent processes.
    # A run that fetched a fixture manual's index must not leave it where the
    # next real search reads it instead of the manual's own -- and a stale
    # fixture index made four search tests answer from the previous test's
    # documents rather than the ones it installed (measured 2026-12-08).
    ("delfin.agent.search_sources", "_index_cache_dir", "cache/manual_index"),
    # The three stores of the knowledge share and the swarm run, all spelled
    # ``Path.home() / ".delfin"`` themselves on the base, so neither
    # ``DELFIN_STATE`` nor this table could move them: a run pointed at its
    # own state root still queued a share's record into the real home, cached
    # a fixture repository's visibility there (which decides the public rules
    # for that path from then on), and wrote a fixture run's findings beside
    # the user's own. Measured on the base with ``DELFIN_STATE`` set: all
    # three landed in the real home.
    ("delfin.agent.knowledge_share", "queue_dir", "knowledge/queue"),
    ("delfin.agent.repo_visibility", "_cache_path",
     "knowledge/visibility.json"),
    ("delfin.agent.swarm_memory", "_root", "swarm"),
)

#: Constants that point into the user's real ``~/.delfin`` DELIBERATELY:
#: ``(module, attribute, one-sentence reason)``. Everything here is a
#: read-mostly store a run legitimately reads (see the note above the
#: sink table) or an intermediate alias whose every leaf is in a table
#: above. A constant on this list that starts WRITING as a matter of
#: course belongs in USER_STATE_SINKS instead, and the watcher test
#: keeps this list honest entry by entry.
USER_STATE_REAL_HOME: tuple[tuple[str, str, str], ...] = (
    # Read-mostly, by the decision recorded above the sink table: the
    # indexed manuals, what earlier runs learned about the models, the
    # credential store (isolated separately, see the secrets deny-list)
    # and the user's MCP server configuration.
    ("delfin.agent.manual_extractor", "_DEFAULT_INDEX",
     "read-mostly: the indexed documentation; redirecting it would only "
     "hide the real manuals from a run that legitimately searches them"),
    ("delfin.agent.credentials", "_DEFAULT_PATH",
     "read-mostly and secret: the credential store, isolated separately "
     "by the secrets deny-list rather than by a redirect"),
    ("delfin.agent.mcp_editor", "_USER_CONFIG",
     "the user's MCP server configuration; runs read it to know which "
     "servers exist, and the write paths go through _user_config_path"),
    # Intermediate aliases: the constant itself is never the sink -- every
    # leaf derived from it is in USER_STATE_SINKS above. They are listed
    # so a leaf added beside them without a table entry fails the watcher.
    ("delfin.agent.bug_watcher", "_DELFIN_DIR",
     "alias: its only leaf bug_watcher._PID_PATH is in USER_STATE_SINKS"),
    ("delfin.agent.job_fix", "_DELFIN_DIR",
     "alias: its only leaf job_fix._ATTEMPTS_PATH is in USER_STATE_SINKS"),
    ("delfin.agent.job_monitor", "_DELFIN_DIR",
     "alias: all four of its leaves are in USER_STATE_SINKS"),
    ("delfin.agent.scheduler_daemon", "_DELFIN_DIR",
     "alias: its only leaf scheduler_daemon._PID_PATH is in "
     "USER_STATE_SINKS"),
)

#: The resolvers that take a repo root and add a per-project leaf.
PROJECT_LEAVES: dict[str, str] = {
    "_delfin_memory_dir": "memory",
    "_delfin_plans_dir": "plans",
}

#: What a LIVE run keeps real even while everything else is redirected.
#: A benchmark attempt runs with the user's configuration -- their
#: settings, their provider -- it just does not run with their past. The
#: bench's own results directory and run lock are the bench's, not the
#: attempt's: both are written outside the guard.
#:
#: The audit log is NOT kept: an attempt writes its own log, signed by
#: its own scratch trust store. Kept, it put scratch-signed records into
#: the account log (archived weeks W46-W50; ``audit_ownership`` now
#: refuses that write). The bench counts an attempt's gate denials from
#: the attempt's own log while the guard is still up
#: (``benchmark_runner._run_task_once``), before the scratch home goes.
KEPT_BY_A_LIVE_RUN: frozenset[tuple[str, str]] = frozenset({
    ("delfin.agent.hooks_editor", "_USER_SETTINGS"),
    ("delfin.agent.kit_settings", "USER_SETTINGS_PATH"),
    ("delfin.agent.benchmark", "_DEFAULT_RUNS_DIR"),
    ("delfin.agent.benchmark_runner", "_RUN_LOCK_DIR"),
    # What earlier runs learned about the models: a live attempt runs with
    # the user's provider and should not re-probe every window from the
    # wire. It is redirected for the SUITE (see USER_STATE_SINKS), which is
    # where the fabricated records came from.
    ("delfin.agent.model_capabilities", "_CACHE_PATH"),
    # The three ways a LIVING run must stay reachable through. A scratch
    # attempt is a real process doing real work; these are not "its
    # past", they are its connections to whoever runs it:
    # The emergency stop. A scratch run that polls a scratch stop file
    # cannot be stopped: `delfin-agent stop-all` writes the real one.
    ("delfin.agent.stop_all", "_PATH"),
    # The process registry. A protected process is invisible to /proc
    # readers (its environment is closed), so stop_all finds it only
    # through the registry -- a scratch run registered in a scratch
    # registry is unfindable by a real stop-all.
    ("delfin.agent.process_guard", "_DIR"),
    # The confirmation room. A question a scratch run asks must be
    # published where the operator reads it, or it waits forever.
    ("delfin.agent.terminal_confirm", "_PENDING_DIR"),
})

#: Set this to a directory and a ``delfin agent`` process keeps its
#: history, memory, profile learning, sessions and logs there instead of
#: under ``~/.delfin``. For probes and interviews driven through the CLI,
#: which otherwise write into the user's history exactly as a benchmark
#: attempt used to.
SCRATCH_STATE_ENV = "DELFIN_SCRATCH_STATE"


class RedirectedUserState:
    """Point every writable sink at ``home/.delfin`` for the duration.

    A context manager, re-entrant across separate instances: each one
    remembers what it replaced and puts exactly that back, so a guard
    inside a suite that already redirected restores the suite's redirect,
    not the real home.

    Nothing on disk is touched. The attributes are swapped in memory;
    what a run writes lands under ``home`` and what it reads is whatever
    ``home`` holds -- for a fresh directory, nothing. A process killed
    mid-run therefore leaves the user's files as they were, which the
    snapshot-and-restore guards this replaced could not promise.
    """

    def __init__(self, home: "Path | str", *,
                 keep: Iterable[tuple[str, str]] = ()) -> None:
        self.home = Path(home)
        self.root = self.home / ".delfin"
        self._keep = frozenset(keep)
        self._saved: list[tuple[Any, str, Any]] = []
        self.redirected: dict[tuple[str, str], Path] = {}

    def __enter__(self) -> "RedirectedUserState":
        import importlib

        for mod_name, attr, rel in USER_STATE_SINKS:
            if (mod_name, attr) in self._keep:
                continue
            try:
                mod = importlib.import_module(mod_name)
            except Exception:
                continue
            if not hasattr(mod, attr):
                continue
            self._saved.append((mod, attr, getattr(mod, attr)))
            target = self.root / rel
            setattr(mod, attr, target)
            self.redirected[(mod_name, attr)] = target

        for mod_name, attr, rel in USER_STATE_RESOLVERS:
            if (mod_name, attr) in self._keep:
                continue
            try:
                mod = importlib.import_module(mod_name)
            except Exception:
                continue
            original = getattr(mod, attr, None)
            if not callable(original):
                continue
            self._saved.append((mod, attr, original))
            leaf = PROJECT_LEAVES.get(attr)
            if leaf is not None:
                def _resolve(repo_root, _root=self.root, _leaf=leaf):
                    from delfin.agent.memory_store import _project_slug
                    return (_root / "projects" / _project_slug(repo_root)
                            / _leaf)
            else:
                def _resolve(_target=self.root / rel):
                    return _target
            setattr(mod, attr, _resolve)
            self.redirected[(mod_name, attr)] = self.root / rel
        return self

    def __exit__(self, *exc) -> None:
        # Reverse order, so an attribute redirected twice by mistake ends
        # up with its first original.
        for mod, attr, original in reversed(self._saved):
            try:
                setattr(mod, attr, original)
            except Exception:
                pass
        self._saved = []


def scratch_state_from_environment(
        environ: "dict | None" = None) -> "RedirectedUserState | None":
    """Honour :data:`SCRATCH_STATE_ENV` for the life of this process.

    Returns the redirect so a caller that wants to end it can; a CLI
    simply lets it stand. An unset or blank variable does nothing, and
    the directory is created so the first write does not have to.
    """
    env = os.environ if environ is None else environ
    raw = (env.get(SCRATCH_STATE_ENV) or "").strip()
    if not raw:
        return None
    home = Path(raw).expanduser()
    try:
        ensure_dir(home / ".delfin")
    except Exception:
        pass
    redirect = RedirectedUserState(home, keep=KEPT_BY_A_LIVE_RUN)
    redirect.__enter__()
    return redirect


__all__ = [
    "DIR_MODE", "FILE_MODE",
    "DEFAULT_RETENTION_DAYS", "DEFAULT_SESSION_RETENTION_DAYS",
    "StateDir", "ensure_dir", "ensure_dir_strict", "secure_file", "write_text", "write_text_atomic", "open_append",
    "repair_tree", "prune_old", "state_dirs", "run_startup_maintenance",
    "reset_maintenance_flag",
    "USER_STATE_SINKS", "USER_STATE_RESOLVERS", "USER_STATE_REAL_HOME",
    "PROJECT_LEAVES",
    "KEPT_BY_A_LIVE_RUN", "SCRATCH_STATE_ENV", "RedirectedUserState",
    "scratch_state_from_environment",
]

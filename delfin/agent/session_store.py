"""Persistent session storage for the DELFIN Agent.

Saves and loads agent sessions so conversations survive dashboard restarts.
Each session is a JSON file in ``~/.delfin/agent_sessions/`` (per-user,
per-machine, 0600 permissions).  Sessions MUST NOT be committed to the repo.
"""

from __future__ import annotations

import json
import os
import re
import time
import zipfile
from pathlib import Path
from .state_paths import state_root
from typing import Any

from . import proc_identity
from . import state_file as _state_file


# ---------------------------------------------------------------------------
# Schema
# ---------------------------------------------------------------------------

# The version stamped into every session file this build writes. The files
# had carried twenty-two keys and no version at all, so a reader had no way
# to tell an old file missing half its fields from a complete one, and a
# file from a newer build was read with today's loaders — silently dropping
# whatever the newer build had added.
#
#   v1  unversioned: no run clock, no outcome-cost baseline
#   v2  run_elapsed_s + last_outcome_cost carried across a resume
SESSION_SCHEMA_VERSION = 2


class SessionSchemaError(Exception):
    """A session file this build must not read.

    Raised for a schema version NEWER than ``SESSION_SCHEMA_VERSION``.
    Refusing is the point: loading it anyway would drop the fields this
    build does not know about and then present the result as a complete
    restore.
    """


def migrate_session_data(
    data: dict[str, Any], from_version: int,
) -> tuple[dict[str, Any], tuple[str, ...]]:
    """Bring an older session dict up to the current schema.

    Returns the upgraded copy (the input is never mutated) and the names of
    the migrations that ran, so the restore report can say which ones did.
    """
    out = dict(data)
    applied: list[str] = []
    if from_version < 2:
        # v1 files predate the run clock and the outcome-cost baseline.
        # Neither can be reconstructed: the elapsed time of the earlier run
        # was never recorded. The resumed run therefore starts its
        # wall-clock budget from zero — stated here rather than left to be
        # discovered as a budget that never expires.
        out.setdefault("run_elapsed_s", 0.0)
        out.setdefault("last_outcome_cost", float(out.get("cost_usd") or 0.0))
        applied.append("v1_to_v2_run_clock_and_cost_baseline")
    out["schema_version"] = SESSION_SCHEMA_VERSION
    return out, tuple(applied)


def _is_json_safe(value: Any) -> bool:
    try:
        json.dumps(value)
    except (TypeError, ValueError):
        return False
    return True


def _chmod_user_only(path: Path) -> None:
    from .state_paths import secure_file
    secure_file(path)


def tasks_as_todo_payload(workspace: Any, session_id: Any) -> list[dict]:
    """The real task store, in the shape ``todo_payload`` consumers read.

    ``todo_payload`` had exactly one producer: the dashboard branch that
    handles an external CLI's todo tool. On every other path -- the
    open-weights backend, the headless CLI -- it stayed empty, so each
    saved episode and every handoff brief told a fresh agent that
    nothing was outstanding while the store still held in_progress
    work. The task store is the list; this is how it reaches the brief.

    Returns [] on any failure — a save must never break on bookkeeping.
    """
    if not workspace:
        return []
    try:
        from .agent_tasks import get_store, resolve_session_scope
        tasks = get_store(Path(workspace)).list(
            session_id=resolve_session_scope(session_id), with_seq=True)
    except Exception:
        return []
    out: list[dict] = []
    for t in tasks or []:
        try:
            out.append({
                "id": t.get("id"),
                "seq": t.get("seq"),
                "subject": str(t.get("subject", "")),
                "status": str(t.get("status", "")),
                "blocked_reason": str(t.get("blocked_reason", "") or ""),
            })
        except Exception:
            continue
    return out


def _atomic_write_text(path: Path, text: str) -> None:
    """Write ``text`` to ``path`` atomically (temp file + ``os.replace``).

    Same pattern as ``memory_store._atomic_write``: a plain ``write_text``
    truncates the file first, so a crash mid-write (or a reader racing the
    writer — two dashboards can share one sessions dir) leaves a torn or
    empty session file. With replace, the file on disk is always either
    the complete old version or the complete new one.

    The transcript archive (``*.jsonl``) intentionally stays append-mode:
    appends can't be replaced atomically without rewriting the whole file,
    and its reader already skips a torn last line.
    """
    import tempfile
    fd, tmp_name = tempfile.mkstemp(
        prefix=f".{path.name}.", suffix=".tmp", dir=str(path.parent))
    tmp = Path(tmp_name)
    try:
        with os.fdopen(fd, "w", encoding="utf-8") as fh:
            fh.write(text)
        os.replace(tmp, path)
        _chmod_user_only(path)
    finally:
        if tmp.exists():
            try:
                tmp.unlink()
            except OSError:
                pass

# Legacy mode name migration
# Kept identical to the engine's table on purpose: when the two disagreed,
# the same saved session migrated differently depending on which one read
# it -- the engine knew `pipeline`, this one did not. See the engine's copy
# for why the multi-role pipelines were retired.
_LEGACY_MODE_MAP = {
    "default": "solo",
    "high_risk": "solo",
    "runtime_cluster": "solo",
    "release": "solo",
    "quick": "solo",
    "reviewed": "solo",
    "tdd": "solo",
    "cluster": "solo",
    "full": "solo",
    "pipeline": "solo",
}


def _migrate_mode(mode: str) -> str:
    return _LEGACY_MODE_MAP.get(mode, mode)


_SESSIONS_DIR = state_root() / "agent_sessions"


# The three directories below stay resolved per call, through
# ``Path.home()``, because tests redirect them by pointing ``Path.home``
# at a fixture root. Each accessor is split in two: a ``_path`` half that
# only names the directory, and the accessor proper that also creates it.
# The state-tree sweep walks the ``_path`` half — asking a creating
# accessor where a directory is would create it, and a machine that has
# never filed a handoff should not grow a ``handoffs/`` folder because
# something went looking for one.

def _transcript_archive_path() -> Path:
    return state_root() / "transcript_archive"


def _handoffs_path() -> Path:
    return state_root() / "handoffs"


def _bundles_path() -> Path:
    return state_root() / "bundles"


def _ensure_dir() -> Path:
    from .state_paths import ensure_dir
    _startup_maintenance()
    return ensure_dir(_SESSIONS_DIR)


def _startup_maintenance() -> None:
    """Run the one-shot state-tree sweep on this process's first state write.

    The sweep belongs at engine start, and this is the earliest point every
    entry point shares: the dashboard, the headless CLI, the scheduler
    daemon and a sub-agent host all reach the session store before they get
    anywhere. Hanging it off ``AgentEngine.__init__`` instead would leave
    the other three unswept.

    Guarded inside :func:`state_paths.run_startup_maintenance`, which is a
    no-op after its first call, so this stays cheap on the hot path.
    """
    try:
        from .state_paths import run_startup_maintenance
        run_startup_maintenance()
    except Exception:
        pass


# ---------------------------------------------------------------------------
# Single-writer guard — one live process per session id
# ---------------------------------------------------------------------------
#
# Two dashboards (or a dashboard + CLI) resuming the SAME session id used
# to silently clobber each other's saves turn-by-turn: last writer wins,
# the other's turns vanish on its next reload. A tiny per-session lock
# file (pid + timestamp) makes the second writer's save fail loudly
# instead of corrupting the first writer's history.

_LOCK_MAX_AGE_S = 3600.0   # locks older than 1h are stale regardless of pid


class SessionLockedError(RuntimeError):
    """Another live process holds the writer lock for this session.

    Raised by :func:`save_session` (via :func:`acquire_session_lock`)
    instead of overwriting a session another dashboard/CLI is actively
    writing. Callers that wrap saves in try/except surface it as a
    save-failed warning; the session file itself is left untouched.
    """

    def __init__(self, session_id: str, holder_pid: int) -> None:
        super().__init__(
            f"session '{session_id}' is locked by live pid {holder_pid}; "
            f"save skipped so two writers don't clobber each other")
        self.session_id = session_id
        self.holder_pid = holder_pid


def _lock_path(session_id: str) -> Path:
    return _SESSIONS_DIR / f"{session_id}.lock"


def _pid_alive(pid: int) -> bool:
    """True when ``pid`` is a live process (EPERM counts as alive)."""
    if pid <= 0:
        return False
    try:
        os.kill(pid, 0)
    except ProcessLookupError:
        return False
    except PermissionError:
        return True   # exists, owned by someone else
    except OSError:
        return False
    return True


def _claim_lock_file(path: Path, payload: str) -> bool:
    """Create ``path`` holding ``payload``, or report that it exists.

    Returns True when THIS call created the file, False when a file was
    already there. Never overwrites, and the file is never visible under
    its own name while incomplete.

    Written as a temp file and then ``os.link``-ed into place: link is
    atomic and fails with FileExistsError if the target exists, so the
    content is complete before any reader can see it. ``O_CREAT|O_EXCL``
    alone would also be an atomic claim, but it publishes an EMPTY file
    and fills it afterwards -- and a reader finding a lock with no pid in
    it treats it as stale and breaks it, which would hand the lock to two
    callers again by a different route. The fallback to O_EXCL is for a
    filesystem without hardlinks, where that narrower window is still
    better than no claim at all.

    This is the primitive the sessions directory needs rather than
    ``flock``: the directory is shared between login nodes over NFS,
    where advisory locks are unreliable and exclusive create is the one
    operation that is not.
    """
    import tempfile
    fd, tmp_name = tempfile.mkstemp(
        prefix=f".{path.name}.", suffix=".claim", dir=str(path.parent))
    try:
        with os.fdopen(fd, "w", encoding="utf-8") as fh:
            fh.write(payload)
        try:
            os.link(tmp_name, str(path))
            return True
        except FileExistsError:
            return False
        except OSError:
            try:
                fd2 = os.open(str(path),
                              os.O_CREAT | os.O_EXCL | os.O_WRONLY, 0o600)
            except FileExistsError:
                return False
            with os.fdopen(fd2, "w", encoding="utf-8") as fh:
                fh.write(payload)
            return True
    finally:
        try:
            os.unlink(tmp_name)
        except OSError:
            pass


def _read_lock(path: Path) -> tuple[int, float, str] | None:
    """``(pid, ts, host)`` from a lock file.

    None when the file is ABSENT, and ``(0, 0.0, "")`` when it is present
    but says nothing usable (truncated, corrupt, no pid). The difference
    decides whether the lock may be broken, so the two cannot share one
    answer: a file that is gone is evidence of another claimer, while a
    file nobody can own is evidence of a lock that is stale.
    """
    try:
        raw = path.read_text(encoding="utf-8")
    except FileNotFoundError:
        return None
    except OSError:
        return (0, 0.0, "")
    try:
        info = json.loads(raw)
        return (int(info.get("pid", 0) or 0),
                float(info.get("ts", 0) or 0),
                str(info.get("host", "") or ""))
    except (json.JSONDecodeError, TypeError, ValueError, AttributeError):
        return (0, 0.0, "")


#: How many times a stale lock may be broken before the attempt is given
#: up. Each pass costs one read; contention this persistent means somebody
#: else is claiming the same id, and refusing is the safe answer.
_LOCK_BREAK_ATTEMPTS = 3


def acquire_session_lock(session_id: str) -> Path:
    """Acquire or refresh the per-session single-writer lock.

    The lock file holds ``{"pid", "ts", "host"}``. Our own pid refreshes
    the timestamp. A DIFFERENT pid that is still alive and whose lock is
    younger than :data:`_LOCK_MAX_AGE_S` raises
    :class:`SessionLockedError`. Stale locks (dead pid, or older than 1h)
    are broken silently.

    The claim is ATOMIC. It used to read the file, decide, and then write
    -- so when the lock did not exist, every concurrent caller read "no
    holder", every one of them wrote, and every one of them returned
    holding it. Measured on this installation with 24 processes released
    by one barrier: 6 of 10 runs produced more than one holder (3 runs
    with two, 3 with three). Each extra holder is a writer that believes
    it alone may save the session, which is the clobbering this lock
    exists to prevent.

    A pid from another login node names nothing here, so a lock taken
    elsewhere is judged by age alone -- it cannot be checked, and must
    not be assumed dead.
    """
    d = _ensure_dir()
    p = d / f"{session_id}.lock"
    me = os.getpid()
    here = _this_host()

    def _payload() -> str:
        return _lock_payload(me, here)

    handed = _read_handover(session_id)
    if handed and handed["from"] == me and _pid_alive(handed["to"]):
        # This process handed the conversation to a reload's kernel. Its
        # saves stop here, whatever the lock file says at this instant.
        raise SessionLockedError(session_id, handed["to"])

    for _attempt in range(_LOCK_BREAK_ATTEMPTS):
        if _claim_lock_file(p, _payload()):
            return p
        # Something was there. Read it and decide.
        found = _read_lock(p)
        if found is None:
            # Gone between our claim and our read: somebody else is
            # claiming the same id right now. Retry the claim WITHOUT
            # breaking anything -- this was the residual race in the first
            # version of this function. Treating "I could not read it" as
            # "it is stale" let a loser unlink the winner's lock and take
            # it, so two callers held it again by a second route. Measured:
            # 4 of 10 runs at N=24 still produced two holders.
            continue
        holder, ts, holder_host = found
        elsewhere = bool(holder_host) and holder_host != here
        if holder == me and not elsewhere:
            # Ours already: refreshing the timestamp is not a claim, and
            # rewriting it in place is safe because we are the holder.
            _atomic_write_text(p, _payload())
            return p
        if (handed and handed["to"] == me and holder == handed["from"]
                and not elsewhere):
            # The previous holder refreshed its lock in the instant of the
            # handover; the handover record decides between the two.
            _atomic_write_text(p, _payload())
            return p
        if holder:
            fresh = (time.time() - ts) < _LOCK_MAX_AGE_S
            if fresh and (elsewhere or _pid_alive(holder)):
                raise SessionLockedError(session_id, holder)
        # Demonstrably stale: a dead pid on this host, a lock older than
        # an hour, or a file nobody can own. Break it and claim again.
        # Two breakers can both unlink, but only one link() then succeeds;
        # the loser comes back, finds the winner's fresh lock, and is
        # refused.
        try:
            os.unlink(p)
        except OSError:
            pass
    # Out of attempts: somebody re-took it on every pass, which is a live
    # holder by any useful definition.
    raise SessionLockedError(session_id, (_read_lock(p) or (0, 0.0, ""))[0])


def _this_host() -> str:
    try:
        import socket
        return (socket.gethostname() or "").strip()
    except Exception:
        return ""


def session_lock_holder(session_id: str) -> dict | None:
    """Who holds the writer lock for ``session_id``, without taking it.

    Returns ``{"pid": int, "host": str, "ts": float, "elsewhere": bool}``
    for a lock that :func:`acquire_session_lock` would honour, and None
    when the lock is absent, stale, or this process's own.

    The same three questions ``acquire_session_lock`` asks -- is the
    holder someone else, is the lock fresh, is the holder alive -- are
    asked here and nowhere else. A reader that needs to know BEFORE
    committing to a save (a dashboard deciding whether to open a
    conversation) previously had no way to ask, so it guessed from its own
    in-memory list of windows and could not see a holder in another
    process or on another node at all.
    """
    # Read through the same helper acquire_session_lock uses. A second
    # copy of "what does this file say" is a second answer that can
    # disagree with the first, and this function exists to agree with it.
    found = _read_lock(_lock_path(session_id))
    if found is None:
        return None
    holder, ts, holder_host = found
    if not holder:
        return None
    here = _this_host()
    elsewhere = bool(holder_host) and holder_host != here
    handed = _read_handover(session_id)
    if handed and not elsewhere:
        if handed["from"] == os.getpid() and _pid_alive(handed["to"]):
            return {"pid": handed["to"], "host": here, "ts": ts,
                    "elsewhere": False, "kernel": ""}
        if handed["to"] == os.getpid() and holder == handed["from"]:
            return None
    if holder == os.getpid() and not elsewhere:
        return None
    if (time.time() - ts) >= _LOCK_MAX_AGE_S:
        return None
    # A pid from another login node names nothing here: age is the only
    # judge available, and it has already been applied above.
    if not elsewhere and not _pid_alive(holder):
        return None
    return {"pid": holder, "host": holder_host, "ts": ts,
            "elsewhere": elsewhere,
            "kernel": _lock_field(_lock_path(session_id), "kernel")}


def release_session_lock(session_id: str) -> None:
    """Drop the lock if THIS process holds it. Best-effort, never raises."""
    p = _lock_path(session_id)
    try:
        info = json.loads(p.read_text(encoding="utf-8"))
        host = str(info.get("host", "") or "")
        if (int(info.get("pid", 0) or 0) == os.getpid()
                and (not host or host == _this_host())):
            p.unlink()
    except (OSError, json.JSONDecodeError, TypeError, ValueError):
        pass
    handed = _read_handover(session_id)
    if handed and handed["to"] == os.getpid():
        try:
            _handover_path(session_id).unlink()
        except OSError:
            pass


# ---------------------------------------------------------------------------
# Handing the lock to a reload
# ---------------------------------------------------------------------------
#
# A reload starts a new dashboard kernel while the server keeps the old one
# for the grace. The old one holds the conversation's lock and nobody is
# looking at it; the new one is where the person is. The lock carries the
# holder's kernel id (set_lock_identity) so the new kernel can ask the
# server's record whether that kernel still has a window
# (dashboard.window_state.may_take_over), and a handover record next to the
# lock names the two processes, so the old one stops saving even if it
# refreshed its lock in the same instant.

_LOCK_IDENTITY: dict[str, str] = {}


def set_lock_identity(**fields: str) -> None:
    """Fields every lock this process takes carries besides pid/ts/host.

    A dashboard kernel sets ``kernel=<its kernel id>``. Input: string
    fields; empty values are dropped. Output: none."""
    _LOCK_IDENTITY.clear()
    _LOCK_IDENTITY.update({k: str(v) for k, v in fields.items()
                           if k not in ("pid", "ts", "host") and v})


def _lock_payload(pid: int, host: str) -> str:
    return json.dumps({**_LOCK_IDENTITY, "pid": pid, "ts": time.time(),
                       "host": host})


def _lock_field(path: Path, name: str) -> str:
    try:
        info = json.loads(path.read_text(encoding="utf-8"))
        return str(info.get(name) or "") if isinstance(info, dict) else ""
    except (OSError, ValueError):
        return ""


def _handover_path(session_id: str) -> Path:
    return _SESSIONS_DIR / f"{session_id}.handover"


def _read_handover(session_id: str) -> dict | None:
    """``{"from": pid, "to": pid}`` of a handover on this host, or None."""
    try:
        info = json.loads(_handover_path(session_id).read_text(encoding="utf-8"))
        if str(info.get("host") or "") != _this_host():
            return None
        return {"from": int(info.get("from") or 0),
                "to": int(info.get("to") or 0)}
    except (OSError, ValueError, TypeError, AttributeError):
        return None


def take_over_session_lock(session_id: str, from_pid: int) -> bool:
    """Take the lock from ``from_pid``, a live holder on this host.

    Input: the session and the pid ``session_lock_holder`` reported. Output:
    True when this process now holds the lock. The caller decides WHETHER
    (dashboard.window_state.may_take_over); this only performs it. The
    handover record is written before the lock, so from the moment the lock
    names this process the old holder's ``acquire_session_lock`` refuses.
    Refuses (False) when the lock no longer names ``from_pid``, or names a
    holder on another host.
    """
    found = _read_lock(_lock_path(session_id))
    if not found or found[0] != int(from_pid) or int(from_pid) == os.getpid():
        return False
    here = _this_host()
    if found[2] and found[2] != here:
        return False
    try:
        _ensure_dir()
        _atomic_write_text(_handover_path(session_id), json.dumps({
            "from": int(from_pid), "to": os.getpid(), "host": here,
            "ts": time.time()}))
        _atomic_write_text(_lock_path(session_id),
                           _lock_payload(os.getpid(), here))
    except OSError:
        return False
    return True


# ---------------------------------------------------------------------------
# Mid-turn checkpoints — crash insurance inside a single long turn
# ---------------------------------------------------------------------------
#
# Full session saves happen only at turn boundaries, but one turn can run
# hundreds of tool rounds over hours. The engine writes this lightweight
# checkpoint (throttled, best-effort) during the tool loop and clears it
# at normal turn end — so a ``<sid>.turn.json`` left on disk is proof of
# an unclean process death, and feeds a recovery note on the next load.


def _turn_checkpoint_path(session_id: str) -> Path:
    return _SESSIONS_DIR / f"{session_id}.turn.json"


#: The supervisor's liveness record. It lives in the sessions directory on
#: purpose: that directory is what a login node and a compute node both
#: reach, so `delfin-agent durable status` on one can read what the service
#: on the other wrote. It is NOT a session.
SUPERVISOR_HEARTBEAT_FILE = "supervisor_heartbeat.json"

#: Every file in the sessions directory that is not a stored session. The
#: list lives with the DIRECTORY rather than with each writer, because the
#: readers are what must skip them -- five of them enumerate this directory
#: and four carried their own copy of the answer (two carried none at all),
#: which is how the heartbeat record came to be listed as a saved session
#: the moment it acquired a producer.
_NOT_A_SESSION_NAMES = frozenset({SUPERVISOR_HEARTBEAT_FILE})
_NOT_A_SESSION_SUFFIXES = (".turn.json",)


def is_shared_record(path: "str | Path") -> bool:
    """Whether a file in the sessions directory belongs to another writer.

    Input: a path or name. Output: True for a record that is not this
    directory's own content and must survive a prune.
    """
    return Path(path).name in _NOT_A_SESSION_NAMES


def is_session_file(path: "str | Path") -> bool:
    """Whether a file in the sessions directory is a stored session.

    Input: a path or name. Output: True only for a session save.
    Semantics: a mid-turn checkpoint (``<sid>.turn.json``) and the shared
    records above live in the same directory and are not sessions.

    Not the same question as "may this be pruned": a stale checkpoint is
    garbage that ``cleanup_old_sessions`` must remove, and asking THIS
    predicate there made the prune keep every checkpoint for good --
    caught by test_cleanup_old_sessions_prunes_stale_checkpoints, which
    is why the two questions are two functions.
    """
    name = Path(path).name
    if not name.endswith(".json"):
        return False
    if is_shared_record(name):
        return False
    return not name.endswith(_NOT_A_SESSION_SUFFIXES)


def _redact_checkpoint(data: dict[str, Any]) -> dict[str, Any]:
    """Run the secret redactor over every string a checkpoint carries.

    The checkpoint is written from inside the tool loop, and the output
    guard runs at the END of the turn — so the partial answer reaches disk
    before anything has looked at it. That is only half the problem: on the
    next start :func:`consume_crash_recovery_note` appends the partial
    straight into the message list, where it re-enters the model context
    and the next session save. Redacting here guards the disk and the
    replay with one call, which is why it belongs in the writer rather than
    at either use site.

    Best-effort: a checkpoint that fails to save costs a crashed turn's
    progress, so a broken redactor must not stop the write.
    """
    try:
        from .output_guard import _redact_secrets
    except Exception:
        return data
    findings: list = []

    def _walk(value: Any) -> Any:
        if isinstance(value, str):
            try:
                return _redact_secrets(value, findings)
            except Exception:
                return value
        if isinstance(value, dict):
            return {k: _walk(v) for k, v in value.items()}
        if isinstance(value, list):
            return [_walk(v) for v in value]
        return value

    try:
        return _walk(data)
    except Exception:
        return data


def save_turn_checkpoint(session_id: str, payload: dict[str, Any]) -> Path | None:
    """Atomically persist a lightweight mid-turn checkpoint.

    ``payload`` should stay cheap: the turn's user message, the partial
    response text so far, the tool-call count and a timestamp. Returns
    the checkpoint path, or ``None`` when there is no session id or the
    write failed (callers treat this as best-effort).

    The payload is redacted here — see :func:`_redact_checkpoint`.
    """
    if not session_id:
        return None
    _ensure_dir()
    data = _redact_checkpoint(dict(payload or {}))
    data.setdefault("ts", time.time())
    data["session_id"] = session_id
    p = _turn_checkpoint_path(session_id)
    try:
        _atomic_write_text(p, json.dumps(data, ensure_ascii=False))
    except OSError:
        return None
    return p


def load_turn_checkpoint(session_id: str) -> dict[str, Any] | None:
    """Return the mid-turn checkpoint dict, or ``None`` if absent/corrupt."""
    if not session_id:
        return None
    p = _turn_checkpoint_path(session_id)
    if not p.exists():
        return None
    try:
        return json.loads(p.read_text(encoding="utf-8"))
    except (OSError, json.JSONDecodeError):
        return None


def clear_turn_checkpoint(session_id: str) -> bool:
    """Remove the mid-turn checkpoint. True if a file was removed."""
    if not session_id:
        return False
    p = _turn_checkpoint_path(session_id)
    try:
        if p.exists():
            p.unlink()
            return True
    except OSError:
        pass
    return False


def consume_crash_recovery_note(session_id: str) -> str | None:
    """One-shot: turn a surviving mid-turn checkpoint into a recovery note.

    Called on session load. If a checkpoint exists AND is newer than the
    session's last full save, the previous process died mid-turn — build
    the "[recovered] ..." note (interrupted task, tool-call count, the
    partial answer) for injection into the restored conversation. The
    checkpoint is cleared in every case (stale ones silently), so the
    note fires exactly once. Returns ``None`` when there is nothing to
    recover.
    """
    ck = load_turn_checkpoint(session_id)
    saved_at = 0.0
    saved = load_session(session_id)
    if saved:
        try:
            saved_at = float(saved.get("updated_at", 0) or 0)
        except (TypeError, ValueError):
            saved_at = 0.0

    # The chain offer is NOT checkpoint-dependent (live run 2, operator,
    # 2026-11-15): a crash before the first turn checkpoint, or a session
    # closed normally whose chain a SLURM kill later hit, must still get
    # the offer on resume.  It is built once per resume, here — with or
    # without a crash note (never twice).
    try:
        chains = _render_chain_offer(
            session_id,
            workspace=_session_record_workspace(session_id) or os.getcwd(),
        )
    except Exception as exc:
        import logging as _logging
        # The session id is not logged: it is a credential-like handle
        # (anyone holding it can resume the session).
        _logging.getLogger(__name__).warning(
            "chain offer skipped on resume: %s", exc)
        chains = None

    if not ck:
        # Live run 2: no surviving checkpoint does NOT mean nothing to
        # recover — the chain offer alone is the note (or None when the
        # session has no unfinished chains: no chain text at all, JC2
        # target 3).
        return chains

    clear_turn_checkpoint(session_id)
    try:
        ck_ts = float(ck.get("ts", 0) or 0)
    except (TypeError, ValueError):
        ck_ts = 0.0
    if ck_ts <= saved_at:
        # Stale — a full save landed after this checkpoint: no
        # "[recovered]" note, but the chain offer was already built and
        # is checkpoint-independent (live run 2/3, operator 2026-11-15)
        # — a stale checkpoint with an unfinished chain still offers.
        return chains
    user_msg = str(ck.get("user_message", "") or "").strip()
    n_tools = int(ck.get("tool_calls", 0) or 0)
    partial = str(ck.get("partial_response", "") or "").strip()
    note = (
        "[recovered] The previous session ended mid-turn while working on: "
        f"{user_msg or '(unknown task)'}. Partial progress ({n_tools} tool "
        "calls, partial answer below) was not committed — verify state "
        "before continuing."
    )
    if partial:
        note += "\n\n" + partial
    # The step journal says which call was in flight when the process
    # died: a started step without a recorded result may or may not have
    # run. Best-effort, like the note itself.
    try:
        from . import step_journal
        steps = step_journal.render_resume_note(session_id)
    except Exception:
        steps = None
    if steps:
        note += "\n\n" + steps
    # The chain offer was already built above (checkpoint-independent).
    if chains:
        note += "\n\n" + chains
    return note


def _session_record_workspace(session_id: str) -> str | None:
    """The workspace the session record holds ("" / None when absent).

    The agent-service restore runs in a service process whose cwd is
    the service dir, not the workspace — the session file is the only
    place the workspace survives the original process (live-run A,
    operator A review of ee05dc9e1).
    """
    try:
        rec = load_session(session_id) or {}
    except Exception:
        return None
    ws = rec.get("workspace") or ""
    return str(ws) or None


def _render_chain_offer(session_id: str, workspace: str | Path | None = None) -> str | None:
    """The unfinished-chains offer for ONE agent session, or None.

    Facts only (JC2 target 3): only chains the index records for THIS
    session id (a chain started outside an agent session is never
    offered to one); a chain whose state file is gone or fully finished
    is not offered; per chain the name, work dir, one status line per
    unfinished step and the exact resume command; the text says the
    chain is NOT resumed automatically and the agent must ask the user
    first.  The index is a pointer: every state comes from the chain's
    own chain_state.json.  A session with no unfinished chains gets no
    chain text at all.

    Live-run A finding (operator, 2026-11-14): a chain started through
    bash inside the agent sandbox cannot write the per-user index (HOME
    is read-only there), so the offer ALSO scans *workspace* — the
    workspace root and its DIRECT subdirectories only, never a tree
    walk — for chain_state.json with unfinished steps.  A chain in this
    session's workspace belongs to this session's offer; the index
    stays the source for chains outside the workspace.  The scan dedupes
    against the index by work dir.
    """
    from delfin.tools import chain_index

    entries = chain_index.load(agent_session_id=session_id)
    scanned = _scan_workspace_chains(workspace)
    # dedupe: an indexed chain whose work dir the scan also finds appears
    # once (the index entry wins — it carries the session binding)
    seen_dirs = {str(Path(e.get("work_dir") or "").resolve())
                 for e in entries if e.get("work_dir")}
    for wd, ch in scanned:
        if str(Path(wd).resolve()) in seen_dirs:
            continue
        entries.append({"work_dir": str(wd)})

    lines: list[str] = []
    for e in entries:
        wd = e.get("work_dir") or ""
        state_file = Path(wd) / "chain_state.json" if wd else None
        if not state_file or not state_file.is_file():
            continue  # gone — a fact that offers nothing
        try:
            from delfin.tools import chain_state
            chain = chain_state.ChainState.load(state_file)
        except Exception as exc:  # noqa: BLE001 - a fact, reported small
            import logging as _logging
            _logging.getLogger(__name__).warning(
                "chain offer: state file %s unreadable (%s)", state_file, exc)
            continue
        if chain.steps and all(s.state == "finished" for s in chain.steps):
            continue  # fully finished — nothing to resume
        unfinished = [s for s in chain.steps if s.state != "finished"]
        if not unfinished:
            continue
        lines.append(f"  chain '{chain.name}' — work dir: {wd}")
        still_running = False
        for s in unfinished:
            line = f"    step '{s.name}' ({s.tool}): {s.state}"
            # JC3: say whether the step's process still runs.  Live run 4
            # of JC2: the restarted agent read an interrupted ORCA run's
            # temporary files as "actively running".
            from delfin.tools import chain_liveness

            alive, why = chain_liveness.runner_liveness(s)
            if why:
                line += f" — {why}"
            still_running = still_running or alive == chain_liveness.RUNNING
            if s.error:
                line += f" — {s.error}"
            lines.append(line)
        if still_running:
            lines.append(
                "    still running — do NOT resume it while it runs; "
                "check again later")
        else:
            lines.append(
                f"    resume with: delfin chain resume {wd}  (NOT resumed "
                "automatically — ask the user first)")
    if not lines:
        return None
    return (
        "[unfinished chains] This session started calculation chains "
        "that are not finished (files an interrupted step left behind, "
        "such as ORCA temporary files or a partial output, do not mean "
        "it is still running — the lines below say whether it is):"
        "\n" + "\n".join(lines)
    )


def _scan_workspace_chains(
    workspace: str | Path | None,
) -> list[tuple[Path, Any]]:
    """Unfinished chains found in the session workspace — bounded scan.

    Only the workspace root and its DIRECT subdirectories are stat'ed
    (live-run A: the sandbox makes HOME read-only, so a chain started
    through bash is never indexed; it lives in the workspace).  This is
    NOT a tree walk: a chain_state.json deeper than one level down is
    not found here (pinned by test).  Symlinks are not followed.  Any
    error yields nothing — the offer is best-effort by design.
    """
    if not workspace:
        return []
    results: list[tuple[Path, "chain_state.ChainState"]] = []
    try:
        root = Path(workspace).expanduser().resolve()
    except (OSError, RuntimeError, ValueError) as exc:
        import logging as _logging
        _logging.getLogger(__name__).warning(
            "chain offer: workspace %s unusable (%s)", workspace, exc)
        return []
    if not root.is_dir():
        return []
    for candidate in [root, *sorted(root.iterdir())]:
        if candidate.is_symlink() or not candidate.is_dir():
            continue
        state_file = candidate / "chain_state.json"
        if not state_file.is_file():
            continue
        try:
            from delfin.tools import chain_state
            chain = chain_state.ChainState.load(state_file)
        except Exception as exc:  # noqa: BLE001 - a fact, reported small
            import logging as _logging
            _logging.getLogger(__name__).warning(
                "chain offer: state file %s unreadable (%s)", state_file, exc)
            continue
        unfinished = [s for s in chain.steps if s.state != "finished"]
        if chain.steps and not unfinished:
            continue  # fully finished — nothing to resume
        if not chain.steps:
            continue
        results.append((candidate, chain))
    return results


def _transcript_archive_dir() -> Path:
    """Directory where full pre-compaction transcripts are archived so
    long sessions never truly lose information — the user can scroll
    back even after the in-memory ``messages`` list was compacted."""
    from .state_paths import ensure_dir
    return ensure_dir(_transcript_archive_path())


def archive_pre_compaction_transcript(
    session_id: str,
    messages: list[dict[str, Any]],
    *,
    info: dict[str, Any] | None = None,
) -> Path:
    """Persist the full pre-compaction conversation to JSONL so the user
    can browse it later (e.g. via /session archive ls). Returns the
    archive file path.

    The file is append-only: every compaction in a session adds a new
    record block at the end with ``info`` (msg count, tokens saved,
    timestamp). Cheap to read tail-first; safe to leave for months.
    """
    if not session_id:
        return Path(os.devnull)
    d = _transcript_archive_dir()
    p = d / f"{session_id}.jsonl"
    rec = {
        "compacted_at": time.time(),
        "n_messages": len(messages),
        "info": info or {},
        "messages": [
            {
                "role": m.get("role", ""),
                "content": (m.get("content", "") if isinstance(m.get("content"), str)
                            else json.dumps(m.get("content"), ensure_ascii=False)),
            }
            for m in messages
        ],
    }
    try:
        with p.open("a", encoding="utf-8") as f:
            f.write(json.dumps(rec, ensure_ascii=False) + "\n")
        _chmod_user_only(p)
    except OSError:
        return Path(os.devnull)
    return p


def list_transcript_archives() -> list[dict[str, Any]]:
    """Return one record per archived session: session_id, size, mtime,
    n_compaction_records (one line per compaction event)."""
    d = _transcript_archive_dir()
    out: list[dict[str, Any]] = []
    for p in d.glob("*.jsonl"):
        try:
            stat = p.stat()
            n_lines = sum(1 for _ in p.open("r", encoding="utf-8"))
        except OSError:
            continue
        out.append({
            "session_id": p.stem,
            "path": str(p),
            "bytes": stat.st_size,
            "mtime": stat.st_mtime,
            "compactions": n_lines,
        })
    out.sort(key=lambda r: r["mtime"], reverse=True)
    return out


def load_transcript_archive(session_id: str) -> list[dict[str, Any]]:
    """Return every compaction record in order (oldest → newest) for the
    given session. Each record contains the messages snapshot at that
    compaction. Empty list when no archive exists."""
    if not session_id:
        return []
    p = _transcript_archive_dir() / f"{session_id}.jsonl"
    if not p.exists():
        return []
    out: list[dict[str, Any]] = []
    try:
        for line in p.read_text(encoding="utf-8").splitlines():
            line = line.strip()
            if not line:
                continue
            try:
                out.append(json.loads(line))
            except json.JSONDecodeError:
                continue
    except OSError:
        return []
    return out


# ---------------------------------------------------------------------------
# Lossless elision store — full originals of in-place-trimmed message bodies
# ---------------------------------------------------------------------------
#
# The compaction ladder's sliding-window trim and hard-clear stages mutate
# message content IN PLACE; unlike the summary path they never archived the
# original, so the dropped middle was gone for good. Every destructive
# in-place edit now first appends the full original body here, keyed by a
# short ref id that the replacement marker carries, so history_search /
# history_get('elided:<ref>') can page the text back in.

# Documented cap: at most this many elision records are kept per session;
# once exceeded the OLDEST records are dropped (newest always survive).
_ELIDED_CAP = 2000


def elided_store_path(session_id: str) -> Path:
    """Path of the per-session elided-content JSONL (may not exist yet)."""
    return _SESSIONS_DIR / f"{session_id}.elided.jsonl"


def _enforce_elided_cap(path: Path, cap: int | None = None) -> None:
    """Drop the oldest records once the store exceeds the cap.

    Single streaming pass with a bounded tail buffer; the rewrite is
    atomic (temp file + replace) so a crash never tears the store.
    ``cap`` defaults to the module-level :data:`_ELIDED_CAP` at call time
    so tests can shrink it.

    Best-effort stays right — a failed cap enforcement must never break
    the append that triggered it — but a failing REWRITE after a
    successful read is no longer silent: every caller believes the cap
    is enforced, and an unbounded store would grow forever with nothing
    anywhere saying so. The store is left whole either way.
    """
    import logging
    if cap is None:
        cap = _ELIDED_CAP
    try:
        from collections import deque
        tail: deque[str] = deque(maxlen=max(1, int(cap)))
        total = 0
        with path.open("r", encoding="utf-8", errors="replace") as fh:
            for line in fh:
                total += 1
                tail.append(line)
        if total > len(tail):
            text = "".join(tail)
            if text and not text.endswith("\n"):
                text += "\n"
            _atomic_write_text(path, text)
    except OSError as exc:
        logging.getLogger(__name__).warning(
            "elided store cap enforcement failed (%s): %s — the store "
            "keeps growing past %s records", type(exc).__name__, exc, cap)


def append_elided_record(
    session_id: str,
    *,
    index: int,
    role: str,
    content: str,
    reason: str = "",
) -> str | None:
    """Append one lossless-elision record; returns its short ref id.

    Record fields: ``ref`` (short id the trim marker carries), ``ts``,
    ``index`` (live message index at elision time), ``role``, ``reason``
    (which compaction stage elided it), ``content`` (the FULL original).

    Same append-mode pattern as the transcript archive: single-line
    appends, and the readers skip torn lines. Best-effort by contract —
    any failure returns ``None`` and the caller keeps a plain marker, so
    a broken store can never break compaction.
    """
    if not session_id:
        return None
    import uuid
    ref = uuid.uuid4().hex[:8]
    rec = {
        "ref": ref,
        "ts": time.time(),
        "index": int(index),
        "role": str(role or ""),
        "reason": str(reason or ""),
        "content": content if isinstance(content, str) else str(content),
    }
    _ensure_dir()
    p = elided_store_path(session_id)
    try:
        with p.open("a", encoding="utf-8") as f:
            f.write(json.dumps(rec, ensure_ascii=False) + "\n")
        _chmod_user_only(p)
        _enforce_elided_cap(p)
    except OSError:
        return None
    return ref


def load_elided_record(session_id: str, ref: str) -> dict[str, Any] | None:
    """Resolve one elision record by its ref id (newest wins on duplicate).

    Returns the record dict or ``None`` when the store or ref is missing;
    torn/corrupt lines are skipped. Never raises on OS errors.
    """
    if not session_id or not ref:
        return None
    p = elided_store_path(session_id)
    if not p.is_file():
        return None
    found: dict[str, Any] | None = None
    try:
        with p.open("r", encoding="utf-8", errors="replace") as fh:
            for line in fh:
                line = line.strip()
                if not line:
                    continue
                try:
                    rec = json.loads(line)
                except json.JSONDecodeError:
                    continue
                if isinstance(rec, dict) and rec.get("ref") == ref:
                    found = rec
    except OSError:
        return None
    return found


# The headers the compactions write, repeated here (engine and
# in_turn_compaction import this module); a test pins each to its writer.
_SUMMARY_MARKER = "[Conversation summary — older messages compacted]"
_IN_TURN_SUMMARY_MARKER = (
    "[Conversation summary — earlier rounds of this turn compacted]")
_WORKING_STATE_HEADER = (
    "[Working state — session recap, rebuilt at each compaction]")
# working_state._MAX_BLOCK_CHARS plus its trim marker: the farthest the
# summary marker can sit behind a block the compaction wrote.
_WORKING_STATE_MAX_CHARS = 2200 + len("\n... [working state trimmed]\n") + 1


def _begins_with_compaction_summary(first) -> bool:
    """Whether a history's first message is a compaction's summary.

    Input: the first message's content (a string, or a list of blocks whose
    first text block is read). Output: True when it starts with the summary
    marker ``AgentEngine._compact_history`` or the in-turn compaction
    writes, or when it starts with the working-state header and the summary
    marker opens a line within the block's size ceiling after it -- the
    compaction composes the block AHEAD of the summary.

    Semantics: exact markers, at the positions the writers use. The former
    test, a ``"[Conversation summary"`` prefix, missed every compaction
    that had a working-state block, so a save without the compaction record
    kept the long history and appended the compacted one. A marker quoted
    later in a message, or after more text than a block can hold, is not a
    compaction. Cost: two prefix tests and one bounded find.
    """
    if isinstance(first, list):
        first = next((b.get("text") for b in first
                      if isinstance(b, dict) and isinstance(b.get("text"), str)),
                     "")
    if not isinstance(first, str):
        return False
    if first.startswith((_SUMMARY_MARKER, _IN_TURN_SUMMARY_MARKER)):
        return True
    if not first.startswith(_WORKING_STATE_HEADER):
        return False
    at = first.find("\n" + _SUMMARY_MARKER + "\n", len(_WORKING_STATE_HEADER),
                    _WORKING_STATE_MAX_CHARS + len(_SUMMARY_MARKER) + 2)
    return at >= 0


def _user_turns(messages) -> int:
    return sum(1 for m in messages or []
               if isinstance(m, dict) and m.get("role") == "user")


# repl._FRESH_CONTEXT_MARKER; repeated here because repl imports this module.
_FRESH_PREFIX = "[Fresh context — full history cut at the token budget]"


def _fresh_start_since(session_id: str, first, stored_file: Path) -> bool:
    """Whether the engine started fresh after ``stored_file`` was written.

    Input: the first message's content of the history about to be saved
    and the stored session file. Output: True when that content starts
    with the fresh-context marker AND the transcript archive holds a
    ``fresh_restart`` record written after the stored file.

    Semantics: a fresh start (``prepare_fresh_turn`` / ``run_turn`` with
    the context over the model's window) archives the history and keeps
    the fused prompt; that shorter history is the one the model works
    with from then on. Keeping the stored one instead would put the
    session over the window at every resume. Both signals are required:
    the marker is plain text a message could carry, the archive record is
    what makes the cut history recoverable. When the archive write failed
    the stored history is kept, and the next turn starts fresh again --
    no history is lost, one turn pays the cut twice. Cost: one read of the
    session's archive file, only on a save that shortens the history.
    """
    if isinstance(first, list):
        first = next((b.get("text") for b in first
                      if isinstance(b, dict) and isinstance(b.get("text"), str)),
                     "")
    if not isinstance(first, str) or not first.startswith(_FRESH_PREFIX):
        return False
    try:
        stored_at = stored_file.stat().st_mtime
    except OSError:
        return False
    for rec in reversed(load_transcript_archive(session_id)):
        if ((rec.get("info") or {}).get("kind") == "fresh_restart"
                and float(rec.get("compacted_at") or 0) >= stored_at):
            return True
    return False


def _keep_engine_history(session_id: str, engine_messages, chat_messages,
                         last_compaction_info):
    """The engine history to save, never silently shorter than the stored one.

    A save writes what the engine holds at that moment. When an engine was
    rebuilt without its history (a dashboard session after a reload, a
    model switch whose hand-over was lost), that is one message, and the
    save replaced a session's whole history with it; every later resume
    then restored that one message while the transcript still showed
    everything (2026-10-14: 902 transcript entries, 1 engine message).

    A shorter history is legitimate in three cases, and only these: the
    engine compacted (its history starts with the summary, or the
    compaction record changed), the transcript was cleared with it (a new
    cycle), or the drop is the size the sliding window takes. Anything
    else keeps the stored history and appends what is new; the file as it
    was is kept beside it. Returns ``(messages, kept_note_or_None)``.
    """
    new = list(engine_messages or [])
    try:
        stored_file = _SESSIONS_DIR / f"{session_id}.json"
        if not stored_file.exists():
            return new, None
        stored = json.loads(stored_file.read_text(encoding="utf-8"))
    except Exception:
        return new, None
    old = stored.get("engine_messages") or []
    if not isinstance(old, list) or len(new) >= len(old):
        return new, None
    first = new[0].get("content") if new and isinstance(new[0], dict) else ""
    if _begins_with_compaction_summary(first):
        return new, None
    if _fresh_start_since(session_id, first, stored_file):
        return new, None
    if (last_compaction_info or None) != (stored.get("last_compaction_info") or None):
        return new, None
    if len(chat_messages or []) < len(stored.get("chat_messages") or []):
        return new, None
    if len(new) * 2 >= len(old) and _user_turns(new) * 2 >= _user_turns(old):
        return new, None                      # a sliding-window trim
    tail = old[-len(new) - 4:] if new else []
    seen = {(m.get("role"), json.dumps(m.get("content"), sort_keys=True,
                                        ensure_ascii=False, default=str))
            for m in tail if isinstance(m, dict)}
    added = [m for m in new if not isinstance(m, dict)
             or (m.get("role"), json.dumps(m.get("content"), sort_keys=True,
                                           ensure_ascii=False, default=str))
             not in seen]
    kept_aside = stored_file.with_name(
        f"{stored_file.name}.history-kept-{int(time.time())}")
    try:
        _atomic_write_text(kept_aside, stored_file.read_text(encoding="utf-8"))
    except OSError:
        pass
    # Counts only: the caller logs them, and nothing of the messages'
    # content may reach a log line (CodeQL alert 59).
    return old + added, (len(old), len(new), len(added))


def save_session(
    session_id: str,
    *,
    mode: str = "quick",
    role_index: int = 0,
    route: list[str] | None = None,
    role_outputs: dict[str, str] | None = None,
    chat_messages: list[dict[str, Any]] | None = None,
    cycle_history: list[dict[str, Any]] | None = None,
    engine_messages: list[dict[str, Any]] | None = None,
    token_usage: dict[str, int] | None = None,
    cost_usd: float = 0.0,
    title: str = "",
    # Which person this session belongs to (people mode: one workspace,
    # one person). A label, not a boundary: nothing enforces or trusts it
    # yet — per-person isolation is enforced in later steps of the plan,
    # and a reader must not mistake this field for that protection. The
    # API key that proves the person is attached by the egress proxy and
    # never reaches the record.
    person: str = "",
    # Long-session extras (all optional, ignored if backend doesn't pass)
    perm_profile: str = "",
    provider: str = "",
    model: str = "",
    effort: str = "",
    active_gate: dict[str, Any] | None = None,
    last_compaction_info: dict[str, Any] | None = None,
    subagent_calls: list[dict[str, Any]] | None = None,
    pending_plan_body: str = "",
    todo_payload: list[dict[str, Any]] | None = None,
    transcript_archive_path: str = "",
    workspace: str = "",
    # Engine state the exporter already produces. Without these two a
    # resumed session forgets the directory it was pinned to, and the
    # context estimator loses its floor — so the window bar reads far
    # emptier than the conversation actually is, until the next turn
    # re-establishes it from the provider.
    project_dir: str = "",
    last_input_tokens: int = 0,
    # Size of the system prompt that drove the last turn. The prompt text
    # itself stays in the process (it carries the injected memory); the
    # estimate only needs its length, and without it a resumed session
    # counts the prompt as nothing.
    system_prompt_chars: int = 0,
    # What stands in for the history a long session has already trimmed
    # away. Dropping these on save means a resumed session keeps the
    # messages it still has and loses the condensed memory of the ones it
    # does not — the part that cannot be reconstructed from anything.
    compaction_summaries: dict[str, Any] | None = None,
    # The ledgers the grounding guards judge against. Without them a
    # resumed session runs the guards in their enforcing branch against an
    # empty record, and corrects the agent for restating what it verified
    # before the save.
    evidence: dict[str, Any] | None = None,
    # Everything else the engine's exporter produces, persisted verbatim.
    # The headless path forwards ``export_state()`` wholesale; without a
    # catch-all here, a field added to the exporter would raise TypeError
    # inside a best-effort save and the whole session would silently not be
    # written. Persisting it unrecognised is strictly better than losing it,
    # and the restore side reads the file by key.
    **extra: Any,
) -> Path:
    """Save a session to disk.

    Parameters
    ----------
    session_id : str
        The CLI session ID (used as filename).
    mode : str
        Active DELFIN_AGENT_LITE mode.
    role_index : int
        Current role index in the route.
    route : list[str]
        The mode's role route.
    role_outputs : dict
        Collected outputs from completed roles.
    chat_messages : list
        The UI chat messages (user/assistant/system with role_label).
    cycle_history : list
        Recent gate / handoff / retry events for the Cycle Inspector.
    engine_messages : list
        The engine's conversation messages (role + content).
    token_usage : dict
        ``{"input": N, "output": N}``.
    cost_usd : float
        Accumulated cost.
    title : str
        Short description (auto-generated from first user message if empty).
    person : str
        The person this session belongs to; ``""`` when there is none
        (the default, and what every pre-existing record reads back as).
        A label, not a boundary — enforcement is a later step.

    Returns
    -------
    Path
        Path to the saved session file.

    Raises
    ------
    SessionLockedError
        When another live process holds this session's writer lock —
        the save is skipped entirely so two writers on the same session
        id can't silently clobber each other.
    """
    if not session_id:
        return Path(os.devnull)

    d = _ensure_dir()

    # Single-writer guard: acquire/refresh our lock, or bail loudly if a
    # different live process is writing this session id right now.
    acquire_session_lock(session_id)

    # Auto-title from first user message
    if not title and chat_messages:
        from delfin.agent.repl_commands import looks_like_command
        for msg in chat_messages:
            if msg.get("role") == "user":
                text = msg.get("content", "")
                if looks_like_command(text):
                    # A builtin command as the first line (/sync, /status,
                    # /mode plan, ...) is not the session's name; the next
                    # real user prompt names it instead.
                    continue
                title = text[:80].replace("\n", " ").strip()
                if len(text) > 80:
                    title += "..."
                break

    engine_messages, _history_kept = _keep_engine_history(
        session_id, engine_messages, chat_messages, last_compaction_info)
    if _history_kept:
        import logging
        _stored, _offered, _added = (int(n) for n in _history_kept)
        logging.getLogger(__name__).warning(
            "engine history kept: a save would have replaced %d messages "
            "by %d with no compaction and no new cycle; kept the stored "
            "history and appended %d", _stored, _offered, _added)

    data = {
        # Unrecognised exporter keys first, so a named parameter always
        # wins over a same-named passthrough. Anything that would not
        # survive json.dumps is dropped here rather than taking the whole
        # save down with it.
        **{str(k): v for k, v in (extra or {}).items()
           if not str(k).startswith("_") and _is_json_safe(v)},
        "schema_version": SESSION_SCHEMA_VERSION,
        "session_id": session_id,
        "mode": mode,
        "role_index": role_index,
        "route": route or [],
        "role_outputs": role_outputs or {},
        "chat_messages": chat_messages or [],
        "cycle_history": cycle_history or [],
        "engine_messages": engine_messages or [],
        "token_usage": token_usage or {"input": 0, "output": 0},
        "cost_usd": cost_usd,
        "title": title,
        "updated_at": time.time(),
        # The directory this session worked in. Sessions are listed and
        # resumed per workspace: a session started elsewhere must not be
        # offered — let alone loaded — in another project's dashboard.
        "workspace": str(workspace or ""),
        # Long-session state (only persisted when callers pass it)
        "perm_profile": perm_profile or "",
        "provider": provider or "",
        "model": model or "",
        "person": person or "",
        # Identity of the process that wrote this record: pid, the
        # start fingerprint that keeps the number honest (a pid alone
        # names nothing, the system hands it out again), the host it
        # ran on, and when it was last seen. Set on every save, never
        # guessed at creation time. Host is the bare hostname -- it
        # must be comparable across nodes, and it carries no home
        # path or account name.
        "pid": os.getpid(),
        "proc_start": proc_identity.process_start(os.getpid()),
        "host": _this_host(),
        "heartbeat_at": time.time(),
        "effort": effort or "",
        "active_gate": active_gate or None,
        "last_compaction_info": last_compaction_info or None,
        "subagent_calls": subagent_calls or [],
        "pending_plan_body": pending_plan_body or "",
        # Fall back to the real task store when the caller passes nothing:
        # only one of the several save paths ever had a payload to pass,
        # and the two consumers ("Open items" in the handoff brief and in
        # the episode) read this key and nothing else.
        "todo_payload": (todo_payload
                         or tasks_as_todo_payload(workspace, session_id)),
        "transcript_archive_path": transcript_archive_path or "",
        "project_dir": str(project_dir or ""),
        "last_input_tokens": int(last_input_tokens or 0),
        "system_prompt_chars": int(system_prompt_chars or 0),
        "evidence": dict(evidence or {}),
        "compaction_summaries": compaction_summaries or {},
    }

    # Set created_at only on first save. The read that feeds it is a WRITER
    # read: its result lands straight back on this same file, so a torn
    # record must not be read as 'empty' and written over. ``read_json_for_write``
    # keeps a damaged file aside and names it; the new session is still stored,
    # and the loss is reported rather than silent.
    filepath = d / f"{session_id}.json"
    existing, moved = _state_file.read_json_for_write(filepath, default=None)
    if isinstance(existing, dict):
        data["created_at"] = existing.get("created_at", data["updated_at"])
        # The "already announced" mark of a pending plan survives a
        # save of the same plan, and only that.
        mark = existing.get("pending_plan_noticed")
        if mark and mark == _plan_mark(data.get("pending_plan_body")):
            data["pending_plan_noticed"] = mark
    else:
        data["created_at"] = data["updated_at"]

    _atomic_write_text(filepath, json.dumps(data, ensure_ascii=False, indent=1))
    if moved is not None:
        import logging
        # Deliberately names NO file. Both names carry the session id, and
        # a session id resumes a session -- CodeQL traces it from a source
        # it classifies as a secret and reports this as clear-text logging
        # of sensitive data (py/clear-text-logging-sensitive-data, two high
        # alerts on the pull request that introduced this line). A log is
        # read by more people, and kept longer, than the directory it talks
        # about.
        #
        # The DIRECTORY is named instead, which holds no id and is what a
        # reader of a log can act on: the kept file is in there, beside the
        # record, under its own name. (An earlier version of this line
        # pointed at the Settings diagnosis instead. That was wrong: the
        # doctor's scan for *.unreadable-* files is not recursive and this
        # directory is a level below the state root, so it would have
        # promised a listing that does not happen.)
        logging.getLogger(__name__).warning(
            "a session record in %s could not be read; it was moved aside "
            "there under a dated name and a fresh session was stored. "
            "Whatever that record still held is in the file kept aside",
            _SESSIONS_DIR)
    return filepath


def _plan_mark(body: Any) -> str:
    """A short digest naming one pending plan body; "" for none."""
    text = str(body or "").strip()
    if not text:
        return ""
    import hashlib
    return hashlib.sha256(text.encode("utf-8")).hexdigest()[:16]


def pending_plan_needs_notice(data: dict[str, Any] | None) -> bool:
    """Whether a restore of *data* should announce its pending plan.

    Input: a loaded session record. Output: True when it holds a pending
    plan that has not been announced yet (``pending_plan_noticed`` is
    absent or names another plan). Every restore announced it before: 10
    notices in 2 sessions (bug archive 2026-09-16..10-14), the same plan
    each time."""
    if not isinstance(data, dict):
        return False
    mark = _plan_mark(data.get("pending_plan_body"))
    return bool(mark) and data.get("pending_plan_noticed") != mark


def mark_pending_plan_noticed(session_id: str) -> bool:
    """Record on the stored session that its pending plan was announced.
    Touches nothing else. False when there is no such session, no plan,
    or the file cannot be rewritten."""
    filepath = _SESSIONS_DIR / f"{session_id}.json"
    try:
        data = json.loads(filepath.read_text())
    except (json.JSONDecodeError, OSError):
        return False
    mark = _plan_mark(data.get("pending_plan_body"))
    if not mark:
        return False
    data["pending_plan_noticed"] = mark
    try:
        _atomic_write_text(filepath, json.dumps(data, ensure_ascii=False, indent=1))
    except OSError:
        return False
    return True


def load_session(session_id: str) -> dict[str, Any] | None:
    """Load a session from disk.

    Returns None if the session file doesn't exist or is corrupt.
    """
    filepath = _SESSIONS_DIR / f"{session_id}.json"
    if not filepath.exists():
        return None
    try:
        return json.loads(filepath.read_text())
    except (json.JSONDecodeError, OSError):
        return None


def list_sessions(
    limit: int = 50, *, workspace: str | Path | None = None,
) -> list[dict[str, Any]]:
    """List saved sessions, newest first.

    Returns a list of lightweight session summaries (no full chat history).

    ``workspace`` scopes the result to the directory the session worked
    in: a project's dashboard offers that project's history, not every
    session on the machine. Sessions saved before the field existed carry
    no workspace and stay visible everywhere, so nothing becomes
    unreachable.
    """
    d = _SESSIONS_DIR
    if not d.exists():
        return []

    want = ""
    if workspace:
        try:
            want = str(Path(workspace).expanduser().resolve())
        except Exception:
            want = str(workspace)

    sessions = []
    for f in d.glob("*.json"):
        if not is_session_file(f):
            continue   # a checkpoint or a shared record, not a session
        try:
            data = json.loads(f.read_text())
            if want:
                own = str(data.get("workspace") or "")
                if own:
                    try:
                        own = str(Path(own).expanduser().resolve())
                    except Exception:
                        pass
                    if own != want:
                        continue
            sessions.append({
                "workspace": data.get("workspace", ""),
                "session_id": data.get("session_id", f.stem),
                "title": data.get("title", "Untitled"),
                "mode": _migrate_mode(data.get("mode", "quick")),
                # Recorded since the store existed and passed on by
                # nothing: a listing that offers sessions to resume
                # showed "?" in the model column, because the column
                # could not be filled from what this returned
                # (2026-09-18).
                "model": data.get("model", ""),
                "provider": data.get("provider", ""),
                # The person this session belongs to; "" when the record
                # predates the field. Data only: nothing filters on it.
                "person": data.get("person", ""),
                # Whether that process still lives, judged through the
                # one reader of that fact (pid AND start fingerprint
                # AND host). None means it cannot be asked here: a
                # record from another machine, or one predating the
                # fields entirely -- never a guess, because guessing
                # could cost somebody their running work.
                "pid": int(data.get("pid", 0) or 0),
                "proc_start": str(data.get("proc_start", "") or ""),
                "host": str(data.get("host", "") or ""),
                "heartbeat_at": float(data.get("heartbeat_at", 0) or 0),
                "alive": proc_identity.alive(
                    data.get("pid", 0),
                    str(data.get("proc_start", "") or ""),
                    str(data.get("host", "") or ""),
                ) if data.get("pid") else None,
                "role_index": data.get("role_index", 0),
                "route": data.get("route", []),
                "cost_usd": data.get("cost_usd", 0.0),
                "token_usage": data.get("token_usage", {}),
                "message_count": len(data.get("chat_messages", [])),
                "created_at": data.get("created_at", 0),
                "updated_at": data.get("updated_at", 0),
            })
        except (json.JSONDecodeError, OSError):
            continue

    sessions.sort(key=lambda s: s.get("updated_at", 0), reverse=True)
    return sessions[:limit]


def latest_session(workspace: str | Path | None = None) -> dict[str, Any] | None:
    """Most recently updated session of ``workspace`` (None if there is
    none). The resume target: continuing a project means continuing THAT
    project's last conversation, never whatever ran last on the machine.
    """
    rows = list_sessions(limit=1, workspace=workspace)
    return rows[0] if rows else None


def touch_heartbeat(session_id: str) -> bool:
    """Refresh the heartbeat of a stored session, touching nothing else.

    The conversation, the cost, the title all stay as they are; only
    ``heartbeat_at`` (and the writer identity, so liveness answers stay
    honest for a long-running process whose start fingerprint cannot
    change) move forward. Returns False when there is no such session
    or the file cannot be rewritten.
    """
    filepath = _SESSIONS_DIR / f"{session_id}.json"
    try:
        data = json.loads(filepath.read_text())
    except (json.JSONDecodeError, OSError):
        return False
    data["pid"] = os.getpid()
    data["proc_start"] = proc_identity.process_start(os.getpid())
    data["host"] = _this_host()
    data["heartbeat_at"] = time.time()
    try:
        _atomic_write_text(filepath, json.dumps(data, ensure_ascii=False, indent=1))
    except OSError:
        return False
    return True


def delete_session(session_id: str) -> bool:
    """Delete a session file. Returns True if deleted."""
    filepath = _SESSIONS_DIR / f"{session_id}.json"
    # Companion files (writer lock, mid-turn checkpoint, elided store, the
    # step journal and its rotated file) go with it so a deleted session
    # can't leave orphan sidecars behind.
    from . import step_journal
    for side in (_lock_path(session_id), _turn_checkpoint_path(session_id),
                 elided_store_path(session_id),
                 *step_journal.journal_files(session_id)):
        try:
            side.unlink()
        except OSError:
            pass
    if filepath.exists():
        filepath.unlink()
        return True
    return False


def rename_session(session_id: str, title: str) -> bool:
    """Give a saved session another title, changing nothing else.

    For a session no process runs (a running one saves its title with its
    next save). Under the writer lock :func:`save_session` takes, so it
    never tears a file another process writes; False when there is no such
    session, another live process holds it, or it cannot be written.
    """
    if not session_id:
        return False
    path = _SESSIONS_DIR / f"{session_id}.json"
    if not path.exists():
        return False
    try:
        acquire_session_lock(session_id)
    except SessionLockedError:
        return False
    try:
        data = json.loads(path.read_text())
        if not isinstance(data, dict):
            return False
        data["title"] = str(title or "")
        _atomic_write_text(path, json.dumps(data, ensure_ascii=False, indent=1))
        return True
    except (OSError, ValueError):
        return False
    finally:
        release_session_lock(session_id)


def fork_session(
    source_id: str,
    new_id: str | None = None,
    *,
    title_suffix: str = " (fork)",
    sessions_dir: Path | None = None,
) -> str | None:
    """Duplicate an existing session under a new ID.

    The fork inherits all chat / engine / cycle history but gets a fresh
    ``session_id``, fresh timestamps, and an appended title suffix.  The
    ``cost_usd`` and ``token_usage`` counters stay attached so the fork's
    cumulative state is honest.

    Parameters
    ----------
    source_id : str
        The session ID to fork.  Must exist on disk.
    new_id : str, optional
        New session ID.  If omitted, a timestamp-based ID is generated.
    title_suffix : str
        Appended to the title to disambiguate from the source.
    sessions_dir : Path, optional
        Override the default ``~/.delfin/agent_sessions/`` path (for tests).

    Returns
    -------
    str | None
        The new session ID, or ``None`` if the source could not be loaded.
    """
    base_dir = sessions_dir or _SESSIONS_DIR
    src_path = base_dir / f"{source_id}.json"
    if not src_path.exists():
        return None
    try:
        data = json.loads(src_path.read_text(encoding="utf-8"))
    except (OSError, json.JSONDecodeError):
        return None

    if not new_id:
        new_id = f"fork-{int(time.time())}-{source_id[-6:] if source_id else 'src'}"

    # Mutate to make this a fresh standalone session
    data["session_id"] = new_id
    src_title = str(data.get("title") or "Untitled")
    if title_suffix and title_suffix not in src_title:
        data["title"] = f"{src_title}{title_suffix}"
    now = time.time()
    data["created_at"] = now
    data["updated_at"] = now
    data["forked_from"] = source_id

    out_path = base_dir / f"{new_id}.json"
    base_dir.mkdir(parents=True, exist_ok=True)
    _atomic_write_text(out_path, json.dumps(data, ensure_ascii=False, indent=1))
    return new_id


def session_lineage(session_id: str) -> list[dict[str, Any]]:
    """Walk the ``forked_from`` chain back to the root and return one
    summary record per ancestor, newest (the given session) first.

    Used by ``/session tree`` to show the branch lineage so the user can
    see where a fork came from. Stops at the first session without a
    ``forked_from`` field or when a parent is missing on disk.
    """
    out: list[dict[str, Any]] = []
    seen: set[str] = set()
    current = session_id
    while current and current not in seen:
        seen.add(current)
        data = load_session(current)
        if not data:
            break
        out.append({
            "session_id": current,
            "title": data.get("title", "Untitled"),
            "forked_from": data.get("forked_from", ""),
            "updated_at": data.get("updated_at", 0),
            "message_count": len(data.get("chat_messages") or []),
            "cost_usd": data.get("cost_usd", 0.0),
        })
        parent = data.get("forked_from") or ""
        current = parent
    return out


def session_children(session_id: str) -> list[dict[str, Any]]:
    """Return immediate child sessions (i.e. sessions whose
    ``forked_from`` points at ``session_id``). Newest first."""
    out: list[dict[str, Any]] = []
    for summary in list_sessions(limit=200):
        sid = summary.get("session_id", "")
        if not sid:
            continue
        data = load_session(sid)
        if not data:
            continue
        if data.get("forked_from") == session_id:
            out.append({
                "session_id": sid,
                "title": data.get("title", "Untitled"),
                "updated_at": data.get("updated_at", 0),
                "message_count": len(data.get("chat_messages") or []),
            })
    out.sort(key=lambda r: r.get("updated_at", 0), reverse=True)
    return out


# ---------------------------------------------------------------------------
# Session handoff — pass a session to a fresh agent
# ---------------------------------------------------------------------------
#
# The handoff brief is the .delfin equivalent of the compaction summary
# a long-running agent produces before continuing in a fresh context: a
# structured, self-contained recap that lets a NEW agent (new engine,
# new session id, zero conversation history) pick up exactly where the
# old one left off.

_FILE_PATH_RE = re.compile(
    r"(?:(?<=\s)|(?<=^)|(?<=`))"
    r"((?:[\w./\-]+/[\w./\-]+|[\w./\-]+\.[a-zA-Z]{1,5}))"
    r"(?::\d+)?"
)


def _extract_files_touched(engine_messages: list[dict]) -> list[str]:
    """Best-effort scan of engine messages for file paths the agent
    read / wrote / edited. Deduplicated, capped at 20."""
    seen: list[str] = []
    for msg in engine_messages or []:
        content = msg.get("content", "")
        if not isinstance(content, str):
            continue
        # Only assistant / tool messages mention files in a useful way
        for m in _FILE_PATH_RE.finditer(content):
            path = m.group(1)
            if "://" in path or path.count("/") == 0 and "." not in path:
                continue
            if len(path) < 4 or len(path) > 120:
                continue
            if path not in seen:
                seen.append(path)
            if len(seen) >= 20:
                return seen
    return seen


#: Candidate orderings for :func:`build_handoff_brief`. ``BRIEF_SOURCES_CURRENT``
#: is the historical order and is what an unset setting means, so nothing a
#: caller already gets changes by default.
BRIEF_SOURCES_CURRENT = "current"
BRIEF_SOURCES_TASK_STATE_FIRST = "task_state_first"
BRIEF_SOURCE_ORDERS: tuple[str, ...] = (
    BRIEF_SOURCES_CURRENT,
    BRIEF_SOURCES_TASK_STATE_FIRST,
)


def restart_brief_sources() -> str:
    """Which ordering a RESTART uses, from ``agent.restart.brief_sources``.

    Read only by the restart path (``benchmark_runner._restart_brief``):
    a session that is continued after a process ended has the disk to
    read and almost no history, so what it needs first is the task state
    and the last test verdict, not the goal it can re-derive from the
    first message anyway. An unset, unknown or unreadable setting answers
    ``BRIEF_SOURCES_CURRENT`` -- a typo in a settings file must not
    silently reorder every brief in the product.
    """
    try:
        from delfin.user_settings import load_settings
        cfg = ((load_settings() or {}).get("agent") or {}).get("restart") or {}
        value = str(cfg.get("brief_sources", "") or "").strip()
    except Exception:
        return BRIEF_SOURCES_CURRENT
    return value if value in BRIEF_SOURCE_ORDERS else BRIEF_SOURCES_CURRENT


def _brief_task_state_block(data: dict[str, Any]) -> str:
    """The session's persisted task state, rendered, or ``""``.

    The store is the one ``task_state`` writes, found through the same
    :func:`task_state.task_state_path` the writer uses, so reader and
    writer cannot disagree about where it is. Best-effort: a missing or
    unreadable store means the brief simply has no such section.
    """
    try:
        from . import task_state as _ts
        path = _ts.task_state_path(
            data.get("workspace") or data.get("project_dir") or "")
        if path is None or not Path(path).is_file():
            return ""
        state = _ts.open(path)
        state.load()
        return state.render().strip()
    except Exception:
        return ""


def _brief_last_test_block(data: dict[str, Any]) -> str:
    """The newest test verdicts recorded in the session, or ``""``.

    Reuses ``working_state._test_outcomes`` -- the same extractor the
    compaction block uses -- rather than a second parser that would drift
    from it, and reads ``engine_messages`` because that is where command
    results live (``chat_messages`` is the role/content projection).
    """
    try:
        from .working_state import _test_outcomes
        lines = _test_outcomes(data.get("engine_messages") or [])
    except Exception:
        return ""
    if not lines:
        return ""
    return "\n".join(f"- {line}" for line in lines)


def build_handoff_brief(data: dict[str, Any], *,
                        brief_sources: str = "") -> str:
    """Produce a structured, self-contained markdown recap of a session
    suitable for briefing a fresh agent.

    Sections: Goal / Key decisions & state / Files touched / Open items /
    Recommended next step. Pure-extractive (no LLM call) so it's cheap
    and deterministic — the format mirrors what a long-running agent
    emits at compaction time.

    ``brief_sources`` picks the ORDER of the sections and nothing else;
    the sections and their text are the same either way.

    * ``""`` / ``"current"`` (default) — the historical order, unchanged
      for every existing caller.
    * ``"task_state_first"`` — ``## Task state`` (the persisted
      ``task_state`` store) and ``## Last test result`` first, then the
      goal. A session continued after a process ended reads the disk it
      still has and almost no history, so what it must not lose is the
      work's state and its newest verdict; both are re-read from disk
      here and neither is in the transcript the brief replaces. Empty
      sections are omitted, never rendered as a placeholder heading, so
      a session with neither gains no line.
    """
    order = (brief_sources or "").strip() or BRIEF_SOURCES_CURRENT
    if order not in BRIEF_SOURCE_ORDERS:
        order = BRIEF_SOURCES_CURRENT
    chat = data.get("chat_messages") or []
    engine_msgs = data.get("engine_messages") or []
    title = data.get("title") or data.get("session_id", "untitled")[:40]

    # Goal: first user message
    goal = ""
    for m in chat:
        if m.get("role") == "user":
            goal = str(m.get("content", "")).strip()
            break
    goal = goal[:500] or "(no explicit goal found in this session)"

    # Key decisions & state: last 3 assistant messages, trimmed
    assistant_msgs = [
        str(m.get("content", "")).strip()
        for m in chat if m.get("role") == "assistant" and m.get("content")
    ]
    decisions: list[str] = []
    for a in assistant_msgs[-3:]:
        first_para = a.split("\n\n")[0].replace("\n", " ").strip()
        if first_para:
            decisions.append(first_para[:280])

    # Files touched
    files = _extract_files_touched(engine_msgs)

    # Open items: pending / in_progress / blocked tasks from the persisted
    # payload — or, when the session was saved without one, from the task
    # store itself. A brief whose "Open items" is empty because nobody
    # filled the field reads exactly like a brief for finished work.
    todos = data.get("todo_payload") or tasks_as_todo_payload(
        data.get("workspace") or data.get("project_dir") or "",
        data.get("session_id") or "")
    open_items: list[str] = []
    for t in todos:
        status = t.get("status", "")
        if status in ("pending", "in_progress", "blocked"):
            mark = {"in_progress": "▶", "blocked": "⛔"}.get(status, "○")
            reason = str(t.get("blocked_reason", "") or "")
            open_items.append(
                f"{mark} #{t.get('id','?')} {t.get('subject','')}"
                + (f" (waiting on {reason})" if status == "blocked" and reason
                   else ""))
    # Active gate is also an open item
    gate = data.get("active_gate")
    if isinstance(gate, dict) and gate.get("type"):
        open_items.append(
            f"⏸ paused on {gate.get('type')} gate: {gate.get('title','')}"
        )
    # Pending plan
    if (data.get("pending_plan_body") or "").strip():
        open_items.append("📋 a plan-mode plan is awaiting approval")

    # Recommended next step: gist of the last assistant message
    next_step = ""
    if assistant_msgs:
        last = assistant_msgs[-1]
        next_step = last.split("\n\n")[-1].replace("\n", " ").strip()[:300]
    if not next_step:
        next_step = "(continue from the open items above)"

    cost = data.get("cost_usd", 0.0)
    tok = data.get("token_usage", {}) or {}
    n_msgs = len(chat)
    sid = data.get("session_id", "")

    lines = [
        f"# Session Handoff — {title}",
        "",
        "_Self-contained recap for a fresh agent. You have NO prior "
        "conversation history — everything you need to continue is below._",
        "",
    ]
    _head: list[str] = []
    if order == BRIEF_SOURCES_TASK_STATE_FIRST:
        # Re-read from disk, not carried in the transcript this brief
        # replaces: after a restart these two are the only things the new
        # process cannot re-derive from the chat it no longer has.
        _state_block = _brief_task_state_block(data)
        if _state_block:
            _head += ["## Task state", "", _state_block, ""]
        _tests_block = _brief_last_test_block(data)
        if _tests_block:
            _head += ["## Last test result", "", _tests_block, ""]
    lines += _head
    lines += [
        "## Goal",
        "",
        goal,
        "",
        "## Key decisions & current state",
        "",
    ]
    if decisions:
        for d in decisions:
            lines.append(f"- {d}")
    else:
        lines.append("- (no assistant turns recorded yet)")
    lines += ["", "## Files touched", ""]
    if files:
        for f in files:
            lines.append(f"- `{f}`")
    else:
        lines.append("- (none detected)")
    lines += ["", "## Open items", ""]
    if open_items:
        for o in open_items:
            lines.append(f"- {o}")
    else:
        lines.append("- (nothing explicitly pending)")
    lines += [
        "",
        "## Recommended next step",
        "",
        next_step,
        "",
        "---",
        f"_Generated {time.strftime('%Y-%m-%d %H:%M')} from session "
        f"`{sid}` — {n_msgs} messages, "
        f"{tok.get('input', 0):,} in / {tok.get('output', 0):,} out tokens, "
        f"${cost:.4f}._",
    ]
    return "\n".join(lines)


def _handoffs_dir() -> Path:
    from .state_paths import ensure_dir
    return ensure_dir(_handoffs_path())


def save_handoff_brief(session_id: str, brief: str) -> Path:
    """Persist a handoff brief to ``~/.delfin/handoffs/<sid>_<ts>.md``."""
    d = _handoffs_dir()
    ts = time.strftime("%Y%m%d_%H%M%S")
    safe_sid = re.sub(r"[^a-zA-Z0-9_-]", "_", session_id or "session")[:40]
    p = d / f"{safe_sid}_{ts}.md"
    _atomic_write_text(p, brief)
    return p


# ---------------------------------------------------------------------------
# Portable session bundles — hand a session to another machine / agent
# ---------------------------------------------------------------------------


# Bundle envelope format — independent of the session schema inside it.
BUNDLE_KIND = "delfin-session-bundle"
BUNDLE_FORMAT_VERSION = 1


def _bundles_dir() -> Path:
    from .state_paths import ensure_dir
    return ensure_dir(_bundles_path())


def export_bundle(session_id: str) -> Path | None:
    """Pack a session into a single portable ``.delfin-session`` zip.

    Contents:
      - ``session.json``        — the full saved-session state
      - ``transcript.jsonl``    — the pre-compaction transcript archive
                                  (if one exists)
      - ``handoff.md``          — a freshly-generated handoff brief

    Returns the bundle path, or ``None`` if the session doesn't exist.
    """
    data = load_session(session_id)
    if not data:
        return None
    bundle_path = _bundles_dir() / f"{session_id}.delfin-session"
    brief = build_handoff_brief(data)
    archive = _transcript_archive_dir() / f"{session_id}.jsonl"
    with zipfile.ZipFile(bundle_path, "w", zipfile.ZIP_DEFLATED) as z:
        z.writestr("session.json", json.dumps(data, ensure_ascii=False, indent=1))
        z.writestr("handoff.md", brief)
        if archive.is_file():
            try:
                z.writestr("transcript.jsonl", archive.read_text(encoding="utf-8"))
            except OSError:
                pass
        # A tiny manifest so importers can sanity-check the bundle. The
        # importer now actually opens it — for its first two releases it
        # did not, so the version written here was decoration.
        z.writestr("manifest.json", json.dumps({
            "kind": BUNDLE_KIND,
            "version": BUNDLE_FORMAT_VERSION,
            "schema_version": SESSION_SCHEMA_VERSION,
            "session_id": session_id,
            "exported_at": time.time(),
        }))
    _chmod_user_only(bundle_path)
    return bundle_path


def import_bundle(bundle_path: Path | str, *, new_id: str | None = None) -> str | None:
    """Ingest a ``.delfin-session`` bundle exported by ``export_bundle``.

    The session lands under a FRESH id (so it never clobbers an existing
    local session) and the transcript archive is restored alongside it.
    Returns the new session id, or ``None`` on failure.

    The manifest the exporter writes is READ here. It carried a version
    from the first release and nothing ever opened it, so a bundle from a
    newer build — or a zip that merely happened to contain a session.json —
    was ingested as if it were ours. A newer envelope or a newer session
    schema is a stated refusal (``SessionSchemaError``), not a silent
    partial import.
    """
    p = Path(bundle_path)
    if not p.is_file():
        return None
    try:
        with zipfile.ZipFile(p, "r") as z:
            names = set(z.namelist())
            if "session.json" not in names:
                return None
            manifest: dict[str, Any] = {}
            if "manifest.json" in names:
                try:
                    manifest = json.loads(
                        z.read("manifest.json").decode("utf-8"))
                except (json.JSONDecodeError, UnicodeDecodeError):
                    manifest = {}
            data = json.loads(z.read("session.json").decode("utf-8"))
            transcript = (
                z.read("transcript.jsonl").decode("utf-8")
                if "transcript.jsonl" in names else ""
            )
    except (zipfile.BadZipFile, json.JSONDecodeError, OSError, KeyError):
        return None

    if isinstance(manifest, dict) and manifest:
        kind = str(manifest.get("kind") or "")
        if kind and kind != BUNDLE_KIND:
            raise SessionSchemaError(
                f"not a session bundle: manifest kind {kind!r}")
        try:
            fmt = int(manifest.get("version") or BUNDLE_FORMAT_VERSION)
        except (TypeError, ValueError):
            fmt = BUNDLE_FORMAT_VERSION
        if fmt > BUNDLE_FORMAT_VERSION:
            raise SessionSchemaError(
                f"bundle envelope v{fmt}; this build understands "
                f"v{BUNDLE_FORMAT_VERSION}. Refusing to import it.")
    try:
        inner = int(data.get("schema_version") or 1)
    except (TypeError, ValueError):
        inner = 1
    if inner > SESSION_SCHEMA_VERSION:
        raise SessionSchemaError(
            f"bundle carries a session of schema v{inner}; this build "
            f"understands v{SESSION_SCHEMA_VERSION}. Refusing to import it.")
    if inner < SESSION_SCHEMA_VERSION:
        data, _applied = migrate_session_data(data, inner)

    sid = new_id or f"import-{int(time.time())}-{(data.get('session_id') or 'x')[-6:]}"
    data["session_id"] = sid
    data["imported_at"] = time.time()
    src_title = str(data.get("title") or "Untitled")
    if "(imported)" not in src_title:
        data["title"] = f"{src_title} (imported)"

    d = _ensure_dir()
    _atomic_write_text(
        d / f"{sid}.json", json.dumps(data, ensure_ascii=False, indent=1)
    )
    if transcript.strip():
        arch = _transcript_archive_dir() / f"{sid}.jsonl"
        _atomic_write_text(arch, transcript)
    return sid


def resume_latest(*, max_age_s: int | None = None) -> dict[str, Any] | None:
    """Return the most recently updated session, or None.

    Parameters
    ----------
    max_age_s : int, optional
        If set, ignore sessions whose ``updated_at`` is older than
        this many seconds. Useful for "resume only if I was just
        working on it" UX.
    """
    summaries = list_sessions(limit=1)
    if not summaries:
        return None
    head = summaries[0]
    if max_age_s is not None and head.get("updated_at"):
        if time.time() - float(head["updated_at"]) > max_age_s:
            return None
    return load_session(str(head["session_id"]))


def cleanup_old_sessions(*, max_age_days: int = 30) -> int:
    """Prune session files older than ``max_age_days``. Returns count."""
    if not _SESSIONS_DIR.exists():
        return 0
    cutoff = time.time() - max_age_days * 86_400
    removed = 0
    for f in _SESSIONS_DIR.glob("*.json"):
        if is_shared_record(f):
            continue   # another writer's record; a stale checkpoint IS pruned
        try:
            mtime = f.stat().st_mtime
        except OSError:
            continue
        if mtime < cutoff:
            try:
                f.unlink()
                removed += 1
            except OSError:
                pass
    return removed


def find_sessions(query: str, *, limit: int = 20) -> list[dict[str, Any]]:
    """Substring search over session titles + first user message."""
    needle = query.strip().lower()
    if not needle:
        return list_sessions(limit=limit)
    out: list[dict[str, Any]] = []
    for s in list_sessions(limit=200):
        if needle in str(s.get("title", "")).lower():
            out.append(s)
            continue
        # Cheap dive into the file for first-message match
        full = load_session(str(s["session_id"]))
        if not full:
            continue
        msgs = full.get("chat_messages") or []
        first_user = ""
        for m in msgs:
            if m.get("role") == "user":
                first_user = str(m.get("content", ""))
                break
        if needle in first_user.lower():
            out.append(s)
        if len(out) >= limit:
            break
    return out

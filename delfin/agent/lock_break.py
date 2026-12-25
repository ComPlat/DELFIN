"""The one safe step for breaking a lock file judged stale.

Each lock kind judges staleness its own way (the job lease in
``bash_jobs``, the git ``index.lock`` in ``dashboard/git_write.py``, the
daemon pid lock in ``pid_lock.py``).
What they share is the break: removing a lock by path after judging it
deletes whatever sits there by then, including a lock a live holder
claimed a moment ago. Here the lock is checked again right before it is
moved, renamed aside, checked once more, and put back unless it is still
the lock that was judged.

Breakers take turns: each holds a sidecar file (``<lock>.breaking``,
created exclusively) while it checks, moves and removes. Without that, a
breaker that checked the old record could move aside the fresh lock of a
breaker that went first, while a third party claimed the empty path, and
two holders would believe they own the lock. Under the sidecar the check
before the move sees what the earlier breaker left. A sidecar older than
:data:`_SIDECAR_STALE_S` belonged to a breaker that died and is removed.
If a put-back still fails, the moved lock is kept beside the path, never
deleted, and the step reports ``"busy"``.
"""
from __future__ import annotations

import json
import os
import secrets
import time
from pathlib import Path

#: How long a breaker waits for another breaker's turn to end.
_SIDECAR_WAIT_S = 10.0

#: A sidecar this old was left by a breaker that died mid-turn. A turn
#: takes a few reads and two renames (two lsof calls for a git lock).
_SIDECAR_STALE_S = 30.0


def _token(path: Path, judged: str, token_of) -> object:
    """The holder token of the lock file at *path*; None when unknown.

    The content is read as bytes and decoded with ``surrogateescape``, so a
    binary lock (a git index) never raises here. Any failure of the
    caller's ``token_of`` is an unknown holder, never the judged one.
    """
    try:
        raw = path.read_bytes().decode("utf-8", "surrogateescape")
    except OSError:
        return None
    try:
        if token_of is not None:
            return token_of(raw, path)
        if judged.startswith("torn:"):
            return "torn:" + raw
        try:
            return str(json.loads(raw or "{}").get("nonce") or "")
        except ValueError:
            return "torn:" + raw
    except Exception:  # best-effort: an unknown holder keeps its lock
        return None


def _take_turn(lock_path: Path):
    """Create the breaker sidecar; its path, or None when the turn did not
    come within :data:`_SIDECAR_WAIT_S`."""
    side = lock_path.with_name(lock_path.name + ".breaking")
    deadline = time.monotonic() + _SIDECAR_WAIT_S
    while True:
        try:
            os.close(os.open(side, os.O_WRONLY | os.O_CREAT | os.O_EXCL, 0o600))
            return side
        except FileExistsError:
            try:
                if time.time() - side.stat().st_mtime > _SIDECAR_STALE_S:
                    side.unlink()             # its breaker died mid-turn
                    continue
            except OSError:
                continue                      # just ended: try again
        except OSError:
            return None
        if time.monotonic() >= deadline:
            return None
        time.sleep(0.02)


def break_stale_lock(lock_path: Path, judged: str, token_of=None) -> str:
    """Remove *lock_path* if it still holds the lock judged stale, in this
    breaker's turn (see the module docstring)."""
    side = _take_turn(lock_path)
    if side is None:
        return "busy"
    try:
        return _break_in_turn(lock_path, judged, token_of)
    finally:
        try:
            side.unlink()
        except OSError:
            pass


def _break_in_turn(lock_path: Path, judged: str, token_of) -> str:
    """Remove *lock_path* if it still holds the lock judged stale.

    *judged* is the token the caller's judgement saw. ``token_of(raw,
    path)`` names the holder of a lock file; the default is the lease's:
    its nonce, or ``"torn:" + raw`` when the judged lease was torn or the
    content does not parse.

    Returns ``"broken"`` (removed), ``"reclaimed"`` (another holder's lock,
    left or put back in place), ``"gone"`` (nothing there to break) or
    ``"busy"`` (it could not be moved, put back or removed; a lock moved
    aside and not put back is kept beside the path, never deleted).
    """
    if _token(lock_path, judged, token_of) != judged:
        return "gone" if not lock_path.exists() else "reclaimed"
    aside = lock_path.with_name(f"{lock_path.name}.broken-{secrets.token_hex(4)}")
    try:
        os.rename(lock_path, aside)
    except OSError:
        return "gone" if not lock_path.exists() else "busy"
    if _token(aside, judged, token_of) == judged:
        try:
            aside.unlink()
        except OSError:
            return "busy"
        return "broken"
    try:
        os.link(aside, lock_path)               # put the fresh one back
    except OSError:
        return "busy"                           # path taken meanwhile: keep it
    try:
        aside.unlink()
    except OSError:
        return "busy"
    return "reclaimed"

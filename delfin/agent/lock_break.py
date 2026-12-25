"""The one safe step for breaking a lock file judged stale.

Each lock kind judges staleness its own way (the job lease in
``bash_jobs``, the git ``index.lock`` in ``dashboard/git_write.py``).
What they share is the break: removing a lock by path after judging it
deletes whatever sits there by then, including a lock a live holder
claimed a moment ago. Here the lock is checked again right before it is
moved, renamed aside, checked once more, and put back unless it is still
the lock that was judged.

The rename leaves the path empty for an instant, so a third party can
claim the path while a fresh lock is aside. Then the put-back fails; the
aside copy is kept (never deleted) and the step reports ``"busy"``. The
check before the rename makes that window the time between one read and
one rename.
"""
from __future__ import annotations

import json
import os
import secrets
from pathlib import Path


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


def break_stale_lock(lock_path: Path, judged: str, token_of=None) -> str:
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

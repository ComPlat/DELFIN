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
before the move sees what the earlier breaker left. The sidecar names its
owner (pid, start, host, nonce); a turn ends only while the sidecar still
holds that record. A sidecar is taken over by rename aside and re-check
when its owner has ended, or by absolute age when the owner cannot be
asked (see :func:`_side_is_stale`). A sidecar that is not a regular file
is never removed: the turn stays busy until the wait ends.
If a put-back still fails, the moved lock is kept beside the path, never
deleted, and the step reports ``"busy"``.
"""
from __future__ import annotations

import json
import os
import secrets
import socket
import stat
import time
from pathlib import Path

#: How long a breaker waits for another breaker's turn to end.
_SIDECAR_WAIT_S = 10.0

#: A sidecar whose owner cannot be asked (unreadable record, another
#: host) is taken over at this age. A turn takes a few reads and two
#: renames; a git lock adds up to three lsof calls of 10 s each.
_SIDECAR_STALE_S = 30.0

#: A sidecar whose owner still runs on this host is taken over only at
#: this age: no turn lasts that long, so its owner is hung or the record
#: is a planted one naming a live pid.
_SIDECAR_LIVE_MAX_S = 300.0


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


def _owner_record() -> str:
    """This breaker's sidecar content: pid, start, host and a nonce."""
    from . import proc_identity
    return json.dumps({"pid": os.getpid(),
                       "start": proc_identity.process_start(os.getpid()),
                       "host": socket.gethostname(),
                       "nonce": secrets.token_hex(8)})


def _read_side(path: Path):
    """``(st, raw)`` of the regular file at *path*, never following a link;
    None when it is gone or not a regular file."""
    try:
        fd = os.open(path, os.O_RDONLY | os.O_NOFOLLOW | os.O_NONBLOCK)
    except OSError:
        return None
    try:
        st = os.fstat(fd)
        if not stat.S_ISREG(st.st_mode):
            return None
        return st, os.read(fd, 4096).decode("utf-8", "surrogateescape")
    except OSError:
        return None
    finally:
        os.close(fd)


def _side_is_stale(st, raw: str) -> bool:
    """Judge a sidecar by its owner when it can be asked, else by age.

    Age is absolute (``abs(now - mtime)``), so a sidecar dated in the
    future is old too and cannot block the lock for ever.
    """
    from . import proc_identity
    age = abs(time.time() - st.st_mtime)
    try:
        owner = json.loads(raw)
        alive = proc_identity.alive(owner["pid"], owner.get("start") or "",
                                    owner.get("host") or "")
    except Exception:  # best-effort: an unreadable owner is judged by age
        alive = None
    if alive is False:
        return True
    return age > (_SIDECAR_LIVE_MAX_S if alive else _SIDECAR_STALE_S)


def _clear_if_stale(side: Path) -> None:
    """Remove a stale sidecar by rename-aside and re-check; never raises.

    A sidecar that is not a regular file (a symlink, a directory) is never
    touched: the turn stays busy until the caller's deadline.
    """
    seen = _read_side(side)
    if seen is None or not _side_is_stale(*seen):
        return
    aside = side.with_name(f"{side.name}.stale-{secrets.token_hex(4)}")
    try:
        os.rename(side, aside)
    except OSError:
        return
    now = _read_side(aside)
    if now is not None and now[1] == seen[1] and (
            now[0].st_ino, now[0].st_dev) == (seen[0].st_ino, seen[0].st_dev):
        try:
            aside.unlink()
        except OSError:
            pass
        return
    try:
        os.link(aside, side, follow_symlinks=False)   # a fresh turn: put back
    except OSError:
        pass
    try:
        os.unlink(aside)
    except OSError:
        pass


def _claim_side(side: Path, record: str) -> bool:
    """Create *side* exclusively with *record*; False when it exists or the
    create failed."""
    try:
        fd = os.open(side, os.O_WRONLY | os.O_CREAT | os.O_EXCL | os.O_NOFOLLOW,
                     0o600)
    except OSError:
        return False
    try:
        os.write(fd, record.encode("utf-8"))
    except OSError:
        pass                      # an empty sidecar is fresh: still a turn
    finally:
        os.close(fd)
    return True


def _take_turn(lock_path: Path):
    """``(sidecar, record)`` of this breaker's turn, or None when the turn
    did not come within :data:`_SIDECAR_WAIT_S`.

    Every failure (a sidecar held, planted, unremovable, a create refused)
    goes through the same deadline check and sleep, so no input spins.
    """
    side = lock_path.with_name(lock_path.name + ".breaking")
    record = _owner_record()
    deadline = time.monotonic() + _SIDECAR_WAIT_S
    while True:
        if _claim_side(side, record):
            return side, record
        _clear_if_stale(side)
        if time.monotonic() >= deadline:
            return None
        time.sleep(0.02)


def _end_turn(side: Path, record: str) -> None:
    """Remove the sidecar only while it is still this breaker's record; a
    successor that took the turn over keeps its own."""
    seen = _read_side(side)
    if seen is None or seen[1] != record:
        return
    aside = side.with_name(f"{side.name}.done-{secrets.token_hex(4)}")
    try:
        os.rename(side, aside)
    except OSError:
        return
    now = _read_side(aside)
    if now is None or now[1] != record:
        try:
            os.link(aside, side, follow_symlinks=False)  # not ours: put back
        except OSError:
            pass
    try:
        os.unlink(aside)
    except OSError:
        pass


def break_stale_lock(lock_path: Path, judged: str, token_of=None) -> str:
    """Remove *lock_path* if it still holds the lock judged stale, in this
    breaker's turn (see the module docstring)."""
    turn = _take_turn(lock_path)
    if turn is None:
        return "busy"
    try:
        return _break_in_turn(lock_path, judged, token_of)
    finally:
        _end_turn(*turn)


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

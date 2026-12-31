"""The harness's write into a member's worktree configuration.

``wave._launch`` -- every start and every resume -- sets one key in the
member worktree's own configuration: the dead push URL. That file,
``config.worktree``, lives in the member's worktree git directory
``<common>/worktrees/<id>/``, which the member's cage can write on a
Landlock-only host (git keeps the worktree's ``HEAD``, ``index`` and logs
there). On bubblewrap the file is bound read-only while a caged command
runs; between commands, and before the tick looks, it is the member's.

``git config --worktree`` resolves a symbolic link at that name and writes
the target (git's lockfile follows links). Measured on git 2.43: with
``config.worktree`` linked to another repository's ``.git/config``, the
harness's write added ``[remote "origin"] pushurl`` to the other file. A
hard link to the same file is written in place by any write that opens it.

So the write here never opens the member's file for writing:

* the worktree git directory comes from the REPOSITORY's registrations
  (``ref_guard``'s one read of ``<common>/worktrees``), not from the
  member's ``.git`` file, and must be a real directory, not a link;
  the worktree's ``.git`` must be a regular file naming that registration;
* ``config.worktree`` is read with ``O_NOFOLLOW`` and refused when it is a
  link, not a regular file, or has a second name (a hard link);
* the key is set in a copy in a directory only the harness holds, by
  ``git config --file`` through ``safe_git``; an unchanged value writes
  nothing;
* the copy goes back by a new file created ``O_EXCL|O_NOFOLLOW`` in the
  worktree git directory and a ``rename`` onto ``config.worktree`` -- a
  rename replaces the name and never writes through it. A busy rename (the
  cage's read-only bind) is tried again like the shared config write.

A refusal is a ``WaveError``: the member's start fails with the reason, and
nothing outside its own directory was touched.
"""
from __future__ import annotations

import errno
import os
import secrets
import shutil
import stat
import subprocess
import tempfile
import time
from collections.abc import Callable
from pathlib import Path

_NAME = "config.worktree"
_BUSY_TRIES = 6
_BUSY_PAUSE_S = 5.0


def _refuse(why: str):
    from .wave import WaveError
    return WaveError(why)


def admin_dir(repo: Path, wt: Path, git: Callable) -> Path:
    """The worktree git directory the repository registers for ``wt``.
    Raises ``WaveError`` when there is none, or it is not a plain directory
    of ``<common>/worktrees``."""
    from . import ref_guard
    try:
        common = Path(git(Path(repo), "rev-parse", "--path-format=absolute",
                          "--git-common-dir"))
    except (subprocess.CalledProcessError, OSError) as exc:
        raise _refuse(f"the repository {repo} cannot be read: {exc}") from None
    dot = Path(wt) / ".git"
    try:
        dot_regular = stat.S_ISREG(os.lstat(dot).st_mode)
    except OSError:
        dot_regular = False
    found = ref_guard._admin_of(ref_guard._registrations(common), str(wt)) \
        if dot_regular else ""
    if not found:
        raise _refuse(f"{wt}: no worktree registration of {repo} names this "
                      "worktree (its .git is missing, a link, or unregistered)")
    admin = Path(found)
    try:
        plain = stat.S_ISDIR(os.lstat(admin).st_mode)
    except OSError:
        plain = False
    if not plain:
        raise _refuse(f"{admin}: the worktree registration is not a plain "
                      f"directory of {common / 'worktrees'}")
    return admin


def _read_current(dfd: int, where: Path) -> tuple[bytes, int]:
    """``(content, mode)`` of ``config.worktree`` (``b""``, 0o644 when absent),
    read without following a link. Raises ``WaveError`` for a link, a hard
    link, or anything not a regular file."""
    try:
        st = os.stat(_NAME, dir_fd=dfd, follow_symlinks=False)
    except FileNotFoundError:
        return b"", 0o644
    if stat.S_ISLNK(st.st_mode):
        raise _refuse(f"{where}: is a symbolic link; the harness does not "
                      "write through it")
    if not stat.S_ISREG(st.st_mode):
        raise _refuse(f"{where}: is not a regular file")
    try:
        fd = os.open(_NAME, os.O_RDONLY | os.O_NOFOLLOW | os.O_NONBLOCK, dir_fd=dfd)
    except OSError as exc:
        raise _refuse(f"{where}: cannot be opened without following a link: "
                      f"{exc}") from None
    try:
        fst = os.fstat(fd)
        if not stat.S_ISREG(fst.st_mode):
            raise _refuse(f"{where}: is not a regular file")
        if fst.st_nlink != 1:
            raise _refuse(f"{where}: has {fst.st_nlink} names (a hard link); "
                          "the harness does not write it")
        chunks = []
        while True:
            b = os.read(fd, 1 << 16)
            if not b:
                break
            chunks.append(b)
        return b"".join(chunks), stat.S_IMODE(fst.st_mode)
    finally:
        os.close(fd)


def _edited(content: bytes, key: str, value: str, git: Callable) -> bytes | None:
    """``content`` with ``key = value``, edited in a private directory;
    ``None`` when the key already holds ``value``."""
    tmp = Path(tempfile.mkdtemp(prefix="delfin-wtcfg-"))
    try:
        copy = tmp / _NAME
        copy.write_bytes(content)
        try:
            if git(tmp, "config", "--file", str(copy), "--get", key, cwd=tmp) == value:
                return None
        except subprocess.CalledProcessError:
            pass                              # unset: git exits 1 on a missing key
        git(tmp, "config", "--file", str(copy), key, value, cwd=tmp,
            env={"LC_ALL": "C"})
        return copy.read_bytes()
    finally:
        shutil.rmtree(tmp, ignore_errors=True)


def _put_back(dfd: int, data: bytes, mode: int, sleep: Callable) -> None:
    """``data`` as the new ``config.worktree``: a fresh file and a rename,
    inside the directory ``dfd`` holds."""
    part = f".{_NAME}.{secrets.token_hex(8)}.harness"
    fd = os.open(part, os.O_WRONLY | os.O_CREAT | os.O_EXCL | os.O_NOFOLLOW,
                 mode, dir_fd=dfd)
    try:
        with os.fdopen(fd, "wb") as fh:
            fh.write(data)
        for attempt in range(_BUSY_TRIES):
            try:
                os.rename(part, _NAME, src_dir_fd=dfd, dst_dir_fd=dfd)
                return
            except OSError as exc:
                if exc.errno != errno.EBUSY or attempt == _BUSY_TRIES - 1:
                    raise
                sleep(_BUSY_PAUSE_S)
    finally:
        try:
            os.unlink(part, dir_fd=dfd)
        except FileNotFoundError:
            pass                              # renamed: nothing left behind


def set_member_key(repo: Path, wt: Path, key: str, value: str, *,
                   git: Callable, sleep: Callable = time.sleep) -> None:
    """Set ``key = value`` in the member worktree ``wt``'s own configuration,
    writing only when it differs. ``git`` is ``wave._git`` (``safe_git``).
    Raises ``WaveError`` for a file the harness will not write."""
    admin = admin_dir(repo, wt, git)
    dfd = os.open(admin, os.O_RDONLY | os.O_DIRECTORY | os.O_NOFOLLOW)
    try:
        content, mode = _read_current(dfd, admin / _NAME)
        data = _edited(content, key, value, git)
        if data is not None:
            _put_back(dfd, data, mode, sleep)
    finally:
        os.close(dfd)

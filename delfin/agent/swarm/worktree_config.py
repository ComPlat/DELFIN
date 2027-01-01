"""A member's git files, checked outside its cage against what the harness
made.

git reads ``<worktree git dir>/config.worktree`` (the harness turns on
``extensions.worktreeConfig``) for every git command run in a member's
worktree: the harness's review and landing, and a person's terminal. A
program key there (``core.pager``, ``core.fsmonitor``, ``include.path``, a
filter) runs outside the cage, with the person's rights.

bubblewrap binds the file read-only (``api_client._GIT_READ_ONLY_IN_THE_SANDBOX``,
after the member's own binds). Landlock grants rights per directory, and a
member's worktree git directory must stay writable (git creates
``index.lock`` and ``HEAD.lock`` there), so on a Landlock-only host the file
can be written from the cage; a background job can also write it after the
per-command check (``git_config_watch``) has run.

git finds that directory through the worktree's ``.git`` file and its common
directory through the ``commondir`` file in it; the directory's ``gitdir``
file names the worktree back. All three can be written from a Landlock cage.
Found from them, the directory read was the member's to choose: three review
rounds found a new way to hide a member or to give it another member's
directory. So nothing is found. When ``git worktree add`` has made a member's
worktree, before the member starts (``wave._launch``), :func:`record` keeps
the git directory's path and the three files' bytes in the run directory
(``.<tid>.git_made.json``), which no member's cage writes: bubblewrap,
Landlock and Seatbelt grant a member its worktree (``<run dir>/<tid>``), its
worktree git directory, ``objects/``, its own ref directories and private
temp directories, never the run directory itself.

The tick (:func:`check_run`) compares each live member against its record.
A file that differs gets the recorded bytes back, a directory in its place
moved aside first; a program key in the recorded directory's
``config.worktree``, or a link in its place, is taken out (the file's bytes
kept in the run directory, the harness's ``remote.origin.pushurl`` written
back). Either way one ``config_planted`` event is recorded and the member
stopped with ``by`` = :data:`STOPPED_BY`, which holds it until a person
resumes it (``wave.stopped_by_a_person``). A member launched before records
existed is placed once by the earlier reading (:func:`_harness_git_dir`),
and its record written from that.

The harness's own write into that file (:func:`set_member_key`).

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

import contextlib
import errno
import glob
import json
import os
import secrets
import shutil
import stat
import subprocess
import tempfile
import time
from collections.abc import Callable
from pathlib import Path

from .. import state_file
from . import wave

#: What a ``.git`` that names no git directory the harness made is set to:
#: a path in which git finds no repository, and does not look further up.
_NOWHERE = "/nonexistent/no-git-directory-the-harness-made"

#: The ``by`` of a stop this check makes.
STOPPED_BY = "the worktree config check"

#: The files git places a worktree by (:func:`_path`: where each lies).
_FILES = (".git", "commondir", "gitdir")


def _git_dir(wt: str) -> Path | None:
    """The git directory git uses for worktree ``wt``: the one its ``.git``
    file names, as git outside the cage reads it too."""
    dot = Path(wt) / ".git"
    if dot.is_dir():
        return dot
    try:
        text = dot.read_text(errors="replace").strip()
    except OSError:
        return None
    if not text.startswith("gitdir:"):
        return None
    return Path(wt) / os.path.expanduser(text[len("gitdir:"):].strip())


def _common_dir(repo: str) -> Path | None:
    """The common git directory of the run's repository ``repo``."""
    gd = _git_dir(repo)
    if gd is None:
        return None
    try:
        rel = (gd / "commondir").read_text(errors="replace").strip()
    except OSError:
        return gd.resolve()
    return (gd / rel).resolve()


def _path(wt: str, admin: Path, name: str) -> Path:
    return Path(wt) / ".git" if name == ".git" else admin / name


def _record_file(run: str, tid: str) -> Path:
    return wave.run_dir(run) / f".{tid}.git_made.json"


def _snapshot(wt, admin: Path, want: dict | None = None) -> dict:
    from .. import git_config_watch as watch
    files = {}
    for name in _FILES:
        data = (want or {}).get(name) or watch._read(_path(str(wt), admin, name))
        files[name] = None if data is None else data.decode("utf-8", "surrogateescape")
    return {"worktree": str(wt), "admin": str(admin.resolve()), "files": files}


def record(run: str, tid: str, wt, admin: Path | None = None,
           want: dict | None = None) -> dict | None:
    """Keep what the harness made for member ``tid``'s worktree ``wt``: its
    git directory (``admin``, by default the one ``.git`` names, read right
    after ``git worktree add``) and the bytes of ``.git``, ``commondir`` and
    ``gitdir`` as they are, or as ``want`` gives them. None, and nothing
    kept, when ``wt`` names no git directory."""
    admin = admin or _git_dir(str(wt))
    if admin is None:
        return None
    rec = _snapshot(wt, admin, want)
    # One regular file with one link (``_recorded`` reads no other), never
    # seen half-written: the package's one atomic JSON write.
    state_file.write_json_atomic(_record_file(run, tid), rec, indent=1,
                                 ensure_ascii=True)
    return rec


def _recorded(run: str, tid: str, wt: str) -> dict | None:
    path = _record_file(run, tid)
    try:
        # One name only: a second (a hard link) is one it could be written by.
        rec = json.loads(path.read_text()) if path.lstat().st_nlink == 1 else None
    except (OSError, ValueError):
        return None
    ok = isinstance(rec, dict) and rec.get("worktree") == wt and rec.get("admin")
    return rec if ok and isinstance(rec.get("files"), dict) else None


def _names(d: Path) -> Path | None:
    """The ``.git`` the ``gitdir`` file of git directory ``d`` names (git
    writes it absolute, or relative to ``d`` with ``worktree.useRelativePaths``).
    Not followed past ``.git`` itself: a link the member put there leads
    elsewhere, while the entry still names the worktree's ``.git``."""
    try:
        p = d / (d / "gitdir").read_text(errors="replace").strip()
        return p.parent.resolve() / p.name
    except OSError:
        return None


def _harness_git_dir(wt: str, common: Path) -> Path | None:
    """For a member launched before records existed: the git directory
    ``git worktree add`` made for ``wt``, the entry of ``common``/worktrees
    named after it, or after it with the number git adds to a name already
    taken (``zz-land1``), whose ``gitdir`` names ``wt``/.git. Of several, the
    one its ``.git`` names, else none. Where none names ``wt``, the entry of
    that name its ``.git`` names, if what that entry's ``gitdir`` names does
    not exist (no other worktree's)."""
    root, name = common / "worktrees", Path(wt).name
    want = Path(wt).resolve() / ".git"
    named = _git_dir(wt)
    at = named.resolve() if named is not None else None
    entries = [root / name, *sorted(root.glob(glob.escape(name) + "[0-9]*"))]
    ours = [d for d in entries if _names(d) == want]
    if ours:
        return next((d for d in ours if d.resolve() == at), ours[0] if len(ours) == 1 else None)
    for d in entries:
        if d.resolve() == at and d.is_dir():
            claimed = _names(d)
            return d if claimed is None or not claimed.exists() else None
    return None


def _first_record(run: str, tid: str, wt: str, common: Path | None) -> dict | None:
    """The record of a member launched before records existed, written once
    from :func:`_harness_git_dir`: each file that does not lead git there,
    or is no plain file, gets the bytes git writes. Where no git directory
    is the worktree's and its ``.git`` names one git would use, a record
    (not kept) that puts there a path git finds no repository in. Without
    the run's repository, the files as they are (not kept)."""
    gd = _harness_git_dir(wt, common) if common else _git_dir(wt)
    named = _git_dir(wt)
    if gd is None:
        if common and named is not None and named.exists():
            return {"admin": _NOWHERE, "files": {".git": f"gitdir: {_NOWHERE}\n"}}
        return None
    if not common:
        # The worktree's own .git placed it, the member's to choose: nothing
        # is written there, and nothing kept.
        return _snapshot(wt, gd)
    from .. import git_config_watch as watch
    try:
        led = (gd / (gd / "commondir").read_text(errors="replace").strip()).resolve()
    except OSError:
        led = None
    git_writes = {".git": f"gitdir: {gd}\n", "commondir": f"{os.path.relpath(common, gd)}\n",
                  "gitdir": f"{Path(wt).resolve() / '.git'}\n"}
    wrong = {".git": named is None or named.resolve() != gd.resolve(),
             "commondir": led != common,
             "gitdir": _names(gd) != Path(wt).resolve() / ".git"}
    # A link (or no plain file) reads as no bytes: kept so, any later link matches.
    want = {n: git_writes[n].encode() for n in _FILES
            if wrong[n] or not watch._read(_path(wt, gd, n))}
    return record(run, tid, wt, gd, want)


def check_run(run: str, agents: dict, live, repo: str | None = None) -> list[str]:
    """One sentence per live member of ``run`` whose ``.git``, ``commondir``
    or ``gitdir`` no longer held what the harness made, or whose
    ``config.worktree`` named a program, each put back and the member
    stopped. ``agents`` is the run state's ``agents``; ``live`` the ids of
    its live members; ``repo`` the run's repository (for a member without a
    record)."""
    from .. import git_config_watch as watch
    common = _common_dir(repo) if repo else None
    out = []
    for tid in sorted(set(live) & set(agents)):
        wt = (agents.get(tid) or {}).get("worktree")
        if not (wt and Path(wt).is_dir()):
            continue
        rec = _recorded(run, tid, wt) or _first_record(run, tid, wt, common)
        if rec is None:
            continue
        gd, found = Path(rec["admin"]), []
        for name, text in rec["files"].items():
            path = _path(wt, gd, name)
            want = None if text is None else str(text).encode("utf-8", "surrogateescape")
            if name not in _FILES or not path.parent.is_dir() or watch._read(path) == want:
                continue                               # a pruned registration: none
            if path.is_dir() and not path.is_symlink():   # a cage that cannot hold .git
                with contextlib.suppress(OSError):
                    path.rename(path.with_name(f"{path.name}.planted.{time.time_ns()}"))
            watch._restore(path, want)
            found.append(name)
        f = gd / "config.worktree"
        data = watch._read(f)
        keys = sorted({k for k, _ in watch._program_entries(data)})
        if f.is_symlink() or (data == b"" and f.exists() and not f.is_file()):
            keys.append("a link in place of the file")
        if keys:
            (wave.run_dir(run) / f".{tid}.config.worktree.planted").write_bytes(
                data or b"")
            watch._restore(f, (f'[remote "origin"]\n\tpushurl = '
                               f"{wave._PUSH_NOWHERE}\n").encode())
        if not (keys or found):
            continue
        named = ", ".join([*(f"its {n} no longer what the harness made" for n in found),
                           *([f"its {f} named {', '.join(keys)}"] if keys else [])])
        why = (f"{run}/{tid}: {named[:240]}, which git would follow outside "
               "the cage; put back and the member stopped")
        wave.record(run, "config_planted", tid, why=why)
        wave.stop(run, tid, by=STOPPED_BY)
        out.append(why)
    return out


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

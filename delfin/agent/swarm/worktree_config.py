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
"""
from __future__ import annotations

import contextlib
import glob
import json
import os
import time
from pathlib import Path

from .. import state_file
# ``wave`` is imported where it is used: ``git_env`` runs in the prior-art CI
# read (landcheck._sources_at), where ``delfin/__init__`` may never run.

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


def _record_file(run: str, tid: str, d: Path | None = None) -> Path:
    if d is None:
        from . import wave
        d = wave.run_dir(run)
    return d / f".{tid}.git_made.json"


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


def _recorded(run: str, tid: str, wt: str, d: Path | None = None) -> dict | None:
    path = _record_file(run, tid, d)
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
    from . import wave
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


#: The files of a member's git directory the harness's own git directory for
#: its worktree links to (:func:`git_env`): what git reads there besides HEAD.
_LINKED = ("index", "logs", "config.worktree")


def _member_at(cwd) -> tuple[Path, str, str, dict] | None:
    """``(run dir, tid, worktree as the state names it, state)`` of the member
    whose worktree is ``cwd`` or holds it, else None. The OUTERMOST run
    directory found wins: a ``state.json`` a member wrote inside its own
    worktree lies below its run's."""
    p = Path(os.path.realpath(cwd))
    for wt in reversed([p, *p.parents][:-1]):
        try:
            st = json.loads((wt.parent / "state.json").read_text())
        except (OSError, ValueError):
            continue
        a = (st.get("agents") or {}).get(wt.name) if isinstance(st, dict) else None
        named = a.get("worktree") if isinstance(a, dict) else None
        if isinstance(named, str) and named and Path(os.path.realpath(named)) == wt:
            return wt.parent, wt.name, named, st
    return None


def operator_repo_of(cwd) -> str | None:
    """The run's own repository (``state["repo"]``) when ``cwd`` is (in) a
    member's worktree: where a read of the base's content runs."""
    found = _member_at(cwd)
    repo = found[3].get("repo") if found else None
    return str(repo) if repo else None


def _read_dir(d: Path, tid: str, admin: Path, common: Path, wt: str) -> Path:
    """``<run dir>/.<tid>.git_read``: a worktree git directory the harness
    writes, for git to be given instead of the member's. ``commondir`` and
    ``gitdir`` are the harness's; ``HEAD`` a copy of the member's, made now
    (git refuses a HEAD that is a link); :data:`_LINKED` link to the member's
    git directory, so a read sees its index, HEAD log and ``config.worktree``,
    and a ``git config --worktree`` write reaches that file (git writes
    through a link)."""
    from .. import git_config_watch as watch
    gd = d / f".{tid}.git_read"
    if gd.is_symlink():
        gd.unlink()
    gd.mkdir(mode=0o700, exist_ok=True)
    for name, data in (("commondir", f"{common}\n".encode()),
                       ("gitdir", f"{Path(wt) / '.git'}\n".encode()),
                       ("HEAD", watch._read(admin / "HEAD") or b"")):
        if watch._read(gd / name) != data and not watch._restore(gd / name, data):
            raise OSError(f"{gd / name} could not be written")
    for name in _LINKED:
        link, to = gd / name, str(admin / name)
        if not (link.is_symlink() and os.readlink(link) == to):
            tmp = gd / f".{name}.{os.getpid()}.{time.time_ns()}"
            tmp.symlink_to(to)
            os.replace(tmp, link)
    return gd


def git_env(cwd) -> dict | None:
    """The environment of a harness git command run in ``cwd`` when that is
    (in) a member's worktree; None for any other path, where git finds the
    repository as before.

    The worktree's ``.git`` and its git directory's ``commondir`` are the
    member's to write, and git takes refs from the ``commondir`` FILE of the
    git directory it is given even with ``GIT_COMMON_DIR`` set (measured,
    git 2.43: a planted ``commondir`` still forged ``origin/main``). So git
    is given the harness's own git directory for the worktree
    (:func:`_read_dir`), whose ``commondir`` names the common directory of
    the run's repository (``state["repo"]``; without one, what the launch
    recorded), for the member's git directory the launch recorded
    (:func:`record`), or, for a member launched before records, the one
    :func:`_harness_git_dir` finds. Neither found, or that directory not
    writable: a git directory in which git finds no repository, so the
    command fails instead of reading the member's. A state with neither a
    repository nor a record names nothing to pin to: None."""
    found = _member_at(cwd)
    if found is None:
        return None
    d, tid, wt, st = found
    rec = _recorded(d.name, tid, wt, d)
    common = _common_dir(str(st["repo"])) if st.get("repo") else None
    if common is None and rec and rec["files"].get("commondir"):
        common = (Path(rec["admin"]) / str(rec["files"]["commondir"]).strip()).resolve()
    if common is None:
        return None if rec is None else {"GIT_DIR": _NOWHERE}
    admin = Path(rec["admin"]) if rec else _harness_git_dir(wt, common)
    try:
        gd = _read_dir(d, tid, admin, common, wt) if admin else None
    except OSError:
        gd = None
    if gd is None:
        return {"GIT_DIR": _NOWHERE}
    return {"GIT_DIR": str(gd), "GIT_COMMON_DIR": str(common), "GIT_WORK_TREE": wt}

"""A member's per-worktree git configuration, checked outside its cage.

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

So the tick reads each live member's file (:func:`check_run`). The harness
writes one key there, ``remote.origin.pushurl`` (``wave._launch``). A program
key (``safe_git.PROGRAM_KEY_RE``, parsed by ``git config --file``, which runs
nothing) is taken out: the file's bytes are kept in the run directory, the
harness's key is written back, one ``config_planted`` event is recorded and
the member is stopped with ``by`` = :data:`STOPPED_BY`. A stop holds the member
until a person resumes it (``wave.stopped_by_a_person``).

git finds that directory through the worktree's ``.git`` file and its common
directory through the ``commondir`` file in it, both writable from a
Landlock cage: a member could point either at a copy of its own whose
``config`` names a program. So the directory read is the one the harness
made (``<common dir of the run's repo>/worktrees/<name>``), not the one the
worktree names; a ``.git`` or ``commondir`` that points elsewhere, or a
``config.worktree`` that is no plain file (a symbolic link git follows), is
put back the same way and the member stopped.
"""
from __future__ import annotations

import contextlib
import glob
import os
import time
from pathlib import Path

from . import wave

#: What a ``.git`` that names no git directory the harness made is set to:
#: a path in which git finds no repository, and does not look further up.
_NOWHERE = "/nonexistent/no-git-directory-the-harness-made"

#: The ``by`` of a stop this check makes.
STOPPED_BY = "the worktree config check"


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
    """The git directory ``git worktree add`` made for ``wt``: the entry of
    ``common``/worktrees named after it, or after it with the number git adds
    to a name already taken (``zz-land1``: a task id another run took first),
    whose ``gitdir`` names ``wt``/.git.

    Each member writes the ``gitdir`` file of its own entry. One naming
    another member's worktree does not take that member's entry from it:
    of several that name ``wt``, the one its ``.git`` names, else none. Where
    none names ``wt``, the entry of that name its ``.git`` names, if what
    that entry's ``gitdir`` names does not exist (no other worktree's)."""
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


def _redirects(wt: str, gd: Path, common: Path) -> list[tuple[Path, bytes, str]]:
    """``(file, what the harness wrote, name)`` for each of the worktree's
    ``.git`` and its git directory's ``commondir`` that no longer leads git
    to ``gd`` and ``common``."""
    out = []
    named = _git_dir(wt)
    if named is None or named.resolve() != gd.resolve():
        out.append((Path(wt) / ".git", f"gitdir: {gd}\n".encode(), ".git"))
    try:
        rel = (gd / "commondir").read_text(errors="replace").strip()
        moved = (gd / rel).resolve() != common
    except OSError:
        moved = True
    if moved:
        out.append((gd / "commondir", f"{os.path.relpath(common, gd)}\n".encode(),
                    "commondir"))
    return out


def check_run(run: str, agents: dict, live, repo: str | None = None) -> list[str]:
    """One sentence per live member of ``run`` whose ``config.worktree``
    named a program, or whose ``.git`` or ``commondir`` led git elsewhere,
    each put back and the member stopped. ``agents`` is the run state's
    ``agents``; ``live`` the ids of its live members; ``repo`` the run's
    repository (without it the worktree's own ``.git`` is followed)."""
    from .. import git_config_watch as watch
    common = _common_dir(repo) if repo else None
    out = []
    for tid in sorted(set(live) & set(agents)):
        wt = (agents.get(tid) or {}).get("worktree")
        if not (wt and Path(wt).is_dir()):
            continue
        gd = _harness_git_dir(wt, common) if common else _git_dir(wt)
        found, todo = [], _redirects(wt, gd, common) if gd and common else []
        named = _git_dir(wt) if common and gd is None else None
        if named is not None and named.exists():
            # No entry is the worktree's and its .git names a directory git
            # would use: none git finds a repository in is put there.
            todo = [(Path(wt) / ".git", f"gitdir: {_NOWHERE}\n".encode(), ".git")]
        for path, value, name in todo:
            if path.is_dir() and not path.is_symlink():   # a cage that cannot hold .git
                with contextlib.suppress(OSError):
                    path.rename(path.with_name(f"{path.name}.planted.{time.time_ns()}"))
            watch._restore(path, value)
            found.append(name)
        if gd is None and not found:
            continue
        f = (gd or Path(_NOWHERE)) / "config.worktree"   # without gd: none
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
        named = ", ".join([*(f"its {n} pointed git elsewhere" for n in found),
                           *([f"its {f} named {', '.join(keys)}"] if keys else [])])
        why = (f"{run}/{tid}: {named[:240]}, which git would follow outside "
               "the cage; put back and the member stopped")
        wave.record(run, "config_planted", tid, why=why)
        wave.stop(run, tid, by=STOPPED_BY)
        out.append(why)
    return out

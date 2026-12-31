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
"""
from __future__ import annotations

import os
from pathlib import Path

from . import wave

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


def check_run(run: str, agents: dict, live) -> list[str]:
    """One sentence per live member of ``run`` whose ``config.worktree``
    named a program, each taken out and the member stopped. ``agents`` is
    the run state's ``agents``; ``live`` the ids of its live members."""
    from .. import git_config_watch as watch
    out = []
    for tid in sorted(set(live) & set(agents)):
        wt = (agents.get(tid) or {}).get("worktree")
        gd = _git_dir(wt) if wt and Path(wt).is_dir() else None
        f = gd / "config.worktree" if gd else None
        data = watch._read(f) if f else None
        keys = sorted({k for k, _ in watch._program_entries(data)})
        if not keys:
            continue
        why = (f"{run}/{tid}: its {f} named {', '.join(keys)[:200]}, which git "
               "would run outside the cage; taken out and the member stopped")
        (wave.run_dir(run) / f".{tid}.config.worktree.planted").write_bytes(data)
        watch._restore(f, (f'[remote "origin"]\n\tpushurl = '
                           f"{wave._PUSH_NOWHERE}\n").encode())
        wave.record(run, "config_planted", tid, why=why)
        wave.stop(run, tid, by=STOPPED_BY)
        out.append(why)
    return out

"""The harness lock on a member worktree, extracted from ``wave``.

A swarm member's worktree is locked while the member works in it, so no
``git worktree prune`` a member runs from its own shell can delete the
administrative registration under the shared ``.git/worktrees/``. Measured
2026-12-04: members ran ``git worktree prune`` from their own bash tool;
inside the member cage ``/tmp`` and the home directory are fresh tmpfs, so
every worktree whose directory lies there looks missing and the prune deleted
its admin entry -- the person's checkout then answered "fatal: not a git
repository". ``git config gc.worktreePruneExpire never`` does not stop a plain
prune (measured); ``git worktree lock`` does (measured on git 2.43: the entry
survives the prune, with the directory present or missing).

The cage (``api_client._member_git_binds``) is the CONTROL for this rule; the
lock here is the belt on top -- the harness's own registration must survive
even a prune a member runs from outside the cage.

Lives in its own module because ``wave`` is at its size budget ceiling and the
rule for that ratchet is "extract code; the ceiling is not raised"
(``tests/fixtures/module_size_budget.txt``). Behaviour and the exact reason
string are unchanged from the in-line version this replaces.

The ``git`` argument is ``wave._git`` (or an equivalent), passed in to avoid a
circular import; it runs git through ``safe_git`` so a member's worktree is the
member's to write.

``lock_member_worktree`` states its decision as an explicit ``if`` guard (does
the worktree directory exist?) so the mutation gate has a decisive changed line
to draw a mutant from and the direct-call tests have a decision to kill -- a
bare ``try/except/pass`` carries no such line, and a gate that could draw no
mutant measured nothing. ``unlock_member_worktree`` does NOT guard on the
registration: ``git worktree unlock`` already answers for a registration whose
directory is gone (measured rc 0), so a guard there would only add an
unobservable branch. Whether a registration exists is read by
``_registration_exists``, whose ``git worktree list`` failure is a distinct,
observable decision the tests pin.
"""
from __future__ import annotations

import subprocess
from pathlib import Path
from typing import Callable


def lock_member_worktree(repo: Path, wt: Path, run: str, tid: str,
                         git: Callable) -> None:
    """Lock the worktree ``wt`` the harness made, reason ``swarm member
    <run>/<tid>``.

    A lock a previous start left is kept: git refuses a second lock (rc 128,
    measured), the refusal below swallows it, and the resume keeps the reason
    the worktree already has. Never a failed start.

    The worktree directory must exist: a missing directory is not the harness
    to lock -- ``_launch`` creates it (``_worktree_back`` re-adds it) before
    this runs, so a missing one means the lock would name a worktree that is
    not there. The guard is the decision; its negation is a mutant the direct
    call below kills (it would make a git call for a path that does not exist).
    """
    if not wt.exists():
        return
    try:
        git(repo, "worktree", "lock", "--reason",
            f"swarm member {run}/{tid}", str(wt))
    except (subprocess.CalledProcessError, OSError):
        pass        # already locked, or git refused: never a failed start


def unlock_member_worktree(repo: Path, wt: Path, git: Callable) -> None:
    """Unlock the registration at ``wt`` before ``_worktree_back`` prunes it.

    A LOCKED registration survives ``worktree prune`` even with its directory
    missing (measured on git 2.43), and ``worktree add`` then refuses "a
    missing but locked worktree" (rc 128) -- so a resume after a directory loss
    would raise straight out of ``advance`` again, the very failure
    ``_worktree_back`` exists to fix. ``worktree unlock`` answers for a
    registration whose directory is gone (measured rc 0); the prune then drops
    the entry. No registration: git answers and the ``except`` swallows it, so
    there is nothing to guard and nothing to do.
    """
    try:
        git(repo, "worktree", "unlock", str(wt))
    except (subprocess.CalledProcessError, OSError):
        pass                                  # no registration: nothing to unlock


def _registration_exists(repo: Path, wt: Path) -> bool:
    """Whether a worktree registration exists at ``wt``.

    ``git worktree list --porcelain`` records the registration path as
    ``worktree <path>``; a LOCKED registration with a missing directory is
    still listed, so this answers for the registration whether or not its
    directory is present -- which is exactly the case the unlock must handle.

    Routed through ``safe_git.run`` (the lazy import ``wave._git`` uses to
    avoid a circular import): DELFIN's own git command lines go through
    ``safe_git`` so a member's worktree is the member's to write, and a
    literal ``["git", ...]`` here would be a second, weaker route the
    safe-git guard refuses. The list failure is a distinct decision, not
    folded into "absent": a repo git cannot list is not the same answer as a
    repo with no such worktree, and the tests pin each branch (a
    listed-present, a listed-absent, and a repo that cannot be listed).
    """
    from delfin.agent import safe_git
    r = safe_git.run(["worktree", "list", "--porcelain"], str(repo))
    if r.returncode != 0:
        return False            # git cannot list: no registration is known
    target = str(wt)
    for line in r.stdout.splitlines():
        if line.startswith("worktree ") and line[len("worktree "):] == target:
            return True
    return False
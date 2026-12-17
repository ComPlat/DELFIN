"""How many commits a branch carries that its base does not.

One question, asked by five places under ``swarm/``: the guard that holds an
ending without a deliverable (``final_guard.branch_commits``), the status and
per-package views of a run (``wave.status``, ``wave.packages``), and the
integrator-empty check with the arm listing it decides on
(``stages._arm_commits``, ``stages._integrator_empty``). Each spelled
``git rev-list --count <base>..<branch>`` itself, and five copies of one range
is five chances to drift: a wrong operator there (``...`` for ``..``) silently
changes which endings count as delivered, which is exactly the class of defect
the final-guard and empty-integrator holds exist to prevent.

The panel that lists branches for a person already answers this question
(``dashboard.branch_list.ahead_of_base``: the same ``rev-list --count`` over
the same range). Its body is not copied here -- a second body of the same git
read is a second thing to keep in step -- but the swarm does not read the count
THROUGH that module either, for two measured reasons:

* ``ahead_of_base`` turns a git that cannot answer into ``None``. The four
  in-swarm callers that catch around this question ask something narrower: the
  two in ``stages.py`` answer ``0`` on a failure (read as "this arm delivered
  nothing") and the two in ``wave.py`` answer ``None`` (read as "unknown").
  Those readings are the callers' own documented semantics; a helper that
  flattened them would change what a hold decides.
* ``delfin.dashboard`` sets environment variables and warning filters as it
  loads, and the swarm's tick would pay for that on every pass.

So this module spells the invocation once, in the service's own shape: it
raises whatever ``safe_git`` raises. :data:`GIT_ERRORS` names the tuple every
caller catches, so no future caller can catch a narrower one and lose a case.

Only ``final_guard.branch_commits`` reads through it in the landed tree: the
other four callers live in ``wave.py`` and ``stages.py``, which are land-gate
self-paths. Their routing is the tracked fixture
``tests/fixtures/rvc-protected-files.patch``, which a person applies.

Prior art: ``dashboard.branch_list.ahead_of_base`` (same range, panel-owned),
``wave._git`` (the swarm's safe_git wrapper -- it keeps the ``cwd``/``env``
handling its own callers read through, so it is passed IN by them rather than
built here), ``launch._git`` and ``job._git`` (member-launch and job paths, not
count readers).
"""
from __future__ import annotations

import subprocess
from pathlib import Path
from typing import Callable, Union

#: What every in-swarm caller catches around this question. One name, so a
#: future caller cannot spell a narrower tuple and lose a case.
GIT_ERRORS = (subprocess.CalledProcessError, OSError, ValueError)

#: A git runner in the shape of ``wave._git``: ``(repo, *args) -> str``.
GitRunner = Callable[..., str]

#: The base every caller falls back to when its task names none. Spelled with
#: ``origin/`` on purpose: a member's branch is compared against the remote main
#: it was cut from, not against whatever a local ``main`` happens to be.
DEFAULT_BASE = "origin/main"


def _safe_git() -> GitRunner:
    """The module's own runner: ``safe_git.check_output`` in the runner shape.

    ``safe_git.check_output(args, cwd)`` takes the argv as a list and the
    repository as ``cwd``; a git runner here is ``(repo, *args) -> str``, the
    ``wave._git`` shape. This adapter is what turns one into the other, with
    the same ``cwd=repo`` the inline ``wave._git(repo, ...)`` spellings the
    callers had -- so a count always asks the repository it was given.
    """
    from delfin.agent import safe_git
    return lambda repo, *args: safe_git.check_output(list(args), str(repo)).strip()


def count_ahead(git: GitRunner | None, repo: Union[Path, str], base: str,
                ref: str) -> int:
    """How many commits *ref* carries that *base* does not.

    The range is EXCLUSIVE of *base* and inclusive of *ref* --
    ``git rev-list --count <base>..<ref>`` -- which counts a branch's own
    commits and never the base's.

    *git* is the runner to use (``wave._git`` where the caller needs its
    ``cwd``/``env`` handling); ``None`` means the module's own safe_git
    adapter, which asks the repository passed as *repo* (``cwd=repo``, the
    same as the inline spellings). It is a parameter rather than a module-level
    import so a test can replace the reading once and watch every caller's
    result move -- which is what proves a caller goes through here.

    A failure stays a failure: this returns no default. Empty output (a runner
    that answered ``""``) is read as ``0`` via the ``int(out or 0)`` pattern the
    inline spellings used, which maps only a FALSY answer to zero -- whitespace
    or non-integer text still raises ``ValueError``, exactly as it did inline.
    """
    return int((git or _safe_git())(repo, "rev-list", "--count",
                                    f"{base}..{ref}") or 0)

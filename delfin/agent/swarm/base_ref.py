"""What "the base" is: resolving and refreshing the land check's base ref.

Extracted from :mod:`delfin.agent.swarm.landcheck` (the size budget; the
behaviour and its defects are documented there and in the tests named below).
Three questions, in this order, and the order is the whole point:

1. A CONFIGURED remote first: ``"<remote>/<branch>"`` whose first segment is
   a configured remote (:func:`configured_remotes`) is ALWAYS fetched from
   that remote and resolved as the fully qualified ``refs/remotes/<base>``
   (:func:`remote_tracking_tip`) -- never by the bare name. A worktree
   shares ``refs/heads``, so a member can create ``refs/heads/origin/main``
   at its own HEAD; a local-first lookup then hands the land check the
   bundle's own commit with ``ok`` True and no fetch, and the bundle is
   measured against itself (measured 2026-12-18, review of #1283).
   ``origin/main`` is a remote-tracking ref: it names main as of the last
   ``git fetch``, not as it is now, so the land fetches it per duty (the
   stale-base comparison w62 was refused for). A failure to reach the remote
   is a RESULT, not an exception: the merge still runs on the ref as it
   stands, and ``refreshed["ok"] is False`` says so.
2. :func:`local_branch_tip` -- a base whose first segment is NOT a
   configured remote is a LOCAL branch (``refs/heads/<base>``): it resolves
   locally and is NEVER fetched. The field case this answers (2026-12-17,
   wave q-stacked-base): a stacked wave's lander has
   ``task["base"] = "wave/<run>/zz-land"`` -- a local branch of ANOTHER
   run's integration, carried in the same repository. The old code split on
   the first ``/`` blindly, read that as remote ``wave`` + branch, and the
   fetch answered ``fatal: 'wave' does not appear to be a git repository``.
   A local branch no configured remote tracks has nothing to refresh it
   from; a local name that ALSO exists on a configured remote (``main``
   beside ``origin/main``) is reported NOT current, since whether it lags is
   not knowable without fetching -- the caller names ``<remote>/<branch>``.
3. Anything else fails CLOSED with a clear sentence naming the base: a ref
   that is neither a local branch nor a tracking ref of a configured remote.
   No git error string is forwarded as the answer -- the caller refuses, and
   the lander reads a reason, not a traceback fragment.

``origin/main`` keeps working on the paths that have a configured origin;
``HEAD``-style bases and hand-copied refs keep the old "as it stands, never
current" answer. Everything here runs through :func:`_operator_git`: git on
the OPERATOR's repository with no worktree's configuration in the way, so no
member's ``config.worktree`` chooses where "main" comes from (measured
2026-12-06: a member's insteadOf rewrite made the per-land fetch fast-forward
the shared ``refs/remotes/origin/main`` to the member's own commit).
"""
from __future__ import annotations

import subprocess


def _operator_git(args, repo, *, timeout: int = 120):
    """git on the operator's repository, with no worktree's configuration.

    ``GIT_DIR`` is the repository's COMMON directory, so git reads the
    repository's own ``config`` (and the main worktree's ``config.worktree``)
    and never a linked worktree's ``worktrees/<id>/config.worktree``. Measured
    2026-12-06: a member that wrote ``url.<its own>.insteadOf <origin's url>``
    into its ``config.worktree`` had the per-land fetch, run in its worktree,
    fetch ITS "main" and fast-forward the shared ``refs/remotes/origin/main``
    to the bundle's commit; the bundle then measured clean against itself.
    """
    from delfin.agent import safe_git
    got = safe_git.run(["rev-parse", "--path-format=absolute", "--git-common-dir"],
                       str(repo), timeout=timeout)
    common = (got.stdout or "").strip() if got.returncode == 0 else ""
    if not common:
        said = " ".join((got.stderr or "").split())[:200]
        return subprocess.CompletedProcess(
            list(args), got.returncode or 1, "",
            f"{repo} is not a git repository the harness can read ({said})")
    return safe_git.run(list(args), common, timeout=timeout, env={"GIT_DIR": common})


def base_commit(repo, base: str) -> str:
    """The commit ``base`` names in the operator's repository, or ``""``.

    As of the last fetch -- nothing is fetched here. Through
    :func:`_operator_git`, so no worktree's configuration decides it.
    """
    got = _operator_git(["rev-parse", "--verify", "-q", f"{base}^{{commit}}"], repo)
    return (got.stdout or "").strip() if got.returncode == 0 else ""


def local_branch_tip(repo, base: str, *, timeout: int = 120) -> str:
    """The commit ``refs/heads/<base>`` names, or ``""`` when there is none.

    THE check for a stacked wave's base: ``wave/<run>/zz-land`` is a local
    branch of the harness's repository (another run's integration branch),
    not a remote-tracking ref, and looking it up under ``refs/heads/`` says
    so without asking any remote. Anchored at both ends: ``refs/heads/`` in
    front and ``--verify`` with the ``^{commit}`` peel, so a tag, a remote
    tracking ref or a loose match of the same name is not read as a local
    branch. A repository git cannot read answers ``""`` -- fail closed: no
    local branch found means the caller does not claim a local resolution.
    """
    got = _operator_git(["rev-parse", "--verify", "-q",
                         f"refs/heads/{base}^{{commit}}"], repo, timeout=timeout)
    return (got.stdout or "").strip() if got.returncode == 0 else ""


def remote_tracking_tip(repo, base: str, *, timeout: int = 120) -> str:
    """The commit ``refs/remotes/<base>`` names, or ``""`` when there is none.

    The fully qualified lookup for a base that names a configured remote: a
    local branch of the same name (``refs/heads/origin/main``, which any
    member can create in the shared repository) would otherwise win git's
    bare-name resolution and make the bundle's base its own HEAD. Anchored
    with ``refs/remotes/`` and ``--verify`` + the ``^{commit}`` peel, like
    :func:`local_branch_tip`; a repository git cannot read answers ``""``.
    """
    got = _operator_git(["rev-parse", "--verify", "-q",
                         f"refs/remotes/{base}^{{commit}}"], repo,
                        timeout=timeout)
    return (got.stdout or "").strip() if got.returncode == 0 else ""


def configured_remotes(repo, *, timeout: int = 120) -> list[str]:
    """The remotes the OPERATOR's repository has, by name (``["origin"]``).

    ``git remote`` reads the common-dir config through :func:`_operator_git`,
    so this is the repository's own answer -- not a member worktree's. The
    fetch in :func:`refresh_base` names a remote only when it is in this
    list; a first path segment that names no remote ("wave") is not an
    addressable remote, and fetching it can only ever fail with git's own
    "does not appear to be a git repository" -- the string the lander read as
    its "stale base" verdict in the field case. A repository whose remote
    list cannot be read answers ``[]``: fail closed, nothing is fetched.
    """
    got = _operator_git(["remote"], repo, timeout=timeout)
    if got.returncode != 0:
        return []
    return (got.stdout or "").split()


def refresh_base(repo, base: str = "origin/main", *, timeout: int = 120) -> dict:
    """Resolve ``base`` -- from its configured remote when it names one, else
    as a local branch -- and say whether the answer is current.

    Input: the OPERATOR's repository (:func:`operator_repo`, never a member's
    worktree) and the ref to merge in (``origin/main``, or a stacked wave's
    local base branch ``wave/<run>/zz-land``). Output: ``{"ok", "ref",
    "remote", "before", "after", "sha", "why"}`` -- ``sha`` the commit the
    base resolves to, which is what every later git call of the duty is
    handed; ``ok`` says the answer is CURRENT: a remote-tracking ref after a
    successful fetch; a local branch no configured remote tracks (the
    stacked wave's base) as its own tip in this repository; NOT a local
    branch that exists beside a configured remote's branch of the same name
    (a local ``main`` may lag ``origin/main``), and never a ref that is
    neither.

    The order is the fix (module docstring): a first segment that is a
    CONFIGURED remote always takes the remote path -- a worktree shares
    ``refs/heads``, so a member can create ``refs/heads/origin/main`` at its
    own HEAD and a bare-name lookup would then measure the bundle against
    itself. The fetch and the lookup are both fully qualified
    (``refs/remotes/<base>``), and ``refs/heads/<base>`` is consulted only
    when the first segment is not a configured remote. Anything else fails
    closed with a clear sentence naming ``base``. A ref that resolves to
    neither a local branch nor a remote-tracking branch of a configured
    remote -- a hand-copied ref, a tag, a commit id -- keeps its value
    (``sha`` = as it stands) but is reported NOT current, never as current.

    Only the remote's own refspec is fetched -- no ``--tags``, no refspec the
    caller names -- and a failure to reach the remote is a RESULT, not an
    exception: the merge still runs, on the ref as it stands, and
    ``refreshed["ok"] is False`` says so. The fetch runs in the operator's
    repository through :func:`_operator_git`, so no member's configuration
    chooses where "main" comes from.
    """
    out = {"ok": False, "ref": base, "remote": "", "before": "", "after": "",
           "sha": "", "why": ""}

    remotes = configured_remotes(repo, timeout=timeout)
    remote, _, branch = base.partition("/")
    if branch and remote in remotes:
        # A configured remote WINS over a local branch of the same name: the
        # refs are shared with every worktree, so resolving the bare name
        # would take a planted refs/heads/origin/main for the base.
        out["remote"] = remote
        out["before"] = remote_tracking_tip(repo, base, timeout=timeout)
        # The fetch writes a private ref of a name nobody can guess, and the
        # tracking ref is then set with ``--no-deref``. A forced fetch
        # straight into ``refs/remotes/<base>`` writes THROUGH a symbolic
        # ref (a file write makes one) over whatever it names -- a sibling
        # member's branch -- and neither a check before the fetch (a
        # re-planted ref wins the race; ``symbolic-ref -q`` also answers 128,
        # not 1, for a target such as ``refs/heads/x/../y`` that the fetch
        # still follows) nor a delete closes that. ``update-ref --no-deref``
        # replaces the ref itself, symbolic or not.
        # The update is unconditional: the tracking ref lives in the shared
        # ``refs/``, so a member can move it (a fetch from ``.`` or a file
        # write), and a fast-forward-only refresh would leave the planted
        # commit standing as "the base". The remote's answer wins.
        import uuid
        private = f"refs/delfin-refresh/{uuid.uuid4().hex}"
        r = _operator_git(["fetch", "--quiet", "--no-tags", "--refmap=",
                           remote, f"+refs/heads/{branch}:{private}"], repo,
                          timeout=timeout)
        sha = ""
        if r.returncode == 0:
            got = _operator_git(["rev-parse", "--verify", "-q",
                                 f"{private}^{{commit}}"], repo,
                                timeout=timeout)
            sha = (got.stdout or "").strip() if got.returncode == 0 else ""
            if sha:
                r = _operator_git(["update-ref", "--no-deref",
                                   f"refs/remotes/{base}", sha], repo,
                                  timeout=timeout)
        _operator_git(["update-ref", "--no-deref", "-d", private], repo,
                      timeout=timeout)
        if r.returncode != 0:
            said = " ".join(((r.stderr or "") or (r.stdout or "")).split())[:200]
            out["why"] = (f"the base could not be refreshed from {remote}"
                          + (f" ({said})" if said else "")
                          + "; it is the ref as of the last fetch")
            out["after"] = out["sha"] = out["before"]
            return out
        # The commit the remote answered, not a re-read of the shared ref,
        # which a symbolic ref planted after the update would redirect.
        out["after"] = out["sha"] = sha
        out["ok"] = bool(out["after"])
        if not out["ok"]:
            out["why"] = f"{remote} answered but {base} still does not resolve"
        return out
    local = local_branch_tip(repo, base, timeout=timeout)
    if local:
        # Only when the first segment is not a configured remote: the stacked
        # wave's base (module docstring) is such a local branch and has no
        # remote to refresh it from. A local name a configured remote also
        # tracks (main beside origin/main) may lag it and is not current.
        out["before"] = out["after"] = out["sha"] = local
        shadows = [name for name in remotes
                   if remote_tracking_tip(repo, f"{name}/{base}",
                                          timeout=timeout)]
        if shadows:
            out["why"] = (f"{base} is a local branch and {shadows[0]}/{base} "
                          f"exists on a configured remote; whether the local "
                          f"branch is current cannot be told without fetching "
                          f"-- name the base as {shadows[0]}/{base} to have "
                          f"it refreshed")
            return out
        out["ok"] = True
        return out
    out["before"] = base_commit(repo, base)
    # Neither a local branch nor a remote of this repository. Fail closed with
    # the harness's own sentence -- never git's error string, which the lander
    # cannot act on and which reads as a "stale base" verdict for a base that
    # was never remote-tracking at all.
    out["sha"] = out["before"]
    if not out["before"]:
        out["why"] = (f"{base} is neither a local branch nor a tracking ref of "
                      f"a configured remote of this repository; the land cannot "
                      f"resolve it (configured remotes: "
                      f"{', '.join(configured_remotes(repo, timeout=timeout)) or 'none'})")
        return out
    out["why"] = (f"{base} is neither a local branch nor a tracking ref of a "
                  f"configured remote; it is the ref as it stands, never current")
    return out

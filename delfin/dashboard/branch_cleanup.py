"""Clean up: merged branches and stale worktrees, deleted on request, undoable.

Input: a checkout, an optional ``gh``, ``stale_days`` and the paths of
worktrees that must not be touched (running previews). Output of
:func:`candidates`: ``(candidates, kept)``.

A local **branch** is a candidate when it is fully merged into
``origin/main``, or when its pull request is merged or closed (a squash
merge leaves its commits outside ``origin/main``; ``unmerged`` counts
them). Never a candidate: ``main``, the branch the checkout is on, a
branch checked out in a worktree that is kept. A branch held only by a
worktree that is itself a candidate carries ``after=<that path>`` and is
deleted after it, in the same run.

A **worktree** (never the main one, never the checkout asked about, never
a protected path) is a candidate when its directory is gone -- and only
then when its commit is on a branch, a remote-tracking ref or a tag, and
its administrative entry (``.git/worktrees/<name>``) is older than
``stale_days``, because a tree moved with ``mv`` or sitting on an unmounted
drive looks exactly like a deleted one (:func:`vanished_refusal`) -- or when it
is clean and its branch is merged / has a merged or closed pull request /
lost its upstream, or it is detached at a commit ``origin/main`` contains,
or nothing changed in it for ``stale_days``. Kept, with the reason:
uncommitted or untracked changes, commits on no branch, a lock, a live
agent session (its sidecar, asked through
``agent_sessions._worktree_is_orphaned``), running background jobs, and
any process of this user using it (``worktree_use.in_use``: working
directory, open or mapped file, executable; asked again at deletion).

:func:`delete` re-checks every rule at the moment of deletion -- the sha
must be the one listed, the branch must not be ``main``, current or
checked out anywhere, a detached tree's commit must still be on some ref, a
vanished tree's entry must still pass :func:`vanished_refusal` -- and needs ``confirm_unmerged=True`` for a branch
with commits not in ``origin/main``. It runs ``git worktree remove``
(without ``--force``: git refuses a tree that is not clean) and
``git branch -D``; nothing is pushed and no remote-tracking ref is
touched. Every deletion is appended to ``~/.delfin/branch_cleanup.jsonl``
with the sha and the command that restores it.

Rejected: ``git worktree remove --force`` (deletes uncommitted work that
no log can bring back) and deleting remote branches (other people's
checkouts track them; the remote is not this list's business).
"""

from __future__ import annotations

import json
import os
import shlex
import time
from dataclasses import dataclass, field
from pathlib import Path
from typing import Iterable, Optional

from delfin.dashboard import branch_list as BL

DEFAULT_STALE_DAYS = 14


@dataclass
class Candidate:
    kind: str                 # branch | worktree
    name: str                 # branch name, or the worktree path
    sha: str
    reason: str
    unmerged: int = 0         # commits not in origin/main
    path: str = ""            # worktree path
    branch: str = ""          # the worktree's branch, "" when detached
    after: str = ""           # branch: the worktree removed first
    upstream: str = ""
    prunable: bool = False

    @property
    def key(self) -> str:
        return f"{self.kind}:{self.name}"


@dataclass(frozen=True)
class Kept:
    kind: str
    name: str
    why: str


@dataclass
class Report:
    deleted: list = field(default_factory=list)
    skipped: list = field(default_factory=list)   # (name, why)
    undo: list = field(default_factory=list)
    log_path: str = ""


def _log_path() -> Path:
    """Resolved per call, so a redirected home moves it."""
    return Path.home() / ".delfin" / "branch_cleanup.jsonl"


def _same(a, b) -> bool:
    try:
        return Path(a).resolve() == Path(b).resolve()
    except OSError:
        return str(a) == str(b)


def worktrees(repo) -> list[dict]:
    """``git worktree list --porcelain`` as dicts; the first is the main one."""
    raw = BL._out(repo, "worktree", "list", "--porcelain")
    out: list[dict] = []
    cur: dict = {}
    for line in raw.splitlines() + [""]:
        if not line.strip():
            if cur.get("worktree"):
                out.append(cur)
            cur = {}
            continue
        key, _, value = line.partition(" ")
        cur[key] = value if value else True
    for row in out:
        row["branch"] = str(row.get("branch") or "").replace("refs/heads/", "")
    return out


#: The reason prefix ``swarm.wtlock.lock_member_worktree`` writes. A lock
#: with it is the swarm harness holding a member's worktree, not a person's
#: "not this one", and the two are named apart so neither is read as the other.
HARNESS_LOCK_PREFIX = "swarm member "


def lock_reason(row: dict) -> str:
    """Why a locked worktree row is kept, naming who holds the lock.

    ``git worktree list --porcelain`` gives ``locked <reason>`` (or a bare
    ``locked``, parsed to True). A harness lock names the run and member and
    says how it ends; any other lock is a person's.
    """
    reason = row.get("locked")
    if isinstance(reason, str) and reason.startswith(HARNESS_LOCK_PREFIX):
        who = reason[len(HARNESS_LOCK_PREFIX):]
        return (f"locked by the swarm harness for member {who}: stop or close "
                "that run, then `git worktree unlock` it")
    return "locked (git worktree lock)"


def _held_by(repo) -> dict[str, list[str]]:
    held: dict[str, list[str]] = {}
    for row in worktrees(repo):
        if row.get("branch"):
            held.setdefault(row["branch"], []).append(row["worktree"])
    return held


def _toplevel(repo) -> str:
    return BL._out(repo, "rev-parse", "--show-toplevel") or str(repo)


def _upstream(repo, branch: str) -> tuple[str, bool]:
    """(upstream name, gone?)"""
    raw = BL._out(repo, "for-each-ref",
                  "--format=%(upstream:short)|%(upstream:track)",
                  f"refs/heads/{branch}")
    up, _, track = raw.partition("|")
    return up, "gone" in track


def _changes(path: str) -> str:
    return BL._out(path, "status", "--porcelain")


#: Ignored entries a test or a tool run leaves behind. ``branch_ops`` already
#: strips exactly these before it judges a tree, and calls them "not work"; a
#: worktree that a suite ran in must stay removable.
_DERIVED_IGNORED = frozenset({
    "__pycache__", ".pytest_cache", ".ruff_cache", ".mypy_cache",
    ".hypothesis", ".ipynb_checkpoints", "node_modules", ".venv",
    "*.pyc", "*.pyo",
})


def ignored_work(path: str) -> list[str]:
    """Ignored entries in *path* that no commit records and no tool rebuilds.

    Plain ``status --porcelain`` omits ``!!`` rows, so a ``results/energy.out``
    under a ``.gitignore``d ``results/`` reads as "nothing here" -- and it is
    exactly what ``git worktree remove`` then takes away, with no commit and no
    undo log behind it. A person who ignores a directory did not say "delete
    it"; they said "keep it out of the index".

    Output of a test or tool run (:data:`_DERIVED_IGNORED`) is excluded: it is
    rebuilt by running the tool again, and counting it would make every tree a
    suite ever ran in permanent. The rule is asked of EVERY component of the
    entry's path: the listing names the files inside an ignored directory
    (``.pytest_cache/v/cache/nodeids``), whose last component is no cache name.

    Raises :class:`IgnoredUnlisted` when git cannot answer: an empty answer
    from a failed listing is not "nothing ignored" (see :func:`ignored_refusal`).
    """
    out: list[str] = []
    for raw in _ignored_entries(path):
        entry = raw[3:].strip().strip('"').rstrip("/")
        if any(_derived(part) for part in entry.split("/")):
            continue
        out.append(entry)
    return out


def _derived(name: str) -> bool:
    return name in _DERIVED_IGNORED or any(
        name.endswith(s[1:]) for s in _DERIVED_IGNORED if s.startswith("*"))


class IgnoredUnlisted(RuntimeError):
    """``git status --ignored`` did not answer, so nothing is known."""


def _ignored_entries(path: str) -> list[str]:
    """The ``!!`` lines of *path*, files inside ignored directories too.

    ``--untracked-files=all`` lists the FILES an ignored directory holds,
    which is what a person needs named: "results/" says the directory, and
    "results/energy.out" says the measurement that would be lost.
    """
    r = BL._git(path, "status", "--porcelain", "--ignored",
                "--untracked-files=all")
    if r.returncode != 0:
        raise IgnoredUnlisted((r.stderr or r.stdout or "").strip()
                              or f"git status exited {r.returncode}")
    return [line for line in r.stdout.splitlines() if line.startswith("!! ")]


def ignored_refusal(path: str, *, now: bool = False) -> str:
    """Why *path* may not be removed for its ignored files; "" when it may.

    The one place both :func:`candidates` and :func:`delete` ask, so the
    listing and the removal cannot word or decide it differently. FAILS
    CLOSED: a listing git could not produce refuses, naming why, because
    ``git worktree remove`` deletes ignored files without asking.
    """
    try:
        ignored = ignored_work(path)
    except IgnoredUnlisted as exc:
        return f"its ignored files could not be listed ({exc})"
    if not ignored:
        return ""
    return ("it holds ignored files no commit records"
            + (" now" if now else "") + ": " + ", ".join(ignored[:4])
            + (" …" if len(ignored) > 4 else ""))


def _base_contains(repo, sha: str, base: str) -> bool:
    """Does *base* contain commit *sha*? ``merge-base --is-ancestor``'s answer.

    One place for the question, so a detached worktree is judged by ancestry
    and never by a branch name it does not have: the same call
    :func:`candidates` makes for a worktree row, reused by the report that
    answers the same question for the same tree.
    """
    if not sha:
        return False
    return BL._git(repo, "merge-base", "--is-ancestor", sha,
                   base).returncode == 0


def _commits_on_no_branch(path: str) -> int:
    raw = BL._out(path, "rev-list", "--count", "HEAD", "--not",
                  "--branches", "--remotes", "--tags")
    try:
        return int(raw)
    except ValueError:
        return 0


def _commits_on_no_ref(repo, sha: str) -> Optional[int]:
    """How many commits of *sha* no branch, remote-tracking ref or tag holds.

    ``None`` when git cannot answer (an unknown or collected commit): the
    callers that decide a removal read that as "not safe", where
    :func:`_commits_on_no_branch` -- the listing's own question -- reads 0.
    """
    if not sha:
        return None
    r = BL._git(repo, "rev-list", "--count", sha, "--not", "--branches",
                "--remotes", "--tags")
    try:
        return int(r.stdout.strip()) if r.returncode == 0 else None
    except ValueError:
        return None


#: The reason :func:`candidates` gives a clean worktree on an unmerged branch
#: that its idle rule did not offer. Named once, so a caller that re-words
#: only THIS reason (``sprawl``) can recognise it and leave every more
#: specific one alone.
RECENT_UNMERGED = "recent and not merged"


def _admin_dir(repo, path: str) -> str:
    """The ``.git/worktrees/<name>`` directory of worktree *path*, or "".

    ``git worktree list`` names the tree, not its entry; the entry is the one
    whose ``gitdir`` file points at ``<path>/.git``.
    """
    common = BL._out(repo, "rev-parse", "--path-format=absolute",
                     "--git-common-dir")
    if not common:
        return ""
    root = os.path.join(common, "worktrees")
    try:
        names = sorted(os.listdir(root))
    except OSError:
        return ""
    for name in names:
        try:
            target = Path(root, name, "gitdir").read_text(
                encoding="utf-8").strip()
        except OSError:
            continue
        if target and _same(os.path.dirname(target), path):
            return os.path.join(root, name)
    return ""


def _entry_mtime(admin: str) -> float:
    """The newest change in an administrative entry: the directory, its files
    and its reflog. Any of them moving says somebody still uses the tree."""
    stamps = []
    try:
        names = os.listdir(admin)
    except OSError:
        names = []
    for p in [admin] + [os.path.join(admin, n) for n in names] + [
            os.path.join(admin, "logs", "HEAD")]:
        try:
            stamps.append(os.stat(p).st_mtime)
        except OSError:
            pass
    return max(stamps) if stamps else 0.0


def vanished_refusal(repo, path: str, sha: str, *, stale_days: float,
                     now: Optional[float] = None) -> str:
    """Why the entry of a worktree whose directory is gone must stay; "" if not.

    A directory that is not there was not necessarily deleted: ``mv`` moves a
    tree without telling git, and a path on an unmounted drive or a stale NFS
    mount is "gone" until it is mounted again. Removing the entry then cuts
    the moved tree off its repository, and a detached tree's commits -- on no
    branch, held only by the entry's own reflog -- are garbage for the next
    ``gc``. So two things are asked, both again at deletion:

    * the commit is reachable from a branch, a remote-tracking ref or a tag
      (``rev-list --count <sha> --not --branches --remotes --tags`` is 0);
    * the entry has not changed for *stale_days* (inclusive, the window both
      screens use). Git itself keeps such entries for three months
      (``gc.worktreePruneExpire``) before its own prune takes them.

    FAILS CLOSED: a commit git cannot count, or an entry that cannot be
    found, refuses.
    """
    if not sha:
        return "its directory is gone and no commit is recorded for it"
    count = _commits_on_no_ref(repo, sha)
    if count is None:
        return (f"its directory is gone and git could not say whether commit "
                f"{sha[:10]} is on a branch")
    if count:
        return (f"its directory is gone but it has {count} commit(s) on no "
                "branch -- a moved or unmounted tree looks the same")
    admin = _admin_dir(repo, path)
    if not admin:
        return "its directory is gone and its entry in .git/worktrees is not found"
    now = time.time() if now is None else float(now)
    age = max(0.0, (now - _entry_mtime(admin)) / 86400.0)
    if age <= float(stale_days):
        return (f"its directory is gone, but its entry changed {age:.1f} days "
                f"ago, inside the {float(stale_days):g}-day window -- a moved "
                "or unmounted tree looks the same")
    return ""


def _last_activity(path: str) -> float:
    times = []
    raw = BL._out(path, "log", "-1", "--format=%ct", "HEAD")
    try:
        times.append(float(raw))
    except ValueError:
        pass
    gitdir = BL._out(path, "rev-parse", "--path-format=absolute", "--git-dir")
    if gitdir:
        for name in ("index", "HEAD"):
            try:
                times.append(os.stat(os.path.join(gitdir, name)).st_mtime)
            except OSError:
                pass
    return max(times) if times else 0.0


def _session_hold(path: str) -> str:
    """Why an agent session worktree must stay, or ""."""
    try:
        from delfin.dashboard import agent_sessions as AS
        side = AS.read_worktree_sidecar(path)
        if not side:
            return ""
        if not _same(side.get("path") or "", path):
            return ""
        why = AS._worktree_is_orphaned(
            side, saved_workspaces=AS._saved_session_workspaces())
        return f"agent session worktree: {why}" if why else ""
    except Exception:
        return ""


def _jobs_hold(path: str) -> str:
    try:
        from delfin.agent.worktree import jobs_holding_worktree
        jobs = jobs_holding_worktree(path)
    except Exception:
        jobs = []
    return f"{len(jobs)} background job(s) running in it" if jobs else ""


def _prunable_entry(repo, path: str) -> str:
    """Remove ONE worktree whose directory is gone; "" on success, else why.

    ``git worktree prune`` was what this replaced, and it was a measured
    defect: prune takes EVERY prunable entry in the repository, including
    worktrees no plan named and no person saw. ``worktree remove <path>`` is
    the per-entry form -- git's own documentation names a missing directory as
    the case it prunes that one entry for -- so the blast radius is the row
    that was planned.

    If a git old enough to need ``prune`` ever meets this, the refusal is the
    outcome: nothing is removed and the person is told, rather than falling
    back to the repo-wide form.
    """
    r = BL._git(repo, "worktree", "remove", path)
    if r.returncode == 0:
        return ""
    return (r.stderr or r.stdout or "git worktree remove failed").strip()


def _pr_note(prs: dict, branch: str):
    pr = prs.get(branch)
    if pr is not None and pr.state in ("MERGED", "CLOSED"):
        return pr
    return None


def candidates(repo, *, gh: Optional[str] = "auto",
               stale_days: float = DEFAULT_STALE_DAYS,
               now: Optional[float] = None,
               protect_paths: Iterable[str] = (),
               refresh: bool = False,
               include_unmerged: bool = False) -> tuple[list[Candidate], list[Kept]]:
    """What Clean up offers to delete, and what it keeps (with why).

    ``include_unmerged`` also offers the local branches with commits not in
    ``origin/main`` and no merged or closed pull request (the only route to
    delete one from the dashboard); their ``unmerged`` count is set, so
    :func:`delete` still wants the second confirmation."""
    now = time.time() if now is None else float(now)
    base = BL.base_ref(repo)
    prs = BL.pull_requests(repo, gh, refresh=refresh) or {}
    merged = set(BL.merged_local_branches(repo, base))
    current = BL.current_branch(repo)
    top = _toplevel(repo)
    protect = [str(p) for p in protect_paths]
    cands: list[Candidate] = []
    kept: list[Kept] = []
    wt_cands: dict[str, Candidate] = {}

    rows = worktrees(repo)
    from delfin.dashboard.worktree_use import in_use
    used = in_use([r["worktree"] for i, r in enumerate(rows)
                   if i and not _same(r["worktree"], top)
                   and os.path.isdir(r["worktree"])])
    for i, row in enumerate(rows):
        path = row["worktree"]
        if i == 0 or _same(path, top):
            continue
        branch = row.get("branch") or ""
        sha = str(row.get("HEAD") or "")
        if any(_same(path, p) for p in protect):
            kept.append(Kept("worktree", path, "a running branch preview"))
            continue
        if row.get("locked"):
            kept.append(Kept("worktree", path, lock_reason(row)))
            continue
        if row.get("prunable") or not os.path.isdir(path):
            vanished = vanished_refusal(repo, path, sha,
                                        stale_days=stale_days, now=now)
            if vanished:
                kept.append(Kept("worktree", path, vanished))
                continue
            c = Candidate("worktree", path, sha, "its directory is gone",
                          path=path, branch=branch, prunable=True)
            cands.append(c)
            wt_cands[path] = c
            continue
        hold = (used.get(path) or _session_hold(path) or _jobs_hold(path))
        if hold:
            kept.append(Kept("worktree", path, hold))
            continue
        if _changes(path):
            kept.append(Kept("worktree", path, "uncommitted or untracked changes"))
            continue
        ignored = ignored_refusal(path)
        if ignored:
            # Not offered at all: removing the tree removes these, and no undo
            # log can bring a file that was never committed back.
            kept.append(Kept("worktree", path, ignored))
            continue
        if not branch and _commits_on_no_branch(path):
            kept.append(Kept("worktree", path,
                             "has commits that are on no branch"))
            continue
        reason = ""
        if branch:
            pr = _pr_note(prs, branch)
            _up, gone = _upstream(repo, branch)
            if branch in merged:
                reason = f"branch {branch} is merged into {base}"
            elif pr is not None:
                reason = f"branch {branch}: PR #{pr.number} {pr.state.lower()}"
            elif gone:
                reason = f"branch {branch}: its upstream is gone"
        elif sha and _base_contains(repo, sha, base):
            reason = f"detached at a commit {base} contains"
        if not reason:
            idle = now - _last_activity(path)
            if idle > float(stale_days) * 86400:
                reason = f"no change for {int(idle // 86400)} days"
        if not reason:
            why = ("it is detached at a commit " + base + " does not contain"
                   if not branch else RECENT_UNMERGED)
            kept.append(Kept("worktree", path, why))
            continue
        c = Candidate("worktree", path, sha, reason, path=path, branch=branch)
        cands.append(c)
        wt_cands[path] = c

    held = _held_by(repo)
    refs: dict[str, tuple[str, str]] = {}
    for line in BL._out(repo, "for-each-ref",
                        "--format=%(refname:short)|%(objectname)|%(upstream:short)",
                        "refs/heads").splitlines():
        name, _, rest = line.partition("|")
        sha, _, up = rest.partition("|")
        refs[name.strip()] = (sha.strip(), up.strip())
    for name in sorted(refs):
        if not name or name == "main" or name == current:
            continue
        pr = _pr_note(prs, name)
        if name in merged:
            reason = f"merged into {base}"
        elif pr is not None:
            reason = f"PR #{pr.number} {pr.state.lower()}"
        elif include_unmerged:
            n = BL.ahead_of_base(repo, name, base) or 0
            reason = f"{n} commit(s) not in {base}"
        else:
            continue
        holders = held.get(name, [])
        after = ""
        if holders:
            removable = [p for p in holders if p in wt_cands]
            if len(removable) != len(holders):
                # Held by a worktree the report keeps. Say so: a branch that
                # vanishes from the list without a reason reads as "nothing
                # here", and a person then cannot tell a merged branch from an
                # unmerged one.
                stay = [p for p in holders if p not in wt_cands]
                kept.append(Kept("branch", name,
                                 "it is checked out in " + ", ".join(stay)))
                continue
            if len(holders) != 1:
                kept.append(Kept("branch", name,
                                 "it is checked out in " + ", ".join(holders)))
                continue
            after = removable[0]
        sha, up = refs[name]
        unmerged = 0 if name in merged else (BL.ahead_of_base(repo, name, base) or 0)
        cands.append(Candidate("branch", name, sha, reason, unmerged=unmerged,
                               after=after, upstream=up))
    return cands, kept


def _branch_refusal(repo, name: str) -> str:
    if name == "main":
        return "main is never deleted"
    if name == BL.current_branch(repo):
        return "it is the branch this checkout is on"
    for row in worktrees(repo):
        if row.get("branch") == name:
            return f"it is checked out in {row['worktree']}"
    if BL._git(repo, "show-ref", "--verify", "--quiet",
               f"refs/heads/{name}").returncode != 0:
        return "it is not a local branch"
    return ""


def delete_refusals(repo, names: Iterable[str]) -> dict[str, str]:
    """``{name: why it may not be deleted}`` ("" = may be, under
    :func:`delete`'s rules), with the worktree list read once."""
    names = list(names)
    current = BL.current_branch(repo)
    held = _held_by(repo)
    local = set(BL._out(repo, "for-each-ref", "--format=%(refname:short)",
                        "refs/heads").splitlines())
    out = {}
    for name in names:
        if name == "main":
            out[name] = "main is never deleted"
        elif name not in local:
            out[name] = "it is not a local branch"
        elif name == current:
            out[name] = "it is the branch the shared checkout is on"
        elif held.get(name):
            out[name] = f"it is checked out in {held[name][0]}"
        else:
            out[name] = ""
    return out


def _undo_branch(repo, name: str, sha: str, upstream: str) -> str:
    q = shlex.quote
    cmd = f"git -C {q(str(repo))} branch {q(name)} {sha}"
    if upstream:
        cmd += f" && git -C {q(str(repo))} branch --set-upstream-to={q(upstream)} {q(name)}"
    return cmd


def _undo_worktree(repo, c: Candidate) -> str:
    q = shlex.quote
    if c.branch:
        return f"git -C {q(str(repo))} worktree add {q(c.path)} {q(c.branch)}"
    return f"git -C {q(str(repo))} worktree add --detach {q(c.path)} {c.sha}"


def _log(entry: dict) -> str:
    try:
        from delfin.agent.state_paths import ensure_dir, open_append, secure_file
        path = _log_path()
        ensure_dir(path.parent)
        with open_append(path) as fh:
            fh.write(json.dumps(entry) + "\n")
        secure_file(path)
        return str(path)
    except Exception:
        return ""


def _log_writable() -> bool:
    try:
        from delfin.agent.state_paths import ensure_dir, open_append
        path = _log_path()
        ensure_dir(path.parent)
        with open_append(path):
            pass
        return True
    except Exception:
        return False


def delete(repo, selected: Iterable[Candidate], *,
           confirm_unmerged: bool = False,
           stale_days: float = DEFAULT_STALE_DAYS,
           require_merged: bool = False) -> Report:
    """Delete *selected* (see the module docstring). Worktrees go first.

    ``stale_days`` is the window :func:`vanished_refusal` asks of a worktree
    whose directory is gone. ``require_merged`` also asks, of every worktree
    whose directory exists, that the base contain its commit at this moment -- the "saved by a merge"
    rule ``delfin-dev sprawl`` offers by; the dashboard's idle rule does not
    need it, because a branch tree's commits stay on its branch.
    """
    report = Report()
    selected = list(selected)
    if selected and not _log_writable():
        report.skipped = [(c.name, f"the undo log {_log_path()} cannot be "
                           "written, so nothing is deleted") for c in selected]
        return report
    top = _toplevel(repo)
    removed_paths: set[str] = set()
    order = ([c for c in selected if c.kind == "worktree"]
             + [c for c in selected if c.kind == "branch"])
    for c in order:
        if c.kind == "worktree":
            rows = {r["worktree"]: r for r in worktrees(repo)}
            row = next((r for p, r in rows.items() if _same(p, c.path)), None)
            if row is None:
                report.skipped.append((c.name, "no longer a worktree"))
                continue
            if _same(c.path, top) or _same(c.path, next(iter(rows), "")):
                report.skipped.append((c.name, "the main checkout is never removed"))
                continue
            head = str(row.get("HEAD") or "")
            if head != c.sha:
                report.skipped.append((c.name, "it moved since the listing"))
                continue
            if not os.path.isdir(c.path):
                # Decided from the tree NOW, never from ``c.prunable``: a
                # stale or edited row calling an existing tree prunable would
                # otherwise skip the sha, the holds and the ignored files.
                # The directory may have been moved or be unmounted, so
                # the listing's two conditions are asked again.
                why = vanished_refusal(repo, c.path, head,
                                       stale_days=stale_days)
                if why:
                    report.skipped.append((c.name, why))
                    continue
                # ONE entry, not `git worktree prune`: prune takes every
                # prunable entry in the repository, planned or not. See
                # :func:`_prunable_entry`.
                why = _prunable_entry(repo, c.path)
                if why:
                    report.skipped.append((c.name, why))
                    continue
            else:
                if _changes(c.path):
                    report.skipped.append((c.name, "it has uncommitted changes now"))
                    continue
                # Asked of the commit as it stands NOW: a detached tree whose
                # commit a branch held at the listing may have lost it since
                # (the base reset, the branch deleted), and removing the tree
                # then drops its reflog -- the last thing naming the commit.
                if not row.get("branch") and _commits_on_no_ref(repo, head) != 0:
                    report.skipped.append((c.name, (
                        "it has commits that are on no branch now")))
                    continue
                if require_merged:
                    base = BL.base_ref(repo)
                    if not _base_contains(repo, head, base):
                        report.skipped.append((c.name, (
                            f"{base} does not contain its commit now, so no "
                            "merge saves it")))
                        continue
                # The holds the listing applies, asked again here: neither is
                # a process, so `in_use` below cannot see either. Asked before
                # the ignored-file rule so the more specific reason is the one
                # a person reads (a session's own `.delfin/` sidecar is itself
                # ignored, and would otherwise mask the session).
                hold = _session_hold(c.path) or _jobs_hold(c.path)
                if hold:
                    report.skipped.append((c.name, hold))
                    continue
                ignored = ignored_refusal(c.path, now=True)
                if ignored:
                    report.skipped.append((c.name, ignored))
                    continue
                from delfin.dashboard.worktree_use import in_use
                busy = in_use([c.path]).get(c.path)
                if busy:
                    report.skipped.append((c.name, busy))
                    continue
                r = BL._git(repo, "worktree", "remove", c.path)
                if r.returncode != 0:
                    report.skipped.append((c.name, (r.stderr or r.stdout).strip()
                                           or "git worktree remove failed"))
                    continue
            removed_paths.add(c.path)
            undo = _undo_worktree(repo, c)
            entry = {"at": time.time(), "repo": str(repo), "kind": "worktree",
                     "name": c.path, "path": c.path, "branch": c.branch,
                     "sha": c.sha, "reason": c.reason, "undo": undo}
            report.log_path = _log(entry) or report.log_path
            report.deleted.append(entry)
            report.undo.append(undo)
            continue
        # a branch
        if c.after and c.after not in removed_paths:
            report.skipped.append((c.name, f"its worktree {c.after} was not removed"))
            continue
        why = _branch_refusal(repo, c.name)
        if why:
            report.skipped.append((c.name, why))
            continue
        sha = BL._out(repo, "rev-parse", f"refs/heads/{c.name}")
        if sha != c.sha:
            report.skipped.append((c.name, "it moved since the listing"))
            continue
        base = BL.base_ref(repo)
        unmerged = BL.ahead_of_base(repo, c.name, base) or 0
        if unmerged and not confirm_unmerged:
            report.skipped.append((c.name, (
                f"has {unmerged} commit(s) not in {base}; needs the second "
                "confirmation")))
            continue
        up, _gone = _upstream(repo, c.name)
        r = BL._git(repo, "branch", "-D", c.name)
        if r.returncode != 0:
            report.skipped.append((c.name, (r.stderr or r.stdout).strip()))
            continue
        undo = _undo_branch(repo, c.name, sha, up)
        entry = {"at": time.time(), "repo": str(repo), "kind": "branch",
                 "name": c.name, "sha": sha, "upstream": up,
                 "unmerged": unmerged, "reason": c.reason, "undo": undo}
        report.log_path = _log(entry) or report.log_path
        report.deleted.append(entry)
        report.undo.append(undo)
        try:
            BL.forget(repo, c.name)
        except Exception:
            pass
    return report


def delete_branch(repo, name: str, *, confirm_unmerged: bool = False
                  ) -> tuple[bool, str, Report]:
    """Delete one branch picked in the list, under the rules of :func:`delete`."""
    why = _branch_refusal(repo, name)
    if why:
        return False, f"{name} was not deleted: {why}.", Report()
    sha = BL._out(repo, "rev-parse", f"refs/heads/{name}")
    c = Candidate("branch", name, sha, "picked in the branch list",
                  unmerged=BL.ahead_of_base(repo, name) or 0)
    report = delete(repo, [c], confirm_unmerged=confirm_unmerged)
    if report.deleted:
        return True, f"Deleted {name} ({sha[:10]}). Undo: {report.undo[0]}", report
    why = report.skipped[0][1] if report.skipped else "not deleted"
    return False, f"{name} was not deleted: {why}.", report


def unmerged_count(repo, name: str) -> int:
    return BL.ahead_of_base(repo, name) or 0

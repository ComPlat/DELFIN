"""Git worktree isolation (.delfin-native enter/exit).

Spawning a sub-task inside a temporary ``git worktree`` lets the
agent edit, build, and test against a side-branch without
disturbing the user's working tree. On exit:

  - if the agent made no commits, the worktree is removed and the
    branch is deleted;
  - if commits exist, the worktree's path and branch are returned
    so the user can review / merge.

This module exposes a small synchronous API plus a context manager
for tests::

    info = enter_worktree(repo_dir)
    ...
    exit_worktree(info, keep_if_changed=True)

    with worktree_session(repo_dir) as info:
        ...

Hard requirements: ``git`` on PATH, the source path is a git repo.
Failures raise ``WorktreeError`` rather than crashing the agent.
"""

from __future__ import annotations

import shutil
import subprocess
import tempfile
import threading
import time
import uuid
from contextlib import contextmanager
from dataclasses import dataclass, field
from pathlib import Path
from typing import Iterator, Optional

from . import safe_git


class WorktreeError(RuntimeError):
    pass


@dataclass
class WorktreeInfo:
    repo_dir: Path        # source repo
    path: Path            # worktree directory (under tmp by default)
    branch: str
    base_ref: str
    created_at: float
    cleaned_up: bool = False
    final_path: Optional[Path] = None    # set if kept after exit
    had_changes: bool = False
    # Background jobs that were still running inside the tree when a
    # teardown was attempted; non-empty means the tree was NOT removed.
    held_by_jobs: list = field(default_factory=list)


def jobs_holding_worktree(path: Path | str) -> list:
    """Background jobs still running inside ``path``.

    ``bash_background`` registers a job under the workspace it was started
    in, and for an isolated sub-agent that workspace IS the worktree —
    including the ``.delfin/bash_jobs.json`` that is the only record of the
    job. The child is started in its own session, so ``git worktree remove
    --force`` does not stop it: it keeps running with its working directory
    deleted underneath it, its completion event destroyed with the registry
    file, and ``bash_status`` answering "unknown job_id", which reads as a
    typo rather than as a live process holding a shared node.

    Best-effort: a registry that cannot be read reports nothing, so a
    teardown behaves exactly as it did before this check existed.
    """
    try:
        from .bash_jobs import running_jobs_for_workspace
        return running_jobs_for_workspace(path) or []
    except Exception:
        return []


def _held_message(path: Path | str, jobs: list) -> str:
    ids = ", ".join(str((j or {}).get("job_id") or "?") for j in jobs[:8])
    return (f"the worktree was NOT removed: {len(jobs)} background job(s) "
            f"started in it are still running ({ids}). Removing it would "
            f"delete their working directory and their completion records "
            f"while the processes keep running. End them with "
            f"bash_kill(job_id) or wait for them; the tree stays at {path}.")


def _run_git(repo: Path, *args: str) -> str:
    result = safe_git.run(args, repo, timeout=30)
    if result.returncode == 127:
        raise WorktreeError("git is not installed")
    if result.returncode != 0:
        raise WorktreeError(
            f"git {' '.join(args)} failed: {result.stderr.strip()}"
        )
    return result.stdout


def drop_entry(repo, path) -> bool:
    """Remove the ONE worktree registered at ``path``; True when git did.

    Never ``git worktree prune``: prune deletes the registration of EVERY
    worktree of the repository whose directory is missing at that moment --
    another run's or session's tree that was moved away or sits on an
    unmounted drive comes back as a ``.git`` file pointing at nothing.
    ``worktree remove --force`` drops this entry whether ``path`` is still
    there or already gone (a run ended halfway). A locked entry is kept
    (that needs ``--force`` twice): lift the lock first. Never raises.
    """
    try:
        return safe_git.run(["worktree", "remove", "--force", str(path)],
                            repo, timeout=120).returncode == 0
    except (OSError, subprocess.SubprocessError, ValueError):
        return False


def _is_git_repo(path: Path) -> bool:
    try:
        return safe_git.run(["rev-parse", "--git-dir"], path,
                            timeout=10).returncode == 0
    except Exception:
        return False


def _current_head(repo: Path) -> str:
    return _run_git(repo, "rev-parse", "HEAD").strip()


# A git ref, and nothing that could be read as an option. `_run_git`
# passes an argument list, so there is no shell to inject into; what this
# rules out is a ref like `--force` arriving where git expects a
# commit-ish. The ref is also resolved against the repo before use, so an
# unknown one is a clear refusal rather than a git usage error.
_REF_RE = None


def _valid_ref(ref: str) -> bool:
    global _REF_RE
    if _REF_RE is None:
        import re
        _REF_RE = re.compile(r"^[A-Za-z0-9][A-Za-z0-9._/@^~-]{0,200}$")
    return bool(_REF_RE.match(ref or ""))


#: The most components a ``branch_prefix`` may carry. A prefix is a scope
#: label ("agent", "probe", "wave/w219"), not a path; the cap keeps a runaway
#: value from spelling out a path one component at a time.
#:
#: This is a rule of OURS, not git's, and the comment above used to claim
#: otherwise ("a ref git would reject for its total length"). Measured
#: 2026-12-10: ``git worktree add -b`` accepts a 408-byte ref made of 200 short
#: components. git has no total-length limit; the limit it does have is
#: per component, at 255 bytes (NAME_MAX), and that one IS checked below,
#: against git.
_PREFIX_MAX_COMPONENTS = 4

#: The longest a single ref COMPONENT may be. Not our rule: measured
#: 2026-12-10 with ``git worktree add -b``, a 255-byte component is created and
#: a 256-byte one fails with "cannot lock ref ... unable to create directory".
#: ``check-ref-format`` does not catch it -- it judges syntax, not the
#: filesystem -- so a guard that only asked git's syntax check let the caller
#: learn it from git's refusal at creation time.
_PREFIX_MAX_COMPONENT_BYTES = 255

#: What the branch will be called after the prefix: ``enter_worktree`` appends
#: ``uuid.uuid4().hex[:8]``, so a prefix must be judged as part of a ref that
#: ends in an 8-character hex token. Measured: ``--branch HEAD`` and
#: ``--branch a.`` are refused, while ``HEAD/7126ffc2`` and ``a./7126ffc2``
#: are accepted, so a check of the prefix alone refuses scopes git allows.
_PREFIX_SAMPLE = "7126ffc2"


def _branch_prefix(value: str, repo: Path | None = None) -> str:
    """The prefix as git will accept it, or ``WorktreeError``.

    THE DEFECT THIS REPLACES: the prefix was interpolated into
    ``f"{branch_prefix}/{suffix}"`` with nothing checking it, while
    ``base_ref`` right above it went through ``_valid_ref``. Asked for
    ``branch_prefix="probe/"`` -- the ordinary way to write a prefix when
    the tool joins the halves itself -- the call built ``probe//7126ffc2``
    and git answered ``fatal: '...' is not a valid branch name`` after the
    worktree lock was taken. The caller learned git's syntax, on a name it
    never wrote.

    Two questions, in this order, because they have different answers:

    * What does the caller MEAN? A trailing or repeated separator, or
      surrounding spaces, is the same prefix -- normalize it.
    * Can git use the result? Not by a character class of ours: the
      question is asked of git, through ``safe_git.branch_name_ok``, on
      the name that will actually be created. Measured on 2026-12-07,
      ``_valid_ref`` let seven of eight names through that git refuses
      (``a.lock``, ``a.lock/b``, ``a/b.lock``, ``a/.hidden``, ``a/.b``,
      ``a^b``, ``a~1``); the class was a second, wrong answer to a
      question git already answers. The old docstring here claimed the
      ``check-ref-format`` call existed -- it did not.

    The name is judged as ``f"{prefix}/{_PREFIX_SAMPLE}"``, not as the
    prefix alone, because git's rule applies to the whole ref: ``HEAD`` and
    ``a.`` are refused as a whole name but fine as a prefix (measured
    2026-12-07, when ``--branch`` was the form asked; ``a.`` is accepted by
    the syntactic form too). ``_PREFIX_SAMPLE`` stands for the 8-character
    hex suffix ``enter_worktree`` appends.

    Anything still invalid is refused BEFORE ``git worktree add`` runs, so
    a bad prefix cannot leave a worktree or a branch behind.

    The question is asked IN *repo*, not in the process's working
    directory. ``branch_name_ok`` takes the directory only to choose which
    git configuration the check runs under, and the ref will be created in
    *repo*; asking anywhere else judges the name under a configuration
    that has no say in it. It also removes a crash: with the directory left
    unset, ``branch_name_ok`` fell back to ``os.getcwd()``, and a session
    whose cwd had been removed got ``FileNotFoundError`` out of the tool
    dispatch instead of an error object. Measured on origin/main before
    this: the same call answered ``status: ok``, because no git ran.
    """
    raw = (value or "").strip()
    parts = [p for p in raw.replace("\\", "/").split("/") if p.strip()]
    if not parts:
        return "agent"
    if len(parts) > _PREFIX_MAX_COMPONENTS:
        raise WorktreeError(
            f"branch_prefix {value!r} has {len(parts)} components; at most "
            f"{_PREFIX_MAX_COMPONENTS} are allowed -- name the scope, not a "
            "path.")
    prefix = "/".join(p.strip() for p in parts)
    # git's per-component limit. A prefix component becomes a directory under
    # .git/refs/heads/, and NAME_MAX stops it there; the suffix is its own
    # component, so a prefix component at exactly the limit is fine.
    for part in parts:
        if len(part.encode("utf-8")) > _PREFIX_MAX_COMPONENT_BYTES:
            raise WorktreeError(
                f"branch_prefix {value!r} has a component "
                f"{len(part.encode('utf-8'))} bytes long; git can create at "
                f"most {_PREFIX_MAX_COMPONENT_BYTES} bytes in one ref "
                "component. Shorten it, or split it into more than one scope.")
    name = f"{prefix}/{_PREFIX_SAMPLE}"
    if not safe_git.branch_name_ok(name, repo):
        raise WorktreeError(
            f"branch_prefix {value!r} is not usable as a branch name: git "
            f"refuses {name!r}. A ref may not begin with '-' (it reads as an "
            "option), may not end a component with '.lock', may not start a "
            "component with '.', may not have a component called 'HEAD', and "
            "may not contain '@{', '..', '^', '~', ':', '?', '*', '[', a "
            "space, a backslash or a control character.")
    return prefix


def _default_parent(repo: Path) -> Path:
    """Where a worktree goes when the caller does not say.

    The system temp directory, EXCEPT when the repository is itself
    under it -- then the worktree goes beside the repository instead.

    A repo under /tmp is a throwaway: a test's tmp_path, a scratch
    checkout. Its worktree used to land in /tmp's root, which outlives
    it, and the `.git` file left behind points at a directory that no
    longer exists. Counted on this machine 2026-09-09: 2532 orphaned
    `/tmp/delfin-wt-*` directories, the oldest from 2026-08-12, growing
    by about a hundred per suite run. Placing it beside the repository
    means it is removed with whatever removes the repository.

    A real user's repository is not under /tmp, so nothing about the
    normal case changes -- which is the point: the worktree must not
    appear inside a project the user is looking at.

    And that promise is checked rather than assumed. A CHECKOUT can live
    under /tmp too -- this project's own benchmark runs from
    ``/tmp/delfin-bench-branch`` -- and asking for a worktree of a fixture
    directory inside it would otherwise land one in
    ``/tmp/delfin-bench-branch/tests/fixtures``, which is the very thing
    the paragraph above rules out. So the parent is used only when it is
    not itself inside a git working tree.
    """
    tmp = Path(tempfile.gettempdir())
    try:
        resolved = repo.resolve()
        tmp_resolved = tmp.resolve()
        if not resolved.is_relative_to(tmp_resolved) or resolved == tmp_resolved:
            return tmp
        if _inside_a_work_tree(repo.parent):
            return tmp
        return repo.parent
    except (OSError, ValueError):
        return tmp


def _inside_a_work_tree(path: Path) -> bool:
    """True when *path* lies inside some git checkout. Fails safe (True)."""
    try:
        out = safe_git.run(["rev-parse", "--is-inside-work-tree"], path,
                           timeout=5)
        if out.returncode == 127:
            return True
        return out.returncode == 0 and out.stdout.strip() == "true"
    except Exception:
        return True


_ADD_LOCKS: dict = {}
_ADD_LOCKS_GUARD = threading.Lock()


@contextmanager
def _worktree_add_lock(repo: Path) -> Iterator[None]:
    """One ``git worktree add`` at a time per repository.

    Two concurrent adds race inside git: one reads the other's
    half-written ``.git/worktrees/<name>/commondir`` and fails with
    "failed to read .git/worktrees/<name>/commondir" (measured: 2 of 400
    four-way parallel adds here; on a CI runner it lost one of two
    parallel orchestration writers). Parallel sub-agents and
    orchestration stages make exactly that call from threads, and
    several sessions of the service from processes. So: a thread lock per
    git common directory, and inside it an ``flock`` on
    ``<common dir>/delfin-worktree-add.lock`` for other processes.
    Without ``fcntl`` (Windows) the thread lock alone holds.
    Rejected: retrying the failed add (the loser's state is not known to
    be clean, and the race stays open for other callers)."""
    common = _run_git(repo, "rev-parse", "--path-format=absolute",
                      "--git-common-dir").strip() or str(repo / ".git")
    with _ADD_LOCKS_GUARD:
        lock = _ADD_LOCKS.setdefault(common, threading.Lock())
    with lock:
        fh = None
        try:
            import fcntl
            fh = open(Path(common) / "delfin-worktree-add.lock", "a")
            fcntl.flock(fh, fcntl.LOCK_EX)
        except (ImportError, OSError):
            fh = None
        try:
            yield
        finally:
            if fh is not None:
                try:
                    fh.close()
                except OSError:
                    pass


def enter_worktree(
    repo_dir: Path | str,
    *,
    branch_prefix: str = "agent",
    parent: Path | str | None = None,
    base_ref: str | None = None,
) -> WorktreeInfo:
    """Create a fresh worktree for the agent. Returns WorktreeInfo.

    ``base_ref`` starts the worktree at a named commit of the SAME repo
    instead of at the current HEAD. That is what makes a control run
    possible: a check that fails here can be run again at the baseline,
    which is the only way to tell "my change broke it" from "it was
    already broken" -- and getting that wrong costs either a good change
    reverted or a real regression shipped.

    Everything else is unchanged. Still a fresh branch, still in the
    repository the workspace already is, still cleaned up on exit; a ref
    is not a way to reach another repository.
    """
    repo = Path(repo_dir).resolve()
    if not _is_git_repo(repo):
        raise WorktreeError(f"not a git repo: {repo}")

    if base_ref:
        ref = base_ref.strip()
        if not _valid_ref(ref):
            raise WorktreeError(
                f"base_ref is not a plain git ref: {base_ref!r}")
        try:
            base_ref = _run_git(
                repo, "rev-parse", "--verify", "--quiet", f"{ref}^{{commit}}"
            ).strip()
        except WorktreeError:
            raise WorktreeError(
                f"base_ref {ref!r} does not name a commit in {repo}. "
                f"Fetch it first, or name one that exists."
            ) from None
        if not base_ref:
            raise WorktreeError(
                f"base_ref {ref!r} does not name a commit in {repo}.")
    else:
        base_ref = _current_head(repo)

    # Before the parent directory, the lock or the branch: a prefix git
    # cannot use is refused while nothing has been created yet. The repository
    # is passed in, so the verdict cannot depend on wherever the caller's
    # process happens to stand.
    branch_prefix = _branch_prefix(branch_prefix, repo)

    parent_dir = Path(parent) if parent else _default_parent(repo)
    parent_dir.mkdir(parents=True, exist_ok=True)
    suffix = uuid.uuid4().hex[:8]
    branch_name = f"{branch_prefix}/{suffix}"
    wt_path = parent_dir / f"delfin-wt-{suffix}"
    if wt_path.exists():
        raise WorktreeError(f"worktree path collision: {wt_path}")
    with _worktree_add_lock(repo):
        _run_git(
            repo, "worktree", "add", "--quiet",
            "-b", branch_name, str(wt_path), base_ref,
        )
    return WorktreeInfo(
        repo_dir=repo,
        path=wt_path,
        branch=branch_name,
        base_ref=base_ref,
        created_at=time.time(),
    )


def _has_changes(info: WorktreeInfo) -> bool:
    """True if the worktree differs from base_ref (commits or dirty files)."""
    try:
        head_now = _run_git(info.path, "rev-parse", "HEAD").strip()
        if head_now != info.base_ref:
            return True
        status = _run_git(info.path, "status", "--porcelain").strip()
        return bool(status)
    except WorktreeError:
        return False


def exit_worktree(
    info: WorktreeInfo,
    *,
    keep_if_changed: bool = True,
) -> WorktreeInfo:
    """Tear down the worktree. Keep it iff there are changes — or iff
    background jobs are still running inside it (see
    :func:`jobs_holding_worktree`); that check lives here rather than in
    one caller so every teardown path is covered by it."""
    if info.cleaned_up:
        return info
    info.held_by_jobs = jobs_holding_worktree(info.path)
    if info.held_by_jobs:
        info.had_changes = _has_changes(info)
        info.final_path = info.path
        return info
    info.had_changes = _has_changes(info)
    if info.had_changes and keep_if_changed:
        info.final_path = info.path
        info.cleaned_up = True
        return info
    # Otherwise remove the worktree and (if no commits exist on it)
    # delete the branch so we don't leave clutter behind.
    try:
        _run_git(info.repo_dir, "worktree", "remove", "--force", str(info.path))
    except WorktreeError:
        # Best-effort cleanup if git refuses for some reason
        if info.path.exists():
            shutil.rmtree(info.path, ignore_errors=True)
    if not info.had_changes:
        try:
            _run_git(info.repo_dir, "branch", "-D", info.branch)
        except WorktreeError:
            pass
    info.cleaned_up = True
    return info


@dataclass
class MergeResult:
    ok: bool                 # operation completed without error
    applied: bool            # changes were actually written to the target tree
    files: list              # changed paths (relative to the worktree)
    message: str             # human/agent-facing summary


def _changed_files(wt: Path, base_ref: str) -> list:
    try:
        out = _run_git(wt, "diff", "--cached", "--name-only", base_ref)
    except WorktreeError:
        return []
    return [ln for ln in out.splitlines() if ln.strip()]


def _git_apply(repo: Path, patch: str, *, check: bool) -> tuple[bool, str]:
    """Run `git apply` reading the patch from stdin. Returns (ok, stderr)."""
    args = ["apply", "--whitespace=nowarn"]
    if check:
        args.append("--check")
    args.append("-")
    proc = safe_git.run(args, repo, input=patch, timeout=60)
    if proc.returncode == 127:
        raise WorktreeError("git is not installed")
    return proc.returncode == 0, proc.stderr.strip()


def _cleanup_merged_worktree(info: WorktreeInfo) -> None:
    """Remove a worktree + its throwaway ``agent/*`` branch after a successful
    merge (the changes now live in the target tree, so both are redundant).
    Best-effort — never raises; the worktree must be removed BEFORE the branch
    so git isn't holding the branch checked out. Prevents parallel-writer
    fan-outs from leaking ``/tmp`` worktrees and orphan branches.

    A merge does not stop the jobs the worktree is running, so the same
    guard applies here: the changes are already in the target tree, and the
    tree can be removed once the processes using it are done."""
    wt = info.final_path or info.path
    info.held_by_jobs = jobs_holding_worktree(wt)
    if info.held_by_jobs:
        info.final_path = Path(wt)
        return
    try:
        _run_git(info.repo_dir, "worktree", "remove", "--force", str(wt))
    except WorktreeError:
        if wt.exists():
            shutil.rmtree(wt, ignore_errors=True)
    try:
        _run_git(info.repo_dir, "branch", "-D", info.branch)
    except WorktreeError:
        pass
    info.cleaned_up = True
    info.final_path = None


def merge_worktree(
    info: WorktreeInfo,
    *,
    target_repo: Path | str | None = None,
    cleanup: bool = True,
    gate=None,
) -> MergeResult:
    """Bring a worktree's changes (vs its ``base_ref``) into the target repo's
    working tree — but ONLY if they apply cleanly. Never forces, never leaves a
    half-applied tree: on any conflict the target is left untouched and the
    worktree is kept for manual merge.

    Completes the fan-out-writers → review (``diff_summary``) → merge flow.
    ``target_repo`` defaults to ``info.repo_dir`` (the source). Changes land in
    the working tree *uncommitted* so the parent can review and commit them.

    ``gate(paths)`` -- every path the merge would add, change, delete or
    rename (both names), relative to the target -- returns a refusal string
    or None. It runs BEFORE anything is applied; a refusal leaves the target
    untouched. Without it the merge was a way around the write gate: a file
    the session may not write (a protected one, one outside its write scope)
    was edited in the worktree and applied back by git, file by file
    unchecked (found running wave 14, 2026-10-09).
    """
    repo = Path(target_repo).resolve() if target_repo else info.repo_dir
    wt = info.final_path or info.path
    if not _is_git_repo(repo):
        raise WorktreeError(f"not a git repo: {repo}")
    if not wt.exists():
        raise WorktreeError(f"worktree path missing: {wt}")
    # Stage everything (including untracked) so the patch captures the full
    # worktree state, then diff against the shared branch point.
    _run_git(wt, "add", "-A")
    patch = _run_git(wt, "diff", "--cached", "--binary", info.base_ref)
    if not patch.strip():
        return MergeResult(True, False, [], "no changes to merge")
    files = _changed_files(wt, info.base_ref)
    if gate is not None:
        # NUL-separated and unquoted (-z): the gate must see the names git
        # will write. Split on whitespace, a rename of "a b/c" (outside the
        # scope) to "b/d" was checked as "a" and "b/c" -- both allowed by a
        # scope of ("a", "b/*") -- and the merge deleted "a b/c" (measured on
        # #143's code). Without -z git also quotes non-ASCII names, which
        # the gate cannot match. --no-renames lists both sides of a rename.
        try:
            touched = [name for name in _run_git(
                wt, "diff", "--cached", "--name-only", "--no-renames", "-z",
                info.base_ref).split("\0") if name]
        except WorktreeError as exc:
            return MergeResult(False, False, files,
                               f"could not list the changed files: {exc}")
        refusal = gate(sorted(set(touched)))
        if refusal:
            return MergeResult(
                False, False, files,
                f"merge refused, nothing applied to {repo}: {refusal}"[:800])
    ok, err = _git_apply(repo, patch, check=True)
    if not ok:
        return MergeResult(
            False, False, files,
            f"changes do not apply cleanly to {repo} (conflicts) — target tree "
            f"left untouched; worktree kept at {wt} for manual merge. "
            f"git: {err}"[:600],
        )
    applied_ok, err2 = _git_apply(repo, patch, check=False)
    if not applied_ok:  # passed --check but failed for real → nothing partial trusted
        return MergeResult(
            False, False, files,
            f"merge failed mid-apply into {repo}: {err2}"[:600],
        )
    # Success: the changes now live in the target working tree, so the
    # isolated worktree + its throwaway branch have served their purpose.
    if cleanup:
        _cleanup_merged_worktree(info)
    message = (f"merged {len(files)} file(s) into the working tree of {repo}; "
               f"review with `git -C {repo} diff` and commit.")
    if info.held_by_jobs:
        message += " " + _held_message(info.final_path or info.path,
                                       info.held_by_jobs)
    return MergeResult(True, True, files, message)


def diff_summary(info: WorktreeInfo, *, max_chars: int = 2000) -> str:
    """Concise review of what a worktree changed vs its base: the ``--stat`` of
    tracked changes plus any new untracked files. Empty when the worktree is
    gone or unchanged. Lets the parent agent SEE what an isolated (e.g.
    parallel-writer) subagent actually did, not just that it changed something."""
    path = info.final_path or info.path
    try:
        stat = _run_git(path, "diff", "--stat", info.base_ref)
        untracked = _run_git(path, "ls-files", "--others", "--exclude-standard")
    except WorktreeError:
        return ""
    parts: list[str] = []
    if stat.strip():
        parts.append(stat.strip())
    if untracked.strip():
        parts.append("Untracked (new):\n" + "\n".join(
            f"  {f}" for f in untracked.strip().splitlines()))
    return "\n".join(parts).strip()[:max_chars]


@contextmanager
def worktree_session(
    repo_dir: Path | str,
    *,
    branch_prefix: str = "agent",
    keep_if_changed: bool = True,
) -> Iterator[WorktreeInfo]:
    info = enter_worktree(repo_dir, branch_prefix=branch_prefix)
    try:
        yield info
    finally:
        exit_worktree(info, keep_if_changed=keep_if_changed)


__all__ = [
    "WorktreeError",
    "WorktreeInfo",
    "MergeResult",
    "enter_worktree",
    "exit_worktree",
    "jobs_holding_worktree",
    "merge_worktree",
    "diff_summary",
    "worktree_session",
]

"""``delfin-dev sprawl`` names what is safe to remove, and removes nothing else.

WHAT THIS PROTECTS. 3,881 worktrees and 4,195 branches were measured on one
development host on 2026-12-05, and nothing in the product listed them. The
new ``delfin-dev sprawl`` command reports them per repository, writes a plan,
and removes nothing unless ``--apply`` names a plan whose every condition
still holds.

The claim is not "it printed something". It is that the plan names exactly
the rows a person would pick -- the tree somebody has finished with, the
branch that is merged -- and keeps every row they would not, with the reason.
So the fixture repository is planted with one of each shape and its correct
answer is written down here:

    removable   a clean worktree whose branch is merged, older than the
                threshold; the merged branch itself; a worktree whose
                directory is gone
    kept        a worktree with an uncommitted file; a locked worktree; a
                worktree whose branch is not merged; a branch that is not
                merged; a branch whose only worktree is still in the way;
                the main checkout

and the ``--apply`` half is shown refusing a row that changed between the
report and the apply, because a plan that deleted on a stale reading is the
one way this command could lose work.

EVERY TEST DRIVES ``delfin.dev_cli.main`` -- parser, dispatch, exit code,
stdout -- so what is proven is that the product command does it. The removal
assertions then read the repository back with git, not the report's own
words.

NOTHING LEAVES THE TEMPORARY DIRECTORY: the repository, the worktrees, the
plan file and the undo log all live under ``tmp_path``. No real checkout is
read, nothing outside it is removed, and no test needs a network, a host
tool or a service.
"""

from __future__ import annotations

import json
import os
import shutil
import subprocess
import time
from pathlib import Path

import pytest

from delfin import dev_cli

_ENV = {**os.environ, "GIT_CONFIG_GLOBAL": os.devnull,
        "GIT_CONFIG_SYSTEM": os.devnull, "GIT_TERMINAL_PROMPT": "0"}

#: Older than this, so the age condition of the report is satisfied by the
#: commits the fixture writes rather than by the wall clock at test time.
_OLD = 40 * 86400
_OLD_STAMP = time.time() - _OLD
_OLD_DATE = f"{int(_OLD_STAMP)} +0000"

#: Every commit the fixture writes is dated _OLD_DATE, merges included. A
#: merge takes the current time unless told otherwise, and a branch created
#: at such a merge would look seconds old -- which is why the first run of
#: this file had ``feat-bare`` correctly kept by the age rule and the test
#: that wanted it offered failed.
_ENV = {**_ENV, "GIT_AUTHOR_DATE": _OLD_DATE, "GIT_COMMITTER_DATE": _OLD_DATE}


def _git(cwd, *args, check=True) -> str:
    out = subprocess.run(
        ["git", "-c", "user.email=t@t", "-c", "user.name=t", *args],
        cwd=str(cwd), env=_ENV, check=check, capture_output=True, text=True)
    return out.stdout.strip()


def _commit(cwd, name) -> str:
    """A commit at the fixture's own old date (see _ENV)."""
    (cwd / name).write_text(name + "\n")
    _git(cwd, "add", name)
    _git(cwd, "commit", "-q", "-m", name)
    return _git(cwd, "rev-parse", "HEAD")


def _sprawl(*args, cwd):
    """``delfin-dev sprawl`` through the console entry point's own dispatch."""
    return dev_cli.main(["sprawl", *args])


def _advance_origin(repo) -> None:
    """Move ``refs/remotes/origin/main`` to the current ``main``.

    No network and no remote: the fixture's ``origin`` IS this repository
    (``remote.origin.url`` points at itself), so what a fetch would have
    updated is written directly. A base that never advances would make every
    branch look unmerged and the whole "removable" half untested.
    """
    _git(repo, "update-ref", "refs/remotes/origin/main",
         _git(repo, "rev-parse", "main"))


@pytest.fixture
def planted(tmp_path):
    """A repository with one instance of every shape the report classifies.

    Returns the paths, so a test can assert on the repository rather than on
    the report's own prose.
    """
    repo = tmp_path / "repo"
    repo.mkdir()
    _git(repo, "init", "-q", "-b", "main", ".")
    _commit(repo, "base.txt")
    _git(repo, "remote", "add", "origin", str(repo))
    _advance_origin(repo)

    made: dict[str, Path] = {"repo": repo}

    # 1. removable: a merged branch in a clean worktree, aged out.
    made["merged_wt"] = tmp_path / "wt-merged"
    _git(repo, "worktree", "add", "-q", str(made["merged_wt"]), "-b", "feat-merged")
    _commit(made["merged_wt"], "merged.txt")
    _git(repo, "merge", "-q", "--no-ff", "-m", "merge feat-merged", "feat-merged")
    _advance_origin(repo)

    # 2. kept: a clean worktree on a branch the base does not contain.
    made["unmerged_wt"] = tmp_path / "wt-unmerged"
    _git(repo, "worktree", "add", "-q", str(made["unmerged_wt"]), "-b", "feat-open")
    _commit(made["unmerged_wt"], "open.txt")

    # 3. kept: uncommitted work in a merged branch's worktree.
    made["dirty_wt"] = tmp_path / "wt-dirty"
    _git(repo, "worktree", "add", "-q", str(made["dirty_wt"]), "-b", "feat-dirty")
    _commit(made["dirty_wt"], "dirty.txt")
    _git(repo, "merge", "-q", "--no-ff", "-m", "merge feat-dirty", "feat-dirty")
    _advance_origin(repo)
    (made["dirty_wt"] / "unsaved.py").write_text("# never committed\n")

    # 4. kept: a locked worktree, whatever else it holds.
    made["locked_wt"] = tmp_path / "wt-locked"
    _git(repo, "worktree", "add", "-q", str(made["locked_wt"]), "-b", "feat-locked")
    _commit(made["locked_wt"], "locked.txt")
    _git(repo, "merge", "-q", "--no-ff", "-m", "merge feat-locked", "feat-locked")
    _advance_origin(repo)
    _git(repo, "worktree", "lock", str(made["locked_wt"]))

    # 5. removable: the directory of a worktree is gone.
    made["gone_wt"] = tmp_path / "wt-gone"
    _git(repo, "worktree", "add", "-q", str(made["gone_wt"]), "-b", "feat-gone")
    _commit(made["gone_wt"], "gone.txt")
    _git(repo, "merge", "-q", "--no-ff", "-m", "merge feat-gone", "feat-gone")
    _advance_origin(repo)
    shutil.rmtree(made["gone_wt"])

    # 6. a merged branch with no worktree at all: removable on its own.
    #    Its commit is the old one, so the age rule -- which keeps a branch
    #    made moments ago -- is satisfied by the fixture and not by luck.
    _git(repo, "branch", "feat-bare", "HEAD")

    # 7. an unmerged branch with no worktree: kept.
    _git(repo, "branch", "feat-left", "HEAD")
    _commit(repo, "only-on-feat-left.txt")
    _git(repo, "branch", "-f", "feat-left", "HEAD")
    _git(repo, "reset", "-q", "--hard", "HEAD~1")
    return made


def _report_json(planted, tmp_path):
    out = tmp_path / "plan.json"
    rc = _sprawl("--repo", str(planted["repo"]), "--plan", str(out), "--json",
                 cwd=str(tmp_path))
    assert rc == 0, "the report command failed"
    return json.loads(out.read_text())


# ---------------------------------------------------------------------------
# The report names the right rows
# ---------------------------------------------------------------------------

def test_the_report_finds_the_planted_sprawl(planted, tmp_path):
    """One measured population, stated: 5 worktrees besides the checkout and
    5 branches besides ``main``. A scan that read nothing would pass every
    "removable" assertion below while naming nothing."""
    data = _report_json(planted, tmp_path)
    assert data["base"] == "origin/main"
    assert len(data["worktrees"]) == 5, [r["path"] for r in data["worktrees"]]
    branches = {r["name"] for r in data["branches"]}
    assert {"feat-merged", "feat-open", "feat-dirty", "feat-locked",
            "feat-gone", "feat-bare", "feat-left"} <= branches
    assert "main" not in branches, "the base branch is never a candidate"


def test_the_clean_merged_worktree_is_offered(planted, tmp_path):
    data = _report_json(planted, tmp_path)
    row = next(r for r in data["worktrees"]
               if r["path"] == str(planted["merged_wt"]))
    assert row["removable"] is True, row["why"]
    assert row["dirty"] is False and row["locked"] is False
    assert row["merged"] is True
    assert row["age_days"] > 14


def test_a_worktree_with_uncommitted_work_is_kept_with_that_reason(planted,
                                                                   tmp_path):
    """FALSIFIED by a report that offers it: the file it holds is on no
    commit, so removing the tree destroys it and no undo log brings it back."""
    data = _report_json(planted, tmp_path)
    row = next(r for r in data["worktrees"]
               if r["path"] == str(planted["dirty_wt"]))
    assert row["removable"] is False
    assert "uncommitted" in row["why"], row["why"]
    assert row["dirty"] is True


def test_a_locked_worktree_is_kept_because_a_person_said_so(planted, tmp_path):
    data = _report_json(planted, tmp_path)
    row = next(r for r in data["worktrees"]
               if r["path"] == str(planted["locked_wt"]))
    assert row["removable"] is False
    assert "locked" in row["why"], row["why"]


def test_a_worktree_on_an_unmerged_branch_is_kept(planted, tmp_path):
    data = _report_json(planted, tmp_path)
    row = next(r for r in data["worktrees"]
               if r["path"] == str(planted["unmerged_wt"]))
    assert row["removable"] is False
    assert "not in origin/main" in row["why"], row["why"]


def test_a_vanished_directory_is_offered_whatever_its_age(planted, tmp_path):
    """The one case where age does not matter: there is nothing left to lose."""
    data = _report_json(planted, tmp_path)
    row = next(r for r in data["worktrees"]
               if r["path"] == str(planted["gone_wt"]))
    assert row["removable"] is True
    assert "directory is gone" in row["why"]


def test_the_merged_branch_with_no_worktree_is_offered(planted, tmp_path):
    data = _report_json(planted, tmp_path)
    row = next(r for r in data["branches"] if r["name"] == "feat-bare")
    assert row["removable"] is True, row["why"]
    assert row["merged"] is True


def test_an_unmerged_branch_is_kept_with_the_count_of_what_it_holds(planted,
                                                                    tmp_path):
    """FALSIFIED by a report that offers it: squash merges leave exactly this
    shape, and a merged pull request is not a reason to delete a commit."""
    data = _report_json(planted, tmp_path)
    row = next(r for r in data["branches"] if r["name"] == "feat-left")
    assert row["removable"] is False
    assert "origin/main does not contain" in row["why"], row["why"]


def test_a_merged_branch_is_kept_while_its_worktree_is_in_the_way(planted,
                                                                  tmp_path):
    """The branch of a KEPT worktree must not be offered: removing it would
    leave the worktree on a branch that no longer exists."""
    data = _report_json(planted, tmp_path)
    row = next(r for r in data["branches"] if r["name"] == "feat-dirty")
    assert row["removable"] is False
    assert "checked out in" in row["why"], row["why"]


def test_every_row_carries_the_facts_a_person_needs(planted, tmp_path):
    """A row without a sha, an age and a reason cannot be reviewed."""
    data = _report_json(planted, tmp_path)
    for row in data["worktrees"] + data["branches"]:
        assert row["sha"], row
        assert row["kind"] in ("worktree", "branch")
        assert row["why"], row


# ---------------------------------------------------------------------------
# Report only: the default touches nothing
# ---------------------------------------------------------------------------

def test_the_report_removes_nothing(planted, tmp_path):
    """The command's default is report only, and it writes one file: the plan."""
    before = _git(planted["repo"], "worktree", "list", "--porcelain")
    branches_before = _git(planted["repo"], "for-each-ref",
                           "--format=%(refname:short)", "refs/heads")
    _sprawl("--repo", str(planted["repo"]), cwd=str(tmp_path))
    assert _git(planted["repo"], "worktree", "list", "--porcelain") == before
    assert _git(planted["repo"], "for-each-ref", "--format=%(refname:short)",
                "refs/heads") == branches_before
    # Every live worktree the fixture planted is still there. ``wt-gone`` is
    # not: the fixture deleted that one itself, which is what makes it the
    # prunable case.
    for name in ("merged_wt", "unmerged_wt", "dirty_wt", "locked_wt"):
        assert planted[name].exists(), name


def test_nothing_outside_the_repository_is_touched(planted, tmp_path):
    """The invariant the package is held to: no removal outside the fixture."""
    outside = tmp_path / "not-a-worktree"
    outside.mkdir()
    (outside / "keep.txt").write_text("mine\n")
    plan = tmp_path / "plan.json"
    _sprawl("--repo", str(planted["repo"]), "--plan", str(plan), cwd=str(tmp_path))
    _sprawl("--apply", str(plan), cwd=str(tmp_path))
    assert (outside / "keep.txt").read_text() == "mine\n"


# ---------------------------------------------------------------------------
# --apply: what the plan names, and only while it still holds
# ---------------------------------------------------------------------------

def test_apply_removes_exactly_what_the_plan_named(planted, tmp_path):
    """FALSIFIED by an apply that removes a kept row, or one more than asked."""
    plan_path = tmp_path / "plan.json"
    _sprawl("--repo", str(planted["repo"]), "--plan", str(plan_path),
            cwd=str(tmp_path))
    plan = json.loads(plan_path.read_text())
    planned = {(r["kind"], r.get("path") or r["name"]) for r in plan["removable"]}

    rc = _sprawl("--apply", str(plan_path), cwd=str(tmp_path))
    assert rc == 0

    left = _git(planted["repo"], "worktree", "list", "--porcelain")
    branches = set(_git(planted["repo"], "for-each-ref",
                        "--format=%(refname:short)", "refs/heads").split())
    for kind, name in planned:
        if kind == "branch":
            assert name not in branches, f"{name} was planned but still exists"
        else:
            assert not Path(name).exists(), f"{name} was planned but still exists"
    # and nothing unplanned went with them
    assert "feat-open" in branches, "an unmerged branch was removed"
    assert "feat-left" in branches, "an unmerged branch was removed"
    assert "feat-dirty" in branches, "the branch of a kept worktree was removed"
    assert planted["dirty_wt"].exists(), "a dirty worktree was removed"
    assert planted["locked_wt"].exists(), "a locked worktree was removed"
    assert planted["unmerged_wt"].exists(), "an unmerged worktree was removed"
    assert str(planted["repo"]) in left


def test_apply_refuses_a_worktree_that_became_dirty(planted, tmp_path):
    """The plan is a reading, not a permission. Between the report and the
    apply somebody may type into the tree, and that work has no commit."""
    plan_path = tmp_path / "plan.json"
    _sprawl("--repo", str(planted["repo"]), "--plan", str(plan_path),
            cwd=str(tmp_path))
    target = planted["merged_wt"]
    (target / "typed-after-the-report.txt").write_text("work\n")

    out = subprocess.run(
        [os.sys.executable, "-c",
         "import sys; from delfin import dev_cli; "
         "sys.exit(dev_cli.main(['sprawl', '--apply', sys.argv[1]]))",
         str(plan_path)],
        cwd=str(tmp_path), capture_output=True, text=True, env={
            **_ENV, "PYTHONPATH": str(Path(__file__).resolve().parents[1])})
    assert out.returncode == 1, out.stdout + out.stderr
    assert target.exists(), "a worktree that gained uncommitted work was removed"
    assert "uncommitted" in out.stdout, out.stdout


def test_apply_refuses_a_branch_that_moved(planted, tmp_path):
    plan_path = tmp_path / "plan.json"
    _sprawl("--repo", str(planted["repo"]), "--plan", str(plan_path),
            cwd=str(tmp_path))
    _commit(planted["repo"], "moved.txt")
    _git(planted["repo"], "branch", "-f", "feat-bare", "HEAD")

    out = subprocess.run(
        [os.sys.executable, "-c",
         "import sys; from delfin import dev_cli; "
         "sys.exit(dev_cli.main(['sprawl', '--apply', sys.argv[1]]))",
         str(plan_path)],
        cwd=str(tmp_path), capture_output=True, text=True, env={
            **_ENV, "PYTHONPATH": str(Path(__file__).resolve().parents[1])})
    assert out.returncode == 1, out.stdout + out.stderr
    assert "moved since the report" in out.stdout, out.stdout
    assert "feat-bare" in _git(planted["repo"], "for-each-ref",
                               "--format=%(refname:short)", "refs/heads")


def test_apply_reads_the_plan_it_is_given_and_nothing_else(tmp_path):
    """A file that is not a plan is refused, not read as an empty plan.

    An empty plan applied quietly would teach the operator that the command
    works when it did nothing -- the empty-answer defect this package is
    written against.
    """
    bad = tmp_path / "not-a-plan.json"
    bad.write_text('{"hello": "world"}\n')
    out = subprocess.run(
        [os.sys.executable, "-c",
         "import sys; from delfin import dev_cli; "
         "sys.exit(dev_cli.main(['sprawl', '--apply', sys.argv[1]]))",
         str(bad)],
        cwd=str(tmp_path), capture_output=True, text=True, env={
            **_ENV, "PYTHONPATH": str(Path(__file__).resolve().parents[1])})
    assert out.returncode == 2, out.stdout + out.stderr
    assert "not a sprawl plan" in out.stderr, out.stderr


def test_the_control_a_repository_with_no_sprawl_says_so(tmp_path):
    """The control case: green on both trees, and it proves the report can
    distinguish "nothing to report" from "the scan did not run"."""
    repo = tmp_path / "plain"
    repo.mkdir()
    _git(repo, "init", "-q", "-b", "main", ".")
    _commit(repo, "only.txt")
    out = subprocess.run(
        [os.sys.executable, "-c",
         "import sys; from delfin import dev_cli; "
         "sys.exit(dev_cli.main(['sprawl', '--repo', sys.argv[1]]))",
         str(repo)],
        cwd=str(tmp_path), capture_output=True, text=True, env={
            **_ENV, "PYTHONPATH": str(Path(__file__).resolve().parents[1])})
    assert out.returncode == 0, out.stderr
    assert "no worktrees and no branches" in out.stdout, out.stdout


def test_the_plan_file_is_json_and_names_every_row(planted, tmp_path):
    plan_path = tmp_path / "plan.json"
    _sprawl("--repo", str(planted["repo"]), "--plan", str(plan_path),
            cwd=str(tmp_path))
    plan = json.loads(plan_path.read_text())
    for key in ("repo", "base", "stale_days", "generated", "worktrees",
                "branches", "removable", "kept"):
        assert key in plan, key
    named = {(r["kind"], r.get("path") or r["name"]) for r in plan["removable"]}
    assert ("worktree", str(planted["merged_wt"])) in named
    assert ("worktree", str(planted["dirty_wt"])) not in named
    assert ("branch", "feat-bare") in named
    assert ("branch", "feat-left") not in named


def test_apply_honours_the_stale_days_the_plan_was_written_with(planted, tmp_path):
    """A plan written with `--stale-days 0` must apply with 0, not 14.

    FALSIFIED by an apply that substitutes the default: `0.0` is falsy, so
    `plan.get("stale_days") or DEFAULT_STALE_DAYS` silently reads 0 as "the
    plan did not say". The fixture's commits are all 40 days old, so the
    substituted 14 would still remove them and this test would pass on the
    bug. The row that separates the two is a worktree whose commit is
    seconds old: offered by a 0-day threshold, refused by 14.
    """
    # A merged worktree with a commit dated NOW -- only "older than 0 days"
    # offers this one, and the default 14 refuses it.
    fresh_wt = tmp_path / "wt-fresh"
    _git(planted["repo"], "worktree", "add", "-q", str(fresh_wt), "-b", "feat-fresh")
    (fresh_wt / "now.txt").write_text("now\n")
    now_env = {**_ENV, "GIT_AUTHOR_DATE": "", "GIT_COMMITTER_DATE": ""}
    subprocess.run(["git", "-c", "user.email=t@t", "-c", "user.name=t",
                    "add", "now.txt"], cwd=str(fresh_wt), check=True,
                   capture_output=True, text=True, env=now_env)
    subprocess.run(["git", "-c", "user.email=t@t", "-c", "user.name=t",
                    "commit", "-q", "-m", "now"], cwd=str(fresh_wt), check=True,
                   capture_output=True, text=True, env=now_env)
    _git(planted["repo"], "merge", "-q", "--no-ff", "-m", "merge feat-fresh",
         "feat-fresh")
    _advance_origin(planted["repo"])

    plan_path = tmp_path / "plan.json"
    _sprawl("--repo", str(planted["repo"]), "--stale-days", "0",
            "--plan", str(plan_path), cwd=str(tmp_path))
    plan = json.loads(plan_path.read_text())
    assert plan["stale_days"] == 0.0, "the report did not record the 0 it was given"
    offered = {r.get("path") for r in plan["removable"] if r["kind"] == "worktree"}
    assert str(fresh_wt) in offered, (
        "a 0-day report did not offer a freshly committed merged worktree")

    rc = _sprawl("--apply", str(plan_path), cwd=str(tmp_path))
    assert rc == 0, "apply refused a row its own plan offered"
    assert not fresh_wt.exists(), (
        "apply at 0 days kept a row the report offered -- it used the "
        "default 14 instead of the plan's 0")


def _ignore_state(path) -> None:
    """Make ``.delfin/`` invisible to ``git status`` in the fixture.

    The hold records live under it. Without this the tree is untracked-clean
    in name only, and "kept" would come from the dirty rule rather than from
    the hold the test is about.
    """
    exclude = Path(_git(path, "rev-parse", "--git-path", "info/exclude"))
    exclude.parent.mkdir(parents=True, exist_ok=True)
    exclude.write_text((exclude.read_text() if exclude.exists() else "")
                       + "\n.delfin/\n")


def test_a_session_held_worktree_is_kept_for_the_session(planted, tmp_path):
    """A tree an agent session owns is not offered, and the hold is the reason.

    FALSIFIED by dropping the session lookup from the report (``busy =
    BC._session_hold(path)``): the row is then clean, merged and old, so it
    lands in ``removable`` and ``--apply`` deletes the directory a live
    session is working in. The reason assertion is what stops a tree kept by
    some other rule from passing this test.
    """
    from delfin.agent import proc_identity

    repo = planted["repo"]
    path = tmp_path / "wt-session"
    _git(repo, "worktree", "add", "-q", str(path), "-b", "feat-session")
    _commit(path, "session.txt")
    _git(repo, "merge", "-q", "--no-ff", "-m", "merge feat-session", "feat-session")
    _advance_origin(repo)

    _ignore_state(path)
    side = path / ".delfin" / "session_worktree.json"
    side.parent.mkdir(parents=True, exist_ok=True)
    side.write_text(json.dumps({
        "path": str(path),
        "pid": os.getpid(),
        "proc_start": proc_identity.process_start(os.getpid()),
        "host": proc_identity.socket.gethostname(),
    }))

    plan_path = tmp_path / "plan.json"
    _sprawl("--repo", str(repo), "--plan", str(plan_path), cwd=str(tmp_path))
    plan = json.loads(plan_path.read_text())
    offered = {r.get("path") for r in plan["removable"] if r["kind"] == "worktree"}
    kept = {r.get("path"): r.get("why") for r in plan["kept"] if r["kind"] == "worktree"}

    assert str(path) not in offered, (
        "a worktree a live agent session owns was offered for removal")
    why = str(kept.get(str(path)) or "")
    assert "agent session worktree" in why, (
        f"the row was kept, but not for the session hold: {why!r}")


def test_a_worktree_with_a_running_job_is_kept_for_that_job(planted, tmp_path):
    """A tree a running background job owns is not offered, and says so.

    FALSIFIED by dropping the job lookup (``busy = BC._jobs_hold(path)``):
    the tree is clean, merged and old, so it is offered while a process
    still runs with its working directory inside it.
    """
    from delfin.agent import bash_jobs

    repo = planted["repo"]
    path = tmp_path / "wt-busy"
    _git(repo, "worktree", "add", "-q", str(path), "-b", "feat-busy")
    _commit(path, "busy.txt")
    _git(repo, "merge", "-q", "--no-ff", "-m", "merge feat-busy", "feat-busy")
    _advance_origin(repo)

    _ignore_state(path)
    registry = bash_jobs._registry_path(path)
    registry.parent.mkdir(parents=True, exist_ok=True)
    machine = bash_jobs.this_machine()
    registry.write_text(json.dumps({"jobs": {"job-1": {
        "pid": os.getpid(),
        "command": "sleep 600",
        "cwd": str(path),
        "started_at": time.time(),
        "host": machine["host"],
        "boot_id": machine["boot_id"],
        "wall_timeout": 3600,
    }}}))

    plan_path = tmp_path / "plan.json"
    _sprawl("--repo", str(repo), "--plan", str(plan_path), cwd=str(tmp_path))
    plan = json.loads(plan_path.read_text())
    offered = {r.get("path") for r in plan["removable"] if r["kind"] == "worktree"}
    kept = {r.get("path"): r.get("why") for r in plan["kept"] if r["kind"] == "worktree"}

    assert str(path) not in offered, (
        "a worktree with a running background job was offered for removal")
    why = str(kept.get(str(path)) or "")
    assert "background job" in why, (
        f"the row was kept, but not for the job hold: {why!r}")


def test_a_young_worktree_is_kept_and_an_old_one_is_offered(planted, tmp_path):
    """The age rule keeps a freshly committed row; the default offers the old.

    FALSIFIED by dropping ``if age < float(stale_days)`` (the young row is
    offered) or inverting it (the old row is kept). Both directions are
    asserted, against two trees that differ only in commit date.
    """
    repo = planted["repo"]

    young = tmp_path / "wt-young"
    _git(repo, "worktree", "add", "-q", str(young), "-b", "feat-young")
    (young / "now.txt").write_text("now\n")
    now_env = {**_ENV, "GIT_AUTHOR_DATE": "", "GIT_COMMITTER_DATE": ""}
    for args in (["add", "now.txt"], ["commit", "-q", "-m", "now"]):
        subprocess.run(["git", "-c", "user.email=t@t", "-c", "user.name=t", *args],
                       cwd=str(young), check=True, capture_output=True, text=True,
                       env=now_env)
    _git(repo, "merge", "-q", "--no-ff", "-m", "merge feat-young", "feat-young")
    _advance_origin(repo)

    old = tmp_path / "wt-old"
    _git(repo, "worktree", "add", "-q", str(old), "-b", "feat-old")
    _commit(old, "old.txt")
    _git(repo, "merge", "-q", "--no-ff", "-m", "merge feat-old", "feat-old")
    _advance_origin(repo)

    plan_path = tmp_path / "plan.json"
    _sprawl("--repo", str(repo), "--plan", str(plan_path), cwd=str(tmp_path))
    plan = json.loads(plan_path.read_text())
    offered = {r.get("path") for r in plan["removable"] if r["kind"] == "worktree"}

    assert str(young) not in offered, (
        "a worktree committed seconds ago was offered by a 14-day window")
    assert str(old) in offered, (
        "a worktree last changed 40 days ago was kept by a 14-day window")

    # The same rule on the branch rows, which are planned separately: a
    # merged branch with no worktree is judged on its newest commit alone.
    offered_branches = {r.get("name") for r in plan["removable"]
                        if r["kind"] == "branch"}
    kept_branches = {r.get("name"): r.get("why") for r in plan["kept"]
                     if r["kind"] == "branch"}
    _git(repo, "branch", "feat-young-bare", "feat-young")
    _git(repo, "branch", "feat-old-bare", "feat-old")
    out = tmp_path / "plan-branches.json"
    _sprawl("--repo", str(repo), "--plan", str(out), cwd=str(tmp_path))
    plan = json.loads(out.read_text())
    offered_branches = {r.get("name") for r in plan["removable"]
                        if r["kind"] == "branch"}
    kept_branches = {r.get("name"): r.get("why") for r in plan["kept"]
                     if r["kind"] == "branch"}

    assert "feat-young-bare" not in offered_branches, (
        "a branch whose newest commit is seconds old was offered: "
        f"{kept_branches.get('feat-young-bare')!r}")
    assert "days old" in str(kept_branches.get("feat-young-bare") or ""), (
        "the branch was kept, but not by the age rule: "
        f"{kept_branches.get('feat-young-bare')!r}")
    assert "feat-old-bare" in offered_branches, (
        "a merged branch last committed 40 days ago was kept: "
        f"{kept_branches.get('feat-old-bare')!r}")


if __name__ == "__main__":  # pragma: no cover
    raise SystemExit(pytest.main([__file__, "-q"]))

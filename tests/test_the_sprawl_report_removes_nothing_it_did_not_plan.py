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

#: The variables every child process of this file gets ON TOP of the
#: environment as it is when the child starts (see :func:`_env`). Not a copy of
#: ``os.environ``: a copy taken at import carries the developer's real
#: ``HOME``, and the ``--apply`` children of the first draft of this file
#: wrote 18 entries into the developer's own undo log that way.
_ENV = {"GIT_CONFIG_GLOBAL": os.devnull,
        "GIT_CONFIG_SYSTEM": os.devnull, "GIT_TERMINAL_PROMPT": "0"}

#: The home this test run started with, read before any fixture moves it, and
#: the two files of it that the cleanup path writes. The guard test below
#: proves that a run of this file leaves them as they were.
_REAL_HOME = os.environ.get("HOME", "")
_REAL_FILES = tuple(Path(_REAL_HOME, ".delfin", name) for name in
                    ("branch_cleanup.jsonl", "branch_list.json")) \
    if _REAL_HOME else ()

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


def _env(**extra) -> dict:
    """A child's environment, built from ``os.environ`` at THIS call.

    So the ``HOME`` a fixture redirected with ``monkeypatch`` is the one the
    child sees -- never the one the test process was started with.
    """
    return {**os.environ, **_ENV, **extra}


def _git(cwd, *args, check=True) -> str:
    out = subprocess.run(
        ["git", "-c", "user.email=t@t", "-c", "user.name=t", *args],
        cwd=str(cwd), env=_env(), check=check, capture_output=True, text=True)
    return out.stdout.strip()


@pytest.fixture(autouse=True)
def _own_home(tmp_path, monkeypatch):
    """Every test of this file runs with ``HOME`` inside its ``tmp_path``.

    The undo log (``~/.delfin/branch_cleanup.jsonl``) and the branch list
    (``~/.delfin/branch_list.json``) are written by the apply path; a test
    that forgets to move the home writes into the developer's own records.
    """
    home = tmp_path / "home"
    home.mkdir(exist_ok=True)
    monkeypatch.setenv("HOME", str(home))
    return home


def _commit(cwd, name) -> str:
    """A commit at the fixture's own old date (see _ENV)."""
    (cwd / name).write_text(name + "\n")
    _git(cwd, "add", name)
    _git(cwd, "commit", "-q", "-m", name)
    return _git(cwd, "rev-parse", "HEAD")


def _sprawl(*args, cwd):
    """``delfin-dev sprawl`` through the console entry point's own dispatch."""
    return dev_cli.main(["sprawl", *args])


def _run_sprawl(*args, cwd):
    """The same command in a CHILD process, for the cases about the real binary.

    The child inherits this process's environment, so the ``HOME`` the planted
    fixture redirected follows it: a test that ran ``--apply`` here would
    otherwise append to the developer's own undo log.
    """
    return subprocess.run(
        [os.sys.executable, "-c",
         "import sys; from delfin import dev_cli; "
         "sys.exit(dev_cli.main(['sprawl', *sys.argv[1:]]))",
         *[str(a) for a in args]],
        cwd=str(cwd), capture_output=True, text=True,
        env=_env(PYTHONPATH=str(Path(__file__).resolve().parents[1])))


def _age_entry(repo, path) -> None:
    """Date the ``.git/worktrees/<name>`` entry of *path* back to ``_OLD``.

    A worktree whose directory is gone is offered only once its entry has not
    changed for the window (``branch_cleanup.vanished_refusal``): a tree moved
    with ``mv`` looks gone too, and the entry is the only clock it leaves.
    """
    common = _git(repo, "rev-parse", "--path-format=absolute",
                  "--git-common-dir")
    want = os.path.realpath(str(path))
    for entry in Path(common, "worktrees").iterdir():
        gitdir = entry / "gitdir"
        if not gitdir.is_file():
            continue
        if os.path.realpath(os.path.dirname(gitdir.read_text().strip())) != want:
            continue
        for item in [*entry.rglob("*"), entry]:
            os.utime(item, (_OLD_STAMP, _OLD_STAMP))
        return
    raise AssertionError(f"no worktree entry names {path}")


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
def planted(tmp_path, monkeypatch):
    """A repository with one instance of every shape the report classifies.

    Returns the paths, so a test can assert on the repository rather than on
    the report's own prose.

    ``HOME`` is redirected first: ``--apply`` writes the undo log to
    ``~/.delfin/branch_cleanup.jsonl``, and a test that does not move the home
    writes into the developer's own record of what was deleted.
    """
    monkeypatch.setenv("HOME", str(tmp_path / "home"))
    (tmp_path / "home").mkdir(exist_ok=True)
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
    _age_entry(repo, made["gone_wt"])     # deleted long ago, not just moved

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
    """Kept, and the reason names a merge -- not idle time.

    ``branch_cleanup`` reaches "not merged" by handing the row to its idle
    rule, so the sentence a person reads is "no change for N days". The reason
    this report must give is that no merge saves the row: idle time is exactly
    what this command refuses to accept on its own (see the offer rule in
    ``report``), so printing it as the reason would tell a reader the wrong
    thing about why the row stays.
    """
    data = _report_json(planted, tmp_path)
    row = next(r for r in data["worktrees"]
               if r["path"] == str(planted["unmerged_wt"]))
    assert row["removable"] is False
    assert "saved by a merge" in row["why"], row["why"]


def test_a_vanished_directory_is_offered_once_its_entry_is_old(planted,
                                                               tmp_path):
    """A directory that is gone, its commit on a branch, its entry untouched
    for longer than the window: nothing is left to lose, so it is offered.

    The commit age does not decide it (the tree is not there to have one);
    the entry's age and the ref do -- see the moved-tree tests below.
    """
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


def test_a_worktree_that_moved_after_the_plan_is_refused(planted, tmp_path):
    """The plan is a reading; the worktree may move under it.

    FALSIFIED by a re-check that compares the sha only for detached worktrees,
    or that asks "is its branch still merged?" instead of "is it the commit I
    planned?". Measured on the untouched tree: a worktree switched to ANOTHER
    merged branch is removed, the branch it originally held stays, and the
    branch it now holds is deleted although no plan row named it -- so the
    removal both destroys an unplanned holding and loses the planned one.

    The re-check that catches this lives in ``branch_cleanup.delete``
    (``"it moved since the listing"``, compared for every worktree row), which
    sprawl calls instead of carrying a second copy.
    """
    plan_path = tmp_path / "plan.json"
    _sprawl("--repo", str(planted["repo"]), "--plan", str(plan_path),
            cwd=str(tmp_path))
    plan = json.loads(plan_path.read_text())
    target = planted["merged_wt"]
    assert str(target) in {r.get("path") for r in plan["removable"]
                           if r["kind"] == "worktree"}

    repo = planted["repo"]
    _git(repo, "branch", "feat-other-merged", "origin/main")
    _git(target, "checkout", "-q", "feat-other-merged")

    rc = _sprawl("--apply", str(plan_path), cwd=str(tmp_path))
    assert rc == 1, "apply did not report the refusal"
    assert target.exists(), "a worktree that moved after the plan was removed"
    branches = set(_git(repo, "for-each-ref", "--format=%(refname:short)",
                        "refs/heads").split())
    assert "feat-merged" in branches, (
        "the branch the plan named went, while the worktree that held it "
        "was left on another branch")
    assert "feat-other-merged" in branches, (
        "a branch no plan row named was deleted with the worktree")


def test_the_undo_log_carries_every_sprawl_removal(planted, tmp_path):
    """A removal a person cannot restore is not cleanup, it is loss.

    FALSIFIED by an apply that removes and does not log: ``branch_cleanup``'s
    undo log is the record, and its absence means the removal has no command
    that brings it back.
    """
    plan_path = tmp_path / "plan.json"
    _sprawl("--repo", str(planted["repo"]), "--plan", str(plan_path),
            cwd=str(tmp_path))
    plan = json.loads(plan_path.read_text())
    planned = {(r["kind"], r.get("path") or r["name"]) for r in plan["removable"]}

    rc = _sprawl("--apply", str(plan_path), cwd=str(tmp_path))
    assert rc == 0

    log = Path(os.environ["HOME"]) / ".delfin" / "branch_cleanup.jsonl"
    rows = [json.loads(line) for line in log.read_text().splitlines() if line]
    logged = {(r["kind"], r["name"]) for r in rows}
    assert planned <= logged, (
        f"removed without an undo record: {sorted(planned - logged)}")
    for row in rows:
        assert row["sha"] and row["undo"], row


def test_the_detached_reason_is_decided_by_the_base_not_by_a_branch(planted):
    """A detached worktree whose commit IS in the base says so.

    FALSIFIED by choosing the text from ``branch in merged``: a detached
    worktree has no branch, so the row read "origin/main does not contain" for
    a commit ``origin/main`` does contain -- the opposite of the truth, on the
    row a person is asked to trust.
    """
    repo = planted["repo"]
    detached = planted["repo"].parent / "wt-detached"
    _git(repo, "worktree", "add", "-q", "--detach", str(detached), "origin/main")

    plan_path = planted["repo"].parent / "plan-detached.json"
    _sprawl("--repo", str(repo), "--plan", str(plan_path),
            cwd=str(planted["repo"].parent))
    plan = json.loads(plan_path.read_text())
    row = next(r for r in plan["worktrees"] if r["path"] == str(detached))
    assert "does not contain" not in row["why"], row["why"]
    assert row["merged"] is True, row["why"]


def test_a_merged_branch_behind_an_offered_worktree_is_planned_too(planted,
                                                                   tmp_path):
    """Item 5: the branch goes in the same plan, not never.

    FALSIFIED by appending "its worktree is offered first" to the *reasons*
    the branch is kept: the branch can then never be offered, so after
    ``--apply`` the worktree is gone and the branch it held stays for ever --
    and the holder logic apply needs is dead code.
    """
    plan_path = tmp_path / "plan.json"
    _sprawl("--repo", str(planted["repo"]), "--plan", str(plan_path),
            cwd=str(tmp_path))
    plan = json.loads(plan_path.read_text())
    offered_branches = {r["name"] for r in plan["removable"]
                        if r["kind"] == "branch"}
    offered_wts = {r["path"] for r in plan["removable"] if r["kind"] == "worktree"}

    assert str(planted["merged_wt"]) in offered_wts
    assert "feat-merged" in offered_branches, (
        "the merged branch behind an offered worktree was never planned: "
        f"{ {r['name']: r['why'] for r in plan['kept']}.get('feat-merged')!r}")
    branch_row = next(r for r in plan["removable"]
                      if r["kind"] == "branch" and r["name"] == "feat-merged")
    assert branch_row.get("after") == str(planted["merged_wt"]), branch_row

    rc = _sprawl("--apply", str(plan_path), cwd=str(tmp_path))
    assert rc == 0
    branches = set(_git(planted["repo"], "for-each-ref",
                        "--format=%(refname:short)", "refs/heads").split())
    assert "feat-merged" not in branches, (
        "apply removed the worktree and left the branch it held")
    assert not planted["merged_wt"].exists()


def test_nothing_outside_the_repository_is_removed(planted, tmp_path):
    """The invariant the package is held to, on the cases that reach removal.

    The draft's version asserted that a directory no plan ever named survived
    -- true of any implementation, including one that removes everything else.
    These four cases each put a decision in front of the removal:

    * an ignored file inside a planned-looking worktree (item 1);
    * a lost worktree that appears AFTER the report, removed alongside the
      rows the plan did name (2: a repository-wide prune would take it);
    * a plan file edited by hand to name a path outside the repository (9);
    * a directory outside the repository that no plan names at all -- the
      control, green on both trees.
    """
    outside = tmp_path / "not-a-worktree"
    outside.mkdir()
    (outside / "keep.txt").write_text("mine\n")

    # (a) an ignored file survives, and the row is refused
    ignored_wt = tmp_path / "wt-ignored"
    _git(planted["repo"], "worktree", "add", "-q", str(ignored_wt),
         "-b", "feat-ignored")
    _commit(ignored_wt, "ignored-row.txt")
    _git(planted["repo"], "merge", "-q", "--no-ff", "-m", "merge feat-ignored",
         "feat-ignored")
    _advance_origin(planted["repo"])
    (ignored_wt / "results").mkdir()
    (ignored_wt / "results" / "energy.out").write_text("-76.0\n")
    exclude = Path(_git(ignored_wt, "rev-parse", "--git-path", "info/exclude"))
    exclude.write_text("results/\n")

    plan_path = tmp_path / "plan.json"
    _sprawl("--repo", str(planted["repo"]), "--plan", str(plan_path),
            cwd=str(tmp_path))
    plan = json.loads(plan_path.read_text())
    offered = {r.get("path") for r in plan["removable"] if r["kind"] == "worktree"}
    assert str(ignored_wt) not in offered

    # (b) a lost worktree that comes into being AFTER the report. It is a row
    #     the plan cannot name -- and a repository-wide prune would take it.
    unplanned = tmp_path / "wt-unplanned"
    _git(planted["repo"], "worktree", "add", "-q", "--detach", str(unplanned),
         "origin/main")
    shutil.rmtree(unplanned)

    # (c) a plan file with a row appended by hand
    plan["removable"].append({"kind": "worktree", "name": str(outside),
                              "path": str(outside), "branch": "", "sha": "",
                              "prunable": False})
    plan_path.write_text(json.dumps(plan))

    rc = _sprawl("--apply", str(plan_path), cwd=str(tmp_path))
    assert rc == 1, "a plan row outside the repository was not refused"
    assert (outside / "keep.txt").read_text() == "mine\n", (
        "a path no plan may name was removed")
    assert (ignored_wt / "results" / "energy.out").exists(), (
        "the ignored file was deleted with its worktree")
    assert str(unplanned) in _git(planted["repo"], "worktree", "list",
                                  "--porcelain"), (
        "a lost worktree the plan never named was pruned")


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
    apply somebody may type into the tree, and that work has no commit.

    A PIN, green on the draft (``land/w187``) too: the draft re-checked
    cleanliness itself, the rework hands the row to ``branch_cleanup.delete``,
    and this test holds that the refusal survived the move.
    """
    plan_path = tmp_path / "plan.json"
    _sprawl("--repo", str(planted["repo"]), "--plan", str(plan_path),
            cwd=str(tmp_path))
    target = planted["merged_wt"]
    (target / "typed-after-the-report.txt").write_text("work\n")

    out = _run_sprawl("--apply", plan_path, cwd=str(tmp_path))
    assert out.returncode == 1, out.stdout + out.stderr
    assert target.exists(), "a worktree that gained uncommitted work was removed"
    assert "uncommitted" in out.stdout, out.stdout


def test_apply_refuses_a_branch_that_moved(planted, tmp_path):
    plan_path = tmp_path / "plan.json"
    _sprawl("--repo", str(planted["repo"]), "--plan", str(plan_path),
            cwd=str(tmp_path))
    _commit(planted["repo"], "moved.txt")
    _git(planted["repo"], "branch", "-f", "feat-bare", "HEAD")

    out = _run_sprawl("--apply", plan_path, cwd=str(tmp_path))
    assert out.returncode == 1, out.stdout + out.stderr
    assert "moved since the listing" in out.stdout, out.stdout
    assert "feat-bare" in _git(planted["repo"], "for-each-ref",
                               "--format=%(refname:short)", "refs/heads")


def test_apply_reads_the_plan_it_is_given_and_nothing_else(tmp_path):
    """A file that is not a plan is refused, not read as an empty plan.

    An empty plan applied quietly would teach the operator that the command
    works when it did nothing -- the empty-answer defect this package is
    written against.

    A PIN, green on the draft (``land/w187``) too: ``read_plan`` is unchanged
    by the rework. Red on main only because the command does not exist there.
    """
    bad = tmp_path / "not-a-plan.json"
    bad.write_text('{"hello": "world"}\n')
    out = _run_sprawl("--apply", bad, cwd=str(tmp_path))
    assert out.returncode == 2, out.stdout + out.stderr
    assert "not a sprawl plan" in out.stderr, out.stderr


def test_the_control_a_repository_with_no_sprawl_says_so(tmp_path):
    """The control case: green on both trees, and it proves the report can
    distinguish "nothing to report" from "the scan did not run"."""
    repo = tmp_path / "plain"
    repo.mkdir()
    _git(repo, "init", "-q", "-b", "main", ".")
    _commit(repo, "only.txt")
    out = _run_sprawl("--repo", repo, cwd=str(tmp_path))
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
    now_env = _env(GIT_AUTHOR_DATE="", GIT_COMMITTER_DATE="")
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
    now_env = _env(GIT_AUTHOR_DATE="", GIT_COMMITTER_DATE="")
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


# ---------------------------------------------------------------------------
# Rework #1090: the four ways the draft removed more than it planned
# ---------------------------------------------------------------------------

def _apply(plan_path, cwd):
    """``--apply`` in its own process, so an earlier import cannot mask it."""
    return subprocess.run(
        [os.sys.executable, "-c",
         "import sys; from delfin import dev_cli; "
         "sys.exit(dev_cli.main(['sprawl', '--apply', sys.argv[1]]))",
         str(plan_path)],
        cwd=str(cwd), capture_output=True, text=True,
        env=_env(PYTHONPATH=str(Path(__file__).resolve().parents[1])))


def _fixture_merged(repo, path, branch, name):
    _git(repo, "worktree", "add", "-q", str(path), "-b", branch)
    _commit(path, name)
    _git(repo, "merge", "-q", "--no-ff", "-m", f"merge {branch}", branch)
    _advance_origin(repo)
    return path


def test_an_ignored_file_the_worktree_holds_is_never_lost(planted, tmp_path):
    """A ``.gitignore``d measurement is not a permission to delete it.

    ``git status --porcelain`` omits ignored entries, so a worktree holding
    only a ``.gitignored`` ``results/energy.out`` reads as clean -- and the
    worktree removal then takes the directory, the file with it, no commit
    recording it and no undo log to bring it back.

    FALSIFIED on the draft: the row was offered ("safe to remove") and
    ``--apply`` removed it. Here the row must be kept, with the file named,
    and the file must still be there after an apply of the plan it wrote.
    """
    repo = planted["repo"]
    (repo / ".gitignore").write_text("results/\n")
    _git(repo, "add", ".gitignore")
    _git(repo, "commit", "-q", "-m", "ignore results")
    _advance_origin(repo)
    wt = _fixture_merged(repo, tmp_path / "wt-ignored", "feat-ignored",
                         "ignored.txt")
    (wt / "results").mkdir()
    (wt / "results" / "energy.out").write_text("the measurement\n")

    plan_path = tmp_path / "plan.json"
    _sprawl("--repo", str(repo), "--plan", str(plan_path), cwd=str(tmp_path))
    plan = json.loads(plan_path.read_text())
    offered = {r.get("path") for r in plan["removable"]
               if r["kind"] == "worktree"}
    kept = {r.get("path"): r.get("why") for r in plan["kept"]
            if r["kind"] == "worktree"}
    assert str(wt) not in offered, (
        "a worktree holding an ignored measurement was offered for removal")
    why = str(kept.get(str(wt)) or "")
    assert "ignored" in why and "energy.out" in why, (
        f"the row was kept, but not for the ignored file it holds: {why!r}")

    _apply(plan_path, tmp_path)
    assert (wt / "results" / "energy.out").exists(), (
        "the plan removed a worktree holding a file no commit records")


def test_apply_never_prunes_a_worktree_the_plan_did_not_name(planted, tmp_path):
    """The removal used to run the repository-wide prune: it took unplanned rows.

    A worktree whose directory is gone is offered, and the draft removed it
    with a repository-wide ``worktree prune --expire=now``, which clears every
    prunable admin entry -- including a ``wt-c`` no plan named. The entry of
    an unplanned worktree must survive an apply.

    FALSIFIED on the draft: the unplanned entry vanished. Here the planned row
    still goes and the unplanned entry stays, which is what says the per-entry
    form was used.
    """
    repo = planted["repo"]
    _fixture_merged(repo, tmp_path / "wt-planned", "feat-planned",
                    "planned.txt")
    unplanned = tmp_path / "wt-c"
    _git(repo, "worktree", "add", "-q", str(unplanned), "-b", "feat-c")
    _commit(unplanned, "c.txt")
    _git(repo, "merge", "-q", "--no-ff", "-m", "merge feat-c", "feat-c")
    _advance_origin(repo)
    shutil.rmtree(unplanned)                  # now prunable, and unplanned

    plan_path = tmp_path / "plan.json"
    _sprawl("--repo", str(repo), "--plan", str(plan_path), cwd=str(tmp_path))
    plan = json.loads(plan_path.read_text())
    # The plan names ONE prunable row: a third worktree whose directory the
    # fixture took away. That is the shape that made the draft reach for the
    # repository-wide prune, with ``wt-c`` sitting there unplanned.
    prunable = _fixture_merged(repo, tmp_path / "wt-named-gone", "feat-named",
                              "named.txt")
    shutil.rmtree(prunable)
    _age_entry(repo, prunable)
    out_now = tmp_path / "plan2.json"
    _sprawl("--repo", str(repo), "--plan", str(out_now), cwd=str(tmp_path))
    plan = json.loads(out_now.read_text())
    plan["removable"] = [r for r in plan["removable"]
                         if r.get("path") == str(prunable)]
    assert plan["removable"], "the prunable row the test needs was not offered"
    out_now.write_text(json.dumps(plan))

    out = _apply(out_now, tmp_path)
    assert out.returncode == 0, out.stdout + out.stderr

    listing = _git(repo, "worktree", "list", "--porcelain")
    assert str(prunable) not in listing, "the planned prunable row was not cleared"
    assert str(unplanned) in listing, (
        "an apply pruned a worktree its plan did not name")


def test_apply_refuses_a_worktree_that_moved_after_the_report(planted, tmp_path):
    """The plan named one commit; the tree now holds another.

    The re-check compared the sha only for a DETACHED worktree, so a branch
    worktree that gained a commit after the report was removed with that
    commit in it. The new commit is merged here too, so a "still merged"
    re-check alone cannot catch it -- only the sha does.

    FALSIFIED on the draft: the apply printed "removed worktree ..." and the
    commit made after the report was gone.
    """
    repo = planted["repo"]
    wt = _fixture_merged(repo, tmp_path / "wt-moved", "feat-moved", "moved.txt")
    plan_path = tmp_path / "plan.json"
    _sprawl("--repo", str(repo), "--plan", str(plan_path), cwd=str(tmp_path))
    plan = json.loads(plan_path.read_text())
    assert str(wt) in {r.get("path") for r in plan["removable"]}

    _commit(wt, "after-the-report.txt")
    _git(repo, "merge", "-q", "--no-ff", "-m", "merge again", "feat-moved")
    _advance_origin(repo)

    out = _apply(plan_path, tmp_path)
    assert out.returncode == 1, out.stdout + out.stderr
    assert wt.exists(), "a worktree that moved after the report was removed"
    assert (wt / "after-the-report.txt").exists(), (
        "the commit made after the report was lost")
    assert "moved" in out.stdout, out.stdout


def test_a_merged_branch_behind_an_offered_worktree_is_offered_too(
        planted, tmp_path):
    """Both rows go in one apply: the worktree, then the branch it held.

    The draft added "its worktree is offered first" as a REFUSAL reason, so
    the branch was kept in the plan and never passed to the apply -- while the
    "removed first, delete after" code in the apply could never run.

    FALSIFIED on the draft: the branch was planned False, kept with that
    reason, and still a local branch after the apply.
    """
    repo = planted["repo"]
    wt = _fixture_merged(repo, tmp_path / "wt-both", "feat-both", "both.txt")
    plan_path = tmp_path / "plan.json"
    _sprawl("--repo", str(repo), "--plan", str(plan_path), cwd=str(tmp_path))
    plan = json.loads(plan_path.read_text())
    named = {(r["kind"], r.get("path") or r.get("name"))
             for r in plan["removable"]}
    assert ("worktree", str(wt)) in named
    assert ("branch", "feat-both") in named, (
        "the merged branch of an offered worktree was not offered")

    out = _apply(plan_path, tmp_path)
    assert out.returncode == 0, out.stdout + out.stderr
    assert not wt.exists(), "the worktree was not removed"
    assert "feat-both" not in _git(
        repo, "for-each-ref", "--format=%(refname:short)", "refs/heads")


def test_a_detached_worktree_the_base_contains_says_so(planted, tmp_path):
    """The reason named the wrong fact for a detached worktree.

    The merge verdict was membership in the merged-BRANCH list, which a
    detached worktree is never in, so the row said the base "does not
    contain" it while ``merge-base --is-ancestor`` said it does. The reason a
    person reads has to be the truth.

    FALSIFIED on the draft: the row read "does not contain" with
    ``merge-base --is-ancestor`` returning 0.
    """
    repo = planted["repo"]
    wt = tmp_path / "wt-detached"
    _git(repo, "worktree", "add", "-q", "--detach", str(wt), "main")
    plan_path = tmp_path / "plan.json"
    _sprawl("--repo", str(repo), "--plan", str(plan_path), cwd=str(tmp_path))
    plan = json.loads(plan_path.read_text())
    row = next(r for r in plan["worktrees"] + plan["kept"]
               if r.get("path") == str(wt))
    assert "does not contain" not in row["why"], row["why"]
    assert "contains" in row["why"], row["why"]


def test_a_plan_tampered_to_name_an_outside_directory_is_refused(
        planted, tmp_path):
    """The apply trusts a plan row only as far as it re-checks it.

    The test that claimed to cover this put a directory outside the
    repository and applied a plan that never named it, so it proved nothing
    about an apply handing that path to git. Here the plan IS tampered to
    name it, and the refusal has to come before anything is removed.

    FALSIFIED on the draft: nothing demonstrated the refusal at all.

    A PIN, not a change: green on the draft (``land/w187``) too, whose apply
    also refused the swapped-in path. It holds the refusal in place now that
    it comes from ``branch_cleanup.delete`` ("no longer a worktree").
    """
    outside = tmp_path / "not-a-worktree"
    outside.mkdir()
    (outside / "keep.txt").write_text("mine\n")
    plan_path = tmp_path / "plan.json"
    _sprawl("--repo", str(planted["repo"]), "--plan", str(plan_path),
            cwd=str(tmp_path))
    plan = json.loads(plan_path.read_text())
    real = next(r for r in plan["removable"] if r["kind"] == "worktree")
    plan["removable"] = [dict(real, path=str(outside))]
    # Both lists are text the person owns, so a tamper edits both: the
    # ``listed`` check is consistency, and the refusal that matters here is
    # ``branch_cleanup.delete``'s.
    plan["listed"] = [*plan["listed"], str(outside)]
    plan_path.write_text(json.dumps(plan))

    out = _apply(plan_path, tmp_path)
    assert out.returncode == 1, out.stdout + out.stderr
    assert (outside / "keep.txt").read_text() == "mine\n"
    assert "no longer a worktree" in out.stdout, out.stdout


def test_every_removal_sprawl_makes_is_in_the_undo_log(planted, tmp_path,
                                                      monkeypatch):
    """The dashboard's undo log is the one written, because it is the same call.

    ``branch_cleanup.delete`` owns the log at ``~/.delfin/branch_cleanup.jsonl``
    and the restore command in it. A second removal path would have no entry,
    which is the difference between undoable and not.

    FALSIFIED on the draft: the apply removed the worktree and deleted the
    branch itself, and wrote no log entry at all.
    """
    from delfin.dashboard import branch_cleanup as BC

    log = tmp_path / "branch_cleanup.jsonl"
    monkeypatch.setattr(BC, "_log_path", lambda: log)
    plan_path = tmp_path / "plan.json"
    _sprawl("--repo", str(planted["repo"]), "--plan", str(plan_path),
            cwd=str(tmp_path))
    # In-process, so the redirected log path is the one the product uses:
    # a subprocess would write to the real ``~/.delfin``, which a test must
    # never touch.
    rc = dev_cli.main(["sprawl", "--apply", str(plan_path)])
    assert rc == 0
    text = log.read_text() if log.exists() else ""
    assert "wt-merged" in text, (
        "a removal sprawl made has no undo-log entry at the dashboard's path")
    assert "worktree" in text and " add " in text, (
        "the log entry carries no restore command")




# ---------------------------------------------------------------------------
# The reason column is decided once, and the age rule is the report's own
# ---------------------------------------------------------------------------
#
# The rows below are planted with the CLOCK on purpose: every other fixture in
# this file writes commits at a fixed old date so the age rule never
# interferes. These two rules cannot be seen that way, because they are about
# what happens when a row is too fresh, so the commits here are written now.



@pytest.fixture
def fresh_rows(tmp_path, monkeypatch):
    """One merged worktree, one merged bare branch and one unmerged branch.

    All three are needed by the rules below: the worktree and the bare branch
    carry a RECENT commit (so the age rule decides them), and the unmerged
    branch carries an old one (so the age rule does not, and the merge rule
    is what keeps it).
    """
    monkeypatch.setenv("HOME", str(tmp_path / "home"))
    (tmp_path / "home").mkdir(exist_ok=True)
    repo = tmp_path / "repo"
    repo.mkdir()
    _git(repo, "init", "-q", "-b", "main", ".")
    _commit(repo, "base.txt")
    _git(repo, "remote", "add", "origin", str(repo))
    _advance_origin(repo)

    # From here on the commits are made at the wall clock, not at the
    # fixture's fixed old date: the age rule is what these tests are about.
    # ``_git`` lays ``_ENV`` over ``os.environ``, so the variable must be
    # removed from THAT dict -- removing it from ``os.environ`` alone would
    # leave the old date on top.
    # ``monkeypatch.delitem`` puts both keys back at teardown.
    monkeypatch.delitem(_ENV, "GIT_AUTHOR_DATE", raising=False)
    monkeypatch.delitem(_ENV, "GIT_COMMITTER_DATE", raising=False)

    made = {"repo": repo}
    made["fresh_wt"] = tmp_path / "wt-fresh"
    _git(repo, "worktree", "add", "-q", str(made["fresh_wt"]), "-b", "feat-wt")
    _commit(made["fresh_wt"], "fresh.txt")
    _git(repo, "merge", "-q", "--no-ff", "-m", "merge feat-wt", "feat-wt")
    _advance_origin(repo)

    # A merged branch with no worktree, and a commit made just now: nothing
    # but the age rule can keep it.
    _git(repo, "branch", "feat-bare-fresh", "HEAD")

    # An unmerged branch with no worktree, at the fixture's OLD date.
    _git(repo, "branch", "feat-left", "HEAD")
    _commit(repo, "only-left.txt")
    _git(repo, "branch", "-f", "feat-left", "HEAD")
    _git(repo, "reset", "-q", "--hard", "HEAD~1")
    return made


def _rows(fresh_rows, tmp_path, *args):
    out = tmp_path / "plan.json"
    rc = _sprawl("--repo", str(fresh_rows["repo"]), "--plan", str(out), "--json",
                 *args, cwd=str(tmp_path))
    assert rc == 0, "the report command failed"
    data = json.loads(out.read_text())
    return ({Path(r["path"]).name: r for r in data["worktrees"]},
            {r["name"]: r for r in data["branches"]})


def test_a_fresh_worktree_is_kept_by_the_age_column_and_says_why(fresh_rows,
                                                                tmp_path):
    """A merged, clean worktree is still kept when its commit is too recent.

    FALSIFIED by dropping the age rule from the worktree verdict, or by only
    widening its window: the row is then offered as removable, and this
    command -- which sweeps hundreds of repositories -- deletes a tree
    somebody finished with five minutes ago. The reason column is asserted
    too: a row that is kept must say which rule kept it, or the operator
    cannot tell a fresh row from one no rule offered.
    """
    wts, _ = _rows(fresh_rows, tmp_path, "--stale-days", "30")
    row = wts["wt-fresh"]
    assert row["removable"] is False, row["why"]
    assert "inside the 30-day window" in row["why"], row["why"]
    assert row["age_days"] < 30


def test_a_fresh_merged_branch_is_kept_by_the_age_column(fresh_rows, tmp_path):
    """The same rule for a branch with no worktree at all.

    FALSIFIED by removing the age check from the branch verdict, or by
    inverting it: ``feat-bare-fresh`` is merged, old enough to be seen, and
    offered -- so this sweeps a branch made moments ago. The control case in
    the same test is ``--stale-days 0``, where the very same row IS offered:
    that is what shows the flag, and not the merged state, decides it.
    """
    _, brs = _rows(fresh_rows, tmp_path, "--stale-days", "30")
    kept = brs["feat-bare-fresh"]
    assert kept["merged"] is True, kept
    assert kept["removable"] is False, kept["why"]
    assert "inside the 30-day window" in kept["why"], kept["why"]

    _, brs = _rows(fresh_rows, tmp_path, "--stale-days", "0")
    offered = brs["feat-bare-fresh"]
    assert offered["removable"] is True, offered["why"]
    assert "merged into origin/main" in offered["why"], offered["why"]


def test_a_held_branch_prints_the_holders_reason_not_a_generic_one(
        fresh_rows, tmp_path):
    """A branch its worktree still holds says exactly that.

    ``candidates`` never offers it, so the report has to ask the holder
    question itself, and the printed reason must be the holder's. KILLED BY a
    mutant that lets the reason fall through to "no rule this report uses
    offers it" (``sprawl.py:356`` and ``:358``).

    This one is GREEN ON THE BASE as well: the base already prints this
    sentence. It is kept as the guard against the surviving mutant above, not
    as evidence that the bundle changed the output.

    The window is 30 days on purpose: at ``--stale-days 0`` the worktree
    itself is offered, and deleting it frees the branch, so the branch is
    legitimately offered too and no holder reason is due.
    """
    _, brs = _rows(fresh_rows, tmp_path, "--stale-days", "30")
    row = brs["feat-wt"]
    assert row["removable"] is False, row["why"]
    assert "checked out in" in row["why"], row["why"]
    assert str(fresh_rows["fresh_wt"]) in row["why"], row["why"]


def test_a_branch_kept_for_no_holder_names_the_base_it_is_ahead_of(
        fresh_rows, tmp_path):
    """No holder, not merged: the printed reason names the base.

    KILLED BY a mutant that returns the generic "no rule this report uses
    offers it" whenever no holder answered (``sprawl.py:383``), or that
    negates the merge test at ``:385``: the operator is then told nothing
    about why an unmerged branch stays, which is the one fact that makes
    deleting it their decision.

    GREEN ON THE BASE as well: the base prints this sentence too. It is a
    guard against the mutants above, not proof the bundle changed it.
    """
    _, brs = _rows(fresh_rows, tmp_path, "--stale-days", "0")
    row = brs["feat-left"]
    assert row["merged"] is False, row
    assert row["removable"] is False, row["why"]
    assert "origin/main does not contain" in row["why"], row["why"]


# ---------------------------------------------------------------------------
# The window's edge, and a row the report never offered
# ---------------------------------------------------------------------------

def test_a_row_exactly_at_the_window_is_inside_it(planted):
    """``older than N days counts as abandoned`` -- a row aged exactly N is not.

    The report prints that sentence, and ``branch_cleanup``'s own idle rule
    reads it the same way (``idle > stale_days``). The offer rule used
    ``age < stale_days`` for "inside the window", so a row aged exactly N was
    offered: the two screens disagreed at the edge, and the report
    contradicted its own header. The clock is the report's documented
    ``now`` argument, set to the fixture's commit time plus exactly N days,
    so the edge is hit to the second without a future-dated commit.

    FALSIFIED on the lander's head: ``wt-merged`` and ``feat-bare`` are
    offered at age 14.0 under a 14-day window. A CONTROL inside the same test:
    one second later both are offered.
    """
    from delfin.agent import sprawl

    repo = planted["repo"]
    stamp = int(_git(planted["merged_wt"], "log", "-1", "--format=%ct", "HEAD"))
    assert stamp == int(_git(repo, "log", "-1", "--format=%ct", "feat-bare"))
    window = 14

    at_edge = sprawl.report(repo, stale_days=window,
                            now=stamp + window * 86400)
    wts = {r.path: r for r in at_edge.worktrees}
    brs = {r.name: r for r in at_edge.branches}
    assert wts[str(planted["merged_wt"])].age_days == float(window)
    assert not wts[str(planted["merged_wt"])].removable, (
        wts[str(planted["merged_wt"])].why)
    assert "inside the 14-day window" in wts[str(planted["merged_wt"])].why
    assert not brs["feat-bare"].removable, brs["feat-bare"].why
    assert "inside the 14-day window" in brs["feat-bare"].why

    past_edge = sprawl.report(repo, stale_days=window,
                              now=stamp + window * 86400 + 1)
    assert {str(planted["merged_wt"]), "feat-bare"} <= {
        r.ident() for r in past_edge.removable}


def test_a_row_the_report_never_offered_is_refused_by_the_apply(planted,
                                                               tmp_path):
    """``listed`` is what the report offered; a row outside it is refused.

    The plan file is text a person can edit, and deleting rows from it is how
    a person applies a subset. ADDING a row is different: the row for
    ``wt-unmerged`` -- clean, but on a branch the base does not contain -- was
    kept by the report. Handed to ``branch_cleanup.delete`` it passes every
    check that function makes (same sha, clean, no hold, nothing ignored, no
    process), because "is it merged?" is the report's rule, not delete's.

    FALSIFIED on the lander's head: ``listed`` was read only for being
    present, the row reached ``delete`` and the worktree was removed.
    """
    plan_path = tmp_path / "plan.json"
    _sprawl("--repo", str(planted["repo"]), "--plan", str(plan_path),
            cwd=str(tmp_path))
    plan = json.loads(plan_path.read_text())
    target = str(planted["unmerged_wt"])
    row = next(r for r in plan["worktrees"] if r["path"] == target)
    assert row["removable"] is False, "the fixture's unmerged row was offered"
    plan["removable"] = [dict(row, removable=True)]
    plan_path.write_text(json.dumps(plan))

    out = _apply(plan_path, tmp_path)
    assert out.returncode == 1, out.stdout + out.stderr
    assert planted["unmerged_wt"].exists(), (
        "a worktree the report kept was removed because a row named it")
    assert "the report did not offer it" in out.stdout, out.stdout


# ---------------------------------------------------------------------------
# Review round 2026-12-08: a vanished tree may only have moved; delete
# re-asks the commit; the specific reason is kept; the real home is untouched
# ---------------------------------------------------------------------------

def _plan_of(planted, tmp_path, name="plan.json") -> tuple[Path, dict]:
    plan_path = tmp_path / name
    _sprawl("--repo", str(planted["repo"]), "--plan", str(plan_path),
            cwd=str(tmp_path))
    return plan_path, json.loads(plan_path.read_text())


def _forge(plan_path, plan, row) -> None:
    """Hand-edit *row* into BOTH ``removable`` and ``listed``.

    The plan file is the person's own text; the "the report did not offer it"
    check is a consistency check, so the safety of the removal must hold
    with it out of the way.
    """
    plan["removable"] = [dict(row, removable=True)]
    plan["listed"] = [row.get("path") or row["name"]]
    plan_path.write_text(json.dumps(plan))


def _row(plan, path) -> dict:
    return next(r for r in plan["worktrees"] if r["path"] == str(path))


def _detached_with_own_commit(repo, path) -> str:
    _git(repo, "worktree", "add", "-q", "--detach", str(path), "main")
    return _commit(path, "lonely.txt")


def test_a_moved_detached_worktree_keeps_its_entry_and_its_commit(planted,
                                                                  tmp_path):
    """``mv`` moves a tree without telling git; its directory reads as gone.

    The detached tree's own commit is on no branch: the entry's reflog is the
    last thing naming it, and removing the entry hands the commit to ``gc``.
    Its entry is dated old here, so only the ref question can keep it.

    FALSIFIED on the review head: the row was offered ("its directory is
    gone") and ``--apply`` removed the entry; the commit was on no ref and
    ``git worktree repair`` could no longer re-attach the moved tree.
    """
    repo = planted["repo"]
    wt = tmp_path / "wt-to-move"
    lonely = _detached_with_own_commit(repo, wt)
    moved = tmp_path / "moved-elsewhere"
    os.rename(wt, moved)
    _age_entry(repo, wt)

    plan_path, plan = _plan_of(planted, tmp_path)
    row = _row(plan, wt)
    assert row["removable"] is False, "a moved tree with its own commit was offered"
    assert "on no branch" in row["why"], row["why"]

    _forge(plan_path, plan, row)
    out = _apply(plan_path, tmp_path)
    assert out.returncode == 1, out.stdout + out.stderr
    assert str(wt) in _git(repo, "worktree", "list", "--porcelain"), (
        "the entry of a moved tree was removed")
    repair = subprocess.run(["git", "worktree", "repair", str(moved)],
                            cwd=str(repo), env=_env(), capture_output=True,
                            text=True)
    assert repair.returncode == 0, repair.stderr
    assert _git(moved, "rev-parse", "HEAD") == lonely


def test_a_moved_branch_worktree_with_a_fresh_entry_is_kept(planted, tmp_path):
    """Its commit is on its branch, but its entry changed today.

    A tree on an unmounted drive or a stale NFS path is "gone" until it is
    mounted again; the window is what tells a tree deleted weeks ago from one
    that went away this morning (git itself waits three months).

    FALSIFIED on the review head: offered and removed at once.
    """
    repo = planted["repo"]
    wt = _fixture_merged(repo, tmp_path / "wt-unmounted", "feat-unmounted",
                         "unmounted.txt")
    os.rename(wt, tmp_path / "on-a-drive-now-unmounted")

    plan_path, plan = _plan_of(planted, tmp_path)
    row = _row(plan, wt)
    assert row["removable"] is False, "a vanished tree with a fresh entry was offered"
    assert "window" in row["why"], row["why"]

    _forge(plan_path, plan, row)
    out = _apply(plan_path, tmp_path)
    assert out.returncode == 1, out.stdout + out.stderr
    assert "window" in out.stdout, out.stdout
    assert str(wt) in _git(repo, "worktree", "list", "--porcelain")


def test_apply_asks_a_vanished_trees_ref_again(planted, tmp_path):
    """Offered while a branch held its commit; the branch went before the apply.

    FALSIFIED on the review head: ``delete`` removed every row whose directory
    was missing without asking anything, so the entry went and the commit
    was on no ref.
    """
    repo = planted["repo"]
    _commit(repo, "tip.txt")
    _advance_origin(repo)
    wt = tmp_path / "wt-gone-detached"
    _git(repo, "worktree", "add", "-q", "--detach", str(wt), "main")
    tip = _git(wt, "rev-parse", "HEAD")
    shutil.rmtree(wt)
    _age_entry(repo, wt)

    plan_path, plan = _plan_of(planted, tmp_path)
    assert _row(plan, wt)["removable"] is True, _row(plan, wt)["why"]
    _git(repo, "reset", "-q", "--hard", "HEAD~1")    # the base rewinds
    _advance_origin(repo)

    out = _apply(plan_path, tmp_path)
    assert str(wt) in _git(repo, "worktree", "list", "--porcelain"), (
        "a vanished tree whose commit left every ref was removed")
    assert "on no branch" in out.stdout, out.stdout
    assert _git(repo, "cat-file", "-t", tip) == "commit"


def test_a_detached_tree_is_refused_when_the_base_rewinds(planted, tmp_path):
    """Detached at a commit the base contained; the base then lost it.

    FALSIFIED on the review head: ``delete`` asked neither "commits on no
    branch" nor "base contains" of a worktree, so the tree went and the
    commit was on no ref.
    """
    repo = planted["repo"]
    _commit(repo, "tip.txt")
    _advance_origin(repo)
    wt = tmp_path / "wt-at-tip"
    _git(repo, "worktree", "add", "-q", "--detach", str(wt), "main")

    plan_path, plan = _plan_of(planted, tmp_path)
    assert _row(plan, wt)["removable"] is True, _row(plan, wt)["why"]
    _git(repo, "reset", "-q", "--hard", "HEAD~1")
    _advance_origin(repo)

    out = _apply(plan_path, tmp_path)
    assert wt.exists(), "a detached tree whose commit is on no ref was removed"
    assert "on no branch" in out.stdout, out.stdout


def test_a_forged_row_for_a_tree_with_its_own_commit_is_refused(planted,
                                                               tmp_path):
    """Added to ``removable`` AND ``listed`` by hand: delete must still say no.

    FALSIFIED on the review head: both lists edited, the row reached
    ``delete``, which asked nothing about the commit, and the tree went.
    """
    repo = planted["repo"]
    wt = tmp_path / "wt-own-commit"
    lonely = _detached_with_own_commit(repo, wt)

    plan_path, plan = _plan_of(planted, tmp_path)
    row = _row(plan, wt)
    assert row["removable"] is False
    _forge(plan_path, plan, row)
    out = _apply(plan_path, tmp_path)
    assert out.returncode == 1, out.stdout + out.stderr
    assert wt.exists() and _git(wt, "rev-parse", "HEAD") == lonely
    assert "on no branch" in out.stdout, out.stdout


def test_the_report_keeps_branch_cleanups_specific_reason(planted, tmp_path):
    """"has commits that are on no branch" is the reason, not "not merged".

    FALSIFIED on the review head: a detached tree with its own commit read
    "it is not saved by a merge, so only idle time would offer it" -- true,
    and the less useful of the two facts.
    """
    wt = tmp_path / "wt-own-commit"
    _detached_with_own_commit(planted["repo"], wt)
    _plan_path, plan = _plan_of(planted, tmp_path)
    assert _row(plan, wt)["why"] == "has commits that are on no branch"


def test_an_idle_unmerged_worktree_is_kept_and_refused_by_delete(planted,
                                                                tmp_path):
    """The "saved by a merge" rule, with the idle rule offering the row.

    ``branch_cleanup`` offers a clean tree on an unmerged branch once nothing
    changed in it for the window; this command does not. The planted
    ``wt-unmerged`` never reached that rule (its entry is fresh), so turning
    the rule off survived every test. Here the entry is old, ``candidates``
    offers the row, and only the rule keeps it -- in the report, and in
    ``delete`` for a plan edited to name it.

    FALSIFIED on the review head: the forged row was removed (``delete`` did
    not ask the merge); with the report's rule disabled, the row is offered.
    """
    from delfin.dashboard import branch_cleanup as BC

    repo = planted["repo"]
    wt = tmp_path / "wt-idle-unmerged"
    _git(repo, "worktree", "add", "-q", str(wt), "-b", "feat-idle")
    _commit(wt, "idle.txt")
    _age_entry(repo, wt)
    cands, _ = BC.candidates(repo, gh=None)
    assert str(wt) in {c.path for c in cands}, (
        "the fixture did not reach branch_cleanup's idle rule")

    plan_path, plan = _plan_of(planted, tmp_path)
    row = _row(plan, wt)
    assert row["removable"] is False, "an unmerged idle tree was offered"
    assert "saved by a merge" in row["why"], row["why"]

    _forge(plan_path, plan, row)
    out = _apply(plan_path, tmp_path)
    assert out.returncode == 1, out.stdout + out.stderr
    assert wt.exists(), "a tree no merge saves was removed"
    assert "does not contain" in out.stdout, out.stdout


def _stat(path: Path):
    try:
        st = path.stat()
    except OSError:
        return None
    return (st.st_mtime_ns, st.st_size)


def test_a_run_of_this_file_leaves_the_real_home_alone(planted, tmp_path):
    """The apply path, run as the tests run it, writes only the fixture's home.

    ``_apply`` used to pass an environment copied at import, so its child ran
    with the developer's real ``HOME``: one run of this file added 18 entries
    to ``~/.delfin/branch_cleanup.jsonl`` and rewrote ``branch_list.json``.
    The real files are only STATTED here, never opened.
    """
    before = {p: _stat(p) for p in _REAL_FILES}
    plan_path, plan = _plan_of(planted, tmp_path)
    assert plan["removable"], "the fixture offered nothing to apply"
    out = _apply(plan_path, tmp_path)
    assert out.returncode == 0, out.stdout + out.stderr
    fixture_log = Path(os.environ["HOME"], ".delfin", "branch_cleanup.jsonl")
    assert fixture_log.is_file() and fixture_log.read_text().strip(), (
        "the apply wrote no undo entry in the fixture's home")
    after = {p: _stat(p) for p in _REAL_FILES}
    assert after == before, (
        "a test run wrote the developer's own ~/.delfin files")


if __name__ == "__main__":  # pragma: no cover
    raise SystemExit(pytest.main([__file__, "-q"]))

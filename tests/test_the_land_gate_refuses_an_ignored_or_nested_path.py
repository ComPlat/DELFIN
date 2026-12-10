"""The land gate refuses a branch that adds an ignored path or a repository.

Field report 2026-12-07: a member committed `scratch/PR.md` and
`realrun.json` although `scratch/` is in `.gitignore` (a force-add), and
another created full repository copies inside its worktree (`baseref/`,
`baserepo/`). Neither reached the reviewer as reviewable files: the first
arrives as a file the ignore rules already exclude, the second as a gitlink
that git records instead of the copy's contents.

`git check-ignore --no-index` is asked because a plain `check-ignore`
answers nothing for a path that is already tracked -- which a force-added
file is. The gitlink is read from `ls-tree` because `safe_git` appends
`--ignore-submodules=all` to every `diff`, so the diff shows neither the
gitlink nor its path.

Red on the base: `land.check` passes both branches for this reason (it has
no such check), so each assertion below fails there because the refusal
sentence is missing.
"""
from __future__ import annotations

import subprocess
import sys
from pathlib import Path

import pytest

from delfin.agent.swarm import land as pr_bot

PERSON = "person@example.org"


def _git(*args, cwd):
    r = subprocess.run(["git", *args], cwd=cwd, capture_output=True, text=True)
    assert r.returncode == 0, r.stderr
    return r.stdout


@pytest.fixture
def branch(tmp_path, monkeypatch):
    """A repository and a linked worktree under a fake HOME.

    The worktree is on its own branch with one commit beyond
    ``origin/main``; ``add(path, text)`` commits one more file with
    ``git add -f``, which is how the field report's paths got in.
    """
    home = tmp_path / "home"
    home.mkdir()
    for k, v in {"GIT_AUTHOR_NAME": "person", "GIT_AUTHOR_EMAIL": PERSON,
                 "GIT_COMMITTER_NAME": "person", "GIT_COMMITTER_EMAIL": PERSON,
                 "GIT_CONFIG_GLOBAL": str(tmp_path / "gitconfig"),
                 "HOME": str(home)}.items():
        monkeypatch.setenv(k, v)
    repo = home / "repo"
    (repo / "tests").mkdir(parents=True)
    _git("init", "-q", "-b", "main", cwd=repo)
    (repo / ".gitignore").write_text("scratch/\ncopies/\n")
    (repo / "tests" / "test_old.py").write_text("def test_old():\n    assert True\n")
    _git("add", "-A", cwd=repo)
    _git("commit", "-qm", "base", cwd=repo)
    _git("update-ref", "refs/remotes/origin/main", "HEAD", cwd=repo)
    wt = home / "waves" / "w1" / "g1"
    wt.parent.mkdir(parents=True)
    _git("worktree", "add", "-q", "-b", "wave/w1/g1", str(wt), "main", cwd=repo)
    monkeypatch.setattr(pr_bot, "identity_email", lambda: PERSON)
    monkeypatch.setattr(pr_bot, "coauthor_email", lambda: "agent@example.org")
    monkeypatch.setattr(pr_bot, "PYCI", sys.executable)

    def add(path: str, text: str, *, force: bool = True) -> None:
        target = wt / path
        target.parent.mkdir(parents=True, exist_ok=True)
        target.write_text(text)
        _git("add", *(("-f",) if force else ()), path, cwd=wt)
        _git("commit", "-qm", f"add {path}", cwd=wt)

    return {"wt": wt, "add": add, "repo": repo}


def _check(branch):
    return pr_bot.check(branch["wt"], "origin/main")


def _nested_repository(parent: Path, name: str = "copy") -> Path:
    """A real second repository at ``parent/name``, committed by the branch."""
    inner = parent / name
    inner.mkdir(parents=True, exist_ok=True)
    _git("init", "-q", "-b", "main", cwd=inner)
    (inner / "f.txt").write_text("inner\n")
    _git("add", "-A", cwd=inner)
    _git("commit", "-qm", "inner", cwd=inner)
    return inner


def test_a_force_added_ignored_path_is_refused_and_named(branch):
    """The s4 case: `scratch/` is ignored and the file was added with -f."""
    branch["add"]("scratch/PR.md", "# a report nobody should commit\n")
    ok, why = _check(branch)
    assert not ok, why
    assert "scratch/PR.md" in why, why
    assert "ignored" in why, why


def test_every_such_path_is_named_not_only_the_first(branch):
    """One finding names each path: a report that fixes one and reruns
    must not then be refused for the next one it was never told about."""
    branch["add"]("scratch/PR.md", "# report\n")
    branch["add"]("scratch/realrun.json", "{}\n")
    ok, why = _check(branch)
    assert not ok, why
    assert "scratch/PR.md" in why and "scratch/realrun.json" in why, why


def test_a_nested_repository_is_refused_and_named(branch):
    """The s3b case: a repository copy inside the worktree.

    `git add` of a directory that holds a `.git` records a gitlink, and the
    copy's files never enter the branch -- so no reviewer ever reads them.
    """
    inner = _nested_repository(branch["wt"])
    _git("add", str(inner.relative_to(branch["wt"])), cwd=branch["wt"])
    _git("commit", "-qm", "add the copy", cwd=branch["wt"])
    ok, why = _check(branch)
    assert not ok, why
    assert "copy" in why, why
    assert "nested repository" in why, why


def test_an_ordinary_added_file_is_not_refused_for_this(branch):
    """Control, green on the base and on the branch: the check is about
    ignored paths and repository copies, not about adding files."""
    branch["add"]("tests/test_new.py",
                  "def test_new():\n    assert True\n", force=False)
    ok, why = _check(branch)
    assert "ignored" not in why, why
    assert "nested repository" not in why, why


def test_an_ignored_path_already_on_main_is_not_this_branchs(branch):
    """Control: main itself carries a tracked file under an ignored
    directory (DELFIN's own tree does). Only what the branch ADDS counts."""
    (branch["wt"] / "scratch").mkdir(exist_ok=True)
    (branch["wt"] / "scratch" / "landed.txt").write_text("landed earlier\n")
    _git("add", "-f", "scratch/landed.txt", cwd=branch["wt"])
    _git("commit", "-qm", "a landed file under an ignored dir", cwd=branch["wt"])
    base = _git("rev-parse", "HEAD", cwd=branch["wt"]).strip()
    _git("update-ref", "refs/remotes/origin/main", base, cwd=branch["wt"])
    branch["add"]("tests/test_new.py",
                  "def test_new():\n    assert True\n", force=False)
    ok, why = _check(branch)
    assert "scratch/landed.txt" not in why, why


def test_a_list_of_added_paths_git_cannot_give_is_not_an_empty_list(
        branch, monkeypatch):
    """Fail closed: when ``git diff --diff-filter=A`` itself fails, the
    branch's force-added ignored file must not pass as "nothing added".

    Red before the fix: the diff's exit code was never read, so a failed
    diff became an empty list and the ignored-path question was skipped.
    """
    branch["add"]("scratch/PR.md", "# report\n")
    real = pr_bot.git

    def failing_added_diff(args, cwd, *a, **kw):
        if args[:1] == ["diff"] and "--diff-filter=A" in args:
            return subprocess.CompletedProcess(args, 128, "", "fatal: broken")
        return real(args, cwd, *a, **kw)

    monkeypatch.setattr(pr_bot, "git", failing_added_diff)
    why = pr_bot._added_or_nested_refusal(branch["wt"], "origin/main")
    assert why, "a failed diff answered 'nothing added'"
    assert "NOT known" in why, why

"""Tests for delfin.agent.worktree (git worktree isolation)."""

from __future__ import annotations

import json
import shutil
import subprocess
import tempfile
from pathlib import Path

import pytest

from delfin.agent import worktree as W
from delfin.agent.api_client import (
    KitToolPermissions, _DocToolExecutor,
)


def _git_init(path: Path) -> None:
    """Init a fresh git repo with one commit."""
    subprocess.run(["git", "init", "--quiet", "--initial-branch=main"],
                   cwd=str(path), check=True)
    subprocess.run(["git", "config", "user.email", "t@t"], cwd=str(path), check=True)
    subprocess.run(["git", "config", "user.name", "t"], cwd=str(path), check=True)
    subprocess.run(["git", "config", "commit.gpgsign", "false"],
                   cwd=str(path), check=True)
    (path / "README.md").write_text("hi\n")
    subprocess.run(["git", "add", "."], cwd=str(path), check=True)
    subprocess.run(["git", "commit", "--quiet", "-m", "init"],
                   cwd=str(path), check=True)


def _git_available() -> bool:
    return shutil.which("git") is not None


pytestmark = pytest.mark.skipif(
    not _git_available(), reason="git not available",
)


def test_enter_creates_worktree():
    with tempfile.TemporaryDirectory() as d:
        repo = Path(d) / "repo"; repo.mkdir()
        _git_init(repo)
        info = W.enter_worktree(repo)
        try:
            assert info.path.is_dir()
            assert info.branch.startswith("agent/")
            assert (info.path / "README.md").is_file()
        finally:
            W.exit_worktree(info, keep_if_changed=False)


def test_exit_cleans_when_no_changes():
    with tempfile.TemporaryDirectory() as d:
        repo = Path(d) / "repo"; repo.mkdir()
        _git_init(repo)
        info = W.enter_worktree(repo)
        wt_path = info.path
        W.exit_worktree(info, keep_if_changed=False)
        assert not wt_path.is_dir()
        assert info.cleaned_up
        assert not info.had_changes
        # branch should be gone too
        out = subprocess.check_output(
            ["git", "branch", "--list"], cwd=str(repo), text=True,
        )
        assert info.branch not in out


def test_exit_keeps_when_changes_detected():
    with tempfile.TemporaryDirectory() as d:
        repo = Path(d) / "repo"; repo.mkdir()
        _git_init(repo)
        info = W.enter_worktree(repo)
        # introduce a change
        (info.path / "new.txt").write_text("changed")
        W.exit_worktree(info, keep_if_changed=True)
        assert info.had_changes
        assert info.final_path is not None


def test_session_context_manager():
    with tempfile.TemporaryDirectory() as d:
        repo = Path(d) / "repo"; repo.mkdir()
        _git_init(repo)
        with W.worktree_session(repo, keep_if_changed=False) as info:
            assert info.path.is_dir()
            wt = info.path
        assert not wt.is_dir()


def test_enter_rejects_non_repo():
    with tempfile.TemporaryDirectory() as d:
        with pytest.raises(W.WorktreeError):
            W.enter_worktree(d)


def test_enter_worktree_tool_dispatch():
    with tempfile.TemporaryDirectory() as d:
        repo = Path(d) / "repo"; repo.mkdir()
        _git_init(repo)
        perms = KitToolPermissions(workspace=repo, mode="default")
        out = _DocToolExecutor().execute(
            "enter_worktree", {"repo_dir": str(repo)}, permissions=perms,
        )
        payload = json.loads(out)
        try:
            assert payload["status"] == "ok"
            assert payload["branch"].startswith("agent/")
            wt_path = Path(payload["path"])
            assert wt_path.is_dir()
            # The worktree must be auto-registered as an extra dir
            assert wt_path in perms.extra_workspace_dirs
        finally:
            _DocToolExecutor().execute(
                "exit_worktree",
                {"path": payload["path"], "keep_if_changed": False},
                permissions=perms,
            )


def test_exit_worktree_tool_dispatch():
    with tempfile.TemporaryDirectory() as d:
        repo = Path(d) / "repo"; repo.mkdir()
        _git_init(repo)
        perms = KitToolPermissions(workspace=repo, mode="default")
        out = _DocToolExecutor().execute(
            "enter_worktree", {"repo_dir": str(repo)}, permissions=perms,
        )
        wt_path = json.loads(out)["path"]
        out2 = _DocToolExecutor().execute(
            "exit_worktree",
            {"path": wt_path, "keep_if_changed": False},
            permissions=perms,
        )
        payload = json.loads(out2)
        assert payload["status"] == "ok"
        assert not payload["had_changes"]
        assert not payload["kept"]


def test_exit_worktree_missing_path():
    perms = KitToolPermissions(
        workspace=Path("/tmp"), mode="default",
    )
    out = _DocToolExecutor().execute(
        "exit_worktree", {"path": "/no/such/dir"}, permissions=perms,
    )
    payload = json.loads(out)
    # Not an error since 2026-09-10: the tool's job is that the worktree no
    # longer exists, and a clean worktree_merge removes it before exit is
    # ever called. The answer says nothing was there to tear down.
    assert "error" not in payload
    assert payload["status"] == "ok" and payload["removed"] is False
    assert "nothing to tear down" in payload["note"]
# ---------------------------------------------------------------------------
# A prefix git cannot turn into a branch is refused before anything is created
# ---------------------------------------------------------------------------

#: Prefixes ``git check-ref-format --branch`` refuses, in the shape the review
#: measured them: a ref's last component may not end in ``.lock``, no component
#: may start with ``.``, and ``^`` / ``~`` are revision syntax. Each of these
#: passed the hand-written character class this replaces.
PREFIXES_GIT_REFUSES = [
    "a.lock",      # a component may not end in .lock
    "a.lock/b",    # ... not even one that is not the last
    "a/b.lock",
    "a/.hidden",   # no component may start with a dot
    "a/.b",
    "a^b",         # revision syntax
    "a~1",
    "a b",         # no whitespace at all
    "a..b",       # no two dots in a row
    "a.@{1}",     # @{ is the reflog / upstream syntax
]


@pytest.mark.parametrize("prefix", PREFIXES_GIT_REFUSES)
def test_a_prefix_git_refuses_never_reaches_git_worktree_add(prefix):
    """The refusal is ours, before the lock, and names what was asked for.

    RED on the base for seven of these ten (``a b``, ``a..b`` and
    ``a.@{1}`` were caught by the old character class): ``enter_worktree``
    built ``a.lock/7126ffc2``, ``git worktree add`` answered
    ``fatal: '...' is not a valid branch name``, and the caller got a syntax
    lesson about a name it never wrote, after the worktree lock had been
    taken. The message is asserted to be OURS, so a change that quietly
    lets git judge the prefix again turns this red.
    """
    with tempfile.TemporaryDirectory() as d:
        repo = Path(d) / "repo"
        repo.mkdir()
        _git_init(repo)
        perms = KitToolPermissions(workspace=repo, mode="bypassPermissions")
        before = subprocess.run(["git", "branch", "--list"], cwd=repo,
                                capture_output=True, text=True,
                                check=True).stdout

        out = _DocToolExecutor().execute(
            "enter_worktree", {"repo_dir": str(repo), "branch_prefix": prefix},
            permissions=perms,
        )
        payload = json.loads(out)

        assert "error" in payload, payload
        assert prefix in payload["error"], payload
        assert "not a valid branch name" not in payload["error"], (
            f"git judged the prefix instead of the product: {payload['error']}")
        after = subprocess.run(["git", "branch", "--list"], cwd=repo,
                               capture_output=True, text=True,
                               check=True).stdout
        assert before == after, "a refused prefix created a branch"
        assert not list(repo.parent.glob("delfin-wt-*")), (
            "a refused prefix left worktrees behind")


#: Prefixes git accepts, in the shapes a caller really writes. The control
#: above is only a control if these pass on the base AND after: a refusal
#: that also refuses ``wave/w219`` would satisfy every assertion there.
#: ``HEAD`` and ``a.`` are here because they are refused as a WHOLE ref name
#: and accepted as a prefix, so a check of the prefix alone refuses them.
PREFIXES_GIT_ACCEPTS = ["a/b", "wave/w219", "probe", "@", "a.", "HEAD"]


@pytest.mark.parametrize("prefix", PREFIXES_GIT_ACCEPTS)
def test_a_prefix_git_accepts_still_enters_a_worktree(prefix):
    """The other half: what git allows, the product allows.

    A guard narrowed until it refuses everything would pass the test above
    and break the tool. ``HEAD`` and ``a.`` are load-bearing: git refuses
    them as a whole ref name and accepts them as a prefix, so they are the
    two inputs that tell the joined judgement apart from the prefix-alone
    one. Measured before the joined check existed: both reached
    ``git worktree add`` and were refused there.
    """
    with tempfile.TemporaryDirectory() as d:
        repo = Path(d) / "repo"
        repo.mkdir()
        _git_init(repo)
        perms = KitToolPermissions(workspace=repo, mode="bypassPermissions")
        out = _DocToolExecutor().execute(
            "enter_worktree", {"repo_dir": str(repo), "branch_prefix": prefix},
            permissions=perms,
        )
        payload = json.loads(out)
        try:
            assert "error" not in payload, payload
            assert payload["status"] == "ok"
            branch = payload["branch"]
            assert branch.startswith(prefix + "/"), payload
            # The ref git says it created -- not merely a string we returned.
            refs = subprocess.run(["git", "branch", "--list", branch],
                                  cwd=repo, capture_output=True, text=True,
                                  check=True)
            assert refs.stdout.strip(), f"{branch} does not exist as a ref"
        finally:
            if payload.get("path"):
                _DocToolExecutor().execute(
                    "exit_worktree",
                    {"path": payload["path"], "keep_if_changed": False},
                    permissions=perms,
                )


def test_a_prefix_with_a_trailing_separator_is_the_prefix_the_caller_meant():
    """``probe/`` is what a person types when the tool joins the halves.

    GREEN on the base as well, and kept as a CONTROL: the base already
    normalised the separator (``_branch_prefix("probe/") == "probe"``,
    measured), so this test is not evidence the bundle changed anything.
    It stays because the joined judgement could have broken the case the
    base got right -- ``probe//7126ffc2`` is a ref git refuses, and a
    guard that refuses it would be a regression the red test above cannot
    see. The duty reports it green on the base for this reason.
    """
    with tempfile.TemporaryDirectory() as d:
        repo = Path(d) / "repo"
        repo.mkdir()
        _git_init(repo)
        perms = KitToolPermissions(workspace=repo, mode="bypassPermissions")
        out = _DocToolExecutor().execute(
            "enter_worktree", {"repo_dir": str(repo), "branch_prefix": "probe/"},
            permissions=perms,
        )
        payload = json.loads(out)
        try:
            assert "error" not in payload, payload
            branch = payload["branch"]
            assert branch.startswith("probe/") and "//" not in branch, branch
            refs = subprocess.run(["git", "branch", "--list", branch],
                                  cwd=repo, capture_output=True, text=True,
                                  check=True)
            assert refs.stdout.strip(), f"{branch} does not exist as a ref"
        finally:
            if payload.get("path"):
                _DocToolExecutor().execute(
                    "exit_worktree",
                    {"path": payload["path"], "keep_if_changed": False},
                    permissions=perms,
                )


def test_the_component_cap_allows_four_scopes_and_refuses_the_fifth():
    """The cap is "at most N": N scopes are usable, N+1 is refused by US.

    ``_PREFIX_MAX_COMPONENTS`` is 4 and the refusal says "at most 4", so
    four must work -- a stricter ``>=`` would refuse the value the message
    advertises. One more must be refused by the product, in a message about
    the scope, not by git in a message about ref syntax: dropping the cap
    let the call reach ``git worktree add`` and come back with git's wording.

    GREEN on the base as well: the cap and the ``>`` comparison are on the
    base (``_branch_prefix("a/b/c/d/e")`` raises "has 5 components; at most
    4", measured), so this is a CONTROL, not evidence of a change. It
    guards the cap against the joined judgement replacing ``_valid_ref``,
    which is where it could have been lost.
    """
    cap = 4  # delfin.agent.worktree._PREFIX_MAX_COMPONENTS

    def parts(n: int) -> str:
        return "/".join(f"p{i}" for i in range(n))

    with tempfile.TemporaryDirectory() as d:
        repo = Path(d) / "repo"
        repo.mkdir()
        _git_init(repo)
        perms = KitToolPermissions(workspace=repo, mode="bypassPermissions")

        out = _DocToolExecutor().execute(
            "enter_worktree",
            {"repo_dir": str(repo), "branch_prefix": parts(cap)},
            permissions=perms,
        )
        payload = json.loads(out)
        try:
            assert "error" not in payload, payload
            assert payload["branch"].startswith(parts(cap) + "/"), payload
        finally:
            if payload.get("path"):
                _DocToolExecutor().execute(
                    "exit_worktree",
                    {"path": payload["path"], "keep_if_changed": False},
                    permissions=perms,
                )

        before = subprocess.run(["git", "branch", "--list"], cwd=repo,
                                capture_output=True, text=True,
                                check=True).stdout
        out = _DocToolExecutor().execute(
            "enter_worktree",
            {"repo_dir": str(repo), "branch_prefix": parts(cap + 1)},
            permissions=perms,
        )
        payload = json.loads(out)
        assert "error" in payload, payload
        assert str(cap + 1) in payload["error"], payload
        assert "not a valid branch name" not in payload["error"], (
            f"git judged the prefix instead of the product: {payload['error']}")
        after = subprocess.run(["git", "branch", "--list"], cwd=repo,
                               capture_output=True, text=True,
                               check=True).stdout
        assert before == after, "a refused prefix created a branch"
        assert not list(repo.parent.glob("delfin-wt-*"))

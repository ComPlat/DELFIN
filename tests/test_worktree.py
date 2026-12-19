"""Tests for delfin.agent.worktree (git worktree isolation)."""

from __future__ import annotations

import json
import os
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
    "..",          # the whole prefix is the one refused component
]


@pytest.mark.parametrize("prefix", PREFIXES_GIT_REFUSES)
def test_a_prefix_git_refuses_never_reaches_git_worktree_add(prefix):
    """The refusal is ours, before the lock, and names what was asked for.

    RED on the base for ALL of these eleven, measured on a pristine
    ``git archive origin/main`` copy on 2026-12-17 (11 failed, every one
    on the same assertion): ``enter_worktree`` interpolated the prefix
    unchecked (``f"{branch_prefix}/{suffix}"``, no validation anywhere in
    main's ``worktree.py``), so ``git worktree add`` answered
    ``fatal: '...' is not a valid branch name`` and the caller got a
    syntax lesson about a name it never wrote, after the worktree lock
    had been taken. The message is asserted to be OURS, so a change that
    quietly lets git judge the prefix again turns this red.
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

    RED on the base: measured on a pristine origin/main copy, the call
    answered ``git worktree add --quiet -b probe//3c3d4ef9 ... failed:
    fatal: 'probe//3c3d4ef9' is not a valid branch name``. ``_branch_prefix``
    does not exist there, so nothing joined the halves and the caller was
    handed git's syntax lesson about a name it never wrote.

    Kept beside the refusal tests because it is the other half of the same
    guard: a normaliser that rejects ``probe/`` instead of reading it as
    ``probe`` would refuse an ordinary prefix, and none of the refusal
    cases above can see that.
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

    RED on the base: measured on a pristine origin/main copy, five
    components were ACCEPTED (``branch=p0/p1/p2/p3/p4/a07ea91c``) -- there
    was no cap there at all. So this is not a control; it is the cap's own
    evidence, in both directions: four still enters a worktree and five is
    refused by the product.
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


# ---------------------------------------------------------------------------
# The guard must agree with git, and must not answer differently depending on
# where the agent's process happens to stand
# ---------------------------------------------------------------------------

def _refs(repo: Path) -> set[str]:
    out = subprocess.run(["git", "branch", "--format=%(refname:short)"],
                         cwd=repo, capture_output=True, text=True, check=True)
    return set(out.stdout.split())


def _worktrees(repo: Path) -> set[str]:
    out = subprocess.run(["git", "worktree", "list", "--porcelain"], cwd=repo,
                         capture_output=True, text=True, check=True)
    return {ln.split(" ", 1)[1] for ln in out.stdout.splitlines()
            if ln.startswith("worktree ")}


def _history(repo: Path, other: str) -> None:
    """Give *repo* a switch history, so ``@{-1}`` expands to *other*."""
    for argv in (["branch", other], ["switch", "--quiet", other],
                 ["switch", "--quiet", "main"], ["branch", "-D", other]):
        subprocess.run(["git", *argv], cwd=repo, check=True,
                       capture_output=True)


def test_the_guard_judges_a_name_not_revision_shorthand():
    """A prefix is a NAME. git must not expand it, and nothing may leak.

    RED on the base, and the leak is the point. ``branch_name_ok`` runs
    ``git check-ref-format --branch`` in ``os.getcwd()``, and ``--branch``
    EXPANDS ``@{-1}`` -- so the guard's verdict depends on the directory the
    agent's process happens to stand in, not on the repository the worktree
    will be created in. Measured on a checkout whose ``@{-1}`` is ``side``:
    the guard accepts ``@{-1}``, ``git worktree add -b @{-1}/<suffix>``
    expands it in the TARGET, fails with ``fatal: invalid reference``
    because the worktree does not exist yet -- and the ref
    ``side/<suffix>`` is left behind while the tool reports an error and no
    branch.

    So the assertions are: the call refuses a name the caller did not write,
    the refusal is OURS, and neither a ref nor a worktree survives it. The
    control at the bottom runs the same call from a directory that is not a
    repository, where the base refuses for the right reason: the two
    positions must agree, which is what "the answer does not depend on
    ``cwd``" means.
    """
    with tempfile.TemporaryDirectory() as d:
        root = Path(d)
        plain = root / "plain"
        plain.mkdir()
        standing = root / "standing"
        standing.mkdir()
        _git_init(standing)
        _history(standing, "elswhere")
        target = root / "target"
        target.mkdir()
        _git_init(target)
        _history(target, "ghost")

        perms = KitToolPermissions(workspace=target, mode="bypassPermissions")
        seen = {}
        for label, cwd in (("a checkout", standing), ("not a repository", plain)):
            before_b, before_w = _refs(target), _worktrees(target)
            old = Path.cwd()
            try:
                os.chdir(cwd)
                payload = json.loads(_DocToolExecutor().execute(
                    "enter_worktree",
                    {"repo_dir": str(target), "branch_prefix": "@{-1}"},
                    permissions=perms))
            finally:
                os.chdir(old)
            seen[label] = payload.get("error") or ""
            if payload.get("path"):
                _DocToolExecutor().execute(
                    "exit_worktree",
                    {"path": payload["path"], "keep_if_changed": False},
                    permissions=perms)
            assert _refs(target) == before_b, (
                f"from {label}, a call that reported an error left a ref "
                f"behind: {sorted(_refs(target) - before_b)}")
            assert _worktrees(target) == before_w, (
                f"from {label}, a call left a worktree behind: "
                f"{sorted(_worktrees(target) - before_w)}")

        assert bool(seen["a checkout"]) == bool(seen["not a repository"]), (
            "the same prefix was judged differently depending on the "
            f"process's directory: {seen}")
        assert "not a valid branch name" not in seen["a checkout"], (
            "git judged the prefix, not us: "
            f"{seen['a checkout']}")


def test_a_component_git_cannot_create_is_refused_by_us():
    """git's ref backend has a per-component limit; the guard must know it.

    RED on the base: a 256-byte component passes every check the guard makes
    (``git worktree add -b`` then answers ``fatal: cannot lock ref ...``), so
    the caller gets git's message -- the exact symptom the guard exists to
    remove. Measured: 255 bytes is accepted by git, 256 is not.

    The message must be ours, name the limit, and nothing may be created.
    """
    with tempfile.TemporaryDirectory() as d:
        repo = Path(d) / "repo"
        repo.mkdir()
        _git_init(repo)
        perms = KitToolPermissions(workspace=repo, mode="bypassPermissions")
        before_b, before_w = _refs(repo), _worktrees(repo)

        payload = json.loads(_DocToolExecutor().execute(
            "enter_worktree",
            {"repo_dir": str(repo), "branch_prefix": "z" * 256},
            permissions=perms))

        assert "error" in payload, payload
        assert "cannot lock ref" not in payload["error"], (
            "git judged the prefix, not us: the 256-byte component reached "
            f"git's ref backend: {payload['error']}")
        assert "255" in payload["error"], (
            f"the refusal does not name git's limit: {payload['error']}")
        assert _refs(repo) == before_b, "a refused prefix created a ref"
        assert _worktrees(repo) == before_w, "a refused prefix created a worktree"

        # The control: the largest component git takes is accepted by us too,
        # so the guard is not simply stricter than git.
        payload = json.loads(_DocToolExecutor().execute(
            "enter_worktree",
            {"repo_dir": str(repo), "branch_prefix": "z" * 255},
            permissions=perms))
        try:
            assert "error" not in payload, (
                f"255 bytes is a component git accepts: {payload}")
        finally:
            if payload.get("path"):
                _DocToolExecutor().execute(
                    "exit_worktree",
                    {"path": payload["path"], "keep_if_changed": False},
                    permissions=perms)


def test_a_removed_working_directory_does_not_make_the_tool_raise():
    """The prefix is judged where the ref is made, so a gone cwd cannot crash.

    ``enter_worktree`` knows its repository before it looks at the prefix,
    and ``safe_git.branch_name_ok`` takes a directory only to choose which
    git configuration ``check-ref-format`` runs under. Passing nothing made
    it fall back to ``os.getcwd()``, so a session whose working directory
    had been removed got ``FileNotFoundError`` straight out of the tool
    dispatch -- a raise where the schema promises a JSON answer.

    RED on the base of ``0f633d434``, the commit that added the prefix
    check -- re-measured there on 2026-12-17, the call raised
    ``FileNotFoundError`` out of ``safe_git.branch_name_ok``. On
    ``origin/main`` this call passes, because main never asks git and so
    never touches the cwd; the test is the pin that keeps the review fix
    (judging the name in *repo*, not in ``os.getcwd()``) from being
    dropped again. Judged on the answer, not the wording: the tool must
    return an object for a repository that really is one.
    """
    with tempfile.TemporaryDirectory() as d:
        repo = Path(d) / "repo"
        repo.mkdir()
        _git_init(repo)
        perms = KitToolPermissions(workspace=repo, mode="bypassPermissions")

        # A directory that is the process's cwd and then is not there any
        # more: what a session sees after its scratch tree is collected.
        doomed = Path(d) / "gone"
        doomed.mkdir()
        previous = os.getcwd()
        os.chdir(doomed)
        doomed.rmdir()
        try:
            payload = json.loads(_DocToolExecutor().execute(
                "enter_worktree",
                {"repo_dir": str(repo), "branch_prefix": "agent"},
                permissions=perms,
            ))
        finally:
            os.chdir(previous)

        try:
            assert "error" not in payload, payload
            assert payload["status"] == "ok", payload
            assert payload["branch"].startswith("agent/"), payload
        finally:
            if payload.get("path"):
                _DocToolExecutor().execute(
                    "exit_worktree",
                    {"path": payload["path"], "keep_if_changed": False},
                    permissions=perms,
                )


def test_the_refusal_teaches_only_rules_git_has():
    """Every rule the refusal states is one git rejects; none is invented.

    The base's message lists what "a ref may not contain" -- and leaves out
    the rule that actually bites here: a name may not begin with ``-``, which
    ``git worktree add -b`` reads as an option. It also states "may not start
    a component with '.'", which is true, and "may not contain a space",
    which is true -- so this test checks the whole sentence against git
    rather than trusting it, and requires the leading-dash rule to be named.
    """
    with tempfile.TemporaryDirectory() as d:
        repo = Path(d) / "repo"
        repo.mkdir()
        _git_init(repo)
        perms = KitToolPermissions(workspace=repo, mode="bypassPermissions")

        payload = json.loads(_DocToolExecutor().execute(
            "enter_worktree",
            {"repo_dir": str(repo), "branch_prefix": "-x"},
            permissions=perms))
        assert "error" in payload, payload
        assert "-x" in payload["error"], (
            f"the refusal does not name the prefix: {payload['error']}")
        assert "'-'" in payload["error"] and "option" in payload["error"], (
            "the refusal does not name the leading-dash rule, which is the "
            f"one that bites here: {payload['error']}")
        listed = _refs(repo)
        assert listed == {"main"}, "a refused prefix created a ref"

        # And each character the message does name is really refused by git.
        for name in ("a.lock/7126ffc2", "a/.b/7126ffc2", "a^b/7126ffc2",
                     "a~1/7126ffc2", "a:b/7126ffc2", "a b/7126ffc2",
                     "a..b/7126ffc2", "a@{1}/7126ffc2"):
            rc = subprocess.run(
                ["git", "check-ref-format", f"refs/heads/{name}"],
                cwd=repo, capture_output=True)
            assert rc.returncode != 0, (
                f"the refusal names a rule git does not have: {name} is legal")


def test_a_gone_working_directory_answers_the_git_question_refused():
    """No answer from git is a refusal: never a raise, never a pass.

    One line owns this contract in ``safe_git.branch_name_ok``: with no
    working directory the question is asked in ``os.getcwd()``, and a
    process whose cwd is gone must get "not ok" out of it, because the
    caller is about to create a ref with the name. The dispatch-level
    test above cannot see this fallback (the dispatch always passes a
    repository), which is exactly why mutants that break only it
    survived there -- this test is the pin those mutants die on.

    RED on ``origin/main`` for the reason it names: ``branch_name_ok``
    does not exist there (``AttributeError``); main judged the prefix
    with a character class and never asked git. The final assertion is
    the control: a guard narrowed until it refuses everything would pass
    the first half and break the tool, so a plain good name is also
    asserted to answer ``True``.
    """
    from delfin.agent import safe_git

    with tempfile.TemporaryDirectory() as d:
        doomed = Path(d) / "gone"
        doomed.mkdir()
        previous = os.getcwd()
        os.chdir(doomed)
        doomed.rmdir()
        try:
            assert safe_git.branch_name_ok("agent/x") is False
        finally:
            os.chdir(previous)
    assert safe_git.branch_name_ok("agent/x") is True

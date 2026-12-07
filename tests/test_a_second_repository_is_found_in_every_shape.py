"""A second repository is found in every shape it is written in, and the
hold it causes can be cleared.

The stage holds a member whose worktree still carries a repository of its own
(``stages.uncommitted`` -> ``nested_repo_roots``); the note that resumes it
and ``scratch/UNCOMMITTED.md`` name the files. Each test below makes ONE real
shape with real git in a throwaway directory -- no fixture pretends to be git
-- and asks the function ``stages.advance`` asks, so a shape that is not found
here is a member marked final on work nobody could hand on.

Every case names what makes it fail: a walk that only looks for a ``.git``
FILE, or only for a real ``.git`` DIRECTORY, or stops at a depth, or reports
the tree's own ``.git``, or reads the harness's ``scratch/``.
"""
from __future__ import annotations

import os
import subprocess
from pathlib import Path

import pytest

from delfin.agent.swarm import member_files, stages

#: git with an identity of its own: the suite must not read (or need) the
#: machine's git config, and a host without one must still pass.
_ENV = {
    **os.environ,
    "GIT_AUTHOR_NAME": "a", "GIT_AUTHOR_EMAIL": "a@example.invalid",
    "GIT_COMMITTER_NAME": "a", "GIT_COMMITTER_EMAIL": "a@example.invalid",
    "GIT_CONFIG_GLOBAL": os.devnull, "GIT_CONFIG_SYSTEM": os.devnull,
}


def _git(*args, cwd, env=None):
    return subprocess.run(["git", *args], cwd=str(cwd), check=True,
                          capture_output=True, text=True,
                          env={**_ENV, **(env or {})}).stdout


@pytest.fixture
def tree(tmp_path):
    """A member's worktree: one real repository with one commit."""
    wt = tmp_path / "wt"
    wt.mkdir()
    _git("init", "-q", "-b", "main", cwd=wt)
    (wt / "a.txt").write_text("x")
    _git("add", "a.txt", cwd=wt)
    _git("commit", "-qm", "initial", cwd=wt)
    # The member's reports live here and are never counted as work.
    (wt / "scratch").mkdir()
    (wt / "scratch" / "PR.md").write_text("# report\n")
    return wt


def _nested(wt):
    return [p for p in stages.uncommitted(wt) if p.endswith("/")
            and "scratch" not in p and p != ".git/"]


def test_a_bare_repository_is_found(tree):
    """``git init --bare x`` writes no ``.git``: the walk that looks only for
    ``.git`` reports nothing and the member lands a tree with a repository in
    it. The bare shape is ``HEAD`` + ``objects/`` + ``refs/``."""
    _git("init", "-q", "--bare", "x.bare", cwd=tree)
    assert (tree / "x.bare" / "HEAD").is_file()
    assert not (tree / "x.bare" / ".git").exists()
    assert stages.nested_repo_roots(tree) == ["x.bare"]


def test_a_bare_clone_is_found(tree):
    """``git clone --bare`` is the other way the same shape is written."""
    _git("clone", "-q", "--bare", str(tree), str(tree / "clone.bare"), cwd=tree)
    assert not (tree / "clone.bare" / ".git").exists()
    assert stages.nested_repo_roots(tree) == ["clone.bare"]


def test_a_git_that_is_a_symlink_is_found(tree):
    """``ln -s <elsewhere> <dir>/.git``: ``is_regular`` answers "not a regular
    file" and ``list_dirs`` answers "not a real directory", so between the two
    a linked ``.git`` was reported by neither."""
    outside = tree.parent / "elsewhere.git"
    outside.mkdir()
    _git("init", "-q", str(outside), cwd=tree)
    (tree / "linked").mkdir()
    os.symlink(str(outside), str(tree / "linked" / ".git"))
    assert stages.nested_repo_roots(tree) == ["linked"]


def test_a_git_dir_named_by_the_environment_is_found(tree):
    """``GIT_DIR=meta git init`` writes ``<dir>/meta``, not ``<dir>/.git``: the
    repository is real, git uses it, and the walk must see it."""
    (tree / "gdir").mkdir()
    _git("init", "-q", cwd=tree / "gdir",
         env={"GIT_DIR": str(tree / "gdir" / "meta")})
    assert (tree / "gdir" / "meta" / "HEAD").is_file()
    assert not (tree / "gdir" / ".git").exists()
    assert stages.nested_repo_roots(tree) == ["gdir/meta"]


def test_a_repository_below_any_depth_is_found(tree):
    """A depth cap is not a bound on what a member does: ``mkdir -p a/b/c/d/e``
    then ``git clone`` is two commands, and a walk that stopped at 4 marked the
    member clean with the clone on disk."""
    deep = tree / "a" / "b" / "c" / "d" / "e"
    deep.mkdir(parents=True)
    _git("clone", "-q", str(tree), str(deep / "deep"), cwd=tree)
    assert stages.nested_repo_roots(tree) == ["a/b/c/d/e/deep"]


def test_a_repository_under_scratch_is_not_the_members(tree):
    """``scratch/`` at ANY depth is the harness's, not the member's.

    ``wave._copy_in`` copies a member's ``scratch/`` into the integrator's
    ``scratch/arms/<id>/``, and real member trees already carry
    ``scratch/base`` and ``scratch/wt-base``: holding the member for a
    repository under its own reports directory holds every collected arm, and
    the member cannot clear it (``scratch/`` is where its reports go).
    """
    (tree / "scratch" / "base").mkdir()
    _git("init", "-q", str(tree / "scratch" / "base"), cwd=tree)
    assert (tree / "scratch" / "base" / ".git").is_dir()
    assert stages.nested_repo_roots(tree) == []
    assert stages.uncommitted(tree) == []


def test_the_trees_own_git_is_not_a_second_repository(tree):
    """The control for every case above: the root's own ``.git`` is the tree,
    not a repository below it. A walk that reported it would hold every member
    from its first tick."""
    assert (tree / ".git").is_dir()
    assert stages.nested_repo_roots(tree) == []
    assert stages.uncommitted(tree) == []


def test_list_entries_names_what_is_at_each_name(tree):
    """``list_entries`` answers NAME AND TYPE together, and the type is what
    the walk branches on: a regular file, a directory, and a link are told
    apart, and a link is never followed.

    The pit: a caller that asks this for an ordinary file must get ``file``
    back. A classification that drops ``file`` (and says ``other``) leaves
    today's two consumers working -- neither asks for a file -- while the
    documented answer silently stops being true, so the bare-shape test that
    asks ``HEAD`` about a FILE would pass for the wrong reason tomorrow.
    """
    (tree / "d1").mkdir()
    (tree / "d1" / "note.txt").write_text("work\n")
    os.symlink("a.txt", tree / "link.txt")

    kinds = dict(member_files.list_entries(tree, "."))

    assert kinds["a.txt"] == "file"
    assert kinds["d1"] == "dir"
    assert kinds["link.txt"] == "link"
    # A link is reported, never followed: pointing it at a directory does not
    # turn it into a directory.
    os.symlink("d1", tree / "link_dir")
    assert dict(member_files.list_entries(tree, "."))["link_dir"] == "link"


def test_an_ordinary_directory_is_not_a_second_repository(tree):
    """The other control: ``git status`` writes an untracked directory as
    ``d1/``, so a trailing slash alone does not make an entry a repository.
    An empty directory is not in ``uncommitted`` at all (git does not list it),
    but a file in one is -- and that file is work, not a tree to move out."""
    (tree / "d1").mkdir()
    (tree / "d1" / "note.txt").write_text("work\n")
    assert stages.nested_repo_roots(tree) == []
    # git names the untracked DIRECTORY (``?? d1/``), so the entry that ends in
    # a slash here is ordinary work -- and the note must NOT tell the member to
    # move it out, only to commit it.
    assert stages.uncommitted(tree) == ["d1/"]
    note = stages._dirty_note(stages.uncommitted(tree))
    assert "A second repository is not work" not in note, note
    assert "d1/" in note


def test_a_scan_that_runs_out_of_budget_holds_the_member(tree, monkeypatch):
    """FAIL CLOSED: a scan that could not read the whole tree must not report
    "nothing nested". The marker stands where a path stands, so ``uncommitted``
    -- what ``stages.advance`` asks -- holds the member, and the note a member
    is resumed with says the scan did not finish.

    The budget is the one the scan really uses (patched on the module), not a
    second argument only this test passes: a default of 0 would make the marker
    unreachable in the product.
    """
    for name in ("d1", "d2", "d3"):
        (tree / name).mkdir()
    monkeypatch.setattr(stages, "_NESTED_BUDGET", 0)
    assert stages.nested_repo_roots(tree) == [stages._NESTED_BUDGET_MARK]
    paths = stages.uncommitted(tree)
    assert stages._NESTED_BUDGET_MARK in paths, paths
    note = stages._dirty_note(paths)
    # a1's fail-closed half: the note for an unfinished scan says reduce it,
    # never "nothing nested".
    assert "reduce it" in note.lower() or "too large" in note.lower(), note


def test_a_committed_submodule_is_not_held(tree):
    """A submodule the member committed is a GITLINK in the index, not a
    repository it left behind: its checked-out ``.git`` is a file, so the disk
    walk names it, and holding it holds every task that legitimately uses a
    submodule -- for a state git reports as clean.

    The failing input is the one this removes: with the gitlink filter gone,
    ``uncommitted`` answers ``["deps/sub/"]`` for a clean tree.
    """
    upstream = tree.parent / "upstream"
    upstream.mkdir()
    _git("init", "-q", "-b", "main", cwd=upstream)
    (upstream / "s.txt").write_text("s\n")
    _git("add", "s.txt", cwd=upstream)
    _git("commit", "-qm", "upstream", cwd=upstream)
    _git("-c", "protocol.file.allow=always", "submodule", "add", "-q",
         str(upstream), "deps/sub", cwd=tree)
    _git("commit", "-qm", "add the submodule", cwd=tree)

    assert (tree / "deps/sub" / ".git").is_file()
    assert stages._committed_gitlinks(tree) == {"deps/sub"}
    # The premise, measured here: git calls the tree clean, and the disk walk
    # still sees the submodule -- so only the gitlink filter keeps it out.
    assert _git("status", "--porcelain", cwd=tree).strip() == "?? scratch/"
    # a1's design excludes a committed gitlink inside the walk itself, so the
    # raw walk answers [] -- the behaviour under test is the one the stage
    # asks: the member is not held for its task's own dependency.
    assert stages.nested_repo_roots(tree) == []
    assert stages.uncommitted(tree) == []


def test_the_note_says_move_it_out_not_add_it(tree):
    """The hold could not be cleared: the generic note said "git add ... or
    rm", and a member may do neither -- ``rm`` is refused by its policy, and
    ``git add`` commits a 160000 gitlink that leaves the tree holding the
    repository. A nested root gets its own instruction."""
    _git("init", "-q", "--bare", "x.bare", cwd=tree)
    paths = stages.uncommitted(tree)
    # The behaviour first, so the base fails HERE -- on the hold it does not
    # apply -- and not on the private function's newer signature.
    assert "x.bare/" in paths, paths
    note = stages._dirty_note(paths)
    assert "x.bare/" in note
    assert "$TMPDIR" in note
    assert "do not `git add` it" in note
    # A file of the member's own work still gets the commit instruction.
    (tree / "a.txt").write_text("changed\n")
    note = stages._dirty_note(stages.uncommitted(tree))
    assert "commit" in note.lower()
    # Both paragraphs: the nested root gets the move-out advice, the member's
    # own changed file still gets the commit advice in the same resume.

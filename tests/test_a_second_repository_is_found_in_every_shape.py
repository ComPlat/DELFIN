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

import pytest

from delfin.agent.swarm import member_files, stages, wave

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


# --------------------------------------------------------------------------
# Rework round 2: the shapes and the blind spots the first cut still had.
# --------------------------------------------------------------------------

def _unreadable(directory) -> bool:
    """Whether this filesystem actually refuses a read of *directory*.

    A case that rests on ``chmod`` alone measures the process's rights, not
    the code: as root every mode is readable and the premise would be false.
    Asked of the tree in hand; when the mode IS honoured, which is what CI
    runs as, the case's assertion runs.
    """
    try:
        os.listdir(directory)
    except PermissionError:
        return True
    return False


@pytest.mark.parametrize("mode", [0o000, 0o100])
def test_a_directory_the_walk_cannot_read_is_held_not_called_clean(tree, mode):
    """FAIL CLOSED, the second shape: a walk that could NOT LOOK.

    Measured 2026-12-07 on a throwaway tree: a clone under a parent with mode
    ``000`` or ``100`` answered ``nested_repo_roots() == []`` and
    ``uncommitted() == []`` -- the second repository was on disk and the
    member was called clean, because ``list_entries`` answered ``[]`` for a
    directory it was not allowed to open. The failing input is exactly that:
    with the ``OSError`` read as "empty", both answers are ``[]``.

    ``000`` and ``100`` are different failures (no permission at all, versus
    a directory with no read or search bit), and both arrive as ``OSError``
    with a different ``errno``; both must hold.
    """
    locked = tree / "locked"
    locked.mkdir()
    _git("clone", "-q", ".", "locked/clone", cwd=tree)
    (tree / ".gitignore").write_text("locked/\n")
    _git("add", ".gitignore", cwd=tree)
    locked.chmod(mode)
    try:
        if not _unreadable(locked):
            pytest.fail(
                f"mode {mode:04o} did not keep this process out of the "
                "directory, so this case's premise does not hold here; it is "
                "refused by name rather than reported as clean")
        paths = stages.uncommitted(tree)
        note = stages._dirty_note(paths)
    finally:
        locked.chmod(0o755)
    # The behaviour, not a private name: nothing in the answer may be a path
    # that claims to be the clone (it is not visible, so naming it would be a
    # lie), and the answer may not be EMPTY either -- that is the clean
    # verdict this case forbids. ``.gitignore`` is this case's own uncommitted
    # edit and is a legitimate path; the clone is not.
    assert paths, "a directory the walk could not read was called clean"
    assert "locked/clone/" not in paths and "locked/" not in paths, paths
    assert "\x00nested-scan-unreadable" in paths, paths
    assert "could not read" in note.lower(), note


def test_a_walk_that_raises_holds_instead_of_escaping_into_the_tick(
        tree, monkeypatch):
    """Any exception inside the walk is a HOLD, never an escape.

    ``nested_repo_roots`` runs inside ``stages.advance``; an exception that
    leaves it there ends the tick and the member is left on no verdict at
    all -- which is not "held", it is "nobody looked". The failure is
    injected into the ONE call the walk makes to read a directory, and it is
    injected at that call's own site (``member_files.list_entries``), so the
    walk really runs and really fails.

    A ``RuntimeError`` (nothing the code classifies) and a ``PermissionError``
    (what a mode raises further down) are both used: they arrive by different
    paths, and both must hold.
    """
    from delfin.agent.swarm import member_files

    for boom in (RuntimeError("walk failed"), PermissionError("not allowed")):
        def explode(*_a, **_k):
            raise boom

        with monkeypatch.context() as patch:
            patch.setattr(member_files, "list_entries", explode)
            try:
                paths = stages.uncommitted(tree)
            except Exception as exc:          # noqa: BLE001 -- that IS the case
                raise AssertionError(
                    f"{type(boom).__name__} escaped the walk and would end the "
                    f"tick: {exc}") from exc
        assert paths, "a walk that raised was reported clean"
        assert [p for p in paths if not p.startswith("\x00")] == [], paths
        assert "could not read" in stages._dirty_note(paths).lower(), paths


def test_a_bare_repository_whose_object_store_is_a_link_is_found(tree):
    """``objects/`` and ``refs/`` may be LINKS to the real store.

    A repository assembled that way is one git accepts and uses, and it is a
    second repository in the tree. Asking ``entry_kind(...) == "dir"`` read
    that bare shape as a plain directory of files, so the tree was invisible.
    """
    bare = tree / "x.bare"
    _git("init", "-q", "--bare", "x.bare", cwd=tree)
    store = tree.parent / "shared-store"
    store.mkdir()
    for name in ("objects", "refs"):
        (bare / name).rename(store / name)
        os.symlink(str(store / name), str(bare / name))
    assert os.path.islink(bare / "objects") and os.path.islink(bare / "refs")
    assert stages.nested_repo_roots(tree) == ["x.bare"]


def test_a_clone_the_member_adds_to_the_index_is_held(tree):
    """``git clone u inner && git add inner`` was called clean at once.

    ``safe_git`` runs ``status``/``diff`` with ``--ignore-submodules=all``,
    and the gitlink lookup read the INDEX -- so the added clone became an
    "exempt submodule" the moment it was staged, with no ``.gitmodules``
    entry anywhere. Measured 2026-12-07 on a throwaway tree: ``status
    --porcelain --ignore-submodules=all`` was empty with the clone staged.

    A gitlink only the index carries is the member ADDING a repository; the
    exemption is a path its COMMIT declares in ``.gitmodules``.
    """
    _git("clone", "-q", ".", "inner", cwd=tree)
    _git("add", "inner", cwd=tree)
    # The premise, measured here, so this cannot pass because git noticed.
    # ``scratch/`` is the fixture's own report directory and is untracked in
    # every tree of this file; everything else must be clean.
    dirty = [line for line in _git("status", "--porcelain",
                                   "--ignore-submodules=all", cwd=tree).splitlines()
             if line.strip() and not line.endswith("scratch/")]
    assert dirty == [], dirty
    assert _git("ls-files", "-s", "inner", cwd=tree).startswith("160000")
    assert stages._committed_gitlinks(tree) == set()
    assert stages.nested_repo_roots(tree) == ["inner"]
    assert stages.uncommitted(tree) == ["inner/"]


def test_a_gitlink_without_a_gitmodules_entry_is_held_even_when_committed(tree):
    """The same shape COMMITTED is still a second repository.

    ``git add`` + ``git commit`` of a clone with no ``.gitmodules`` entry is
    a repository the member smuggled in and recorded; the commit does not make
    it a submodule. The failing input: asking only "is this path a gitlink"
    exempts it, and this tree answers ``[]``.
    """
    _git("clone", "-q", ".", "inner", cwd=tree)
    _git("add", "inner", cwd=tree)
    _git("commit", "-qm", "add the copy", cwd=tree)
    assert _git("ls-tree", "-r", "HEAD", cwd=tree).count("160000") == 1
    assert (tree / ".gitmodules").exists() is False
    assert stages._committed_gitlinks(tree) == set()
    assert stages.uncommitted(tree) == ["inner/"]


def test_a_gitlink_the_commit_declares_in_gitmodules_is_exempt(tree):
    """The control for the two cases above: a DECLARED submodule stays work.

    Same gitlink, same ``.git`` file on disk; the one difference is the
    ``.gitmodules`` entry in the commit. Without this, "hold every gitlink"
    would pass the cases above and hold every member that legitimately adds a
    submodule.
    """
    upstream = tree.parent / "up-mod"
    upstream.mkdir()
    (upstream / "s.txt").write_text("s\n")
    for args in (("init", "-q", "-b", "main"),):
        _git(*args, cwd=upstream)
    _git("add", "s.txt", cwd=upstream)
    _git("commit", "-qm", "upstream", cwd=upstream)
    _git("-c", "protocol.file.allow=always", "submodule", "add", "-q",
         str(upstream), "deps/sub", cwd=tree)
    _git("commit", "-qm", "add the submodule", cwd=tree)

    assert (tree / "deps/sub" / ".git").is_file()
    assert stages._committed_gitlinks(tree) == {"deps/sub"}
    assert stages.nested_repo_roots(tree) == []
    assert stages.uncommitted(tree) == []


def test_uncommitted_md_labels_a_nested_tree_apart_from_the_files(tmp_path,
                                                                 monkeypatch):
    """``scratch/UNCOMMITTED.md`` says which entry is a nested tree.

    The integrator reads that file and must not try to ``git add`` a second
    repository into the bundle, so the nested roots are labelled apart from
    the files that can be committed -- and each is listed ONCE, under one
    label. Measured 2026-12-07 (rework round 2): deleting the ``nested:``
    line failed no test at all, so nothing said the label was still there.
    """
    run, tid = "r9", "p9-a1"
    wt = tmp_path / "wt"
    wt.mkdir()
    (tmp_path / "waves" / run).mkdir(parents=True)
    monkeypatch.setattr(wave, "run_dir", lambda r: tmp_path / "waves" / r)
    monkeypatch.setattr(wave, "record", lambda *a, **k: {})

    stages._dirty(run, tid, ["src/x.py", "other-repo/"], wt)
    body = (wt / "scratch" / "UNCOMMITTED.md").read_text()
    assert "- nested: other-repo/" in body, body
    # Listed under ONE label: the same path is not also written as a file
    # the integrator could commit.
    as_file = [ln for ln in body.splitlines() if ln.strip() == "- other-repo/"]
    assert as_file == [], body
    assert "- src/x.py" in body, body

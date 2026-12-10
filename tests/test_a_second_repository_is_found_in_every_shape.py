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


def test_an_ordinary_directory_is_not_a_second_repository(tree, tmp_path,
                                                         monkeypatch):
    """``git status`` writes an untracked folder of ordinary files exactly as
    it writes a nested repository: ``?? d1/``, with the slash.

    So a trailing slash is evidence of a DIRECTORY, never of a tree, and the
    note must send the member to commit the work -- not to move it out of the
    worktree, which would throw it away. Measured 2026-12-08 (rework round 3):
    the note said "Your worktree holds a SECOND REPOSITORY in d1/ ... do not
    `git add` it" and ``scratch/UNCOMMITTED.md`` listed ``- nested: d1/``.

    The earlier version of this test asserted the phrase "A second repository
    is not work", which appears in NO note, so it could not fail on any
    implementation. This one drives ``_dirty`` -- the product writer, whose
    signature is the same on the base and on the fix -- so it fails on the
    base for the WORDING, not for a call shape.
    """
    (tree / "d1").mkdir()
    (tree / "d1" / "note.txt").write_text("work\n")
    _git("init", "-q", "--bare", "real.bare", cwd=tree)
    assert stages.nested_repo_roots(tree) == ["real.bare"]
    # git names the untracked DIRECTORY (``?? d1/``), so the entry that ends in
    # a slash here is ordinary work.
    loose = stages.uncommitted(tree)
    assert "d1/" in loose and "real.bare/" in loose, loose

    # The integrator's file: only the repository may carry the nested label.
    (tmp_path / "waves" / "run-d").mkdir(parents=True)
    monkeypatch.setattr(wave, "run_dir", lambda r: tmp_path / "waves" / r)
    monkeypatch.setattr(wave, "record", lambda *a, **k: {})
    stages._dirty("run-d", "d1-a1", loose, tree)
    body = (tree / "scratch" / "UNCOMMITTED.md").read_text()
    assert "- nested: real.bare/" in body, body
    assert "- nested: d1/" not in body, body
    assert "- d1/" in body, body

    # ... and the member's note says the same thing.
    note = stages._dirty_note(loose, tree)
    assert "SECOND REPOSITORY" in note, note          # about real.bare/
    assert "do not `git add`" in note, note
    move_para = note.split("SECOND REPOSITORY", 1)[1].split("\n\n", 1)[0]
    assert "d1/" not in move_para, move_para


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
    """A submodule the BASE declares is the task's own dependency, not a
    repository the member left behind: its checked-out ``.git`` is a file, so
    the disk walk names it, and holding it holds every task that legitimately
    uses a submodule -- for a state git reports as clean.

    The submodule is added to the BASE commit here, because that is the state
    the exemption is for. A submodule the MEMBER adds and commits is held --
    see ``test_a_submodule_the_member_commits_is_held``; read at ``HEAD`` the
    exemption was member-controlled (rework round 3, 2026-12-08).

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
    # The member's branch, cut from the commit that carries the gitlink. It is
    # created with `git worktree add -b`, as `wave._launch` creates it, so the
    # reflog records `branch: Created from ...` -- which is what
    # `_base_commit` reads and what makes the dependency recognisably the
    # base's rather than the member's.
    wt = tree.parent / "member"
    _git("worktree", "add", "-q", "-b", "wave/t/t1", str(wt), "main", cwd=tree)
    # The member checks out the dependency the base declares. A worktree does
    # not populate submodule contents by itself, so without this there is no
    # ``.git`` on disk and the case would pass for the wrong reason.
    _git("-c", "protocol.file.allow=always", "submodule", "update",
         "--init", "-q", cwd=wt)
    # The behaviour FIRST, so on the base this fails on the hold and not on a
    # helper that does not exist there: the base reads the exemption at HEAD,
    # where the gitlink the base's own commit added is "the member's".
    assert (wt / "deps/sub" / ".git").is_file()
    assert stages.uncommitted(wt) == [], stages.uncommitted(wt)
    # The premise, measured here: git calls the tree clean, and the disk walk
    # still sees the submodule -- so only the gitlink filter keeps it out.
    assert _git("status", "--porcelain", cwd=wt).strip() == "", \
        _git("status", "--porcelain", cwd=wt)
    assert stages.nested_repo_roots(wt) == []
    # A submodule the MEMBER declares in its own commit, in the same tree, is
    # held while the base's is not -- the pair is what makes this a behaviour
    # difference and not a helper's existence. Read at HEAD, both are exempt.
    inner = wt.parent / "inner-upstream"
    inner.mkdir(exist_ok=True)
    _git("init", "-q", "-b", "main", cwd=inner)
    (inner / "i.txt").write_text("i\n")
    _git("add", "i.txt", cwd=inner)
    _git("commit", "-qm", "inner", cwd=inner)
    _git("clone", "-q", str(inner), "own", cwd=wt)
    (wt / ".gitmodules").write_text(
        (wt / ".gitmodules").read_text()
        + '[submodule "own"]\n\tpath = own\n\turl = ../inner-upstream\n')
    _git("add", ".gitmodules", "own", cwd=wt)
    _git("commit", "-qm", "add own", cwd=wt)
    assert "own/" in stages.uncommitted(wt), stages.uncommitted(wt)
    assert "deps/sub/" not in stages.uncommitted(wt), stages.uncommitted(wt)


def test_a_submodule_the_member_commits_is_held(tree):
    """The exemption must not be MEMBER-CONTROLLED.

    A member that runs ``git clone``, writes ``.gitmodules`` and commits both
    declared its own submodule, and reading the exemption at ``HEAD`` made
    that exempt from the very hold that exists to catch it. Measured
    2026-12-08 (rework round 3): ``git -C . clone``, ``.gitmodules`` written,
    ``git add .gitmodules inner && git commit``, and ``uncommitted()`` was
    ``[]`` with the clone on disk.

    The base exemption is what changes the answer here: with the gitlinks read
    at ``HEAD`` again, ``_committed_gitlinks`` answers ``{'inner'}`` and this
    test fails on its first assertion.
    """
    upstream = tree.parent / "upstream"
    upstream.mkdir()
    _git("init", "-q", "-b", "main", cwd=upstream)
    (upstream / "s.txt").write_text("s\n")
    _git("add", "s.txt", cwd=upstream)
    _git("commit", "-qm", "upstream", cwd=upstream)

    _git("clone", "-q", str(upstream), "inner", cwd=tree)
    (tree / ".gitmodules").write_text(
        '[submodule "inner"]\n\tpath = inner\n\turl = ../upstream\n')
    _git("add", ".gitmodules", "inner", cwd=tree)
    _git("commit", "-qm", "add inner", cwd=tree)

    # The member's own commit declares it -- and that is exactly what must not
    # exempt it, because the base it started from did not.
    assert "160000" in _git("ls-tree", "-r", "HEAD", cwd=tree)
    assert stages._committed_gitlinks(tree) == set(), \
        stages._committed_gitlinks(tree)
    assert "inner/" in stages.uncommitted(tree), stages.uncommitted(tree)


def test_the_note_says_move_it_out_not_add_it(tree):
    """The hold could not be cleared: the generic note said "git add ... or
    rm", and a member may do neither -- ``rm`` is refused by its policy, and
    ``git add`` commits a 160000 gitlink that leaves the tree holding the
    repository. A nested root gets its own instruction.

    ``wt`` is passed because the note may only say that about a path the scan
    confirmed is a repository (see ``test_an_ordinary_directory_is_not_a_
    second_repository``). Called without it, as the first cut did, the note
    has no way to tell ``x.bare/`` from an untracked folder of files, and
    answering "no trees" is the direction that keeps the member's work.
    """
    _git("init", "-q", "--bare", "x.bare", cwd=tree)
    paths = stages.uncommitted(tree)
    # The behaviour first, so the base fails on the WORDS it writes and not on
    # the private function's newer signature: called with one argument, both
    # sides answer, and the base calls x.bare/ a plain file to commit.
    assert "x.bare/" in paths, paths
    # Called with one argument -- the signature both sides accept -- the base
    # calls a bare repository a file to commit. That is the defect measured
    # here, and it is what makes this test red on the base.
    base_note = stages._dirty_note(paths)
    assert "SECOND REPOSITORY" not in base_note, base_note
    note = stages._dirty_note(paths, tree)
    assert "x.bare/" in note
    assert "$TMPDIR" in note
    assert "do not `git add` it" in note
    # A file of the member's own work still gets the commit instruction.
    (tree / "a.txt").write_text("changed\n")
    note = stages._dirty_note(stages.uncommitted(tree), tree)
    assert "commit" in note.lower()
    # Both paragraphs: the nested root gets the move-out advice, the member's
    # own changed file still gets the commit advice in the same resume.
    assert "$TMPDIR" in note and "commit" in note.lower(), note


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


def test_a_gitlink_the_base_records_without_gitmodules_is_held(tree):
    """The ``.gitmodules`` half is read from the BASE too, not just the
    gitlink.

    A gitlink the base commit records with no ``.gitmodules`` entry beside it
    is a repository somebody recorded, not a submodule: git calls the path a
    submodule only when the commit declares it. Read the gitlink alone and
    this tree is exempt, so the member is called clean with the clone on
    disk -- the failing input this removes.

    The pair to ``test_a_committed_submodule_is_not_held``: same gitlink, and
    the one difference is the declaration in the base commit.
    """
    _git("clone", "-q", ".", "inner", cwd=tree)
    _git("add", "inner", cwd=tree)
    _git("commit", "-qm", "record the copy", cwd=tree)
    assert _git("ls-tree", "-r", "HEAD", cwd=tree).count("160000") == 1
    assert (tree / ".gitmodules").exists() is False

    wt = tree.parent / "member"
    _git("worktree", "add", "-q", "-b", "wave/t/t2", str(wt), "main", cwd=tree)
    # The member's own copy of the repository, on disk in ITS worktree. This
    # is the state the hold is about: a repository in the tree the member will
    # hand on.
    _git("clone", "-q", str(tree), "inner", cwd=wt)
    # This is a CONTROL, not the change: the base already holds this shape,
    # because it reads the ``.gitmodules`` entry and there is none. It is here
    # so the fix cannot pass by holding every gitlink -- the base's submodule
    # (declared in the base commit) stays exempt, and this one does not.
    assert "inner/" in stages.uncommitted(wt), stages.uncommitted(wt)
    assert stages._committed_gitlinks(wt) == set(), \
        stages._committed_gitlinks(wt)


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
    # A REAL second repository, because the label is now only written for a
    # path the scan confirmed (rework round 3): with a bare name here, the
    # test would check the label against a tree that does not exist.
    _git("init", "-q", "--bare", str(wt / "other-repo"), cwd=wt)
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

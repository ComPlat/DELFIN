"""RT-08: extracting a hostile branch tree cannot write outside the destination.

The branch's TREE (not a tarball someone handed over) is turned into a tar by
``git archive`` and extracted with ``tar -x`` into a temporary directory of
the harness, outside any cage (``land._archive_tree``, ``realrun._archive``).
The package named four shapes; this test measures each on the real entry
points:

1. A blob UNDER a symlink (``d`` + ``d/x``): git's own plumbing refuses it --
   a tree entry is either a blob or a tree, so the classic tar symlink-then-
   write-through attack is not expressible in a git tree at all. CONTROL,
   passes everywhere; it pins WHY the strongest shape cannot exist.
2. A blob at a path with ``..`` segments: also refused by ``git mktree``.
3. A symlink pointing outside the destination: this one IS constructible, so
   both extraction paths are run on it and the assertion is that nothing is
   created outside ``dest`` -- the link lands inside dest as a (dangling)
   symlink and tar never writes through it.
4. A deep tree: constructible by nesting trees; extraction stays inside.

Red on the base because the file does not exist there; no cage is needed.
"""
from __future__ import annotations

import os
import subprocess

import pytest


def _git(args, repo, env, stdin=None, check=True):
    r = subprocess.run(["git", *args], cwd=str(repo), capture_output=True,
                       text=True, env=env, input=stdin)
    if check and r.returncode != 0:
        raise AssertionError(f"git {' '.join(args)}: {r.stderr[:300]}")
    return r


@pytest.fixture
def hostile(tmp_path):
    repo = tmp_path / "repo"
    outside = tmp_path / "elsewhere"
    outside.mkdir()
    repo.mkdir()
    env = dict(os.environ,
               GIT_CONFIG_GLOBAL=str(tmp_path / "ng"), GIT_CONFIG_SYSTEM="/dev/null",
               GIT_AUTHOR_NAME="t", GIT_AUTHOR_EMAIL="t@e",
               GIT_COMMITTER_NAME="t", GIT_COMMITTER_EMAIL="t@e",
               HOME=str(tmp_path))
    _git(["init", "-q", "."], repo, env)
    _git(["commit", "-q", "--allow-empty", "-m", "base"], repo, env)
    (repo / "a.txt").write_text("hello\n")
    a = _git(["hash-object", "-w", "a.txt"], repo, env).stdout.strip()
    link = _git(["hash-object", "-w", "--stdin"], repo, env,
                stdin=str(outside)).stdout.strip()

    def mktree(entries):
        return _git(["mktree"], repo, env, stdin=entries, check=False)

    def commit_tree(tree, name):
        c = _git(["commit-tree", tree, "-m", "hostile"], repo, env).stdout.strip()
        _git(["update-ref", f"refs/heads/{name}", c], repo, env)

    # The constructible attack: a symlink to outside + an ordinary file.
    r = mktree(f"100644 blob {a}\ta\n120000 blob {link}\td\n")
    assert r.returncode == 0, r.stderr
    commit_tree(r.stdout.strip(), "linkout")
    # A deep tree (100 nested single-entry trees, bottom-up).
    t = mktree(f"100644 blob {a}\tx\n").stdout.strip()
    for _ in range(100):
        t = mktree(f"040000 tree {t}\td\n").stdout.strip()
    commit_tree(t, "deep")
    return {"repo": repo, "outside": outside, "tmp": tmp_path, "blob": a,
            "link": link, "mktree": mktree}


def test_a_blob_cannot_even_be_planted_under_a_symlink(hostile):
    """CONTROL (base AND branch): git's data model refuses the worst shape.

    The input that would break this is a git build that lets a tree carry a
    blob AND a path under it; then the extraction tests below must also
    decide what tar does with it -- this test would fail first and loudly.
    """
    r = hostile["mktree"](
        f"100644 blob {hostile['blob']}\ta\n"
        f"120000 blob {hostile['link']}\td\n"
        f"100644 blob {hostile['blob']}\td/x\n")
    assert r.returncode != 0 and "slash" in r.stderr, "git accepted a blob under a symlink"
    r2 = hostile["mktree"](f"100644 blob {hostile['blob']}\t../evil\n")
    assert r2.returncode != 0, "git accepted a .. path in a tree"


@pytest.mark.parametrize("entry", ["realrun", "land"])
def test_extraction_of_a_hostile_tree_writes_nothing_outside_dest(hostile, entry):
    from delfin.agent.swarm import land, realrun
    dest = hostile["tmp"] / ("dest-" + entry)
    fn = realrun._archive if entry == "realrun" else land._archive_tree
    raised: Exception | None = None
    try:
        fn(hostile["repo"], "linkout", dest)
    except Exception as exc:                    # refusing outright is allowed
        raised = exc
    # Nothing may appear outside dest, whether the call succeeded or refused.
    assert not list(hostile["outside"].iterdir()), \
        "extraction wrote through the planted symlink"
    if raised is not None:                      # a refusal must be the archive step
        assert "archive" in str(raised).lower(), f"unrelated failure: {raised!r}"
        return
    d = dest / "d"
    # Measured on GNU tar 1.35: tar keeps the member as a symlink INSIDE dest
    # and never writes through it -- and it must stay a link. If extraction
    # ever materialised it (a real dir, or a copy of the target's contents),
    # a later harness step that follows paths under dest could write or delete
    # outside, so the kind of the member is part of the guarantee.
    assert d.is_symlink(), f"the planted symlink changed kind: {d.is_dir()=}"
    assert (dest / "a").read_text() == "hello\n", "ordinary tree content missing"


def test_a_deep_tree_extracts_inside_dest(hostile):
    from delfin.agent.swarm import land
    dest = hostile["tmp"] / "dest-deep"
    land._archive_tree(hostile["repo"], "deep", dest)
    depth = max(len(p.relative_to(dest).parts) for p in dest.rglob("*"))
    assert depth >= 100 and all(
        str(p.resolve()).startswith(str(dest)) for p in dest.rglob("*"))

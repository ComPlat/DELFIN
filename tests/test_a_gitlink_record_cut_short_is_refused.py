"""A gitlink record git cut short is refused, not read as "no repository".

The land gate refuses a branch that adds a nested repository, and it finds one
by reading the ``160000`` gitlinks out of ``git ls-tree``. That parse skipped
any record it could not split into ``<mode> <type> <sha>``, so a tree read
through a closed pipe -- or a buffer cut short -- came back as "this tree
carries no nested repository" about a tree that was never read. The gitlink
that was cut is exactly the one the search exists to find, so the answer has to
be a refusal rather than an empty set.

Red on the base: there is no such function there. ``land`` has no
``_gitlinks_in``, so this module fails to import (an ERROR, not a pass), and
every assertion below is unmeasurable until the parse exists.

The input is the real shape of ``git ls-tree -r -z --full-tree`` -- NUL between
records, ``<mode> SP <type> SP <sha> TAB <path>`` inside one -- so the case
that matters is the one a truncated read produces: a record that HAS a
``160000`` mode and a path but lost its sha.
"""
from __future__ import annotations

import subprocess

import pytest

from delfin.agent.swarm import land as pr_bot


def test_a_gitlink_without_its_sha_is_refused_not_skipped():
    """The record a cut-off read leaves behind: mode and path, no sha.

    This is the case the old parse dropped: it had a mode, so it belonged to
    the search, but too few fields, so it was skipped and the branch's new
    repository answered as absent.
    """
    cut = "160000 commit\tbaserepocopy\0"  # no sha between type and TAB
    with pytest.raises(RuntimeError) as exc:
        pr_bot._gitlinks_in(cut, "HEAD")
    said = str(exc.value)
    assert "not <mode> <type> <sha>" in said, said
    assert "HEAD" in said, f"the refusal does not name the tree it read: {said}"
    assert "160000 commit" in said, f"the refusal does not quote the record: {said}"


def test_a_record_with_no_meta_at_all_is_refused():
    """A record that is only a path: nothing said whether it is a gitlink."""
    with pytest.raises(RuntimeError) as exc:
        pr_bot._gitlinks_in("just-a-path\tand-a-name\0", "REV")
    assert "not <mode> <type> <sha>" in str(exc.value), str(exc.value)


def test_a_well_formed_gitlink_is_still_found():
    """Control, the other way: the same shape, complete, is a finding."""
    good = ("100644 blob aaaa\tordinary.txt\0"
            "160000 commit bbbb\tbaserepocopy\0"
            "120000 blob cccc\ta-symlink\0")
    assert pr_bot._gitlinks_in(good, "HEAD") == {"baserepocopy"}


def test_an_empty_tree_is_not_a_refusal():
    """Control: nothing recorded is nothing to refuse -- an empty tree git
    reported cleanly is a real answer, not a truncated one."""
    assert pr_bot._gitlinks_in("", "HEAD") == set()


def test_real_git_output_parses_to_no_gitlink_in_an_ordinary_tree(tmp_path):
    """The parse is driven on git's OWN output, not a hand-written string.

    A fake that only ever yields malformed lines proves the fake. Here real
    git writes the tree, the parse reads it, and the answer is a set: this
    repository has no gitlink, so the set is empty and nothing is refused.
    """
    repo = tmp_path / "repo"
    repo.mkdir()
    for args in (("init", "-q", "-b", "main"),
                 ("config", "user.email", "p@example.org"),
                 ("config", "user.name", "p")):
        subprocess.run(["git", *args], cwd=repo, check=True,
                       capture_output=True, text=True)
    (repo / "a.txt").write_text("a\n")
    (repo / "tests").mkdir()
    (repo / "tests" / "test_a.py").write_text("def test_a():\n    assert True\n")
    for args in (("add", "-A"), ("commit", "-qm", "base")):
        subprocess.run(["git", *args], cwd=repo, check=True,
                       capture_output=True, text=True)
    out = subprocess.run(["git", "ls-tree", "-r", "-z", "--full-tree", "HEAD"],
                         cwd=repo, check=True, capture_output=True, text=True).stdout
    assert out, "git wrote no tree at all, so the parse was never driven"
    assert pr_bot._gitlinks_in(out, "HEAD") == set()


def test_a_nested_repository_in_real_git_output_is_found(tmp_path):
    """And the same real path DOES find a gitlink when one is there.

    Without this case the parse could return ``set()`` unconditionally and
    every assertion above would still hold -- the input that makes it fail is
    a tree that carries a gitlink, so that tree is built here.
    """
    repo = tmp_path / "repo"
    inner = repo / "copy"
    inner.mkdir(parents=True)
    for args in (("init", "-q", "-b", "main"),):
        subprocess.run(["git", *args], cwd=repo, check=True,
                       capture_output=True, text=True)
    for args in (("init", "-q", "-b", "main"),
                 ("config", "user.email", "p@example.org"),
                 ("config", "user.name", "p")):
        subprocess.run(["git", *args], cwd=inner, check=True,
                       capture_output=True, text=True)
    (inner / "f.txt").write_text("inner\n")
    for args in (("add", "-A"), ("commit", "-qm", "inner")):
        subprocess.run(["git", *args], cwd=inner, check=True,
                       capture_output=True, text=True)
    for args in (("config", "user.email", "p@example.org"),
                 ("config", "user.name", "p"),
                 ("add", "copy"), ("commit", "-qm", "with a copy")):
        subprocess.run(["git", *args], cwd=repo, check=True,
                       capture_output=True, text=True)
    out = subprocess.run(["git", "ls-tree", "-r", "-z", "--full-tree", "HEAD"],
                         cwd=repo, check=True, capture_output=True, text=True).stdout
    assert "160000" in out, f"git recorded no gitlink, so nothing was proven: {out!r}"
    assert pr_bot._gitlinks_in(out, "HEAD") == {"copy"}

"""A walk that could NOT LOOK is a hold, not an empty answer -- with no
``chmod`` anywhere in the test.

The sibling case in ``test_a_second_repository_is_found_in_every_shape`` makes
a real unreadable directory and asks the filesystem whether the mode is
honoured. That is the right shape for a person running as an ordinary user,
and it is what CI runs as. It is not the shape of every process: as root, and
on a filesystem that does not enforce the mode, ``chmod 000`` keeps nobody
out, and the case then has no premise to stand on.

The two answers that must never be given, whatever the process's rights, are
``[]`` for a directory the walk could not open and a tree reported clean. Both
are decided in ``member_files`` by catching the ``OSError`` and asking
``_nothing_there``: only "the name is not there" answers empty, every other
failure raises ``DirectoryUnreadable`` and the caller holds.

So this file drives the same two functions with the error PUT THERE at the
``os`` call, which binds the test to the code and not to the host:

* ``ENOENT`` -> nothing there, an empty answer is correct (the control: it
  passes on the base too, because the base answered ``[]`` for everything);
* ``EACCES`` -> a walk that did not finish, and the answer may not be empty.

The sterile error is raised from inside the real ``_Walk``/``os`` call the
production line makes, so a ``raise`` that is dropped, a guard whose condition
is negated, or an ``except`` that swallows it all change the answer here.
"""
from __future__ import annotations

import errno
import os
import subprocess

import pytest

from delfin.agent.swarm import member_files, stages

_ENV = {
    **os.environ,
    "GIT_AUTHOR_NAME": "a", "GIT_AUTHOR_EMAIL": "a@example.invalid",
    "GIT_COMMITTER_NAME": "a", "GIT_COMMITTER_EMAIL": "a@example.invalid",
    "GIT_CONFIG_GLOBAL": os.devnull, "GIT_CONFIG_SYSTEM": os.devnull,
}


def _git(*args, cwd):
    return subprocess.run(["git", *args], cwd=str(cwd), check=True,
                          capture_output=True, text=True, env=_ENV).stdout


@pytest.fixture
def tree(tmp_path):
    """A member's worktree with one commit and a report under scratch/."""
    wt = tmp_path / "wt"
    wt.mkdir()
    _git("init", "-q", "-b", "main", cwd=wt)
    (wt / "a.txt").write_text("x")
    _git("add", "a.txt", cwd=wt)
    _git("commit", "-qm", "initial", cwd=wt)
    (wt / "scratch").mkdir()
    (wt / "scratch" / "PR.md").write_text("# report\n")
    return wt


def _raise_at(monkeypatch, name, err):
    """Make every ``os.<name>`` call raise *err* for the rest of the test.

    The signature is forwarded, so the call sites below the patch keep working
    exactly as they would: what changes is only the outcome of the syscall.
    """
    real = getattr(os, name)

    def failing(*a, **kw):
        raise OSError(err, os.strerror(err), a[0] if a else "")

    monkeypatch.setattr(os, name, failing)
    return real


def test_a_listing_that_could_not_be_read_holds_instead_of_answering_empty(
        tree, monkeypatch):
    """``list_entries``: ``EACCES`` is not an empty directory.

    The failing input is a directory the process is not allowed to open. Read
    as "nothing there" it answers ``[]``, which is the answer for a directory
    that holds no entries -- and the caller then reports a clean tree.
    """
    _raise_at(monkeypatch, "listdir", errno.EACCES)
    with pytest.raises(member_files.DirectoryUnreadable):
        member_files.list_entries(tree, "")


def test_an_entry_that_could_not_be_looked_at_holds_instead_of_answering_nothing(
        tree, monkeypatch):
    """``entry_kind``: ``EACCES`` is not "the name is not there".

    Same rule one level down: a name the walk may not stat is not a name that
    is absent, and ``""`` from here means absent.
    """
    _raise_at(monkeypatch, "lstat", errno.EACCES)
    with pytest.raises(member_files.DirectoryUnreadable):
        member_files.entry_kind(tree, "a.txt")


def test_a_name_that_is_really_absent_still_answers_empty(tree, monkeypatch):
    """The control: ``ENOENT`` keeps answering empty, and this passes on the
    base as well.

    Without it, "raise on every ``OSError``" would pass the two cases above
    and turn every absent path into a hold -- a member that can never be
    marked final. This case fails if ``_nothing_there`` stops recognising the
    errno that means the name is not there.
    """
    _raise_at(monkeypatch, "listdir", errno.ENOENT)
    assert member_files.list_entries(tree, "no-such-dir") == []
    monkeypatch.undo()
    _raise_at(monkeypatch, "lstat", errno.ENOENT)
    assert member_files.entry_kind(tree, "no-such-entry") == ""


def test_a_link_where_a_directory_was_expected_is_still_refused_not_held(
        tree, monkeypatch):
    """``ELOOP`` is the harness's own refusal, not a blind walk.

    ``_NOTHING_THERE`` names it deliberately: a link is a shape this module
    refuses to follow by rule, and reading it as a hold would turn every
    member's ``.git`` link into one. This case fixes that distinction, and it
    is the one a widened "nothing there" set breaks.
    """
    _raise_at(monkeypatch, "listdir", errno.ELOOP)
    assert member_files.list_entries(tree, "") == []


def test_the_stage_holds_on_a_walk_that_could_not_read(tree, monkeypatch):
    """Through the entry point the stage itself calls: ``stages.uncommitted``.

    ``DirectoryUnreadable`` is caught by ``nested_repo_roots`` and turned into
    a marker, and ``uncommitted`` carries that marker into its answer; the
    note then says why. An escaping exception is a tick that dies instead of
    a member that is held.
    """
    _raise_at(monkeypatch, "listdir", errno.EACCES)
    paths = stages.uncommitted(tree)
    assert paths, "a walk that could not read its directories was called clean"
    assert "\x00nested-scan-unreadable" in paths, paths
    note = stages._dirty_note(paths)
    assert "could not" in note.lower(), note

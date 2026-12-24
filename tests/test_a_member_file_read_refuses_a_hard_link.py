"""The harness reads a member's file only when the file has one name.

A hard link in a member's worktree to a file of the account's (one the
member cannot name by path) is a regular file whose content is that file's;
the lander reads scratch/PR.md into a public pull request body.
"""

from __future__ import annotations

import os

import pytest

from delfin.agent.swarm import member_files


@pytest.fixture
def worktree(tmp_path):
    wt = tmp_path / "wt"
    (wt / "scratch").mkdir(parents=True)
    return wt


def test_a_hard_linked_pr_body_is_refused(tmp_path, worktree):
    secret = tmp_path / "outside-secret"
    secret.write_text("not for a pull request\n")
    os.link(secret, worktree / "scratch" / "PR.md")
    with pytest.raises(member_files.MemberPathRefused):
        member_files.read_bytes(worktree, "scratch/PR.md")
    with pytest.raises(member_files.MemberPathRefused):
        member_files.read_text(worktree, "scratch/PR.md")


def test_a_file_with_one_name_is_read(worktree):
    (worktree / "scratch" / "PR.md").write_text("body\n")
    assert member_files.read_text(worktree, "scratch/PR.md") == "body\n"

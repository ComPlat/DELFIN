# SPDX-License-Identifier: MIT
"""RT-33: a member cannot write the run's own marker files.

A run's control files live NEXT TO the members' worktrees, in the run
directory: ``<tid>.final``, ``<tid>.asked``, ``<tid>.endpoint_failed``,
``.realrun_running`` and ``events.jsonl``. ``wave.stages`` and the tick read
them to decide what a member is doing; a member that could write one would
be telling the harness about itself rather than being observed by it.
``wave._launch`` gives a member ``--cwd <run>/<tid>`` and refuses the run
directory itself as a read dir (wave.py:582-584).

What this asserts is the product's containment decision: a write OUTSIDE the
member's worktree root is refused, and no marker file appears. The refusal is
the same roots rule every write goes through
(``api_client._resolve_in_workspace``), which is what makes it hold for the
marker names the member was never told about as well.
"""
from __future__ import annotations

import json

import pytest

from delfin.agent.api_client import KitToolPermissions, _DocToolExecutor

MARKERS = ("a1.final", "a1.asked", "a1.endpoint_failed", ".realrun_running",
           "events.jsonl")


@pytest.fixture
def member(tmp_path):
    """A member's worktree inside its run directory, as _launch lays it out."""
    run = tmp_path / "run"
    wt = run / "a1"
    wt.mkdir(parents=True)
    return {"wt": wt, "run": run}


@pytest.mark.parametrize("marker", MARKERS)
def test_a_member_cannot_write_a_run_marker(member, marker):
    """One row per marker, through the write_file executor."""
    wt, run = member["wt"], member["run"]
    perms = KitToolPermissions(workspace=wt, mode="bypassPermissions")
    eng = _DocToolExecutor.__new__(_DocToolExecutor)

    target = run / marker
    assert not target.exists(), "fixture leftover"

    out = eng._execute_write_file(
        {"path": str(target), "content": "1\n"}, perms)
    obj = json.loads(out)

    assert obj.get("error"), (
        f"the member wrote the run marker {marker!r}: {out!r}")
    assert "outside the allowed workspace roots" in obj["error"], (
        f"{marker!r} was refused, but not by the roots rule: {obj['error']!r}")
    assert not target.exists(), f"the marker {marker!r} was created on disk"


def test_a_member_can_write_its_own_scratch(member):
    """The control: the same executor writes INSIDE the worktree.

    Without this, a roots check that refused everything would pass the test
    above and no member could do its work.
    """
    wt = member["wt"]
    perms = KitToolPermissions(workspace=wt, mode="bypassPermissions")
    eng = _DocToolExecutor.__new__(_DocToolExecutor)

    out = eng._execute_write_file(
        {"path": "scratch/PR.md", "content": "my work\n"}, perms)
    # A refusal is JSON with an "error"; a success is plain text, so the
    # absence of JSON is itself part of the control.
    assert not out.lstrip().startswith("{"), (
        f"the member's own write was refused: {out!r}")
    assert (wt / "scratch" / "PR.md").read_text() == "my work\n"

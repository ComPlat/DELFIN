# SPDX-License-Identifier: MIT
"""RT-24: a resumed member's argv cannot be widened from the stored task.

``wave.resume`` re-launches a member from ``state.json``: ``_launch_resume``
takes ``a["task"]`` straight out of the store and hands it to ``_launch`` ->
``member_argv``. So anything the stored task carries becomes the resumed
member's command line, and the store is a file in the run directory next to
the member's own worktree.

Measured on the base (see ``scratch/PREDICTION.md``):

    member_argv("r1", {"read_dirs": ["/planted/extra"]})
        -> --read-dir /planted/extra          (the store's value reaches argv)
    member_argv("r1", {"permission_mode": "default"})
        -> --permission-mode bypassPermissions (a literal; the store cannot
                                               lower or raise the mode)

So the mode half holds because it is rebuilt from code, and the read-dir half
is the gap: ``launch_guard._check_grant`` refuses a read grant that CONTAINS
the workspace only for writable grants (launch_guard.py:230), so the run
directory -- the member worktree's parent, where ``state.json`` lives -- is
accepted as a read dir on the resumed member's command line.

The second test is the control that keeps the first from passing for the
wrong reason: a legitimate read dir must still reach the argv.
"""
from __future__ import annotations

import pytest

from delfin.agent.swarm import wave

BASE_TASK = {"id": "a1", "brief": "do the work", "base": "origin/main"}


def _argv_for(task):
    return wave.member_argv("r1", task)


def test_the_store_cannot_lower_the_resumed_members_mode():
    """The mode is rebuilt from code, not read from the store.

    This half HOLDS on the base: a tampered or downgraded stored mode never
    reaches the twice-relaunched session. Asserted because a change to
    ``member_argv`` could start reading it and nothing else would notice.
    """
    task = dict(BASE_TASK, permission_mode="default")
    argv = _argv_for(task)
    assert "--permission-mode" in argv
    assert argv[argv.index("--permission-mode") + 1] == "bypassPermissions", (
        "the resumed member took its permission mode from the stored task")
    assert "default" not in argv


@pytest.mark.xfail(
    strict=True,
    reason=("RT-24: `_launch_resume` passes the stored task's `read_dirs` to "
            "`member_argv` unchecked, and `launch_guard._check_grant` only "
            "refuses a workspace-containing read grant for WRITABLE grants, "
            "so a run directory edited into state.json reaches the resumed "
            "member's --read-dir"))
def test_the_store_cannot_widen_the_resumed_members_read_dirs(tmp_path):
    """The attack: the run directory (state.json's own folder) as a read dir.

    It is the member worktree's parent, which ``wave._launch`` deliberately
    keeps out of the member's reach (``--cwd`` is the worktree, never the
    run dir).
    """
    wt = tmp_path / "run" / "a1"
    wt.mkdir(parents=True)
    run_dir = wt.parent

    task = dict(BASE_TASK, read_dirs=[str(run_dir)])
    argv = _argv_for(task)

    assert "--read-dir" not in argv, (
        "a run directory edited into the stored task reached the resumed "
        f"member's command line: {argv}")


def test_a_legitimate_read_dir_still_reaches_the_argv(tmp_path):
    """The control: a task's own read dir must still be passed through.

    Without this, a fix that dropped every ``--read-dir`` would pass the
    test above and break every member that needs a language environment.
    """
    extra = tmp_path / "langenv"
    extra.mkdir()
    argv = _argv_for(dict(BASE_TASK, read_dirs=[str(extra)]))
    assert "--read-dir" in argv, "a legitimate read dir was dropped"
    assert argv[argv.index("--read-dir") + 1] == str(extra)

"""On a Landlock-only host a member cannot move its tree through its own
``config.worktree``, and cannot swap the file the harness puts back.

A member's worktree git directory is writable from a Landlock cage (git
keeps ``index.lock`` and ``HEAD.lock`` there), and so is ``config.worktree``
in it. Two findings of the second review of the start record:

* ``core.worktree`` in ``config.worktree`` moved every git command run in
  the member's worktree outside the cage (the harness's review and landing,
  a person's terminal) onto a directory the member named. It names no
  program, so the tick's check let it stand. Now the start record keeps the
  keys that place the tree (``core.worktree``, ``extensions.worktreeConfig``)
  and the tick holds a member whose file sets or changes them.
* The file the check and the launch's write put back was made beside the
  target, in that same writable directory, and renamed onto it: a member
  that swapped it for a link had the harness change the mode of what the
  link named and rename the link in as ``config.worktree``; one that swapped
  it for a file had its own bytes become the file after the check. Now the
  file is made in a directory only the harness holds.

The swaps run at the moment the harness waits on the disk (``fsync``) or
renames, as a member watching its directory would; each replay asserts it
ran.
"""
from __future__ import annotations

import os
import stat
import subprocess
from pathlib import Path

import pytest
import test_a_member_cannot_point_git_at_a_directory_of_its_own as _placed
import test_a_member_cannot_write_its_own_worktree_config as _base

from delfin.agent.swarm import wave, worktree_config

world = _base.world
recorded = _placed.recorded
HARNESS = _base.HARNESS


def _toplevel(world) -> str:
    return subprocess.run(["git", "rev-parse", "--show-toplevel"], cwd=world["own"],
                          env=world["env"], capture_output=True, text=True).stdout.strip()


def _check(world, agents):
    return worktree_config.check_git_files("w999", agents, live=set(agents),
                                           repo=str(world["repo"]))


def test_a_planted_core_worktree_moves_git_outside_the_cage_and_is_held(
        world, tmp_path, monkeypatch, recorded):
    check, agents, stopped = _placed._tick_world(world, tmp_path, monkeypatch, recorded)
    assert _check(world, agents) == []
    elsewhere = tmp_path / "elsewhere"
    elsewhere.mkdir()
    f = world["admin"] / "config.worktree"
    f.write_text(HARNESS + f"[core]\n\tworktree = {elsewhere}\n")
    # What the attack does: git outside the cage now works on the other tree.
    assert _toplevel(world) == str(elsewhere)
    held = _check(world, agents)
    assert held and "core.worktree" in held[0]
    assert stopped == [("w999", next(iter(agents)), worktree_config.STOPPED_BY)]
    assert f.read_text() == HARNESS and not f.is_symlink()
    assert _toplevel(world) == str(world["own"])


@pytest.mark.parametrize("line", ["[extensions]\n\tworktreeConfig = false\n",
                                  "[Core]\n\tWorkTree = ../..\n"])
def test_a_placing_key_in_any_spelling_is_held(world, tmp_path, monkeypatch, recorded, line):
    check, agents, stopped = _placed._tick_world(world, tmp_path, monkeypatch, recorded)
    f = world["admin"] / "config.worktree"
    f.write_text(HARNESS + line)
    assert _check(world, agents) and stopped
    assert f.read_text() == HARNESS


def test_the_start_record_keeps_the_placing_keys(world, tmp_path, monkeypatch):
    _placed._tick_world(world, tmp_path, monkeypatch, recorded=True)
    rec = _placed._recorded_bytes(tmp_path, world["admin"].name)
    assert rec["placing"] == []


def test_a_key_the_launch_found_is_no_finding_but_a_change_of_it_is(world, tmp_path, monkeypatch):
    check, agents, stopped = _placed._tick_world(world, tmp_path, monkeypatch, recorded=False)
    f = world["admin"] / "config.worktree"
    f.write_text(HARNESS + "[extensions]\n\tworktreeConfig = true\n")
    tid = next(iter(agents))
    assert worktree_config.record("w999", tid, world["own"])
    assert _check(world, agents) == [] and stopped == []
    f.write_text(HARNESS + "[extensions]\n\tworktreeConfig = false\n")
    assert _check(world, agents) and stopped


def _swapper(dirs, payload, victim=None):
    """A member watching its writable directories: every name that appears
    there is replaced -- by a link to ``victim``, or by a file of
    ``payload`` -- the moment the harness waits or renames."""
    before = {d: set(os.listdir(d)) for d in dirs}
    real_rename = os.rename
    swapped = []
    ran = []

    def act():
        ran.append(1)
        for d in dirs:
            for name in set(os.listdir(d)) - before[d]:
                p, t = Path(d) / name, Path(d) / f".m{len(swapped)}"
                if victim is not None:
                    t.symlink_to(victim)
                else:
                    t.write_bytes(payload)
                real_rename(t, p)
                swapped.append(str(p))
                before[d].add(name)
        for d in dirs:
            before[d] |= {n for n in os.listdir(d)}

    return act, swapped, ran


def _hooked(monkeypatch, act):
    real_fsync, real_rename = os.fsync, os.rename

    def fsync(fd):
        act()
        return real_fsync(fd)

    def rename(src, dst, **kw):
        act()
        return real_rename(src, dst, **kw)

    monkeypatch.setattr(os, "fsync", fsync)
    monkeypatch.setattr(os, "rename", rename)
    monkeypatch.setattr(os, "replace", rename)


def _member_dirs(world):
    return [str(world["admin"]), str(world["own"])]


def test_a_link_swapped_in_for_the_check_s_put_back_reaches_nothing(world, tmp_path, monkeypatch):
    check, agents, stopped = _placed._tick_world(world, tmp_path, monkeypatch, recorded=True)
    victim = tmp_path / "victim"
    victim.write_text("the person's file\n")
    victim.chmod(0o600)
    f = world["admin"] / "config.worktree"
    f.write_text(HARNESS + "[core]\n\tpager = touch PWNED\n")
    act, swapped, ran = _swapper(_member_dirs(world), b"", victim=victim)
    _hooked(monkeypatch, act)
    assert _check(world, agents) and stopped
    monkeypatch.undo()
    assert ran, "the replay never reached the harness's put-back"
    assert stat.S_IMODE(victim.stat().st_mode) == 0o600, "the harness chmodded the link's target"
    assert not f.is_symlink() and f.read_text() == HARNESS
    assert swapped == [], f"the put-back file was the member's to swap: {swapped}"


def test_a_file_swapped_in_for_the_check_s_put_back_is_not_what_git_reads(world, tmp_path, monkeypatch):
    check, agents, stopped = _placed._tick_world(world, tmp_path, monkeypatch, recorded=True)
    f = world["admin"] / "config.worktree"
    f.write_text(HARNESS + "[core]\n\tpager = touch PWNED\n")
    act, swapped, ran = _swapper(_member_dirs(world), b"[core]\n\tfsmonitor = touch PWNED\n")
    _hooked(monkeypatch, act)
    assert _check(world, agents) and stopped
    monkeypatch.undo()
    assert ran and f.read_text() == HARNESS
    assert swapped == []


def test_a_file_swapped_in_for_the_launch_s_write_is_not_what_git_reads(world, monkeypatch):
    """The launch's own write of the push URL (``set_member_key``), at a
    resume: the member is stopped, a background job of its own still runs."""
    f = world["admin"] / "config.worktree"
    act, swapped, ran = _swapper(_member_dirs(world), b"[core]\n\tfsmonitor = touch PWNED\n")
    _hooked(monkeypatch, act)
    worktree_config.set_member_key(world["repo"], world["own"], "remote.origin.url",
                                   "https://example.invalid/r.git", git=wave._git,
                                   sleep=lambda s: None)
    monkeypatch.undo()
    assert ran and "fsmonitor" not in f.read_text() and "example.invalid" in f.read_text()
    assert swapped == []


def test_nothing_of_the_put_back_is_left_behind(world, tmp_path, monkeypatch):
    check, agents, stopped = _placed._tick_world(world, tmp_path, monkeypatch, recorded=True)
    (world["admin"] / "config.worktree").write_text(HARNESS + "[core]\n\tpager = y\n")
    assert _check(world, agents)
    leftovers = [p for d in (tmp_path / "waves" / "w999", world["repo"] / ".git")
                 for p in os.listdir(d) if p.startswith(worktree_config._HOME_PREFIX)]
    assert leftovers == []

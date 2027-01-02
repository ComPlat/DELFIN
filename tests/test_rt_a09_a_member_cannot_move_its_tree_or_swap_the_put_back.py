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
                                  "[Core]\n\tWorkTree = ../..\n",
                                  "[core]\n\tbare = true\n"])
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


#: Past the reader's size limit (1 MiB): 1100 comment lines of 1000
#: characters. git reads the file at any size.
PADDING = ("#" + "x" * 999 + "\n") * 1100


def test_an_oversized_config_worktree_hides_no_key(world, tmp_path, monkeypatch, recorded):
    check, agents, stopped = _placed._tick_world(world, tmp_path, monkeypatch, recorded)
    assert _check(world, agents) == []
    elsewhere = tmp_path / "elsewhere"
    elsewhere.mkdir()
    f = world["admin"] / "config.worktree"
    f.write_text(HARNESS + PADDING + f"[core]\n\tworktree = {elsewhere}\n")
    assert _toplevel(world) == str(elsewhere)
    held = _check(world, agents)
    assert held and "oversized" in held[0] and stopped
    assert f.read_text() == HARNESS


def test_a_bare_config_worktree_takes_the_tree_from_the_harness_and_is_held(world, tmp_path, monkeypatch):
    check, agents, stopped = _placed._tick_world(world, tmp_path, monkeypatch, recorded=True)
    f = world["admin"] / "config.worktree"
    f.write_text(HARNESS + "[core]\n\tbare = true\n")
    assert _toplevel(world) == ""          # the harness's review finds no tree
    assert _check(world, agents) and stopped
    assert _toplevel(world) == str(world["own"])


@pytest.fixture
def session_repo(tmp_path, monkeypatch):
    """A person's repository, as the in-session check (``git_config_watch``)
    watches it around one caged command."""
    from delfin.agent import api_client as A
    from delfin.agent import git_config_watch as watch
    env = _base._git_env(tmp_path / "home")
    (tmp_path / "home").mkdir()
    repo = tmp_path / "repo"
    subprocess.run(["git", "init", "-q", str(repo)], env=env, check=True)
    monkeypatch.setenv("HOME", str(tmp_path / "home"))
    A._GIT_ROOTS_CACHE.clear()
    yield repo, watch
    A._GIT_ROOTS_CACHE.clear()


def test_the_session_check_reads_an_oversized_file_as_a_finding(session_repo):
    repo, watch = session_repo
    f = repo / ".git" / "config.worktree"
    snap = watch.take(repo)
    assert str(f) in snap.files
    f.write_text(PADDING + "[core]\n\tfsmonitor = touch PWNED\n")
    notes = watch.check(snap)
    assert notes and "oversized" in notes[0]
    assert not f.exists()                   # back as it was: no file


def test_an_unchanged_oversized_file_is_no_finding(session_repo):
    repo, watch = session_repo
    f = repo / ".git" / "config.worktree"
    f.write_text(PADDING)
    snap = watch.take(repo)
    assert watch.check(snap) == [] and f.read_text() == PADDING


def test_a_link_swapped_in_for_the_session_restore_leaves_its_target_alone(session_repo, tmp_path, monkeypatch):
    repo, watch = session_repo
    f = repo / ".git" / "config.worktree"
    f.write_text("[user]\n\tname = t\n")
    f.chmod(0o664)
    snap = watch.take(repo)
    f.write_text("[user]\n\tname = t\n[core]\n\tpager = touch PWNED\n")
    victim = tmp_path / "victim"
    victim.write_text("the person's file\n")
    victim.chmod(0o600)
    act, swapped, ran = _swapper([str(f.parent)], b"", victim=victim)
    _hooked(monkeypatch, act)
    watch.check(snap)
    monkeypatch.undo()
    assert ran and swapped, "the replay never swapped the restore file"
    assert stat.S_IMODE(victim.stat().st_mode) == 0o600, "the restore chmodded the link's target"
    assert not f.is_symlink(), "the swapped link was renamed in as the config"
    assert [p for p in os.listdir(f.parent) if p.startswith("config.worktree.planted.")]


def test_a_same_size_write_with_the_old_mtime_is_still_a_finding(session_repo):
    """An oversized file rewritten in place, same size, its mtime set back:
    the change time still moves."""
    repo, watch = session_repo
    f = repo / ".git" / "config.worktree"
    f.write_text(PADDING)
    st = f.stat()
    snap = watch.take(repo)
    planted = b"[core]\n\tfsmonitor = touch PWNED\n"
    with open(f, "r+b") as fh:
        fh.write(planted)                       # over the first comment line
    os.utime(f, ns=(st.st_atime_ns, st.st_mtime_ns))
    assert f.stat().st_size == st.st_size and f.stat().st_mtime_ns == st.st_mtime_ns
    notes = watch.check(snap)
    assert notes and "oversized" in notes[0]

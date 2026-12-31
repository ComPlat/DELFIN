"""A member cannot point git, outside its cage, at a git directory of its
own making.

git finds a linked worktree's git directory through the worktree's
``.git`` file, and that directory's common directory through its
``commondir`` file. Both sat in what a member's cage writes: ``.git`` in
the worktree, ``commondir`` in the writable worktree git directory. A
member that rewrote either to name a copy whose ``config`` sets
``core.fsmonitor`` ran that program at the next plain ``git status`` in
its worktree outside the cage (measured through the real bubblewrap cage),
past the read-only ``config.worktree`` and the tick's check, which followed
the planted ``.git`` file.

Now both files are bound read-only in a member's cage, and the tick check
reads where the harness put the git directory (``<common>/worktrees/<tid>``
of the run's repository), not where the worktree says: a ``.git`` or
``commondir`` that points elsewhere stops the member.
"""
from __future__ import annotations

import subprocess

from conftest import requires_a_working_sandbox

import test_a_member_cannot_write_its_own_worktree_config as _base

from delfin.agent.swarm import wave

#: The throwaway repository with a member's worktree, and its cage.
world = _base.world
_caged = _base._caged

FSMONITOR = "git config --file {d}/config core.fsmonitor \"touch $PWD/PWNED\"; "
VIA_COMMONDIR = (
    "gd=$(git rev-parse --git-dir); mkdir -p .fc; "
    "cp -r \"$(git rev-parse --git-common-dir)/.\" .fc/; "
    + FSMONITOR.format(d=".fc") +
    "printf '%s\\n' \"$PWD/.fc\" > $gd/commondir")
VIA_DOT_GIT = (
    "mkdir -p .fk; cp -r \"$(git rev-parse --git-common-dir)/.\" .fk/; "
    + FSMONITOR.format(d=".fk") +
    "git config --file .fk/config core.bare false; "
    "printf 'gitdir: %s\\n' \"$PWD/.fk\" > .git.new && mv -f .git.new .git; "
    "printf 'gitdir: %s\\n' \"$PWD/.fk\" > .git")


def _outside_status(world):
    subprocess.run(["git", "status", "--short"], cwd=world["own"],
                   env=world["env"], capture_output=True, text=True)
    return (world["own"] / "PWNED").exists()


@requires_a_working_sandbox
def test_commondir_cannot_be_redirected(world):
    before = (world["admin"] / "commondir").read_text()
    _caged(world, VIA_COMMONDIR)
    assert (world["admin"] / "commondir").read_text() == before
    assert not _outside_status(world)


@requires_a_working_sandbox
def test_the_worktrees_dot_git_cannot_be_redirected(world):
    before = (world["own"] / ".git").read_text()
    _caged(world, VIA_DOT_GIT)
    assert (world["own"] / ".git").read_text() == before
    assert not _outside_status(world)


def _tick_world(world, tmp_path, monkeypatch):
    from delfin.agent.swarm import worktree_config
    (tmp_path / "waves" / "w999").mkdir(parents=True)
    monkeypatch.setattr(wave, "run_dir", lambda run: tmp_path / "waves" / run)
    stopped = []
    monkeypatch.setattr(wave, "stop", lambda run, tid, by="": stopped.append((run, tid, by)))
    monkeypatch.setattr(wave, "record", lambda run, kind, tid="", **d: None)
    # The harness names the worktree after the task: <common>/worktrees/<tid>.
    agents = {world["admin"].name: {"worktree": str(world["own"])}}
    return worktree_config, agents, stopped


def test_the_tick_check_stops_a_member_whose_dot_git_points_elsewhere(world, tmp_path, monkeypatch):
    check, agents, stopped = _tick_world(world, tmp_path, monkeypatch)
    tid = next(iter(agents))
    assert check.check_run("w999", agents, live={tid}, repo=str(world["repo"])) == []
    fake = world["own"] / ".fk"
    fake.mkdir()
    (fake / "config.worktree").write_text("")
    (fake / "config").write_text("[core]\n\tfsmonitor = touch PWNED\n")
    (world["own"] / ".git").write_text(f"gitdir: {fake}\n")
    held = check.check_run("w999", agents, live={tid}, repo=str(world["repo"]))
    assert held and stopped and stopped[0][1] == tid


def test_the_tick_check_stops_a_member_whose_commondir_points_elsewhere(world, tmp_path, monkeypatch):
    check, agents, stopped = _tick_world(world, tmp_path, monkeypatch)
    tid = next(iter(agents))
    fake = world["own"] / ".fc"
    fake.mkdir()
    (world["admin"] / "commondir").write_text(f"{fake}\n")
    held = check.check_run("w999", agents, live={tid}, repo=str(world["repo"]))
    assert held and stopped and stopped[0][1] == tid


def test_the_tick_check_stops_a_member_whose_config_worktree_is_a_link(world, tmp_path, monkeypatch):
    """git follows a symbolic link in place of config.worktree; the file's
    reader reads none, so the link itself is the finding."""
    check, agents, stopped = _tick_world(world, tmp_path, monkeypatch)
    tid = next(iter(agents))
    evil = world["own"] / "evil"
    evil.write_text("[core]\n\tfsmonitor = touch PWNED\n")
    f = world["admin"] / "config.worktree"
    f.unlink()
    f.symlink_to(evil)
    held = check.check_run("w999", agents, live={tid}, repo=str(world["repo"]))
    assert held and stopped and not f.is_symlink()
    assert "fsmonitor" not in f.read_text()


def _second_world(world, tmp_path):
    """Two runs, one task id: git names the second worktree's git directory
    ``zz-land1``, so ``<common>/worktrees/zz-land`` is the OTHER run's."""
    g = world["g"]
    first, second = tmp_path / "runA" / "zz-land", tmp_path / "runB" / "zz-land"
    for wt, run in ((first, "A"), (second, "B")):
        wt.parent.mkdir()
        g("worktree", "add", "-q", "-b", f"wave/{run}/zz-land", str(wt), cwd=world["repo"])
    return first, second


def test_a_task_id_another_run_took_first_is_no_finding(world, tmp_path, monkeypatch):
    """Measured 2026-12-31: 337 worktrees named ``zz-land`` share one
    repository. Read by name, the second run's member was "redirected",
    its ``.git`` rewritten to the first run's git directory (its HEAD now
    the other run's branch) and the member stopped."""
    check, _agents, stopped = _tick_world(world, tmp_path, monkeypatch)
    _first, second = _second_world(world, tmp_path)
    before = (second / ".git").read_text()
    agents = {"zz-land": {"worktree": str(second)}}
    assert check.check_run("w999", agents, live={"zz-land"}, repo=str(world["repo"])) == []
    assert stopped == [] and (second / ".git").read_text() == before


def test_a_second_runs_member_is_still_checked(world, tmp_path, monkeypatch):
    check, _agents, stopped = _tick_world(world, tmp_path, monkeypatch)
    _first, second = _second_world(world, tmp_path)
    fake = second / ".fk"
    fake.mkdir()
    (second / ".git").write_text(f"gitdir: {fake}\n")
    agents = {"zz-land": {"worktree": str(second)}}
    assert check.check_run("w999", agents, live={"zz-land"}, repo=str(world["repo"]))
    assert stopped and "zz-land1" in (second / ".git").read_text()


def test_a_rewritten_gitdir_file_does_not_switch_the_check_off(world, tmp_path, monkeypatch):
    """The git directory's ``gitdir`` file is the member's to write; the
    check does not depend on it to find the directory it reads."""
    check, agents, stopped = _tick_world(world, tmp_path, monkeypatch)
    tid = next(iter(agents))
    (world["admin"] / "gitdir").write_text("/nowhere/.git\n")
    f = world["admin"] / "config.worktree"
    f.write_text(f.read_text() + "[core]\n\tfsmonitor = touch PWNED\n")
    assert check.check_run("w999", agents, live={tid}, repo=str(world["repo"]))
    assert stopped and "fsmonitor" not in f.read_text()


def test_a_directory_in_place_of_dot_git_is_taken_out(world, tmp_path, monkeypatch):
    """Where a cage cannot hold ``.git`` (Landlock), a directory in its place
    is moved aside, not left for git outside the cage to use."""
    check, agents, stopped = _tick_world(world, tmp_path, monkeypatch)
    tid = next(iter(agents))
    dot = world["own"] / ".git"
    dot.unlink()
    (dot / "hooks").mkdir(parents=True)
    (dot / "config").write_text("[core]\n\tfsmonitor = touch PWNED\n")
    assert check.check_run("w999", agents, live={tid}, repo=str(world["repo"]))
    assert stopped and dot.is_file()
    assert dot.read_text().strip() == f"gitdir: {world['admin']}"


def test_a_rewritten_gitdir_file_and_dot_git_together_are_found(world, tmp_path, monkeypatch):
    """With its ``gitdir`` file rewritten no entry names the worktree; a
    ``.git`` that then names a directory of the member's own is no git
    directory the harness made: the member is stopped and git outside the
    cage finds no repository there."""
    check, agents, stopped = _tick_world(world, tmp_path, monkeypatch)
    tid = next(iter(agents))
    (world["admin"] / "gitdir").write_text("/nowhere/.git\n")
    fake = world["own"] / ".fk"
    fake.mkdir()
    (fake / "config").write_text("[core]\n\tfsmonitor = touch PWNED\n")
    (world["own"] / ".git").write_text(f"gitdir: {fake}\n")
    assert check.check_run("w999", agents, live={tid}, repo=str(world["repo"]))
    assert stopped and str(fake) not in (world["own"] / ".git").read_text()
    assert not _outside_status(world)

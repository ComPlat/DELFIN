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
compares ``.git``, ``commondir`` and ``gitdir`` with what the launch
recorded right after ``git worktree add`` (in the run directory, which no
cage writes), not with what the worktree says: a file that differs is put
back and the member stopped. A member launched before records existed is
placed once by reading its files, and recorded.
"""
from __future__ import annotations

import subprocess
from pathlib import Path

import pytest
import test_a_member_cannot_write_its_own_worktree_config as _base
from conftest import requires_a_cage_layer, requires_a_working_sandbox

from delfin.agent.shell_sandbox import _landlock_functional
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


@pytest.fixture(params=[True, False], ids=["recorded", "launched-before-records"])
def recorded(request):
    """Every attack runs on a member whose worktree the harness recorded at
    its launch (``worktree_config.record``), and on one launched before
    records existed, which the check places once by reading its files."""
    return request.param


def _tick_world(world, tmp_path, monkeypatch, recorded=False):
    from delfin.agent.swarm import worktree_config
    (tmp_path / "waves" / "w999").mkdir(parents=True)
    monkeypatch.setattr(wave, "run_dir", lambda run: tmp_path / "waves" / run)
    stopped = []
    monkeypatch.setattr(wave, "stop", lambda run, tid, by="": stopped.append((run, tid, by)))
    monkeypatch.setattr(wave, "record", lambda run, kind, tid="", **d: None)
    # The harness names the worktree after the task: <common>/worktrees/<tid>.
    agents = {world["admin"].name: {"worktree": str(world["own"])}}
    _made(recorded, world["admin"].name, world["own"])
    return worktree_config, agents, stopped


def _made(recorded, tid, wt):
    """What ``wave._launch`` does right after ``git worktree add``."""
    from delfin.agent.swarm import worktree_config
    if recorded:
        assert worktree_config.record("w999", tid, wt)


def _recorded_bytes(tmp_path, tid):
    import json
    return json.loads((tmp_path / "waves" / "w999" / f".{tid}.git_made.json").read_text())


def test_the_tick_check_stops_a_member_whose_dot_git_points_elsewhere(world, tmp_path, monkeypatch, recorded):
    check, agents, stopped = _tick_world(world, tmp_path, monkeypatch, recorded)
    tid = next(iter(agents))
    assert check.check_git_files("w999", agents, live={tid}, repo=str(world["repo"])) == []
    fake = world["own"] / ".fk"
    fake.mkdir()
    (fake / "config.worktree").write_text("")
    (fake / "config").write_text("[core]\n\tfsmonitor = touch PWNED\n")
    (world["own"] / ".git").write_text(f"gitdir: {fake}\n")
    held = check.check_git_files("w999", agents, live={tid}, repo=str(world["repo"]))
    assert held and stopped and stopped[0][1] == tid


def test_the_tick_check_stops_a_member_whose_commondir_points_elsewhere(world, tmp_path, monkeypatch, recorded):
    check, agents, stopped = _tick_world(world, tmp_path, monkeypatch, recorded)
    tid = next(iter(agents))
    fake = world["own"] / ".fc"
    fake.mkdir()
    (world["admin"] / "commondir").write_text(f"{fake}\n")
    held = check.check_git_files("w999", agents, live={tid}, repo=str(world["repo"]))
    assert held and stopped and stopped[0][1] == tid


def test_the_tick_check_stops_a_member_whose_config_worktree_is_a_link(world, tmp_path, monkeypatch, recorded):
    """git follows a symbolic link in place of config.worktree; the file's
    reader reads none, so the link itself is the finding."""
    check, agents, stopped = _tick_world(world, tmp_path, monkeypatch, recorded)
    tid = next(iter(agents))
    evil = world["own"] / "evil"
    evil.write_text("[core]\n\tfsmonitor = touch PWNED\n")
    f = world["admin"] / "config.worktree"
    f.unlink()
    f.symlink_to(evil)
    held = check.check_git_files("w999", agents, live={tid}, repo=str(world["repo"]))
    assert held and stopped and not f.is_symlink()
    assert "fsmonitor" not in f.read_text()


def _second_world(world, tmp_path, recorded=False, checked=1):
    """Two runs, one task id: git names the second worktree's git directory
    ``zz-land1``, so ``<common>/worktrees/zz-land`` is the OTHER run's. The
    ``checked`` one (0 the first, 1 the second) is recorded as its launch
    would."""
    g = world["g"]
    first, second = tmp_path / "runA" / "zz-land", tmp_path / "runB" / "zz-land"
    for wt, run in ((first, "A"), (second, "B")):
        wt.parent.mkdir()
        g("worktree", "add", "-q", "-b", f"wave/{run}/zz-land", str(wt), cwd=world["repo"])
    _made(recorded, "zz-land", (first, second)[checked])
    return first, second


def test_a_task_id_another_run_took_first_is_no_finding(world, tmp_path, monkeypatch, recorded):
    """Measured 2026-12-31: 337 worktrees named ``zz-land`` share one
    repository. Read by name, the second run's member was "redirected",
    its ``.git`` rewritten to the first run's git directory (its HEAD now
    the other run's branch) and the member stopped."""
    check, _agents, stopped = _tick_world(world, tmp_path, monkeypatch, recorded)
    _first, second = _second_world(world, tmp_path, recorded)
    before = (second / ".git").read_text()
    agents = {"zz-land": {"worktree": str(second)}}
    assert check.check_git_files("w999", agents, live={"zz-land"}, repo=str(world["repo"])) == []
    assert stopped == [] and (second / ".git").read_text() == before


def test_a_second_runs_member_is_still_checked(world, tmp_path, monkeypatch, recorded):
    check, _agents, stopped = _tick_world(world, tmp_path, monkeypatch, recorded)
    _first, second = _second_world(world, tmp_path, recorded)
    fake = second / ".fk"
    fake.mkdir()
    (second / ".git").write_text(f"gitdir: {fake}\n")
    agents = {"zz-land": {"worktree": str(second)}}
    assert check.check_git_files("w999", agents, live={"zz-land"}, repo=str(world["repo"]))
    assert stopped and "zz-land1" in (second / ".git").read_text()


def test_a_rewritten_gitdir_file_does_not_switch_the_check_off(world, tmp_path, monkeypatch, recorded):
    """The git directory's ``gitdir`` file is the member's to write; the
    check does not depend on it to find the directory it reads."""
    check, agents, stopped = _tick_world(world, tmp_path, monkeypatch, recorded)
    tid = next(iter(agents))
    (world["admin"] / "gitdir").write_text("/nowhere/.git\n")
    f = world["admin"] / "config.worktree"
    f.write_text(f.read_text() + "[core]\n\tfsmonitor = touch PWNED\n")
    assert check.check_git_files("w999", agents, live={tid}, repo=str(world["repo"]))
    assert stopped and "fsmonitor" not in f.read_text()
    # The gitdir file is put back as git writes it, and recorded so.
    assert (world["admin"] / "gitdir").read_text() == f"{world['own'].resolve() / '.git'}\n"


def test_a_directory_in_place_of_dot_git_is_taken_out(world, tmp_path, monkeypatch, recorded):
    """Where a cage cannot hold ``.git`` (Landlock), a directory in its place
    is moved aside, not left for git outside the cage to use."""
    check, agents, stopped = _tick_world(world, tmp_path, monkeypatch, recorded)
    tid = next(iter(agents))
    dot = world["own"] / ".git"
    dot.unlink()
    (dot / "hooks").mkdir(parents=True)
    (dot / "config").write_text("[core]\n\tfsmonitor = touch PWNED\n")
    assert check.check_git_files("w999", agents, live={tid}, repo=str(world["repo"]))
    assert stopped and dot.is_file()
    assert dot.read_text().strip() == f"gitdir: {world['admin']}"


def test_a_rewritten_gitdir_file_and_dot_git_together_are_found(world, tmp_path, monkeypatch, recorded):
    """With its ``gitdir`` file rewritten no entry names the worktree; a
    ``.git`` that then names a directory of the member's own is no git
    directory the harness made: the member is stopped and git outside the
    cage finds no repository there."""
    check, agents, stopped = _tick_world(world, tmp_path, monkeypatch, recorded)
    tid = next(iter(agents))
    (world["admin"] / "gitdir").write_text("/nowhere/.git\n")
    fake = world["own"] / ".fk"
    fake.mkdir()
    (fake / "config").write_text("[core]\n\tfsmonitor = touch PWNED\n")
    (world["own"] / ".git").write_text(f"gitdir: {fake}\n")
    assert check.check_git_files("w999", agents, live={tid}, repo=str(world["repo"]))
    assert stopped and str(fake) not in (world["own"] / ".git").read_text()
    assert not _outside_status(world)


def test_a_gitdir_naming_a_sibling_does_not_move_or_stop_the_sibling(world, tmp_path, monkeypatch, recorded):
    """The first run's ``zz-land`` member writes its own ``gitdir`` file (in
    its writable git directory) to name the second run's ``.git``. Read in
    name order, ``zz-land`` came first and was taken for the second run's:
    its ``.git`` was pointed at the first member's git directory and the
    second member, which planted nothing, stopped."""
    check, _agents, stopped = _tick_world(world, tmp_path, monkeypatch, recorded)
    first, second = _second_world(world, tmp_path, recorded)
    admin_first = world["repo"] / ".git" / "worktrees" / "zz-land"
    (admin_first / "gitdir").write_text(f"{second / '.git'}\n")
    before = (second / ".git").read_text()
    agents = {"zz-land": {"worktree": str(second)}}
    assert check.check_git_files("w999", agents, live={"zz-land"}, repo=str(world["repo"])) == []
    assert stopped == [] and (second / ".git").read_text() == before


def test_a_member_cannot_take_a_siblings_git_directory(world, tmp_path, monkeypatch, recorded):
    """With its own ``gitdir`` file rewritten, a ``.git`` naming another
    member's git directory (one whose ``gitdir`` names that member's
    worktree) is no git directory of its own: git outside the cage would
    work on the sibling's branch and index in this worktree."""
    check, agents, stopped = _tick_world(world, tmp_path, monkeypatch, recorded)
    tid = next(iter(agents))
    _first, second = _second_world(world, tmp_path, recorded)
    sibling = Path((second / ".git").read_text().split(":", 1)[1].strip())
    (world["admin"] / "gitdir").write_text("/nowhere/.git\n")
    (world["own"] / ".git").write_text(f"gitdir: {sibling}\n")
    assert check.check_git_files("w999", agents, live={tid}, repo=str(world["repo"]))
    assert stopped and [s[1] for s in stopped] == [tid]
    assert str(sibling) not in (world["own"] / ".git").read_text()


def test_a_relative_gitdir_is_read_from_the_git_directory(world, tmp_path, monkeypatch, recorded):
    """git 2.48 (``worktree.useRelativePaths``) writes ``gitdir`` relative to
    the git directory that holds it, not to where the check runs: read so,
    the entry is found by it, and a ``.git`` the member took away is put
    back."""
    import os
    check, agents, stopped = _tick_world(world, tmp_path, monkeypatch, recorded)
    tid = next(iter(agents))
    rel = os.path.relpath(world["own"] / ".git", world["admin"])
    (world["admin"] / "gitdir").write_text(f"{rel}\n")
    _made(recorded, tid, world["own"])        # as git 2.48 wrote it at the add
    monkeypatch.chdir(tmp_path / "home")
    assert check.check_git_files("w999", agents, live={tid}, repo=str(world["repo"])) == []
    (world["own"] / ".git").unlink()
    assert check.check_git_files("w999", agents, live={tid}, repo=str(world["repo"]))
    assert stopped and (world["own"] / ".git").is_file()


def test_a_member_of_the_same_task_id_cannot_take_the_others_git_directory(
        world, tmp_path, monkeypatch, recorded):
    """The first run's ``zz-land`` member points its ``.git`` at
    ``zz-land1``, an entry of its own name, after rewriting its own
    ``gitdir``: ``zz-land1`` names the second run's worktree, so it is not
    the first one's."""
    check, _agents, stopped = _tick_world(world, tmp_path, monkeypatch, recorded)
    first, second = _second_world(world, tmp_path, recorded, checked=0)
    admin_first = world["repo"] / ".git" / "worktrees" / "zz-land"
    (admin_first / "gitdir").write_text("/nowhere/.git\n")
    (first / ".git").write_text(f"gitdir: {admin_first.parent / 'zz-land1'}\n")
    agents = {"zz-land": {"worktree": str(first)}}
    assert check.check_git_files("w999", agents, live={"zz-land"}, repo=str(world["repo"]))
    assert stopped and "zz-land1" not in (first / ".git").read_text()


def test_two_entries_naming_one_worktree_give_it_neither(world, tmp_path, monkeypatch, recorded):
    """The second run's ``.git`` is gone and two entries name its worktree,
    its own and one the first run's member rewrote: neither is put in its
    ``.git``, and the member that planted nothing is not stopped. A
    recorded member's own ``.git`` (only its cage writes its worktree) is
    put back as git made it, and that member stopped."""
    check, _agents, stopped = _tick_world(world, tmp_path, monkeypatch, recorded)
    _first, second = _second_world(world, tmp_path, recorded)
    (world["repo"] / ".git" / "worktrees" / "zz-land" / "gitdir").write_text(
        f"{second / '.git'}\n")
    (second / ".git").unlink()
    agents = {"zz-land": {"worktree": str(second)}}
    held = check.check_git_files("w999", agents, live={"zz-land"}, repo=str(world["repo"]))
    if recorded:
        made = _recorded_bytes(tmp_path, "zz-land")["files"][".git"]
        assert held and (second / ".git").read_text() == made and "zz-land1" in made
        return
    assert held == [] and stopped == [] and not (second / ".git").exists()


def test_a_pruned_registration_is_no_finding(world, tmp_path, monkeypatch, recorded):
    """A worktree whose entry git pruned: its ``.git`` names a directory
    that is gone, in which git finds nothing either."""
    import shutil
    check, agents, stopped = _tick_world(world, tmp_path, monkeypatch, recorded)
    tid = next(iter(agents))
    before = (world["own"] / ".git").read_text()
    shutil.rmtree(world["admin"])
    assert check.check_git_files("w999", agents, live={tid}, repo=str(world["repo"])) == []
    assert stopped == [] and (world["own"] / ".git").read_text() == before


def test_a_dot_git_link_does_not_hide_the_member_from_the_check(world, tmp_path, monkeypatch, recorded):
    """``gitdir`` names ``<worktree>/.git`` itself: read through a ``.git``
    the member made a symbolic link (here to a file git cannot use), no
    entry named the worktree and its ``config.worktree`` went unread."""
    check, agents, stopped = _tick_world(world, tmp_path, monkeypatch, recorded)
    tid = next(iter(agents))
    junk = world["own"] / "junk"
    junk.write_text("not a gitfile\n")
    (world["own"] / ".git").unlink()
    (world["own"] / ".git").symlink_to(junk)
    f = world["admin"] / "config.worktree"
    f.write_text(f.read_text() + "[core]\n\tfsmonitor = touch PWNED\n")
    assert check.check_git_files("w999", agents, live={tid}, repo=str(world["repo"]))
    assert stopped and "fsmonitor" not in f.read_text()
    assert not (world["own"] / ".git").is_symlink()


def test_an_entry_of_the_same_name_left_behind_is_not_taken(world, tmp_path, monkeypatch, recorded):
    """The first run's worktree is gone, its entry not yet pruned. The
    second run's member, its own ``gitdir`` rewritten and its ``.git``
    pointed at a directory of its own, is not given that entry instead."""
    import shutil
    check, _agents, stopped = _tick_world(world, tmp_path, monkeypatch, recorded)
    first, second = _second_world(world, tmp_path, recorded)
    shutil.rmtree(first)
    (world["repo"] / ".git" / "worktrees" / "zz-land1" / "gitdir").write_text("/nowhere/.git\n")
    fake = second / ".fk"
    fake.mkdir()
    (second / ".git").write_text(f"gitdir: {fake}\n")
    agents = {"zz-land": {"worktree": str(second)}}
    assert check.check_git_files("w999", agents, live={"zz-land"}, repo=str(world["repo"]))
    text = (second / ".git").read_text()
    assert stopped and str(fake) not in text
    if recorded:     # what git made: zz-land1, not the entry left behind
        assert text == _recorded_bytes(tmp_path, "zz-land")["files"][".git"]
        assert text.rstrip().endswith("worktrees/zz-land1")
    else:
        assert "worktrees/zz-land" not in text


def test_junk_in_all_three_files_does_not_hide_a_recorded_member(world, tmp_path, monkeypatch):
    """Round 3 left one way to hide: ``gitdir`` and ``.git`` both made junk,
    so nothing read from them led to the member's git directory, and its
    ``config.worktree`` went unread. Against the record nothing is read
    from them: each is put back as git made it, the key taken out, and the
    member, now clean, is no finding at the next tick."""
    check, agents, stopped = _tick_world(world, tmp_path, monkeypatch, True)
    tid = next(iter(agents))
    made = _recorded_bytes(tmp_path, tid)["files"]
    for path in (world["admin"] / "gitdir", world["own"] / ".git", world["admin"] / "commondir"):
        path.write_text("junk\n")
    f = world["admin"] / "config.worktree"
    f.write_text(f.read_text() + "[core]\n\tfsmonitor = touch PWNED\n")
    assert check.check_git_files("w999", agents, live={tid}, repo=str(world["repo"]))
    assert stopped == [("w999", tid, check.STOPPED_BY)]
    assert (world["own"] / ".git").read_text() == made[".git"]
    for name in ("gitdir", "commondir"):
        assert (world["admin"] / name).read_text() == made[name]
    assert "fsmonitor" not in f.read_text() and not _outside_status(world)
    assert check.check_git_files("w999", agents, live={tid}, repo=str(world["repo"])) == []


def test_only_the_planting_member_is_stopped(world, tmp_path, monkeypatch):
    """Two live members of one run. One points its ``.git`` at the other's
    git directory and its own ``gitdir`` at the other's ``.git``: it gets
    its own files back and is stopped; the other is neither changed nor
    stopped."""
    check, agents, stopped = _tick_world(world, tmp_path, monkeypatch, True)
    tid = next(iter(agents))
    _first, second = _second_world(world, tmp_path, True)
    agents["zz-land"] = {"worktree": str(second)}
    theirs = world["repo"] / ".git" / "worktrees" / "zz-land1"
    before = {p: p.read_bytes() for p in (second / ".git", theirs / "gitdir", theirs / "commondir")}
    (world["own"] / ".git").write_text(f"gitdir: {theirs}\n")
    (world["admin"] / "gitdir").write_text(f"{second / '.git'}\n")
    held = check.check_git_files("w999", agents, live=set(agents), repo=str(world["repo"]))
    assert len(held) == 1 and [s[1] for s in stopped] == [tid]
    assert {p: p.read_bytes() for p in before} == before
    assert str(theirs) not in (world["own"] / ".git").read_text()


def _record_beside_the_worktree(world, monkeypatch):
    """The record where a live run keeps it: in the run directory, the
    parent of the member's worktree (``<run dir>/<tid>``)."""
    from delfin.agent.swarm import worktree_config
    monkeypatch.setattr(wave, "run_dir", lambda run: world["own"].parent)
    tid = world["admin"].name
    assert worktree_config.record("w999", tid, world["own"])
    return world["own"].parent / f".{tid}.git_made.json"


def _no_cage_writes_the_record(world, monkeypatch, cage):
    """bubblewrap and Landlock give a member its worktree, not the run
    directory that holds it and the record (Seatbelt has the same write
    roots: ``api_client._seatbelt_argv``)."""
    from delfin.agent import api_client as A
    from delfin.agent import shell_sandbox
    path = _record_beside_the_worktree(world, monkeypatch)
    before = path.read_bytes()
    n = f"../{path.name}"
    cmd = (f"printf y > inside; printf x > {n}; printf x > {n}.new; "
           f"mv -f {n}.new {n}; rm -f {n}; ln -sf /etc/passwd {n}; "
           f"python3 -c \"open('{n}', 'w').write('x')\"; "
           f"ln {n} hard; printf x >> hard")
    perms = A.KitToolPermissions(workspace=str(world["own"]), mode="bypassPermissions",
                                 confirm_callback=None)
    argv = (A._bash_isolation_argv(cmd, world["own"], perms, mode="bwrap") if cage == "bwrap"
            else shell_sandbox._landlock_argv(["/bin/bash", "-c", cmd], perms,
                                              git_reach=A._member_git_reach(perms)))
    run = subprocess.run(argv, cwd=world["own"], env=world["env"], capture_output=True,
                         text=True, timeout=120)
    assert (world["own"] / "inside").exists(), run.stderr   # the cage ran it
    assert path.read_bytes() == before and not path.is_symlink()
    assert path.stat().st_nlink == 1        # no second name to write it through


@requires_a_working_sandbox
def test_no_bwrap_cage_writes_the_record(world, monkeypatch):
    _no_cage_writes_the_record(world, monkeypatch, "bwrap")


# Landlock through the census decorator: where a cage is promised (CI) a
# host without Landlock fails here instead of skipping.
@requires_a_working_sandbox
@requires_a_cage_layer(_landlock_functional(), "Landlock")
def test_no_landlock_cage_writes_the_record(world, monkeypatch):
    _no_cage_writes_the_record(world, monkeypatch, "landlock")


def test_a_record_of_another_worktree_is_not_used(world, tmp_path, monkeypatch):
    """A record is the one worktree's it was made for: the first run's
    ``zz-land`` record is not what the second run's ``zz-land`` worktree is
    compared with (it is placed as a member launched before records)."""
    check, _agents, stopped = _tick_world(world, tmp_path, monkeypatch, False)
    _first, second = _second_world(world, tmp_path, True, checked=0)
    before = (second / ".git").read_text()
    agents = {"zz-land": {"worktree": str(second)}}
    assert check.check_git_files("w999", agents, live={"zz-land"}, repo=str(world["repo"])) == []
    assert stopped == [] and (second / ".git").read_text() == before


def test_without_the_runs_repository_nothing_is_written_where_dot_git_points(
        world, tmp_path, monkeypatch):
    """A run whose state names no repository (runs started before ``repo``
    was kept): the git directory is the one the worktree's ``.git`` names,
    the member's to choose. Its ``gitdir`` is not written: that would put a
    file wherever the member pointed ``.git``."""
    check, agents, stopped = _tick_world(world, tmp_path, monkeypatch, False)
    tid = next(iter(agents))
    elsewhere = tmp_path / "elsewhere"
    elsewhere.mkdir()
    (elsewhere / "gitdir").write_text("theirs\n")
    (world["own"] / ".git").write_text(f"gitdir: {elsewhere}\n")
    check.check_git_files("w999", agents, live={tid}, repo=None)
    assert (elsewhere / "gitdir").read_text() == "theirs\n"
    assert sorted(p.name for p in elsewhere.iterdir()) == ["gitdir"]


def test_a_link_from_before_records_is_not_recorded_as_a_link(world, tmp_path, monkeypatch):
    """A member launched before records made its ``.git`` a symbolic link to
    a file that still names its git directory. The record keeps what git
    writes, not the link: a link reads as no bytes, and a later link to a
    file naming a directory of the member's own would have matched it."""
    check, agents, stopped = _tick_world(world, tmp_path, monkeypatch, False)
    tid = next(iter(agents))
    target = world["own"] / "dotgit"
    target.write_text((world["own"] / ".git").read_text())
    (world["own"] / ".git").unlink()
    (world["own"] / ".git").symlink_to(target)
    check.check_git_files("w999", agents, live={tid}, repo=str(world["repo"]))
    assert not (world["own"] / ".git").is_symlink()
    assert _recorded_bytes(tmp_path, tid)["files"][".git"] == f"gitdir: {world['admin']}\n"
    fake = world["own"] / ".fk"
    fake.mkdir()
    target.write_text(f"gitdir: {fake}\n")
    (world["own"] / ".git").unlink()
    (world["own"] / ".git").symlink_to(target)
    stopped.clear()
    assert check.check_git_files("w999", agents, live={tid}, repo=str(world["repo"]))
    assert stopped and not (world["own"] / ".git").is_symlink()


def test_a_record_with_a_second_name_is_not_trusted(world, tmp_path, monkeypatch):
    """A cage that let a member hard-link the record into its worktree
    (none of ours on Linux: ``test_no_cage_writes_the_record``) would let it
    write the record through that name. A record with more than one name is
    not used: the member is placed by reading its files, as one launched
    before records."""
    import os
    check, agents, stopped = _tick_world(world, tmp_path, monkeypatch, True)
    tid = next(iter(agents))
    rec = tmp_path / "waves" / "w999" / f".{tid}.git_made.json"
    os.link(rec, world["own"] / "rec")
    fake = world["own"] / ".fk"
    fake.mkdir()
    (fake / "config").write_text("[core]\n\tfsmonitor = touch PWNED\n")
    planted = f"gitdir: {fake}\n"
    with open(world["own"] / "rec", "r+") as fh:      # in place: the record's inode
        text = fh.read().replace(f"gitdir: {world['admin']}\\n", planted.replace("\n", "\\n"))
        fh.seek(0)
        fh.write(text)
        fh.truncate()
    (world["own"] / ".git").write_text(planted)
    assert check.check_git_files("w999", agents, live={tid}, repo=str(world["repo"]))
    assert stopped and str(fake) not in (world["own"] / ".git").read_text()


@requires_a_working_sandbox
def test_ordinary_git_work_in_the_cage_is_no_finding(world, tmp_path, monkeypatch):
    """What a member does all day, in the real bubblewrap cage after its
    launch was recorded, changes none of the three files: no finding."""
    check, agents, stopped = _tick_world(world, tmp_path, monkeypatch, True)
    tid = next(iter(agents))
    work = ("printf y >> f && git commit -qam one && git checkout -qb wave/w999/t1-x "
            "&& printf z >> f && git commit -qam two && git checkout -q wave/w999/t1 "
            "&& git rebase -q wave/w999/t1-x && git -c gc.auto=1 gc --auto -q; "
            "echo rc=$?")
    run = _caged(world, work)
    assert "rc=0" in run.stdout, run.stderr
    assert world["g"]("log", "--format=%s", "-1", cwd=world["own"]) == "two"
    assert check.check_git_files("w999", agents, live={tid}, repo=str(world["repo"])) == []
    assert stopped == []


def test_a_record_names_only_the_three_files(world, tmp_path, monkeypatch):
    """A record is read for ``.git``, ``commondir`` and ``gitdir`` only: any
    other name in it writes nothing (it would lie beside the git directory)."""
    import json
    check, agents, stopped = _tick_world(world, tmp_path, monkeypatch, True)
    tid = next(iter(agents))
    path = tmp_path / "waves" / "w999" / f".{tid}.git_made.json"
    rec = json.loads(path.read_text())
    rec["files"]["../escape"] = "x\n"
    path.write_text(json.dumps(rec))
    assert check.check_git_files("w999", agents, live={tid}, repo=str(world["repo"])) == []
    assert not (world["admin"].parent / "escape").exists()

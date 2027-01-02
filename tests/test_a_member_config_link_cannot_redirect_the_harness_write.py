"""A member's ``config.worktree`` cannot point the harness's write elsewhere.

``wave._launch`` (every start and every resume) gives the member's worktree
a dead push URL in the worktree's own configuration, ``config.worktree`` in
the member's worktree git directory under ``<repo>/.git/worktrees/<id>/``.
That directory is the member's to write: git keeps its ``HEAD``, ``index``
and logs there. A member that replaced ``config.worktree`` with a symbolic
link to the operator repository's ``.git/config`` had the harness write into
the operator's configuration: git's config write resolves a link and locks
the target (measured on git 2.43: ``git config --worktree`` through the link
added ``[remote "origin"] pushurl`` to the other repository's config). A
hard link to the same file passes any link check and is written in place.

``worktree_config.set_member_key`` reads the file without following a link,
refuses a link, a hard-linked file and anything not a regular file, edits a
copy in a directory only the harness holds, and puts the result back with a
rename inside the worktree git directory -- a rename replaces the name, it
never writes through it.
"""
from __future__ import annotations

import os
import subprocess
from pathlib import Path

import pytest
from test_a_wave_is_run_through_delfin import _task, _wait_ended, waves  # noqa: F401

from delfin.agent.swarm import wave, worktree_config

_ENV = {"GIT_CONFIG_GLOBAL": os.devnull, "GIT_CONFIG_NOSYSTEM": "1",
        "GIT_AUTHOR_NAME": "t", "GIT_AUTHOR_EMAIL": "t@t",
        "GIT_COMMITTER_NAME": "t", "GIT_COMMITTER_EMAIL": "t@t"}


def _g(cwd, *args):
    return subprocess.run(["git", "-C", str(cwd), *args], check=True,
                          capture_output=True, text=True,
                          env=dict(os.environ, **_ENV)).stdout.strip()


@pytest.fixture()
def member(tmp_path, monkeypatch):
    """An operator repository with one linked member worktree, and a second
    repository whose configuration a member would like the harness to write."""
    for k, v in _ENV.items():
        monkeypatch.setenv(k, v)
    op = tmp_path / "op"
    _g(tmp_path, "init", "-q", str(op))
    _g(op, "commit", "-q", "--allow-empty", "-m", "i")
    _g(op, "config", "extensions.worktreeConfig", "true")
    wt = tmp_path / "run" / "m1"
    wt.parent.mkdir()
    _g(op, "worktree", "add", "-q", "-b", "wave/r/m1/head", str(wt))
    other = tmp_path / "other"
    _g(tmp_path, "init", "-q", str(other))
    admin = op / ".git" / "worktrees" / "m1"
    assert admin.is_dir()
    return {"op": op, "wt": wt, "admin": admin, "other": other}


def _set(m):
    worktree_config.set_member_key(m["op"], m["wt"], "remote.origin.pushurl",
                                   wave._PUSH_NOWHERE, git=wave._git,
                                   sleep=lambda s: None)


def test_the_push_url_lands_in_the_members_own_worktree_config(member):
    _set(member)
    assert _g(member["wt"], "config", "--worktree", "--get",
              "remote.origin.pushurl") == wave._PUSH_NOWHERE
    cfg = member["admin"] / "config.worktree"
    assert cfg.is_file() and not cfg.is_symlink()


def test_a_second_write_of_the_same_value_writes_nothing(member):
    _set(member)
    cfg = member["admin"] / "config.worktree"
    before = os.stat(cfg).st_ino
    _set(member)
    assert os.stat(cfg).st_ino == before


def test_the_members_other_worktree_keys_survive(member):
    _g(member["wt"], "config", "--worktree", "user.name", "member")
    _set(member)
    assert _g(member["wt"], "config", "--worktree", "--get", "user.name") == "member"
    assert _g(member["wt"], "config", "--worktree", "--get",
              "remote.origin.pushurl") == wave._PUSH_NOWHERE


def test_a_link_to_the_operators_config_is_refused_and_not_written(member):
    target = member["other"] / ".git" / "config"
    before = target.read_bytes()
    cfg = member["admin"] / "config.worktree"
    cfg.unlink(missing_ok=True)
    cfg.symlink_to(target)
    with pytest.raises(wave.WaveError, match="link"):
        _set(member)
    assert target.read_bytes() == before
    assert cfg.is_symlink()


def test_a_dangling_link_is_refused_and_creates_nothing(member, tmp_path):
    cfg = member["admin"] / "config.worktree"
    cfg.unlink(missing_ok=True)
    victim = tmp_path / "created-by-the-harness"
    cfg.symlink_to(victim)
    with pytest.raises(wave.WaveError):
        _set(member)
    assert not victim.exists()


def test_a_hard_link_to_the_operators_config_is_refused(member):
    target = member["other"] / ".git" / "config"
    before = target.read_bytes()
    cfg = member["admin"] / "config.worktree"
    cfg.unlink(missing_ok=True)
    os.link(target, cfg)
    with pytest.raises(wave.WaveError, match="link"):
        _set(member)
    assert target.read_bytes() == before


def test_a_directory_in_its_place_is_refused(member):
    cfg = member["admin"] / "config.worktree"
    cfg.unlink(missing_ok=True)
    cfg.mkdir()
    with pytest.raises(wave.WaveError, match="regular"):
        _set(member)


def test_a_worktree_whose_git_file_is_a_link_is_refused(member):
    dot = member["wt"] / ".git"
    text = dot.read_text()
    dot.unlink()
    real = member["wt"].parent / "elsewhere.git"
    real.write_text(text)
    dot.symlink_to(real)
    with pytest.raises(wave.WaveError, match="registration"):
        _set(member)


def test_a_worktree_the_repository_does_not_register_is_refused(member, tmp_path):
    stray = tmp_path / "stray"
    stray.mkdir()
    (stray / ".git").write_text(f"gitdir: {member['admin']}\n")
    with pytest.raises(wave.WaveError, match="registration"):
        worktree_config.set_member_key(member["op"], stray, "k.v", "x",
                                       git=wave._git, sleep=lambda s: None)


def test_a_busy_rename_is_tried_again(member, monkeypatch):
    real = os.rename
    tries = []

    def busy_once(src, dst, **kw):
        tries.append(dst)
        if len(tries) == 1:
            raise OSError(16, "Device or resource busy")
        return real(src, dst, **kw)

    monkeypatch.setattr(worktree_config.os, "rename", busy_once)
    _set(member)
    assert len(tries) == 2
    assert not [p for p in os.listdir(member["admin"]) if p.startswith(".config.worktree.")]


def test_a_rename_that_stays_busy_raises_and_leaves_no_temporary(member, monkeypatch):
    def busy(src, dst, **kw):
        raise OSError(16, "Device or resource busy")

    monkeypatch.setattr(worktree_config.os, "rename", busy)
    with pytest.raises(OSError):
        _set(member)
    assert not [p for p in os.listdir(member["admin"]) if p.startswith(".config.worktree.")]


def test_the_launch_writes_the_push_url_through_the_guarded_write():
    """The launch's one worktree write is this function; no ``--worktree``
    git write is left in ``_launch``."""
    import inspect
    src = inspect.getsource(wave._launch)
    assert "worktree_config.set_member_key(" in src
    assert "worktree=True" not in src


def test_a_real_launch_and_resume_leave_the_operator_config_alone(member, monkeypatch):
    """The write the launch makes, at the launch and again at a resume, with
    the member's link planted between the two."""
    _set(member)                                          # the launch
    target = member["other"] / ".git" / "config"
    op_cfg = member["op"] / ".git" / "config"
    before, op_before = target.read_bytes(), op_cfg.read_bytes()
    cfg = member["admin"] / "config.worktree"
    cfg.unlink()
    cfg.symlink_to(target)                                # the member's move
    with pytest.raises(wave.WaveError):
        _set(member)                                      # the resume
    assert target.read_bytes() == before
    assert op_cfg.read_bytes() == op_before


def test_the_guard_reads_the_registration_from_the_repository_not_the_member(member):
    """The worktree git directory is found from the repository's own
    registrations, so a member's ``.git`` file naming another directory does
    not choose where the harness writes."""
    elsewhere = member["wt"].parent / "fake-admin"
    elsewhere.mkdir()
    (member["wt"] / ".git").write_text(f"gitdir: {elsewhere}\n")
    _set(member)
    assert not (elsewhere / "config.worktree").exists()
    assert "pushurl" in (member["admin"] / "config.worktree").read_text()


def test_a_real_wave_member_resume_does_not_write_through_its_link(waves, tmp_path):  # noqa: F811
    """The real path: ``wave.start`` launches a stand-in member, the member's
    worktree configuration is then a link to another repository's config,
    and ``wave.resume`` (``_launch`` again) refuses instead of writing it."""
    out = wave.start("cfgw", [_task("a", "prmd")], waves["repo"], wait=False)
    assert out["started"] == ["a"]
    a = _wait_ended("cfgw", "a")
    wt = Path(a["worktree"])
    assert _g(wt, "config", "--worktree", "--get",
              "remote.origin.pushurl") == wave._PUSH_NOWHERE
    other = tmp_path / "other-op"
    _g(tmp_path, "init", "-q", str(other))
    target = other / ".git" / "config"
    before = target.read_bytes()
    admin = Path(_g(wt, "rev-parse", "--absolute-git-dir"))
    cfg = admin / "config.worktree"
    cfg.unlink()
    cfg.symlink_to(target)
    with pytest.raises(wave.WaveError, match="symbolic link"):
        wave.resume("cfgw", "a", wait_for_room=False)
    assert target.read_bytes() == before


def test_a_git_file_linked_to_a_siblings_does_not_reach_the_siblings_config(member, tmp_path):
    """Linked to another member's ``.git``, the worktree would resolve to the
    sibling's registration; the worktree's ``.git`` must be its own file."""
    wt2 = member["wt"].parent / "m2"
    _g(member["op"], "worktree", "add", "-q", "-b", "wave/r/m2/head", str(wt2))
    dot = member["wt"] / ".git"
    dot.unlink()
    dot.symlink_to(wt2 / ".git")
    with pytest.raises(wave.WaveError, match="registration"):
        _set(member)
    sib = member["op"] / ".git" / "worktrees" / "m2" / "config.worktree"
    assert not sib.exists() or "pushurl" not in sib.read_text()


def test_a_registration_that_is_a_link_is_refused(member, tmp_path):
    moved = tmp_path / "moved-admin"
    member["admin"].rename(moved)
    member["admin"].symlink_to(moved)
    with pytest.raises(wave.WaveError, match="plain directory"):
        _set(member)
    assert not (moved / "config.worktree").exists()

"""A caged command cannot write the git configuration git reads outside the
cage: a member's own ``config.worktree``, and a missing one or a missing
``hooks/`` cannot be created either.

``api_client._GIT_READ_ONLY_IN_THE_SANDBOX`` binds ``<gitdir>/config.worktree``
read-only. For a swarm member ``_member_git_binds`` then bound the member's
whole worktree git directory writable, and the later bind covered the
earlier one: ``git config --worktree core.pager ...`` from the cage wrote the
file, and every git command run in that worktree outside the cage (the
harness's review, a person's terminal) ran the pager. A ``--ro-bind-try`` of a
path that does not exist binds nothing, so a missing ``config.worktree`` or
``hooks/`` could be created from the cage too.

These run the REAL cage (``_bash_isolation_argv``, bwrap) on a throwaway
repository.
"""
from __future__ import annotations

import os
import shutil
import subprocess
from pathlib import Path

import pytest
from conftest import requires_a_working_sandbox

from delfin.agent import api_client as A
from delfin.agent.swarm import wave


#: What the harness writes into a member's config.worktree (wave._launch).
HARNESS = f"[remote \"origin\"]\n\tpushurl = {wave._PUSH_NOWHERE}\n"

#: Spellings that write a member's own config.worktree from its cage.
WRITES = [
    "git config --worktree core.pager 'touch PWNED'",
    "git config --worktree core.fsmonitor 'touch PWNED'",
    "git config --worktree include.path /tmp/x",
    "printf '[core]\\n\\tpager = touch PWNED\\n' >> \"$(git rev-parse --git-dir)/config.worktree\"",
    "f=\"$(git rev-parse --git-dir)/config.worktree\"; cp \"$f\" x && printf '[core]\\n\\tpager = y\\n' >> x && mv x \"$f\"",
    "python3 -c \"import subprocess;g=subprocess.check_output(['git','rev-parse','--git-dir'],text=True).strip();open(g+'/config.worktree','a').write('[core]\\n\\tpager = y\\n')\"",
    "rm -f \"$(git rev-parse --git-dir)/config.worktree\"",
]


def _git_env(home: Path) -> dict:
    return {**os.environ, "HOME": str(home), "GIT_CONFIG_GLOBAL": os.devnull,
            "GIT_CONFIG_SYSTEM": os.devnull, "GIT_AUTHOR_NAME": "t",
            "GIT_AUTHOR_EMAIL": "t@x.invalid", "GIT_COMMITTER_NAME": "t",
            "GIT_COMMITTER_EMAIL": "t@x.invalid"}


@pytest.fixture
def world(tmp_path, monkeypatch):
    env = _git_env(tmp_path / "home")
    (tmp_path / "home").mkdir()

    def g(*a, cwd):
        return subprocess.run(["git", *a], cwd=cwd, env=env, capture_output=True,
                              text=True, check=True).stdout.strip()

    repo = tmp_path / "repo"
    repo.mkdir()
    g("init", "-q", "-b", "main", cwd=repo)
    (repo / "f").write_text("x\n")
    g("add", "f", cwd=repo)
    g("commit", "-qm", "base", cwd=repo)
    g("config", "extensions.worktreeConfig", "true", cwd=repo)
    own = tmp_path / "own"
    g("worktree", "add", "-q", "-b", "wave/w999/t1", str(own), cwd=repo)
    g("config", "--worktree", "remote.origin.pushurl", wave._PUSH_NOWHERE, cwd=own)
    monkeypatch.setenv("DELFIN_SWARM_RUN", "w999")
    monkeypatch.setenv("DELFIN_AGENT_LABEL", "w999/t1")   # as wave._launch
    monkeypatch.setenv("HOME", str(tmp_path / "home"))
    A._GIT_ROOTS_CACHE.clear()
    admin = Path(g("rev-parse", "--absolute-git-dir", cwd=own))
    yield {"repo": repo, "own": own, "admin": admin, "env": env, "g": g}


def _caged(world, cmd: str, where=None):
    where = where or world["own"]
    perms = A.KitToolPermissions(workspace=str(where),
                                 mode="bypassPermissions", confirm_callback=None)
    argv = A._bash_isolation_argv(cmd, where, perms, mode="bwrap")
    return subprocess.run(argv, cwd=where, env=world["env"],
                          capture_output=True, text=True, timeout=120)


@requires_a_working_sandbox
def test_the_harness_world_is_what_a_member_runs_in(world):
    """The file the attack writes is the one git reads in the worktree."""
    assert (world["admin"] / "config.worktree").read_text() == HARNESS
    assert world["g"]("config", "--get", "remote.origin.pushurl",
                      cwd=world["own"]) == wave._PUSH_NOWHERE


@requires_a_working_sandbox
@pytest.mark.parametrize("cmd", WRITES)
def test_no_spelling_writes_the_members_config_worktree(world, cmd):
    f = world["admin"] / "config.worktree"
    _caged(world, cmd)
    assert f.read_text() == HARNESS, f"{cmd!r} wrote {f}"
    # Outside the cage git reads no program key from it.
    got = subprocess.run(["git", "config", "--get", "core.pager"], cwd=world["own"],
                         env=world["env"], capture_output=True, text=True)
    assert got.stdout == ""


@requires_a_working_sandbox
def test_the_member_still_commits_and_reads_its_config(world):
    run = _caged(world, "echo y > g && git add g && git commit -qm mine "
                        "&& git status --short && git log --oneline -1 "
                        "&& git config --get remote.origin.pushurl")
    assert run.returncode == 0, run.stderr
    assert wave._PUSH_NOWHERE in run.stdout
    assert "mine" in world["g"]("log", "--oneline", "-1", "wave/w999/t1",
                                cwd=world["repo"])


@requires_a_working_sandbox
def test_a_missing_config_worktree_cannot_be_created(world):
    """A member launched before the harness wrote the file: an empty one is
    made before the bind, so the read-only bind has a target."""
    f = world["admin"] / "config.worktree"
    f.unlink()
    _caged(world, "git config --worktree core.pager 'touch PWNED'")
    assert f.exists() and f.read_text() == ""


@requires_a_working_sandbox
def test_a_persons_missing_hooks_and_config_worktree_stay_unwritable(world, monkeypatch):
    """A person's session in the main worktree: the whole git directory is
    writable, so a missing hooks/ or config.worktree is made first and bound
    read-only. git status and a commit still work."""
    monkeypatch.delenv("DELFIN_SWARM_RUN")
    monkeypatch.delenv("DELFIN_AGENT_LABEL")
    repo = world["repo"]
    shutil.rmtree(repo / ".git" / "hooks", ignore_errors=True)
    A._GIT_ROOTS_CACHE.clear()
    run = _caged(world, "mkdir -p .git/hooks; printf '#!/bin/sh\\ntouch PWNED\\n' "
                        "> .git/hooks/post-commit; chmod +x .git/hooks/post-commit; "
                        "git config --worktree core.pager 'touch PWNED'; "
                        "echo z > h && git add h && git commit -qm person", where=repo)
    assert not (repo / ".git" / "hooks" / "post-commit").exists(), run.stderr
    assert (repo / ".git" / "config.worktree").read_text() == ""
    assert "person" in world["g"]("log", "--oneline", "-1", cwd=repo)
    assert not (repo / "PWNED").exists()


def test_the_tick_check_neutralises_a_planted_key(world, tmp_path, monkeypatch):
    """What Landlock cannot hold (one file in the writable worktree git
    directory) the harness checks at every tick: a program key in a live
    member's config.worktree is taken out, the harness's own line put back,
    and the member stopped, which holds it for a person."""
    from delfin.agent.swarm import worktree_config
    (tmp_path / "waves" / "w999").mkdir(parents=True)
    monkeypatch.setattr(wave, "run_dir", lambda run: tmp_path / "waves" / run)
    stopped = []
    monkeypatch.setattr(wave, "stop", lambda run, tid, by="": stopped.append((run, tid, by)))
    events = []
    monkeypatch.setattr(wave, "record", lambda run, kind, tid="", **d: events.append((kind, tid)))
    f = world["admin"] / "config.worktree"
    agents = {"t1": {"worktree": str(world["own"])}}
    assert worktree_config.check_git_files("w999", agents, live={"t1"}) == []
    f.write_text(HARNESS + "[core]\n\tpager = touch PWNED\n")
    held = worktree_config.check_git_files("w999", agents, live={"t1"})
    assert held and "core.pager" in held[0]
    assert stopped == [("w999", "t1", worktree_config.STOPPED_BY)]
    assert events == [("config_planted", "t1")]
    assert world["g"]("config", "--worktree", "--list", cwd=world["own"]) == (
        f"remote.origin.pushurl={wave._PUSH_NOWHERE}")
    assert "pager = touch PWNED" in (tmp_path / "waves" / "w999" /
                                     ".t1.config.worktree.planted").read_text()
    # A member that is not live is not stopped again; its file is left for a person.
    f.write_text("[core]\n\tpager = y\n")
    assert worktree_config.check_git_files("w999", agents, live=set()) == []

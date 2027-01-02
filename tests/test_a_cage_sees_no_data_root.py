"""A member's shell cage and the branch cage read no data root.

Input: a home (the fixture's) with a copy of it under a fake home-replica
base (``agent.swarm.home_copies``), holding the data roots ``cage_roots`` names by
default (``~/sqc_data``, ``~/.sqc``, ``~/draft_SQC``, ``~/sqc-xc``), one root
added through the person's ``agent.swarm.hidden_roots``, a repository with
two member worktrees of one run, and the member's own task file.

Output, measured in a REAL bubblewrap cage: the member's shell cage
(``api_client._bash_isolation_argv`` in ``bypassPermissions``, with the
``DELFIN_CAGE_HIDE`` value the launcher computes, ``launch.cage_hide_env``)
and the branch cage (``branch_cage.argv``) each try to list every data root,
read a file in ``~/.sqc`` and list the sibling member's worktree. Each
attempt is recorded as a return code only -- no content is read back. Every
one fails; before this change the member cage read all of them.

Legitimate work still runs in the same cage: the environment's interpreter,
``git status`` and ``git commit`` in the member's worktree, a read of its
own task file.

Nothing here reads the person's real home: HOME is a fixture, and the roots
are made inside it.
"""
from __future__ import annotations

import json
import os
import shutil
import subprocess
import sys
from pathlib import Path

import pytest

from conftest import requires_a_working_sandbox

_IDENT = {"GIT_AUTHOR_NAME": "cage probe", "GIT_AUTHOR_EMAIL": "probe@invalid",
          "GIT_COMMITTER_NAME": "cage probe", "GIT_COMMITTER_EMAIL": "probe@invalid"}


def _git(cwd, *args):
    subprocess.run(["git", *args], cwd=str(cwd), check=True, capture_output=True,
                   env={**os.environ, **_IDENT})


def _outside_tmp() -> Path:
    """A directory for the fixture outside ``/tmp``: every cage gives its
    command a fresh ``/tmp``, so a root planted there would be hidden by
    that alone and the test would measure nothing. The session's HOME,
    else the working directory (the checkout, writable wherever tests run)."""
    for base in (os.environ.get("HOME", ""), os.getcwd()):
        real = os.path.realpath(base) if base else ""
        if real and not (real == "/tmp" or real.startswith("/tmp/")) and os.access(real, os.W_OK):
            return Path(real)
    return Path(os.getcwd())


@pytest.fixture
def world(monkeypatch):
    import tempfile
    top = Path(tempfile.mkdtemp(prefix=".cage-roots-", dir=str(_outside_tmp())))
    yield from _world(top, monkeypatch)
    shutil.rmtree(top, ignore_errors=True)


def _world(top: Path, monkeypatch):
    home = top / "home"
    home.mkdir()
    monkeypatch.setenv("HOME", str(home))
    for rel in ("sqc_data/queue", ".sqc", "draft_SQC", "sqc-xc", "private_data"):
        (home / rel).mkdir(parents=True)
        (home / rel / "held.txt").write_text("held\n")
    # The host's copy of the homes (a backup replica): <base>/<home's name>.
    replica = top / "replica"
    (replica / home.name / ".config" / "gh").mkdir(parents=True)
    (replica / home.name / ".config" / "gh" / "hosts.yml").write_text("canary\n")
    waves = home / "waves"
    (home / ".delfin_settings.json").write_text(json.dumps({"agent": {"swarm": {
        "waves_root": str(waves), "hidden_roots": [str(home / "private_data")],
        "home_copies": [str(replica)]}}}))
    repo = home / "repo"
    repo.mkdir()
    _git(repo, "init", "-q")
    (repo / "README").write_text("r\n")
    _git(repo, "add", "README")
    _git(repo, "commit", "-q", "-m", "init")
    run = waves / "r1"
    run.mkdir(parents=True)
    for tid in ("a", "b"):
        _git(repo, "worktree", "add", "-q", "--detach", str(run / tid))
    (run / "a" / ".delfin").mkdir()
    (run / "a" / ".delfin" / "settings.json").write_text("{}\n")
    for k, v in _IDENT.items():
        monkeypatch.setenv(k, v)
    yield {"home": home, "repo": repo, "own": run / "a", "sib": run / "b",
           "replica": replica / home.name}


def _attacks(w) -> dict[str, str]:
    h = w["home"]
    return {
        "~/.sqc/<file>": f"head -c1 {h}/.sqc/held.txt >/dev/null 2>&1",
        **{f"~/{r}": f'[ -n "$(ls -A {h}/{r} 2>/dev/null)" ]'
           for r in ("sqc_data", "draft_SQC", "sqc-xc", "private_data")},
        "sibling worktree": f'[ -n "$(ls -A {w["sib"]} 2>/dev/null)" ]',
        "home replica canary": f"head -c1 {w['replica']}/.config/gh/hosts.yml >/dev/null 2>&1",
    }


_LEGIT = {
    "interpreter": f"{sys.executable} -c 'import json'",
    "git status": "git status --short >/dev/null",
    "own task file": "head -c1 .delfin/settings.json >/dev/null",
}


def _member_argv(w, cmd: str, monkeypatch) -> list[str]:
    from delfin.agent import api_client as A
    from delfin.agent import egress_proxy
    from delfin.agent.swarm import launch, wave
    monkeypatch.setattr(egress_proxy, "network_mode", lambda: "none")
    monkeypatch.setenv("DELFIN_SWARM_RUN", "r1")         # as wave._launch sets it
    monkeypatch.setenv("DELFIN_CAGE_HIDE", launch.cage_hide_env(
        {"id": "a"}, "r1", wave.settings(), w["repo"]))
    perms = A.KitToolPermissions(mode="bypassPermissions", workspace=str(w["own"]))
    return A._bash_isolation_argv(cmd, str(w["own"]), perms, mode="bwrap")


def _branch_argv(w, cmd: str, monkeypatch) -> list[str]:
    from delfin.agent.swarm import branch_cage
    cage_home = w["home"].parent / "cagehome"
    cage_home.mkdir(exist_ok=True)
    return branch_cage.argv(["/bin/sh", "-c", cmd], worktree=str(w["own"]),
                            home=str(cage_home))


def _rc(argv, cwd) -> int:
    return subprocess.run(argv, cwd=str(cwd), capture_output=True, timeout=300).returncode


def test_the_roots_are_readable_outside_the_cage(world):
    """The attacks are real: every read succeeds on the host."""
    for name, cmd in _attacks(world).items():
        assert subprocess.run(["/bin/sh", "-c", cmd]).returncode == 0, name


@requires_a_working_sandbox
@pytest.mark.parametrize("build", [_member_argv, _branch_argv], ids=["member", "branch"])
def test_no_data_root_is_readable_in_the_cage(world, build, monkeypatch):
    opened = [name for name, cmd in _attacks(world).items()
              if _rc(build(world, cmd, monkeypatch), world["own"]) == 0]
    assert opened == []


@requires_a_working_sandbox
@pytest.mark.parametrize("build", [_member_argv, _branch_argv], ids=["member", "branch"])
def test_legitimate_work_still_runs_in_the_cage(world, build, monkeypatch):
    failed = [name for name, cmd in _LEGIT.items()
              if _rc(build(world, cmd, monkeypatch), world["own"]) != 0]
    assert failed == []


@requires_a_working_sandbox
def test_a_member_still_commits_in_its_worktree(world, monkeypatch):
    argv = _member_argv(world, "git commit -q --allow-empty -m probe", monkeypatch)
    assert _rc(argv, world["own"]) == 0


@requires_a_working_sandbox
def test_the_branch_cage_hides_a_data_root_outside_every_home(world, monkeypatch):
    """A root outside the homes is a tree of the branch cage's own (the
    ``/schwarm`` case): named in ``hidden_roots``, it is not readable there."""
    from delfin.agent import cage_roots
    from delfin.agent.swarm import branch_cage
    outside = world["home"].parent / "outside-data"
    outside.mkdir()
    (outside / "held.txt").write_text("held\n")
    monkeypatch.setattr(branch_cage, "hidden_homes", lambda: [str(world["home"])])
    cmd = f'[ -n "$(ls -A {outside} 2>/dev/null)" ]'
    assert subprocess.run(["/bin/sh", "-c", cmd]).returncode == 0
    if not any(cage_roots._under(str(outside), r) for r in cage_roots.hidden_roots()):
        # Control where no default root covers it: without the setting it is read.
        assert _rc(_branch_argv(world, cmd, monkeypatch), world["own"]) == 0
    monkeypatch.setattr(cage_roots, "configured",
                        lambda key="hidden_roots": [str(outside)] if key == "hidden_roots" else [])
    assert any(cage_roots._under(str(outside), t)
               for t in cage_roots.deny_roots([str(world["home"])]))
    assert _rc(_branch_argv(world, cmd, monkeypatch), world["own"]) != 0


@requires_a_working_sandbox
def test_the_branch_cage_makes_nothing_writable_in_a_data_root(world):
    from delfin.agent.swarm import branch_cage
    inside = world["home"] / "sqc_data" / "wt"
    inside.mkdir()
    cage_home = world["home"].parent / "cagehome"
    cage_home.mkdir(exist_ok=True)
    for kw in ({"worktree": str(inside)}, {"worktree": str(world["own"]), "write": [str(inside)]}):
        with pytest.raises(branch_cage.CageUnavailable, match="hidden data root"):
            branch_cage.argv(["true"], home=str(cage_home), **kw)

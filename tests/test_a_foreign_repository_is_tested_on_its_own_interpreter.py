"""A wave's repository that is not DELFIN runs its tests on its own interpreter.

The land gate ran every repository's tests on one interpreter
(``agent.swarm.test_python``, ``land.PYCI``). A wave on another project whose
tests import that project's own environment then measured nothing: pytest
could not import the project, the branch's run was red or no verdict at all,
and the land-test reported "pytest exited 4, which is not a finished run".

``agent.swarm.test_python_by_repo`` maps a repository path to its
interpreter, and ``land.test_python(wt, run)`` resolves a member worktree to the
run's repository and answers that interpreter, or ``PYCI`` for any repository the
mapping does not name, DELFIN's own included.

The second interpreter here is a wrapper script around this interpreter that
puts a directory holding ``foreign_only_lib`` on ``PYTHONPATH``: the module
can be imported under it and under no other. The fake repository's test
imports it. Driven through ``land.test_duty`` -- the lander's test phase --
with the cage replaced by a plain subprocess, because the interpreter choice
is under test here and the cage has its own suites.
"""
from __future__ import annotations

import os
import stat
import subprocess
import sys
from pathlib import Path

import pytest

from delfin.agent.swarm import land

_TEST = ("import foreign_only_lib\n\n\n"
         "def test_the_project_module_imports():\n"
         "    assert foreign_only_lib.VALUE == 42\n")


def _git(*args, cwd):
    r = subprocess.run(["git", *args], cwd=cwd, capture_output=True, text=True)
    assert r.returncode == 0, r.stderr
    return r.stdout.strip()


@pytest.fixture
def foreign(tmp_path, monkeypatch):
    for k, v in {"GIT_AUTHOR_NAME": "person", "GIT_AUTHOR_EMAIL": "person@example.org",
                 "GIT_COMMITTER_NAME": "person",
                 "GIT_COMMITTER_EMAIL": "person@example.org",
                 "GIT_CONFIG_GLOBAL": str(tmp_path / "gitconfig")}.items():
        monkeypatch.setenv(k, v)
    # The second environment: a module only its interpreter can import.
    site = tmp_path / "env2" / "site"
    site.mkdir(parents=True)
    (site / "foreign_only_lib.py").write_text("VALUE = 42\n")
    py2 = tmp_path / "env2" / "bin" / "python"
    py2.parent.mkdir()
    py2.write_text("#!/bin/sh\n"
                   f'PYTHONPATH="{site}${{PYTHONPATH:+:$PYTHONPATH}}" '
                   f'exec "{sys.executable}" "$@"\n')
    py2.chmod(py2.stat().st_mode | stat.S_IXUSR)
    # The project's repository, and a member's linked worktree of it.
    repo = tmp_path / "project"
    (repo / "tests").mkdir(parents=True)
    _git("init", "-q", "-b", "main", cwd=repo)
    (repo / "README").write_text("a project\n")
    _git("add", "README", cwd=repo)
    _git("commit", "-qm", "base", cwd=repo)
    base = _git("rev-parse", "HEAD", cwd=repo)
    wt = tmp_path / "member"
    _git("worktree", "add", "-q", "-b", "wave/w1/p1", str(wt), "main", cwd=repo)
    (wt / "tests").mkdir(exist_ok=True)
    (wt / "tests" / "test_project.py").write_text(_TEST)
    _git("add", "tests/test_project.py", cwd=wt)
    _git("commit", "-qm", "add a test", cwd=wt)

    def uncaged(cmd, tree, *, env=None, timeout=1800, write=()):
        return subprocess.run(list(cmd), cwd=str(tree), capture_output=True, text=True,
                              timeout=timeout, env={**os.environ, **(env or {})})

    monkeypatch.setattr(land, "run_branch_code", uncaged)
    # The repository is the run's (``landcheck.operator_repo``), never the one
    # the member's worktree names: run "proj" is the project's, "own" DELFIN's.
    from delfin.agent.swarm import wave
    delfin_repo = Path(land.__file__).resolve().parents[3]
    monkeypatch.setattr(wave, "load_state", lambda run: {
        "proj": {"repo": str(repo)}, "own": {"repo": str(delfin_repo)}}.get(run, {}))
    return {"repo": repo, "wt": wt, "base": base, "py2": py2}


def test_the_project_interpreter_is_answered_for_its_worktree(foreign, monkeypatch):
    monkeypatch.setitem(land._S, "test_python_by_repo",
                        {str(foreign["repo"]): str(foreign["py2"])})
    assert land.test_python(foreign["wt"], "proj") == str(foreign["py2"])
    assert land.test_python(foreign["repo"], "proj") == str(foreign["py2"])


def test_a_repository_the_mapping_does_not_name_keeps_pyci(foreign, monkeypatch):
    monkeypatch.setitem(land._S, "test_python_by_repo",
                        {str(foreign["repo"]): str(foreign["py2"])})
    assert land.test_python(foreign["wt"], "own") == land.PYCI
    monkeypatch.setitem(land._S, "test_python_by_repo", {})
    assert land.test_python(foreign["wt"], "proj") == land.PYCI


def test_the_land_test_measures_the_project_on_its_interpreter(foreign, monkeypatch):
    monkeypatch.setitem(land._S, "test_python_by_repo",
                        {str(foreign["repo"]): str(foreign["py2"])})
    got = land.test_duty(foreign["wt"], "main", run="proj",
                         resolved={"sha": foreign["base"]})
    assert got["tests"] == ["tests/test_project.py"], got
    assert got["ok"] is True and got["own"] == [], got

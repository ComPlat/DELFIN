"""A repository's land tests get the variables configured for it, and no other's do.

A project's tests may need a variable naming a tool (the path of a binary the
project drives). The cage the land gate runs a branch's tests in passes an
allow-list of variables (``branch_cage.scrub_env``) and hides every home
directory and /tmp, so such a test could not be run green by the gate. A
global change (the variable in the harness's environment, the tool on PATH)
would also reach DELFIN's own land tests, whose optional-tool checks then
differ from CI.

``agent.swarm.test_env_by_repo`` maps a repository path to ``{VAR: value}``.
``land.test_cage(wt)`` resolves a worktree to its repository the way
``test_python`` does (``land_routes._by_repo``) and answers the variables and
the paths to bind read-only; every land-test pytest call that runs on
``test_python(wt)`` passes them on. A name that would weaken the cage or the
interpreter is refused before anything runs.

Driven through ``land.test_duty`` with the REAL cage (skipped where no cage
can be built): the variable is asserted inside the caged pytest itself.
"""
from __future__ import annotations

import ast
import subprocess
import sys
from pathlib import Path

import pytest

from delfin.agent.swarm import branch_cage, land

_SEES = ("import os\n\n\n"
         "def test_the_variable_is_set():\n"
         "    assert os.environ.get('SQC_MODE') == 'fast'\n")
_READS = ("import os\n\n\n"
          "def test_the_named_file_is_readable():\n"
          "    with open(os.environ['SQC_TBLITE']) as fh:\n"
          "        assert fh.read() == '#!/bin/sh\\necho tool\\n'\n")
_BLIND = ("import os\n\n\n"
          "def test_no_variable_of_another_repository():\n"
          "    assert 'SQC_MODE' not in os.environ\n"
          "    assert 'SQC_TBLITE' not in os.environ\n")

needs_cage = pytest.mark.skipif(not branch_cage.available()[0],
                                reason="no cage can be built on this host")


def _git(*args, cwd):
    r = subprocess.run(["git", *args], cwd=cwd, capture_output=True, text=True)
    assert r.returncode == 0, r.stderr
    return r.stdout.strip()


def _member(tmp_path: Path, name: str, test: str) -> dict:
    """A repository and a member's linked worktree of it adding ``test``."""
    repo = tmp_path / name
    repo.mkdir()
    _git("init", "-q", "-b", "main", cwd=repo)
    (repo / "README").write_text("a project\n")
    _git("add", "README", cwd=repo)
    _git("commit", "-qm", "base", cwd=repo)
    base = _git("rev-parse", "HEAD", cwd=repo)
    wt = tmp_path / f"{name}-member"
    _git("worktree", "add", "-q", "-b", "wave/w1/p1", str(wt), "main", cwd=repo)
    (wt / "tests").mkdir()
    (wt / "tests" / "test_env.py").write_text(test)
    _git("add", "tests/test_env.py", cwd=wt)
    _git("commit", "-qm", "add a test", cwd=wt)
    return {"repo": repo, "wt": wt, "base": base}


@pytest.fixture
def setup(tmp_path, monkeypatch):
    for k, v in {"GIT_AUTHOR_NAME": "person", "GIT_AUTHOR_EMAIL": "person@example.org",
                 "GIT_COMMITTER_NAME": "person",
                 "GIT_COMMITTER_EMAIL": "person@example.org",
                 "GIT_CONFIG_GLOBAL": str(tmp_path / "gitconfig")}.items():
        monkeypatch.setenv(k, v)
    monkeypatch.setattr(land, "PYCI", sys.executable)
    monkeypatch.setitem(land._S, "test_python_by_repo", {})
    tool = tmp_path / "tools" / "tblite"
    tool.parent.mkdir()
    tool.write_text("#!/bin/sh\necho tool\n")
    tool.chmod(0o755)
    return {"tmp": tmp_path, "tool": tool}


def _configure(monkeypatch, repo: Path, env: dict) -> None:
    monkeypatch.setitem(land._S, "test_env_by_repo", {str(repo): env})


def _duty(m: dict) -> dict:
    return land.test_duty(m["wt"], "main", resolved={"sha": m["base"]})


@needs_cage
def test_the_configured_repository_sees_its_variable_in_the_cage(setup, monkeypatch):
    m = _member(setup["tmp"], "project", _SEES)
    _configure(monkeypatch, m["repo"], {"SQC_MODE": "fast"})
    got = _duty(m)
    assert got["ok"] is True and got["own"] == [], got


@needs_cage
def test_another_repository_does_not_see_it(setup, monkeypatch):
    configured = _member(setup["tmp"], "project", _SEES)
    other = _member(setup["tmp"], "delfin", _BLIND)
    _configure(monkeypatch, configured["repo"],
               {"SQC_MODE": "fast", "SQC_TBLITE": str(setup["tool"])})
    # Not even through the harness's own environment.
    monkeypatch.setenv("SQC_MODE", "fast")
    assert land.test_cage(other["wt"]) == {}
    assert land.test_cage(configured["wt"])["env"]["SQC_MODE"] == "fast"
    got = _duty(other)
    assert got["ok"] is True and got["own"] == [], got


@needs_cage
def test_an_absolute_path_value_is_readable_in_the_cage(setup, monkeypatch):
    m = _member(setup["tmp"], "project", _READS)
    _configure(monkeypatch, m["repo"], {"SQC_TBLITE": str(setup["tool"])})
    got = _duty(m)
    assert got["ok"] is True and got["own"] == [], got


@pytest.mark.parametrize("name", [
    "PATH", "PYTHONPATH", "PYTHONHOME", "LD_PRELOAD", "LD_LIBRARY_PATH", "HOME",
    "XDG_CONFIG_HOME", "GIT_DIR", "BASH_ENV", "ENV", "TMPDIR", "KIT_API_KEY",
    "GH_TOKEN", "MY_SECRET", "DB_PASSWORD", "SSH_AUTH_SOCK", "lower", "1BAD", "A-B",
])
def test_a_name_that_weakens_the_cage_is_refused(setup, monkeypatch, name):
    m = _member(setup["tmp"], "project", _SEES)
    _configure(monkeypatch, m["repo"], {"SQC_MODE": "fast", name: "x"})
    with pytest.raises(branch_cage.CageUnavailable, match="test_env_by_repo"):
        land.test_cage(m["wt"])
    # Before anything runs: the duty raises rather than running the tests.
    with pytest.raises(branch_cage.CageUnavailable):
        _duty(m)


@pytest.mark.parametrize("env", [
    {"SQC_MODE": 3}, {"SQC_MODE": None}, {"SQC_MODE": "a\0b"},
    {"SQC_TBLITE": "/nonexistent/path/to/a/tool"}, ["SQC_MODE"],
])
def test_a_value_that_is_not_a_usable_string_is_refused(setup, monkeypatch, env):
    m = _member(setup["tmp"], "project", _SEES)
    monkeypatch.setitem(land._S, "test_env_by_repo", {str(m["repo"]): env})
    with pytest.raises(branch_cage.CageUnavailable, match="test_env_by_repo"):
        land.test_cage(m["wt"])


def test_every_land_test_on_the_repository_interpreter_gets_its_variables():
    """Each call of ``test_python(wt)`` in the land modules sits in a
    statement that also passes ``test_cage(wt)``: a pytest run on the
    repository's interpreter without its variables is the defect."""
    root = Path(land.__file__).resolve().parent
    seen = 0
    for name in ("land.py", "landcheck.py", "patch_coverage.py"):
        src = (root / name).read_text()
        tree = ast.parse(src)
        parent = {c: p for p in ast.walk(tree) for c in ast.iter_child_nodes(p)}
        for node in ast.walk(tree):
            if not (isinstance(node, ast.Call) and (
                    getattr(node.func, "id", "") == "test_python"
                    or getattr(node.func, "attr", "") == "test_python")):
                continue
            up = node
            while not isinstance(parent[up], ast.stmt):
                up = parent[up]
            stmt = parent[up]
            scope = up if isinstance(stmt, ast.For) and up is stmt.iter else stmt
            seg = ast.get_source_segment(src, scope) or ""
            assert "test_cage(wt)" in seg, f"{name}:{node.lineno} runs without test_cage"
            seen += 1
    assert seen >= 7, seen

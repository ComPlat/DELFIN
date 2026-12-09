"""A top-level product module is selected by its path, never by its bare word.

``delfin/cli.py`` trimmed to the bare word ``cli``, which appears in prose
("what the cli does") and in other packages' own ``cli`` modules
(``delfin.lab.cli``, ``delfin.messenger``). On this tree 1789 of 3696 test
modules contain it, so a bundle touching ``delfin/cli.py`` selected 1808 files
and the duty spent its budget without measuring anything.

One test, both directions: the loose matches must go AND the genuine importer
must stay. The second half is what fails a fix that narrows too far, and it is
an assertion inside the red test rather than a test of its own, so there is no
case here that is green on the base for the wrong reason.

Red on the base: the base selects ``test_prose.py``, which only says the word.
"""

from __future__ import annotations

import os
import subprocess
from pathlib import Path

from delfin.agent.swarm import land

_ENV = {
    "GIT_AUTHOR_NAME": "person",
    "GIT_AUTHOR_EMAIL": "person@example.org",
    "GIT_COMMITTER_NAME": "person",
    "GIT_COMMITTER_EMAIL": "person@example.org",
}


def _git(*args: str, cwd: Path, home: Path) -> None:
    env = {**_ENV, "HOME": str(home), "PATH": os.environ["PATH"]}
    subprocess.run(["git", *args], cwd=cwd, env=env, check=True,
                   capture_output=True, text=True)


def _tree(tmp_path: Path) -> Path:
    """A member worktree whose ONE product module is top-level."""
    wt = tmp_path / "wt"
    (wt / "delfin").mkdir(parents=True)
    (wt / "tests").mkdir()
    (wt / "scratch").mkdir()
    (wt / "scratch" / ".gitignore").write_text("*\n")
    (wt / "delfin" / "cli.py").write_text("VALUE = 1\n")
    # Prose only: the word, not the module.
    (wt / "tests" / "test_prose.py").write_text(
        '"""Explain what the cli does."""\n\n'
        "def test_prose():\n    assert True\n")
    # A DIFFERENT package's own cli -- not delfin.cli.
    (wt / "tests" / "test_other_cli.py").write_text(
        "def test_other():\n    from delfin.lab import cli\n"
        "    assert cli is not None\n")
    # The genuine consumer, importing the changed module by its dotted path.
    (wt / "tests" / "test_imports_it.py").write_text(
        "from delfin.cli import VALUE\n\n"
        "def test_imports():\n    assert VALUE == 1\n")
    _git("init", "-q", "-b", "main", cwd=wt, home=tmp_path)
    _git("add", "-A", cwd=wt, home=tmp_path)
    _git("commit", "-qm", "base", cwd=wt, home=tmp_path)
    _git("update-ref", "refs/remotes/origin/main", "HEAD", cwd=wt, home=tmp_path)
    (wt / "delfin" / "cli.py").write_text("VALUE = 2\n")
    _git("commit", "-qam", "change the top-level cli", cwd=wt, home=tmp_path)
    return wt


def test_a_top_level_module_is_selected_by_its_path_not_its_bare_word(tmp_path):
    """Fails on the base because it selects a suite that only says the word;
    fails a too-narrow fix because the genuine importer must still be there."""
    got, why = land.consuming_tests(_tree(tmp_path), "origin/main")
    assert why == "", why
    assert "tests/test_prose.py" not in got, got
    assert "tests/test_other_cli.py" not in got, got
    assert "tests/test_imports_it.py" in got, got

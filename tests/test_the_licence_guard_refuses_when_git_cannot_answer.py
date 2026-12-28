"""A git that cannot answer refuses; it does not read as "nothing to check".

``_git()`` returned ``subprocess.run(...).stdout`` and never looked at the
exit status, so in a directory that is not a repository (a tree deployed by
``git archive``/tar, or git missing) ``git ls-files`` and ``git diff --cached``
exited 128 with empty stdout, ``tracked_text_files()``/``staged_files()``
returned an empty list and both ``--package`` and ``--staged`` printed
"CLEAN" and exited 0.

Input: a throwaway directory under ``tmp_path`` with no repository above it
(``GIT_CEILING_DIRECTORIES``), and a throwaway repository as the control.
Driven through ``scripts/license_guard.py``.  Output: exit code and stdout.
"""
from __future__ import annotations

import os
import subprocess
import sys
from pathlib import Path

SCRIPT = Path(__file__).resolve().parents[1] / "scripts" / "license_guard.py"


def _env(root: Path) -> dict:
    """A git environment that cannot reach this checkout or the user's config."""
    return dict(
        os.environ,
        GIT_CEILING_DIRECTORIES=str(root),
        HOME=str(root),
        GIT_CONFIG_NOSYSTEM="1",
        GIT_CONFIG_GLOBAL=os.devnull,
        GIT_AUTHOR_NAME="t",
        GIT_AUTHOR_EMAIL="t@invalid",
        GIT_COMMITTER_NAME="t",
        GIT_COMMITTER_EMAIL="t@invalid",
    )


def _run(cwd: Path, *flags: str) -> subprocess.CompletedProcess:
    return subprocess.run([sys.executable, str(SCRIPT), *flags], cwd=str(cwd),
                          capture_output=True, text=True, env=_env(cwd.parent))


def _outside_a_repository(tmp_path: Path) -> Path:
    plain = tmp_path / "plain"
    plain.mkdir()
    return plain


def _repository(tmp_path: Path) -> Path:
    repo = tmp_path / "repo"
    repo.mkdir()
    env = _env(tmp_path)
    for args in (("init", "-q"), ("config", "user.email", "t@invalid"),
                 ("config", "user.name", "t")):
        assert subprocess.run(["git", *args], cwd=str(repo), capture_output=True,
                              text=True, env=env).returncode == 0
    (repo / "note.txt").write_text("a tracked note\n", encoding="utf-8")
    assert subprocess.run(["git", "add", "note.txt"], cwd=str(repo),
                          capture_output=True, text=True,
                          env=env).returncode == 0
    assert subprocess.run(["git", "commit", "-qm", "one"], cwd=str(repo),
                          capture_output=True, text=True,
                          env=env).returncode == 0
    return repo


def test_the_package_audit_refuses_when_git_cannot_answer(tmp_path):
    out = _run(_outside_a_repository(tmp_path), "--package")
    assert out.returncode == 1, out.stdout + out.stderr
    assert "git" in out.stdout.lower()
    assert "LICENSE GUARD: clean" not in out.stdout


def test_the_staged_audit_refuses_when_git_cannot_answer(tmp_path):
    out = _run(_outside_a_repository(tmp_path), "--staged")
    assert out.returncode == 1, out.stdout + out.stderr
    assert "git" in out.stdout.lower()
    assert "LICENSE GUARD: clean" not in out.stdout


def test_a_repository_where_git_answers_is_still_clean(tmp_path):
    out = _run(_repository(tmp_path), "--package")
    assert out.returncode == 0, out.stdout + out.stderr
    assert "LICENSE GUARD: clean" in out.stdout


def test_a_machine_without_git_refuses_the_package_audit(tmp_path):
    """git itself cannot be started: an empty PATH is the same empty listing."""
    repo = _repository(tmp_path)
    env = dict(_env(tmp_path), PATH=str(tmp_path / "empty-bin"))
    (tmp_path / "empty-bin").mkdir()
    out = subprocess.run([sys.executable, str(SCRIPT), "--package"],
                         cwd=str(repo), capture_output=True, text=True, env=env)
    assert out.returncode == 1, out.stdout + out.stderr
    assert "git" in out.stdout.lower()
    assert "LICENSE GUARD: clean" not in out.stdout


def test_a_staged_entry_whose_content_git_cannot_show_is_refused(tmp_path):
    """A staged gitlink has no blob: scanning '' for it is not a scan."""
    repo = _repository(tmp_path)
    env = _env(tmp_path)
    zero = "1" * 40
    assert subprocess.run(
        ["git", "update-index", "--add", "--cacheinfo", "160000", zero, "sub"],
        cwd=str(repo), capture_output=True, text=True, env=env).returncode == 0
    out = _run(repo, "--staged")
    assert out.returncode == 1, out.stdout + out.stderr
    assert "sub" in out.stdout
    assert "LICENSE GUARD: clean" not in out.stdout

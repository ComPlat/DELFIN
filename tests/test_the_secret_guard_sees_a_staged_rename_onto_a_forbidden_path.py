"""A staged rename onto a forbidden path is refused by secret_guard --staged.

``git mv note.txt data.gbw`` is recorded by git as a rename (R100), and
``git diff --cached --name-only --diff-filter=ACM`` leaves it out: a rename
is neither Added, Copied nor Modified, so the pre-commit hook scanned neither
the destination path nor the renamed content and the commit passed. The
--diff-filter=ACMRC -z -C shape is the one scripts/license_guard.py:450
already uses. Input: a throwaway git repository under ``tmp_path``, driven
through the script's own CLI (``scripts/secret_guard.py --staged``); never
this checkout's index. Output: exit code and stdout of the CLI.
"""
from __future__ import annotations

import os
import subprocess
import sys
from pathlib import Path

SCRIPT = Path(__file__).resolve().parents[1] / "scripts" / "secret_guard.py"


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


def _git(repo: Path, *args: str) -> subprocess.CompletedProcess:
    return subprocess.run(["git", *args], cwd=str(repo), capture_output=True,
                          text=True, env=_env(repo.parent))


def _run(repo: Path, *flags: str) -> subprocess.CompletedProcess:
    return subprocess.run([sys.executable, str(SCRIPT), *flags], cwd=str(repo),
                          capture_output=True, text=True, env=_env(repo.parent))


def _repo(tmp_path: Path) -> Path:
    repo = tmp_path / "repo"
    repo.mkdir()
    assert _git(repo, "init", "-q").returncode == 0
    (repo / "note.txt").write_text("a tracked note\n", encoding="utf-8")
    assert _git(repo, "add", "note.txt").returncode == 0
    assert _git(repo, "commit", "-qm", "one").returncode == 0
    return repo


def test_a_staged_rename_onto_a_forbidden_path_is_refused(tmp_path):
    repo = _repo(tmp_path)
    # .env matches the guard's own _SECRET_PATH_RE (a credential store by
    # name); data.gbw is license_guard's forbidden path, not this guard's.
    assert _git(repo, "mv", "note.txt", ".env").returncode == 0
    out = _run(repo, "--staged")
    assert out.returncode == 1, out.stdout + out.stderr
    assert ".env" in out.stdout


def test_a_staged_rename_to_a_plain_name_is_clean(tmp_path):
    # Control: the same rename to an allowed name passes clean on base and
    # branch -- the guard fires on the destination path, not the rename.
    repo = _repo(tmp_path)
    assert _git(repo, "mv", "note.txt", "note2.txt").returncode == 0
    out = _run(repo, "--staged")
    assert out.returncode == 0, out.stdout + out.stderr
    assert "BLOCKED" not in out.stdout
    assert "note2.txt" not in out.stdout  # a clean rename is not printed


def test_a_staged_add_is_still_refused(tmp_path):
    # Control: the ordinary ACM case keeps working after the filter changed.
    repo = _repo(tmp_path)
    (repo / ".env.dev").write_text("a tracked note\n", encoding="utf-8")
    assert _git(repo, "add", ".env.dev").returncode == 0
    out = _run(repo, "--staged")
    assert out.returncode == 1, out.stdout + out.stderr
    assert ".env.dev" in out.stdout
    assert "BLOCKED" in out.stdout  # the banner still names the block

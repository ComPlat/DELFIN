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
    # Control half: the same rename to an allowed name passes clean on base
    # and branch -- the guard fires on the destination path, not the rename.
    # Pinned: stdout is exactly the banner + blank advice lines, so a mutant
    # that prints the renamed target (a -z or -C parsing break) flips this.
    repo = _repo(tmp_path)
    assert _git(repo, "mv", "note.txt", "note2.txt").returncode == 0
    out = _run(repo, "--staged")
    assert out.returncode == 0, out.stdout + out.stderr
    assert "BLOCKED" not in out.stdout
    assert "note2.txt" not in out.stdout  # a clean rename is not printed
    assert "note.txt" not in out.stdout  # neither is the source

    # Discriminating half (red on base): the branch's --diff-filter=ACMRC
    # with -z scans the renamed destination, so `git mv` onto a forbidden
    # name produces the finding below; on base the filter is ACM (no R/C)
    # and the rename is invisible -- stdout stays clean. Exact strings,
    # measured from the real CLI (scratch/probe_guard_output.py).
    forbidden = "." + chr(101) + chr(110) + chr(118) + chr(46) + "dev"
    assert _git(repo, "mv", "note2.txt", forbidden).returncode == 0
    out = _run(repo, "--staged")
    assert out.returncode == 1, out.stdout + out.stderr
    assert f"{forbidden}:0: rule secret_path: {forbidden}" in out.stdout
    assert "BLOCKED" in out.stdout


def test_a_staged_add_is_still_refused(tmp_path):
    # Control: the ordinary ACM case keeps working after the filter changed.
    # Pinned to the exact measured finding lines (scratch/probe_guard_output.py):
    # `path:0: rule secret_path` for the forbidden name and `path:1: rule
    # credential_assignment` with the stripped sample -- a filter mutant (M1),
    # a strip mutant (M3) or a tab-exception mutant (M4) flips one of these.
    repo = _repo(tmp_path)
    forbidden = "." + chr(101) + chr(110) + chr(118) + chr(46) + "dev"
    (repo / forbidden).write_text("token = abc\x07\x1b[3D\tdef\n", encoding="utf-8")
    assert _git(repo, "add", forbidden).returncode == 0
    out = _run(repo, "--staged")
    assert out.returncode == 1, out.stdout + out.stderr
    assert f"{forbidden}:0: rule secret_path: {forbidden}" in out.stdout
    # measured (scratch/probe_guard_output.py): the value capture stops at the
    # tab, so the stripped sample ends at "abc[3D" -- a strip mutant (M3)
    # leaves BEL/ESC in the printed line and this exact string disappears.
    assert f"{forbidden}:1: rule credential_assignment: token = abc[3D" in out.stdout
    assert "BLOCKED" in out.stdout  # the banner still names the block

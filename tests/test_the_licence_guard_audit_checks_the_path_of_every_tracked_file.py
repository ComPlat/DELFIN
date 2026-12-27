"""The --package audit refuses a git-tracked forbidden PATH.

``run_package()`` walked ``tracked_text_files()`` and scanned CONTENT only:
it never called ``check_path()``, although ``run_staged()`` and
``run_paths()`` both do.  A committed ``data/sample.gbw`` or
``reports/ccdc_fragment_index_v3.json`` whose content carries no QM
signature and no forbidden string was therefore reported ``clean``.

Input: a throwaway git repository under ``tmp_path`` holding two committed
forbidden paths with plain content.  Driven through ``scripts/license_guard.py
--package``.  Output: exit code and stdout.  Never this checkout's index.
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


def _git(repo: Path, *args: str) -> subprocess.CompletedProcess:
    return subprocess.run(["git", *args], cwd=str(repo), capture_output=True,
                          text=True, env=_env(repo.parent))


def _run(repo: Path, *flags: str) -> subprocess.CompletedProcess:
    return subprocess.run([sys.executable, str(SCRIPT), *flags], cwd=str(repo),
                          capture_output=True, text=True, env=_env(repo.parent))


def _repo(tmp_path: Path, *paths: tuple[str, str]) -> Path:
    repo = tmp_path / "repo"
    repo.mkdir()
    assert _git(repo, "init", "-q").returncode == 0
    for rel, text in paths:
        p = repo / rel
        p.parent.mkdir(parents=True, exist_ok=True)
        p.write_text(text, encoding="utf-8")
        assert _git(repo, "add", rel).returncode == 0
    assert _git(repo, "commit", "-qm", "one").returncode == 0
    return repo


def test_the_package_audit_refuses_a_tracked_forbidden_path(tmp_path):
    repo = _repo(tmp_path,
                 ("note.txt", "a tracked note\n"),
                 ("data/sample.gbw", "plain text, no QM signature\n"),
                 ("reports/ccdc_fragment_index_v3.json",
                  '{"note": "plain"}\n'))
    out = _run(repo, "--package")
    assert out.returncode == 1, out.stdout + out.stderr
    assert "data/sample.gbw" in out.stdout
    assert "ccdc_fragment_index_v3.json" in out.stdout


def test_the_package_audit_still_accepts_a_clean_tracked_tree(tmp_path):
    repo = _repo(tmp_path, ("note.txt", "a tracked note\n"),
                 ("pkg/mod.py", "VALUE = 1\n"))
    out = _run(repo)
    assert out.returncode == 0, out.stdout + out.stderr
    assert "clean" in out.stdout

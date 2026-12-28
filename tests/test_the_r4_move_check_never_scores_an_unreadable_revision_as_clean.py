"""R4: a revision it cannot read must never score as "nothing lost".

coverage._show turns a failed ``git show`` into "", so r4 with a typo'd or
unreachable OLD revision computes its token set from an empty README and
reports ``percent: 100.0, lost: []`` with exit 0 — exactly the verdict a
real loss would also get. Driven through the product's public path: the
``r4`` CLI verb (``python -m scripts.docs_measure r4 OLD NEW``).
"""
from __future__ import annotations

import json
import os
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]


def _git(repo: Path, *args: str) -> str:
    return subprocess.run(["git", "-C", str(repo), *args], check=True, capture_output=True,
                          text=True, env={"GIT_AUTHOR_NAME": "t", "GIT_AUTHOR_EMAIL": "t@t",
                                          "GIT_COMMITTER_NAME": "t", "GIT_COMMITTER_EMAIL": "t@t",
                                          "HOME": str(repo), "PATH": "/usr/bin:/bin"}).stdout.strip()


def _r4(repo: Path, old: str, new: str) -> subprocess.CompletedProcess:
    env = {**os.environ, "PYTHONPATH": str(ROOT)}
    return subprocess.run([sys.executable, "-m", "scripts.docs_measure", "r4", old, new],
                          capture_output=True, text=True, cwd=repo, env=env, timeout=300)


def test_r4_refuses_a_revision_it_cannot_read(tmp_path):
    repo = tmp_path
    (repo / "docs").mkdir()
    (repo / "README.md").write_text("# R\n\nSet `DELFIN_FOO=1`.\n", encoding="utf-8")
    (repo / "docs/USER_MANUAL.md").write_text("# M\n", encoding="utf-8")
    _git(repo, "init", "-q")
    _git(repo, "add", "README.md", "docs/USER_MANUAL.md")
    _git(repo, "commit", "-qm", "one")
    # Red: an unreachable revision must never read as "nothing lost, 100%".
    bad = _r4(repo, "deadbeefdeadbeef", "HEAD")
    assert bad.returncode != 0, bad.stdout + bad.stderr
    assert "deadbeefdeadbeef" in bad.stderr
    # Green control: a readable revision still scores and exits 0.
    ok = _r4(repo, "HEAD", "HEAD")
    assert ok.returncode == 0, ok.stderr[-500:]
    assert json.loads(ok.stdout)["percent"] == 100.0

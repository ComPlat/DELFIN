"""A unicode file path in ``git status --porcelain`` is fingerprinted, not "gone".

``evidence_freshness._dirty_state`` stripped the quote characters from a
C-quoted porcelain path (``"src/caf\\303\\251.py"``) but kept the ``\\303\\251``
escapes. stat(2) answered "gone" for a file that exists, so every later
``is_stale`` judgement about that path said "fresh" even after the tested
file was edited again -- the unsafe direction this module exists to prevent.

Throwaway repo in tmp_path, the same pattern as test_evidence_freshness.py.
"""

from __future__ import annotations

import os
import subprocess

from delfin.agent.evidence_freshness import fingerprint, is_stale, stamp


def _git(repo, *args):
    env = {
        "PATH": os.environ.get("PATH", "/usr/bin:/bin"),
        "GIT_CONFIG_GLOBAL": "/dev/null",
        "GIT_CONFIG_SYSTEM": "/dev/null",
        "GIT_CONFIG_NOSYSTEM": "1",
        "GIT_CONFIG_COUNT": "1",
        "GIT_CONFIG_KEY_0": "safe.directory",
        "GIT_CONFIG_VALUE_0": "*",
        "GIT_AUTHOR_NAME": "t", "GIT_AUTHOR_EMAIL": "t@t",
        "GIT_COMMITTER_NAME": "t", "GIT_COMMITTER_EMAIL": "t@t",
    }
    subprocess.run(
        ["git", "-C", str(repo), *args], check=True,
        stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True, env=env)


def test_a_dirty_unicode_path_is_keyed_by_its_real_stat(tmp_path):
    (tmp_path / "tests").mkdir()
    target = tmp_path / "tests" / "test_café.py"
    target.write_text("def test_x():\n    assert True\n", encoding="utf-8")
    _git(tmp_path, "init", "-q")
    _git(tmp_path, "add", "-A")
    _git(tmp_path, "commit", "--allow-empty", "-m", "initial")

    target.write_text("X = 2\n", encoding="utf-8")
    fp = fingerprint(tmp_path)
    assert "tests/test_café.py" in fp["files"], fp["files"]
    assert fp["files"]["tests/test_café.py"] != "gone"

    # The run's evidence was stamped before this edit: is_stale must say the
    # tested file changed (on the base it answered None: "fresh").
    evidence = stamp({"tool": "run_tests", "command": "tests/test_café.py",
                      "exit_code": 0, "status": "ok", "passed": 1, "failed": 0},
                     tmp_path)
    target.write_text("def test_x():\n    assert False\n", encoding="utf-8")
    reason = is_stale(evidence, fingerprint(tmp_path))
    assert reason is not None and "test_café.py" in reason, reason


def test_a_renamed_c_quoted_target_is_keyed_by_its_real_stat(tmp_path):
    # git status --porcelain writes a rename as
    # R  "src/caf\303\251.py" -> "src/caf\303\250.py": the target after the
    # arrow is quoted too, and must be dequoted like a plain path.
    (tmp_path / "src").mkdir()
    old = tmp_path / "src" / "café.py"
    old.write_text("x = 1\n", encoding="utf-8")
    _git(tmp_path, "init", "-q")
    _git(tmp_path, "add", "-A")
    _git(tmp_path, "commit", "-m", "initial")
    _git(tmp_path, "mv", "src/café.py", "src/cafè.py")

    fp = fingerprint(tmp_path)
    assert "src/cafè.py" in fp["files"], fp["files"]
    assert fp["files"]["src/cafè.py"] != "gone", fp["files"]

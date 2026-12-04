"""The quality scan's git reads go through safe_git, not a plain subprocess.

`delfin.agent.quality` reads a repository DELFIN does not control (the
session's workspace, a wave member's worktree). A plain ``subprocess.run(["git",
...])`` in that repository runs whatever its configuration and attributes name;
``delfin.agent.safe_git.run`` is the runner that neutralises those. The
repository-wide guard (tests/test_delfins_own_git_reads_go_through_safe_git.py)
found both call sites on this branch; this test holds them to the runner by
observing the call, so a rewrite that goes back to subprocess fails here too.

Both tests drive the real functions and check what they RETURN, so a call that
went through safe_git but lost its output would fail as well.
"""
from __future__ import annotations

import subprocess
import tempfile
from pathlib import Path

import pytest

from delfin.agent import quality, safe_git


def _git(repo: Path, *args: str) -> str:
    proc = subprocess.run(
        ["git", "-c", "user.name=Test User", "-c",
         "user.email=test@example.invalid", *args],
        cwd=repo, capture_output=True, text=True)
    assert proc.returncode == 0, proc.stderr
    return proc.stdout.strip()


@pytest.fixture()
def repo(tmp_path: Path) -> Path:
    repo = tmp_path / "scanned"
    (repo / "delfin").mkdir(parents=True)
    (repo / "delfin" / "__init__.py").write_text("")
    (repo / "delfin" / "app.py").write_text("def reached():\n    return 1\n")
    _git(repo, "init", "-q")
    _git(repo, "add", "-A")
    _git(repo, "commit", "-qm", "A: one function")
    (repo / "delfin" / "app.py").write_text(
        "def reached():\n    return 1\n\n\ndef added():\n    return 2\n")
    _git(repo, "add", "-A")
    _git(repo, "commit", "-qm", "B: a second function")
    return repo


@pytest.fixture()
def observed(monkeypatch):
    """Every safe_git.run call, and every git subprocess safe_git did NOT make.

    safe_git.run ends in subprocess.run with its hardening flags on the line
    (`--no-optional-locks`, `core.fsmonitor=false`); an argv carrying them is
    safe_git's own and a plain git call cannot carry them by accident. So the
    second list is exactly "git started outside the runner".
    """
    calls: list[list[str]] = []
    plain: list[list[str]] = []
    real_run = safe_git.run

    def spy(args, cwd, **kw):
        calls.append(list(args))
        return real_run(args, cwd, **kw)

    monkeypatch.setattr(safe_git, "run", spy)

    real_subprocess_run = subprocess.run

    def watching_run(argv, *a, **kw):
        if isinstance(argv, (list, tuple)) and argv:
            words = [str(x) for x in argv]
            if any(w == "git" or w.endswith("/git") for w in words[:2]):
                hardened = ("--no-optional-locks" in words
                            and "core.fsmonitor=false" in words)
                if not hardened:
                    plain.append(words)
        return real_subprocess_run(argv, *a, **kw)

    monkeypatch.setattr(subprocess, "run", watching_run)
    return calls, plain


def test_export_rev_reads_the_revision_through_safe_git(repo, observed):
    """``export_rev`` returns the commit's tree AND used safe_git to get it."""
    calls, plain = observed
    # The destination is the CALLER's: the extraction is a whole checkout,
    # so the caller decides when it goes (``diff_revs_text`` owns both in
    # one TemporaryDirectory). The test's own tmp dir is that caller.
    with tempfile.TemporaryDirectory() as room:
        tree = quality.export_rev(repo, "HEAD", Path(room) / "head")
        assert (tree / "delfin" / "app.py").read_text().count("def ") == 2, \
            "the extracted tree is not the HEAD revision"
    assert any(c[:1] == ["ls-tree"] for c in calls) and any(
        c[:1] == ["cat-file"] for c in calls), \
        f"export_rev never read the tree through safe_git.run: {calls}"
    assert not plain, f"export_rev ran git outside safe_git: {plain}"


def test_touched_coverage_reads_the_diff_through_safe_git(repo, observed):
    """``touched_coverage_lines`` names the changed file AND used safe_git.

    A coverage dict is supplied so the function really lists the touched
    files: without one it answers with its note and no file name, and the
    file-name assertion would then pass on any implementation.
    """
    calls, plain = observed
    snap = quality.Snapshot(coverage={"delfin/app.py": 91.5})
    lines = quality.touched_coverage_lines(repo, "HEAD~1", "HEAD", snap)
    joined = "\n".join(lines)
    assert "delfin/app.py" in joined, joined
    assert "91.5%" in joined, joined
    assert any(c[:1] == ["diff"] for c in calls), \
        f"the touched-file read never called safe_git.run: {calls}"
    assert not plain, f"the touched-file read ran git outside safe_git: {plain}"

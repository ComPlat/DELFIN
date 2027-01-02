"""A dirty path git C-escapes is still the file that is on disk.

``git status --porcelain`` quotes paths with control or non-ASCII
characters and writes their bytes as C-style ``\\xNN`` escapes inside the
quotes. The fingerprint's dirty-state reader stripped the quotes but
kept the escapes, so the stat key was computed against a path that does
not exist, the file was recorded as ``gone``, and -- after the dirty
file was edited further -- the fingerprint of the edited state matched
the ``gone`` record only in the paths that never resolved: every later
``is_stale`` judgement against that path was wrong, in the unsafe
direction (false freshness). Measured on the base: porcelain prints
``"src/caf\\303\\251.py"``, the fingerprint records it gone, and a
second edit of the same file is not seen as a change.
"""

from __future__ import annotations

import os
import subprocess

import pytest

from delfin.agent.evidence_freshness import fingerprint, is_stale, stamp


def _git(repo, *args):
    # Fully self-contained git environment (as in test_evidence_freshness):
    # no global/system config, identity fixed.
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
        ["git", "-C", str(repo), *args], env=env, check=True,
        capture_output=True, text=True,
    )


@pytest.fixture
def repo_with_non_ascii_dirty_file(tmp_path):
    repo = tmp_path / "repo"
    (repo / "src").mkdir(parents=True)
    _git(repo, "init", "-q")
    f = repo / "src" / "caf\u00e9.py"
    f.write_text("x = 1\n", encoding="utf-8")
    _git(repo, "add", "-A")
    _git(repo, "-c", "user.name=t", "-c", "user.email=t@t",
         "commit", "-qm", "init")
    f.write_text("x = 2\n", encoding="utf-8")     # dirty, non-ASCII name
    return repo, f


def test_porcelain_really_quotes_the_path(tmp_path, repo_with_non_ascii_dirty_file):
    """The premise, measured: git quotes and C-escapes this path."""
    repo, _ = repo_with_non_ascii_dirty_file
    out = subprocess.run(
        ["git", "-C", str(repo), "status", "--porcelain"],
        env={"PATH": os.environ.get("PATH", "/usr/bin:/bin"),
             "GIT_CONFIG_GLOBAL": "/dev/null", "GIT_CONFIG_SYSTEM": "/dev/null",
             "GIT_CONFIG_NOSYSTEM": "1"},
        check=True, capture_output=True, text=True).stdout
    assert '"src/caf\\303\\251.py"' in out, out


def test_a_c_escaped_dirty_path_is_not_recorded_gone(repo_with_non_ascii_dirty_file):
    """The red case: the stat key must resolve to the real file."""
    repo, f = repo_with_non_ascii_dirty_file
    fp = fingerprint(repo)
    escaped = 'src/caf\\303\\251.py'
    real = "src/caf\u00e9.py"
    keys = fp["files"]
    # The fingerprint must know the file under its real name ...
    assert real in keys or escaped in keys, keys
    resolved = keys.get(real, keys.get(escaped))
    assert resolved != "gone", (
        f"the dirty path was recorded gone; the stat key was computed "
        f"against the escaped spelling: {keys}")
    st = f.stat()
    assert resolved == f"{st.st_mtime_ns}:{st.st_size}", resolved


def test_a_second_edit_of_a_c_escaped_file_is_still_seen(repo_with_non_ascii_dirty_file):
    """The unsafe direction, closed: an edit after stamping is a change.

    The run names the C-escaped file itself, so the relatedness rule
    counts its change (a change to an unrelated file is not staleness
    -- that is the module's documented behaviour)."""
    repo, f = repo_with_non_ascii_dirty_file
    entry = stamp({"command": f"pytest {repo / 'src' / 'café.py'}"}, repo)
    assert is_stale(entry, fingerprint(repo)) is None, "fresh before the edit"
    f.write_text("x = 3\ny = 4\n", encoding="utf-8")   # edited further
    reason = is_stale(entry, fingerprint(repo))
    assert reason is not None, (
        "the second edit of the C-escaped file was not seen: the evidence "
        "would be quoted as fresh although the tested file changed")
    assert "café.py" in reason, reason
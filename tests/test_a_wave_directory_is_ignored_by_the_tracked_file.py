"""Wave working directories are ignored by the TRACKED .gitignore.

A wave leaves its working directories under ``scratch/``: probe scripts, suite
logs and raw real-run transcripts. Those hold absolute paths inside somebody's
home directory and complete transcripts of tool calls. They were kept out of
git only by ``.git/info/exclude`` -- a file that is per-checkout and does not
travel to a clone -- while files under ``scratch/`` were tracked on main, so
``scratch/`` read as an ordinary committable directory. One
``git add -A`` in a fresh checkout, or in a landing checkout, published the
traces.

The rule now lives in ``.gitignore``. This pins two things so it cannot
silently regress:

* a path under ``scratch/`` is ignored, and the reason git names is
  ``.gitignore`` rather than ``.git/info/exclude``;
* nothing under ``scratch/`` is tracked. An ignore rule does not hide a
  file git already follows, so a tracked file there is versioned against
  the rule: a lander's report committed once was carried on main and read
  as the current one by every later checkout.

``git check-ignore`` is asked, not the file text: the text of a rule and the
effect of one are different things (a later ``!`` line, a global excludes file
or an ordering rule all change the effect).
"""
from __future__ import annotations

import subprocess
from pathlib import Path

import pytest

_REPO = Path(__file__).resolve().parent.parent

pytestmark = pytest.mark.skipif(
    not (_REPO / ".git").exists(),
    reason="needs a git checkout to ask git itself",
)


def _git(*args: str) -> str:
    return subprocess.run(
        ["git", *args], cwd=_REPO, capture_output=True, text=True,
        check=False).stdout


def test_a_wave_working_directory_is_ignored_by_the_tracked_gitignore():
    """The rule that keeps transcripts out of the repository is versioned."""
    out = _git("check-ignore", "-v", "scratch/arms/zz-land/realrun.json")

    assert out.strip(), (
        "scratch/arms/... is not ignored at all; a `git add -A` would publish "
        "the raw run traces")
    source = out.split(":", 1)[0]
    assert source == ".gitignore", (
        f"the ignore rule comes from {source!r}, not the tracked .gitignore; "
        "a clone does not inherit that rule")


def test_nothing_under_scratch_is_tracked():
    """A per-wave working file must not be versioned against the rule."""
    tracked = _git("ls-files", "scratch/").split()

    assert tracked == [], (
        f"tracked under scratch/: {tracked[:5]}; untrack them with "
        "`git rm --cached` -- an ignore rule never hides a followed file")

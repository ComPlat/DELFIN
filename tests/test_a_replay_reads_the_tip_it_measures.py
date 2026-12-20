"""A replay reads the text of the tip it measures, never the worktree's copy.

The land stage found two surviving mutants in ``land.consuming_tests`` on the
w235 bundle (2026-12-07), both on the branch that handles a REPLAY -- a
selection measured against a ref that is not ``HEAD``:

    land.py:639   if rev == "HEAD":        ->  if rev != "HEAD":
    land.py:648   if not got:              ->  if got:

Neither survived because the code was wrong; they survived because no test
ever called ``consuming_tests`` with a rev other than ``"HEAD"``. Every
existing test passes ``"HEAD"`` or a base name, so the whole ``else`` arm --
the one that exists so a replay does not mix two trees into one selection --
was never entered.

What the arm protects. A member's worktree holds ITS OWN copy of a test file.
A replay measures another tip (a landed branch being re-judged). If the needle
scan reads the worktree's copy while the diff came from the replayed tip, the
selection describes one tree and is justified by another.

The tree these tests plant separates the three copies on purpose:

* ``origin/main`` -- ``keeper.py`` at VALUE = 1; ``tests/test_quiet.py`` names
  nothing of keeper; ``tests/test_names_it.py`` names keeper.
* ``landed``      -- ``keeper.py`` at VALUE = 11. Both test files are
  UNCHANGED from main, so neither is a "changed test" and the needle scan is
  the only thing that can select them.
* ``work`` (the worktree) -- the third state: ``tests/test_quiet.py`` here
  DOES name keeper, while the tip's copy does not.

That last line is what separates the trees, and it is why the naive test is
useless: a file the tip CHANGED is selected through ``changed_tests`` before
the needle scan runs, so it is selected under either mutant. Only a file the
tip left alone, whose worktree copy differs, can tell the two apart.
"""

from __future__ import annotations

import os
import subprocess

import pytest

from delfin.agent.swarm import land as pr_bot


def _git(*args, cwd):
    r = subprocess.run(["git", *args], cwd=cwd, capture_output=True, text=True)
    assert r.returncode == 0, r.stderr
    return r.stdout


@pytest.fixture
def three_tree(tmp_path, monkeypatch):
    """main, a landed tip, and a worktree on a third state.

    ``tests/test_quiet.py`` : main names nothing, the tip names nothing, the
    WORKTREE names keeper.
    ``tests/test_names_it.py`` : named keeper on main and on the tip, never
    changed by the tip.
    """
    wt = tmp_path / "wt"
    (wt / "scratch").mkdir(parents=True)
    (wt / "delfin" / "agent" / "swarm").mkdir(parents=True)
    (wt / "tests").mkdir()
    env = {"GIT_AUTHOR_NAME": "person", "GIT_AUTHOR_EMAIL": "person@example.org",
           "GIT_COMMITTER_NAME": "person",
           "GIT_COMMITTER_EMAIL": "person@example.org",
           "GIT_CONFIG_GLOBAL": str(tmp_path / "gitconfig"),
           "HOME": str(tmp_path), "PATH": os.environ["PATH"]}
    for k, v in env.items():
        monkeypatch.setenv(k, v)
    _git("init", "-q", "-b", "main", cwd=wt)
    (wt / "scratch" / ".gitignore").write_text("*\n")
    (wt / "delfin" / "agent" / "swarm" / "__init__.py").write_text("")
    (wt / "delfin" / "agent" / "swarm" / "keeper.py").write_text("VALUE = 1\n")
    (wt / "tests" / "test_quiet.py").write_text(
        "def test_quiet():\n    assert True\n")
    (wt / "tests" / "test_names_it.py").write_text(
        "from delfin.agent.swarm import keeper\n\n"
        "def test_names():\n    assert keeper.VALUE >= 1\n")
    _git("add", "-A", cwd=wt)
    _git("commit", "-qm", "base", cwd=wt)
    _git("update-ref", "refs/remotes/origin/main", "HEAD", cwd=wt)

    # The landed tip: keeper changes; NEITHER test file is touched.
    _git("checkout", "-q", "-b", "landed", cwd=wt)
    (wt / "delfin" / "agent" / "swarm" / "keeper.py").write_text("VALUE = 11\n")
    _git("add", "-A", cwd=wt)
    _git("commit", "-qm", "change keeper", cwd=wt)

    # The worktree sits on a third state where test_quiet DOES name keeper.
    _git("checkout", "-q", "-b", "work", "main", cwd=wt)
    (wt / "tests" / "test_quiet.py").write_text(
        "from delfin.agent.swarm import keeper\n\n"
        "def test_quiet():\n    assert keeper.VALUE == 1\n")
    _git("add", "-A", cwd=wt)
    _git("commit", "-qm", "worktree copy names keeper", cwd=wt)
    return {"wt": wt}


def test_the_replay_reads_the_tips_copy_and_not_the_worktrees(three_tree):
    """Killer for ``land.py:639`` (``rev == "HEAD"`` -> ``!=``).

    ``tests/test_quiet.py`` is unchanged on the tip, so ``changed_tests``
    does not carry it and the needle scan decides. The tip's copy names
    nothing of keeper; the WORKTREE's copy names keeper.

    Correct code reads the tip and does not select it. The mutant reads the
    worktree and does. Failing input, therefore: a test file whose worktree
    copy names the changed module and whose replayed-tip copy does not.
    """
    got, why = pr_bot.consuming_tests(three_tree["wt"], "origin/main", "landed")
    assert why == "", why
    assert "tests/test_quiet.py" not in got, (
        "the replay selected a test file by its WORKTREE copy, not the "
        f"replayed tip's: {got}")


def test_the_replay_still_selects_a_test_the_tip_itself_names(three_tree):
    """Killer for ``land.py:648`` (``if not got`` -> ``if got``).

    ``tests/test_names_it.py`` is unchanged on the tip and names keeper in
    BOTH trees, so only the needle scan can select it. Correct code reads the
    tip's text through ``rev_blobs`` and selects it.

    The mutant inverts the guard: ``if got: continue`` skips every file
    ``rev_blobs`` DID return, so no replay ever selects anything by its text
    -- the whole point of the arm. Failing input: an unchanged test that names
    the changed module, replayed.
    """
    got, why = pr_bot.consuming_tests(three_tree["wt"], "origin/main", "landed")
    assert why == "", why
    assert "tests/test_names_it.py" in got, (
        f"the replay read nothing for a test that names the change: {got}")

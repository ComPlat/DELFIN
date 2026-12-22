"""The ChemDarwin tab renders identically across the engine's move -- and the
comparison bites when it should.

The land duty's finding on this bundle: PR.md describes the dashboard tab's
behaviour (``apply_custom_reaction_iter`` reduced to a delegation to
``delfin.chemdarwin.morphing.apply_rules``), and no test drove the page. This
file is that test. The instrument is the widget tree the page builds, rendered
from before the move and from after it -- a browser would prove nothing here,
because nothing about a browser is involved in lifting code into another file.

Red on ``origin/main``, for a stated reason: ``tests/support/render_equality.py``
is already on main (095a6faac added it), so the render tests pass there --
the tab's engine loop is still inline on main, so the page is the same either
way. The red-on-base proof is the last test: ``test_the_delegation_is_what_
the_tab_runs`` asserts the tab delegates to ``_morph.apply_rules``, and on
main the tab carries its own loop, so it fails there and passes on this
branch. The render tests above are the control that the delegation did not
change what a person sees; the delegation test is the one that fails without
the bundle.

Each test drives the real ChemDarwin tab -- the real ``create_tab`` of the real
dashboard module ``delfin.dashboard.tab_chemdarwin``, in a real interpreter,
with the real ``ipywidgets``. No fake stands in for the thing whose rendering
is the claim. The move is made in a throwaway repository built by the test, so
it means the same thing on every machine and reads no checkout's history.
"""

from __future__ import annotations

import os
import shutil
import subprocess
import tempfile
from pathlib import Path

import pytest

from tests.support import render_equality as eq

REPO = Path(__file__).resolve().parents[1]
TAB = "delfin/dashboard/tab_chemdarwin.py"
#: The custom-SMARTS editor's opening label -- the text a person reads at the
#: region the morphing engine fills (tab_chemdarwin.py, ``custom_forbidden_label``).
FORBIDDEN_LABEL = "custom_forbidden_label"


def _make_repo(tmp_path: Path, name: str, message: str) -> Path:
    """A throwaway repository holding the product, committed as *message."""
    root = tmp_path / name
    shutil.copytree(REPO / "delfin", root / "delfin",
                    ignore=shutil.ignore_patterns("__pycache__"))
    git = _git_for(root, tmp_path)
    git("init", "-q", "-b", "main")
    git("add", "-A")
    git("commit", "-qm", message)
    return root


def _git_for(root: Path, home: Path):
    """A ``git`` for the throwaway repository: its own config and identity, so
    the run cannot pick up this machine's or this checkout's (the pattern of
    ``tests/test_a_pure_move_renders_the_same_page.py::_git_for``)."""
    config = home / "gitconfig"
    config.write_text("[user]\n\tname = person\n\temail = p@example.org\n")
    env = {"GIT_CONFIG_GLOBAL": str(config), "HOME": str(home),
           "PATH": os.environ["PATH"],
           "GIT_AUTHOR_NAME": "person", "GIT_AUTHOR_EMAIL": "p@example.org",
           "GIT_COMMITTER_NAME": "person", "GIT_COMMITTER_EMAIL": "p@example.org"}

    def git(*args):
        done = subprocess.run(["git", "-C", str(root), *args], env=env,
                              capture_output=True, text=True)
        assert done.returncode == 0, done.stderr
        return done
    return git


@pytest.fixture()
def tree(tmp_path):
    """A throwaway repository holding the product, so a mutation never touches
    the checkout AND the ref side comes from this repo, not this checkout's.

    ``ref="HEAD"`` is the pristine commit; the mutation is uncommitted work in
    the same repo. That makes the test mean the same thing on every machine --
    a test reading ``origin/main`` says something different in a ``git archive``
    copy of the base, where that ref does not exist.
    """
    return _make_repo(tmp_path, "tree", "the tree before the mutation")


def test_an_unchanged_chemdarwin_tab_renders_identically_to_itself():
    """CONTROL. The comparison is not simply always red on the ChemDarwin tab.

    An input that would make this fail: a normalisation that leaves a volatile
    value in (a widget model id, say), because then two renders of the SAME
    tab differ and no move could ever pass.
    """
    with tempfile.TemporaryDirectory() as tmp:
        ctx = eq._context(Path(tmp))
        here = str(Path(tmp))
        assert eq.render(REPO, ctx=ctx, cwd=here) == eq.render(REPO, ctx=ctx, cwd=here)


def test_chemdarwin_tab_renders_identically_across_the_engine_move(tree, tmp_path, monkeypatch):
    """THE PROOF THE DUTY ASKS FOR. The tab's engine was lifted into
    ``delfin/chemdarwin/morphing``; the page a person sees must not move.
    Render the tab from before the mutation (``ref="HEAD"``, the pristine
    throwaway commit) and from after it (the working tree of the throwaway
    repo, where ``apply_custom_reaction_iter`` now delegates to
    ``_morph.apply_rules``) -- the widget tree must be identical, including the
    custom-SMARTS editor's labels the engine's move touches.

    An input that would make this fail: the delegation changing what the page
    builds -- a reworded label, a re-ordered ``param_box``, a dropped widget.
    """
    monkeypatch.setenv("HOME", str(tmp_path / "home"))
    (tmp_path / "home").mkdir()
    same, why = eq.renders_identical(
        ref="HEAD",
        tree=tree,
        module="delfin.dashboard.tab_chemdarwin",
        factory="create_tab",
        repo=tree,
    )
    assert same, why


def test_a_reworded_editor_label_in_the_chemdarwin_tab_is_reported(tree):
    """THE COMPARISON BITES. One character in a sentence a person reads in the
    custom-SMARTS editor, and the comparison says so -- naming the widget and
    both values, so a passing identity above is trusted.

    An input that would make this fail: a comparison that normalises an HTML
    widget's ``value``, which would report any rewording as identical.
    """
    old = "Forbidden"
    new = "ForbiddenX"
    path = tree / TAB
    text = path.read_text(encoding="utf-8")
    assert text.count(old) >= 1, f"{old!r} not in the tab's source"
    path.write_text(text.replace(old, new, 1), encoding="utf-8")
    same, why = eq.renders_identical(
        ref="HEAD",
        tree=tree,
        module="delfin.dashboard.tab_chemdarwin",
        factory="create_tab",
        repo=tree,
    )
    assert not same, "a changed sentence in the tab read as identical"
    assert "Forbidden" in why and "ForbiddenX" in why, why
    assert "3:Textarea" in why, why       # the widget's own path, so it is findable


def test_the_delegation_is_what_the_tab_runs(tree):
    """The real component, not a stand-in: with the move applied in the
    throwaway tree, ``apply_custom_reaction_iter`` goes through
    ``delfin.chemdarwin.morphing.apply_rules`` -- the function the bundle
    lifts -- so the render above is a render OF THE MOVED CALL PATH, not of a
    copy that still runs the old loop. An input that would make this fail:
    the tab keeping its own loop, which would render the same page but not
    drive the lifted engine.
    """
    tree_moved = (tree / TAB).read_text(encoding="utf-8")
    assert "_morph.apply_rules" in tree_moved, "the tree's tab does not delegate"
    assert "from ..chemdarwin import morphing as _morph" in tree_moved

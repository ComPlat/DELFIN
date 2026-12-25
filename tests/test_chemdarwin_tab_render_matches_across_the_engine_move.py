"""The ChemDarwin tab's render comparison -- what it can and cannot show.

The land duty's finding on this bundle was that PR.md describes the dashboard
tab's behaviour and no test drove the page. This file renders the page, and it
keeps the two tests that show the instrument works: two renders of the same
tree are identical, and one reworded sentence is reported with both values.

What this file deliberately does NOT contain is a before/after render across
the engine's move. Such a test was here and it could not fail, by
construction: ``apply_custom_reaction_iter`` runs when a person presses Run,
never while the page is being built, so moving it into
``delfin.chemdarwin.morphing`` cannot change the widget tree. Measured, not
reasoned: that test passed on ``origin/main``, where the engine is still
inline -- a test that passes with and without the change it claims to prove
is not evidence, and the land duty flagged it as "not red on the base".

The move's real proof lives in
``tests/test_the_lifted_engine_answers_like_the_tab_did.py``, which compares
the lifted engine against the tab's engine FROZEN AS TEST DATA, answer by
answer, including the error text and the [DEBUG] lines a person reads.

Red on ``origin/main``: ``test_the_delegation_is_what_the_tab_runs`` asserts
the tab delegates, and on main the tab carries its own loop, so it fails
there and passes here.

Each test drives the real ChemDarwin tab -- the real ``create_tab`` of the
real dashboard module, in a real interpreter, with the real ``ipywidgets``.
The mutation is made in a throwaway repository built by the test, so it means
the same thing on every machine and reads no checkout's history.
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
#: The module this file is about. ``render`` defaults to another tab, so every
#: call here names it; a default would silently measure a different page.
MODULE = "delfin.dashboard.tab_chemdarwin"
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

    The module is named explicitly. ``render`` defaults to
    ``delfin.dashboard.tab_settings``, so this control used to render the
    SETTINGS page while claiming to be about the ChemDarwin tab -- and that
    page carries a live record count, measured changing between two renders
    (441 against 437) while other processes wrote, which made the control
    fail for a reason that has nothing to do with this tab.
    """
    with tempfile.TemporaryDirectory() as tmp:
        ctx = eq._context(Path(tmp))
        here = str(Path(tmp))
        assert eq.render(REPO, module=MODULE, ctx=ctx, cwd=here) == \
            eq.render(REPO, module=MODULE, ctx=ctx, cwd=here)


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


def test_the_tab_really_calls_the_lifted_engine():
    """Delegation proven by EXECUTION, not by a substring in the source.

    The text checks above (and the ones in
    test_morphing_engine_is_one_function_the_ga_drives.py) would all pass if
    the tab kept its own loop and merely carried an unused import and a
    call-shaped line in a helper nobody runs. This one spies on
    delfin.chemdarwin.morphing.apply_rules and asserts the tab's own
    function went through it with the arguments it was given.
    """
    pytest.importorskip("rdkit", reason="the engine is RDKit's")
    from delfin.chemdarwin import morphing
    from delfin.dashboard import tab_chemdarwin as live_tab

    calls = []
    real = morphing.apply_rules

    def spy(seed_smiles, rxn_smarts, **kwargs):
        calls.append((seed_smiles, rxn_smarts, kwargs))
        return real(seed_smiles, rxn_smarts, **kwargs)

    morphing.apply_rules = spy
    try:
        products = live_tab.apply_custom_reaction_iter(
            "CCc1ccc(O)cc1", "[cH:1]>>[c:1]Cl", iterations=1,
            keep_rings=False)
    finally:
        morphing.apply_rules = real

    assert calls, (
        "apply_custom_reaction_iter did not reach "
        "delfin.chemdarwin.morphing.apply_rules: the tab is running a loop "
        "of its own")
    assert calls[0][0] == "CCc1ccc(O)cc1"
    assert calls[0][1] == "[cH:1]>>[c:1]Cl"
    assert products, "the delegated call produced nothing"

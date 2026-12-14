"""A pure move of a dashboard section renders byte-identically -- and the
comparison bites when it should.

The property a held split bundle is refused for: the report says a person sees
something on a page, the bundle lifts a section into a module of its own, and
no test shows the page still builds the same thing. Driving a browser to check
that is the wrong instrument for a move -- nothing about a browser is involved
in lifting code into another file -- so the instrument is the widget tree the
page builds, rendered from before the move and from after it.

Red on ``origin/main``, for a reason stated here rather than implied:
``tests/support/render_equality.py`` is not there, so every test below fails at
its import. The tests that could pass without the helper are the two controls
(a tree against itself, and a move that changes nothing), and they are red on
the base for the same import, which is honest: a base cannot compare renders.

Each test drives the real Settings tab -- the real ``create_tab`` of the real
dashboard module, in a real interpreter, with the real ``ipywidgets``. No fake
stands in for the thing whose rendering is the claim, and no test reads this
checkout's history: the move is made in a throwaway repository built by the
test, so it means the same thing on every machine.
"""

from __future__ import annotations

import re
import shutil
import subprocess
import tempfile
from pathlib import Path

import pytest

from tests.support import render_equality as eq

REPO = Path(__file__).resolve().parents[1]
SETTINGS = "delfin/dashboard/tab_settings.py"
#: The footer of ``create_tab``: the five status boxes' opening lines, the text
#: a person reads before pressing any button.
FOOT = "    qm_status_box.children = [widgets.HTML("
END = "    save_btn.disabled = True"


@pytest.fixture()
def tree(tmp_path):
    """A throwaway repository holding the product, so a mutation never touches
    the checkout AND the ref side comes from this repo, not this checkout's.

    ``ref="HEAD"`` is the pristine commit; the mutation is uncommitted work in
    the same repo. That makes the test mean the same thing on every machine --
    a test reading ``origin/main`` says something different in a ``git archive``
    copy of the base, where that ref does not exist.
    """
    root = tmp_path / "tree"
    shutil.copytree(REPO / "delfin", root / "delfin",
                    ignore=shutil.ignore_patterns("__pycache__"))
    git = _git_for(root, tmp_path)
    git("init", "-q", "-b", "main")
    git("add", "-A")
    git("commit", "-qm", "the tree before the mutation")
    return root


def _mutate(tree: Path, old: str, new: str) -> None:
    path = tree / SETTINGS
    text = path.read_text(encoding="utf-8")
    assert text.count(old) == 1, f"{old!r} appears {text.count(old)} times"
    path.write_text(text.replace(old, new), encoding="utf-8")


def test_an_unchanged_tree_renders_identically_to_itself():
    """CONTROL. The comparison is not simply always red.

    An input that would make this fail: a normalisation that leaves a volatile
    value in (a widget model id, say), because then two renders of the SAME
    code differ and no move could ever pass.
    """
    with tempfile.TemporaryDirectory() as tmp:
        ctx = eq._context(Path(tmp))
        here = str(Path(tmp))
        assert eq.render(REPO, ctx=ctx, cwd=here) == eq.render(REPO, ctx=ctx, cwd=here)


def test_an_unchanged_tree_renders_identically_under_a_fresh_home(tree, tmp_path, monkeypatch):
    """REAL-RUN FINDING. The Settings tab prints its working directory in the
    ``memory store`` badge (``tab_settings.py:687-698``), so two renders of the
    SAME code in two different temp dirs differ -- measured in a real run with a
    fresh HOME, where 2 of 5 tests failed for exactly this. The comparison now
    gives both sides one shared cwd, so an unchanged tree is identical.

    An input that would make this fail: dropping the shared ``cwd`` from
    ``renders_identical``.
    """
    monkeypatch.setenv("HOME", str(tmp_path / "home"))
    (tmp_path / "home").mkdir()
    assert eq.renders_identical(ref="HEAD", tree=tree, repo=tree)[0]


def test_a_one_character_change_in_the_page_is_reported(tree):
    """THE PROOF THE HELPER EXISTS FOR. One character, in a sentence a person
    reads, and the comparison says so -- naming the widget and both values.

    An input that would make this fail: a comparison that normalises an HTML
    widget's ``value``, which would report any rewording as identical.
    """
    _mutate(tree, "to scan installed MLP backends.",
            "to scan installed MLP backend.")
    same, why = eq.renders_identical(ref="HEAD", tree=tree, repo=tree)
    assert not same, "a changed sentence in the page read as identical"
    assert "MLP backends." in why and "MLP backend." in why, why
    assert ":HTML" in why, why           # the widget's own path, so it is findable


def test_a_changed_layout_is_reported(tree):
    """The gap that made this helper's first version useless for a move.

    ``layout`` and ``style`` are separate trait objects held by id, so a walk
    that follows ``children`` alone compares a REFERENCE to them and a changed
    padding reads as identical -- measured, and why the probe walks the traits.
    An input that would make this fail: dropping the trait walk.
    """
    _mutate(tree, "padding='10px'", "padding='11px'")
    same, why = eq.renders_identical(ref="HEAD", tree=tree, repo=tree)
    assert not same, "a changed layout padding read as identical"
    assert "padding" in why and "11px" in why, why


def test_a_move_that_changes_nothing_passes(tmp_path):
    """The case a held bundle needs: the footer lifted into its own module and
    called from where it was, with the page unchanged.

    A move that fails this is a move that changed the page -- which is exactly
    what the bundles were refused for.
    """
    repo = _lift_the_footer(tmp_path)
    same, why = eq.renders_identical(ref="HEAD~1", tree=repo, repo=repo)
    assert same, why


def test_a_move_that_drops_a_widget_is_reported(tmp_path):
    """The same lift, one status line short: the comparison must not shrug.

    Every new name is there and the page is missing a piece of itself -- the
    failure a name-existence test cannot see.
    """
    repo = _lift_the_footer(tmp_path, drop="mlp")
    same, why = eq.renders_identical(ref="HEAD~1", tree=repo, repo=repo)
    assert not same, "a section dropped in the move read as identical"
    assert ":HTML" in why or "rows" in why, why


def _lift_the_footer(tmp_path: Path, drop: str = "") -> Path:
    """A throwaway repository: the Settings tab, then the same tab with its
    status-box footer lifted into a module of its own. ``drop`` removes one of
    the five lines from the moved copy, so the move loses a piece.

    A throwaway repository, not this checkout: a test that read the real
    history would mean something different on every machine.
    """
    repo = tmp_path / "repo"
    shutil.copytree(REPO / "delfin", repo / "delfin",
                    ignore=shutil.ignore_patterns("__pycache__"))
    git = _git_for(repo, tmp_path)
    git("init", "-q", "-b", "main")
    git("add", "-A")
    git("commit", "-qm", "the footer inline")

    source = (repo / SETTINGS).read_text(encoding="utf-8")
    start = source.index(FOOT)
    footer = source[start:source.index(END, start)]
    # One status box is THREE lines: the leftover `)]` of a box dropped by the
    # line is an IndentationError, so a box leaves or stays as a whole.
    boxes = re.findall(r"    (\w+)_status_box\.children = \[widgets\.HTML\(\n"
                       r"        .*?\n    \)\]\n", footer)
    assert len(boxes) == 5, boxes
    moved = re.sub(rf"    {drop}_status_box\.children = \[widgets\.HTML\(\n"
                   rf"        .*?\n    \)\]\n", "", footer) if drop else footer
    (repo / "delfin/dashboard/tab_settings_sections.py").write_text(
        '"""The Settings tab\'s status-box footer, lifted out of its tab."""\n'
        "\n\n"
        "def fill_status_boxes(qm_status_box, csp_status_box, mlp_status_box,\n"
        "                      analysis_status_box, ai_status_box):\n"
        '    """Put each status box\'s opening line in it."""\n'
        "    import ipywidgets as widgets\n"
        f"{moved}"
        "    return locals()\n", encoding="utf-8")
    (repo / SETTINGS).write_text(
        source[:start]
        + "    from delfin.dashboard import tab_settings_sections as _sections\n"
        + "    _sections.fill_status_boxes(\n"
        + "".join(f"        {name},\n" for name in
                  [f"{b}_status_box" for b in boxes])
        + "    )\n"
        + source[start + len(footer):],
        encoding="utf-8")
    # A lift that does not compile is not a move: fail here, not later as a
    # mysterious render error.
    compile((repo / "delfin/dashboard/tab_settings_sections.py").read_text(),
            "tab_settings_sections.py", "exec")
    compile((repo / SETTINGS).read_text(), SETTINGS, "exec")
    git("add", "-A")
    git("commit", "-qm", "the footer moved")
    return repo


def _git_for(repo: Path, home: Path):
    """A ``git`` for the throwaway repository: its own config and identity, so
    the run cannot pick up this machine's or this checkout's."""
    config = home / "gitconfig"
    config.write_text("[user]\n\tname = person\n\temail = p@example.org\n")
    env = {"GIT_CONFIG_GLOBAL": str(config), "HOME": str(home),
           "PATH": "/usr/bin:/bin:/usr/local/bin",
           "GIT_AUTHOR_NAME": "person", "GIT_AUTHOR_EMAIL": "p@example.org",
           "GIT_COMMITTER_NAME": "person", "GIT_COMMITTER_EMAIL": "p@example.org"}

    def git(*args):
        done = subprocess.run(["git", *args], cwd=repo, env=env,
                              capture_output=True, text=True)
        assert done.returncode == 0, done.stderr
        return done
    return git

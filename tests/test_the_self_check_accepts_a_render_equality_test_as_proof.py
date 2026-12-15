"""The self-check accepts a render-equality test as proof of a pure move.

The gap the held split bundles fall into: the report says a person sees
something on a page, the bundle lifts a section into a module of its own, and
the only tests that check it build the widget and compare the render -- no
browser is involved in a move at all, so the old rule ("a test that drives a
page") reported every one of them.

The property: a bundle that changes a UI path and claims a UI behaviour is
clean when it ships the render helper AND a test that calls it, and is still a
finding when it ships a test that merely mentions the helper, or one that is
neither. That last case is the control: admitting any test at all would be a
gate nobody can pass, and a lander learns to ignore those.

Driven through the self-check's own entry (``landcheck.run``) on the published
planted-repository fixture, with the real-pytest seam the product itself
accepts -- not through the helper, so what is measured is the finding a lander
reads. Red on ``origin/main``: there, ``ui_proof`` does not exist and a
render-equality test is the "no test drives it" case.

Nothing here compares this checkout's history or needs a browser: the helper
the bundle ships is a stub in the planted repository, and what the gate judges
is the SOURCE of the test the bundle added.
"""

from __future__ import annotations

import pytest

from delfin.agent.swarm import landcheck

# The planted repository, its git helper and the real-pytest seam are the
# harness suite's published fixtures; importing them keeps ONE definition of
# "a bundle".
from test_the_harness_runs_the_landers_self_check import (   # noqa: F401
    RUN, TID, Repo, _git, _real_pytest)

#: A dashboard module that paints something: the path the change touches.
PANEL = "delfin/dashboard/panel.py"
PANEL_SOURCE = ("def build_status_strip(status):\n"
                '    """The strip a person sees above the chat."""\n'
                "    return {'text': status}\n")

#: What the report claims about it, in the words a report uses for a page.
CLAIM = ("## Item\n\n"
         "| item | decision | test | reason |\n|---|---|---|---|\n"
         "| p1 | the status strip shows on the page exactly as before | "
         "`tests/test_panel.py` | a section moved and a person sees the same "
         "page |\n")

#: The helper a bundle ships for the move, as the gate looks for it.
HELPER = "tests/support/render_equality.py"
HELPER_SOURCE = ('"""Two renders of a page section, compared."""\n\n\n'
                 "def assert_renders_identical(**kwargs):\n"
                 "    pass\n")

#: A test that calls the helper: the proof of a move.
CALLS_IT = ("from tests.support.render_equality import "
            "assert_renders_identical\n\n\n"
            "def test_the_strip_is_the_same_after_the_move():\n"
            "    assert_renders_identical(ref='origin/main', tree='.')\n")

#: A test that only NAMES it -- in prose, never in code. Not a proof.
MENTIONS_IT = ("def test_the_strip_is_built():\n"
               '    """Rendered by the helper; see render_equality."""\n'
               "    assert True\n")


@pytest.fixture
def repo(tmp_path, monkeypatch):
    return Repo(tmp_path, monkeypatch)


def _bundle(repo, test_source: str, *, ship_helper: bool, name="test_panel.py",
            claim: str = CLAIM):
    repo.change(PANEL, PANEL_SOURCE)
    repo.change(f"tests/{name}", test_source)
    if ship_helper:
        repo.change(HELPER, HELPER_SOURCE)
    repo.change("scratch/PR.md", claim)
    repo.commit()


def _findings(repo) -> list[str]:
    result = landcheck.run(repo.wt, repo.base, caged_pytest=_real_pytest,
                           cage=(True, ""))
    return [f for f in result["findings"] if "no test drives it" in f]


def test_a_render_equality_test_proves_a_move(repo):
    """The case the held split bundles need: shipped helper, test that calls it,
    and no browser anywhere -- clean."""
    _bundle(repo, CALLS_IT, ship_helper=True)
    assert _findings(repo) == [], _findings(repo)


def test_a_test_that_merely_names_the_helper_is_not_a_proof(repo):
    """CONTROL that keeps the rule a rule: prose about the helper proves
    nothing. The input: a bundle that ships the helper and a test whose docstring
    mentions it, so `render_equality` appears in the file's text."""
    _bundle(repo, MENTIONS_IT, ship_helper=True)
    named = _findings(repo)
    assert named, "a test that only mentions the helper was accepted"
    assert "on the page" in named[0], named[0]


def test_a_call_without_the_shipped_helper_is_not_a_proof(repo):
    """CONTROL. A test importing a helper the bundle never adds is a file that
    describes a module that is not there -- not a proof."""
    _bundle(repo, CALLS_IT, ship_helper=False)
    assert _findings(repo), "a call to an unshipped helper was accepted"


def test_a_helper_already_on_the_base_is_enough(repo):
    """The helper lands ONCE; a later held split only writes the test that calls
    it. Refusing that bundle for not re-adding a file its base already carries
    would leave every convert after the first permanently unprovable.

    The input that would make this fail: ``helper_shipped`` read only from the
    bundle's own diff (``RENDER_HELPER in changed``), which is what the first
    version did -- measured: this case reported the claim as unproven.
    """
    repo.advance_main(HELPER, HELPER_SOURCE)
    _bundle(repo, CALLS_IT, ship_helper=False)
    assert _findings(repo) == [], _findings(repo)


#: A claim whose only UI word is "window".
WINDOW_CLAIM = "the window stays the same after the move"
#: A test that drives a terminal with xdotool and nothing else.
XDOTOOL_TEST = ("import subprocess\n\n\n"
                "def test_the_strip_is_typed():\n"
                "    subprocess.run(['xdotool', 'type', 'ok'], check=True)\n")


def test_a_page_check_driver_change_is_a_ui_change(repo):
    """A change to ``scripts/page_check.py`` is what a person sees too.

    The input that fails when the UI path tuple loses its last entry: a bundle
    that touches only the page-check driver and claims a UI behaviour without a
    test proving it.
    """
    repo.change("scripts/page_check.py", "def render():\n    return '<html/>'\n")
    repo.change("tests/test_panel.py", MENTIONS_IT)
    repo.change("scratch/PR.md", CLAIM)
    repo.commit()
    named = _findings(repo)
    assert named, "a changed page_check driver was not treated as a UI path"


def test_a_claim_that_uses_window_alone_is_a_claim(repo):
    """The UI word list includes "window", not only page/tab/panel.

    The input that fails when "window" is dropped from the word tuple: a claim
    whose only UI word is "window".
    """
    _bundle(repo, MENTIONS_IT, ship_helper=False, claim=WINDOW_CLAIM)
    named = _findings(repo)
    assert named, "a claim using 'window' was not reported"
    assert "window" in named[0], named[0]


def test_an_xdotool_test_drives_the_page(repo):
    """The page-driver tuple still recognises xdotool, not just a browser.

    The input that fails when ``\\bxdotool\\b`` is dropped: a test that drives a
    terminal session with xdotool and nothing else.
    """
    _bundle(repo, XDOTOOL_TEST, ship_helper=False)
    assert _findings(repo) == [], _findings(repo)


def test_a_twelve_character_claim_is_still_a_claim(repo):
    """A 12-character sentence is long enough to be a UI claim.

    The input that fails when the length floor changes from ``>= 12`` to
    ``> 12``: a claim of exactly 12 characters whose UI word is "tab".
    """
    _bundle(repo, MENTIONS_IT, ship_helper=False, claim="the tab is x")
    named = _findings(repo)
    assert named, "a 12-character claim was dropped"


def test_an_unreadable_base_is_not_a_shipped_helper(repo, monkeypatch):
    """FAIL CLOSED: a helper that cannot be read at the base is not assumed there.

    The input that fails when ``helper_available`` returns True on a
    ``ValueError``: a bundle that does not ship the helper, whose test calls
    it, while the base tree cannot be read.
    """
    repo.change(PANEL, PANEL_SOURCE)
    repo.change("tests/test_panel.py", CALLS_IT)
    repo.change("scratch/PR.md", CLAIM)
    repo.commit()
    from delfin.agent import quality

    def refuse(*args, **kwargs):
        raise ValueError("git could not read the base")

    monkeypatch.setattr(quality, "rev_blobs", refuse)
    lines, why = landcheck.ui_findings(repo.wt, repo.base)
    assert lines, ("a helper that could not be read at the base counted as "
                   f"shipped (why={why!r})")

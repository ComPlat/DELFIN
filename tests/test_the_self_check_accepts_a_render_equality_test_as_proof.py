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

#: The helper a bundle ships for the move, as the gate looks for it. It has
#: the two callable functions and the normalisation anchors an intact helper
#: is made of (the IPY_MODEL reference matcher and the get_state trait walk).
HELPER = "tests/support/render_equality.py"
HELPER_SOURCE = ('"""Two renders of a page section, compared."""\n\n\n'
                 '_PROBE = "IPY_MODEL_... get_state ..."\n\n\n'
                 "def renders_identical(**kwargs):\n"
                 "    return True, ''\n\n\n"
                 "def assert_renders_identical(**kwargs):\n"
                 "    pass\n")

#: The same-named stub: one call name and none of the normalisation it stands
#: for. The gate must not accept it as the helper.
GUTTED_HELPER_SOURCE = ('"""Two renders of a page section, compared."""\n\n\n'
                        "def assert_renders_identical(**kwargs):\n"
                        "    pass\n")

#: A stub that names both normalisation anchors ONLY in a comment and a
#: docstring: the text contains them, the body does not use them.
COMMENT_ANCHOR_HELPER_SOURCE = (
    '"""Two renders of a page section, compared (IPY_MODEL, get_state)."""\n\n\n'
    "# IPY_MODEL and get_state are named here in prose only\n"
    "def renders_identical(**kwargs):\n"
    "    return True, ''\n\n\n"
    "def assert_renders_identical(**kwargs):\n"
    "    pass\n")

#: A test that calls the helper: the proof of a move. `module=` names the
#: changed dashboard module and `ref=` is the base the move is measured from.
CALLS_IT = ("from tests.support.render_equality import "
            "assert_renders_identical\n\n\n"
            "def test_the_strip_is_the_same_after_the_move():\n"
            "    assert_renders_identical(ref='origin/main', tree='.',\n"
            "                              module='delfin.dashboard.panel')\n")

#: The other public entry point, called through the module, with its result
#: checked -- an ignored result would prove nothing.
CALLS_RENDERS_IDENTICAL = (
    "from tests.support import render_equality\n\n\n"
    "def test_the_strip_is_the_same_after_the_move():\n"
    "    assert render_equality.renders_identical(\n"
    "        ref='origin/main', tree='.',\n"
    "        module='delfin.dashboard.panel')[0]\n")

#: B1: the call's result is thrown away, so a false "not identical" passes.
IGNORES_RESULT = (
    "from tests.support.render_equality import renders_identical\n\n\n"
    "def test_the_strip_is_the_same_after_the_move():\n"
    "    renders_identical(ref='origin/main', tree='.',\n"
    "                      module='delfin.dashboard.panel')\n")

#: B2: once the base carries the helper, the bundle's own rewrite is judged
#: by the bundle's copy. This copy still passes the structural anchor check.
REWRITTEN_HELPER_SOURCE = HELPER_SOURCE.replace(
    "    return True, ''\n", "    return False, 'rewritten stub'\n")

#: B3: a locally defined same-named function is not the imported helper.
LOCAL_CALL = (
    "from tests.support.render_equality import render\n\n\n"
    "def assert_renders_identical(**kwargs):\n"
    "    return None\n\n\n"
    "def test_the_strip_is_the_same_after_the_move():\n"
    "    assert_renders_identical(ref='origin/main', tree='.',\n"
    "                              module='delfin.dashboard.panel')\n")

#: B4: the call sits in a helper function the test never calls.
UNCALLED_HELPER = (
    "from tests.support.render_equality import assert_renders_identical\n\n\n"
    "def compare_the_move():\n"
    "    assert_renders_identical(ref='origin/main', tree='.',\n"
    "                              module='delfin.dashboard.panel')\n\n\n"
    "def test_the_strip_is_the_same_after_the_move():\n"
    "    assert True\n")

#: B4: the call sits in a skipped test, which pytest never runs.
SKIPPED_TEST = (
    "import pytest\n\n"
    "from tests.support.render_equality import assert_renders_identical\n\n\n"
    "@pytest.mark.skip(reason='not today')\n"
    "def test_the_strip_is_the_same_after_the_move():\n"
    "    assert_renders_identical(ref='origin/main', tree='.',\n"
    "                              module='delfin.dashboard.panel')\n")

#: B5: ref='HEAD' compares the tree with itself in a landing worktree.
REF_IS_HEAD = (
    "from tests.support.render_equality import assert_renders_identical\n\n\n"
    "def test_the_strip_is_the_same_after_the_move():\n"
    "    assert_renders_identical(ref='HEAD', tree='.',\n"
    "                              module='delfin.dashboard.panel')\n")

#: B5: module= is omitted, so the helper's default tab_settings is compared
#: while the changed dashboard module is another one.
DEFAULT_MODULE = (
    "from tests.support.render_equality import assert_renders_identical\n\n\n"
    "def test_the_strip_is_the_same_after_the_move():\n"
    "    assert_renders_identical(ref='origin/main', tree='.')\n")

#: B5: the changed UI path is under tui/, which the helper cannot render.
TUI_CHANGE_TEST = (
    "from tests.support.render_equality import assert_renders_identical\n\n\n"
    "def test_the_tui_is_the_same():\n"
    "    assert_renders_identical(ref='origin/main', tree='.',\n"
    "                              module='delfin.dashboard.panel')\n")

#: A test that only NAMES it -- in prose, never in code. Not a proof.
MENTIONS_IT = ("def test_the_strip_is_built():\n"
               '    """Rendered by the helper; see render_equality."""\n'
               "    assert True\n")

#: The CALL name in a docstring -- still prose, not a call.
DOCSTRING_MENTIONS_IT = ("def test_the_strip_is_built():\n"
                         '    """Checked with assert_renders_identical."""\n'
                         "    assert True\n")

#: The CALL name in a comment -- still prose, not a call.
COMMENT_MENTIONS_IT = ("def test_the_strip_is_built():\n"
                       "    # assert_renders_identical would go here\n"
                       "    assert True\n")

#: A test file that does not parse: nothing in it is a call.
BROKEN_SYNTAX = ("def test_the_strip(\n"
                 "    # assert_renders_identical\n"
                 "    pass\n")


@pytest.fixture
def repo(tmp_path, monkeypatch):
    return Repo(tmp_path, monkeypatch)


def _bundle(repo, test_source: str, *, ship_helper: bool, name="test_panel.py",
            claim: str = CLAIM, helper: str = HELPER_SOURCE):
    repo.change(PANEL, PANEL_SOURCE)
    repo.change(f"tests/{name}", test_source)
    if ship_helper:
        repo.change(HELPER, helper)
    repo.change("scratch/PR.md", claim)
    repo.commit()


def _findings(repo) -> list[str]:
    result = landcheck.run(repo.wt, repo.base, caged_pytest=_real_pytest,
                           cage=(True, ""))
    return [f for f in result["findings"] if "no test drives it" in f]


def _ui_claims_findings(repo) -> list[str]:
    """The UI-rule findings alone, without running the added tests."""
    lines, _ = landcheck.ui_findings(repo.wt, repo.base)
    return lines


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


def test_b1_a_renders_identical_call_whose_result_is_ignored_is_not_a_proof(repo):
    """B1: a render call whose result nobody checks proves nothing.

    The attack: `renders_identical(...)` called as a bare statement -- it
    returns `(False, why)` on a mismatch and the test still passes. Only
    `assert_renders_identical(...)` or a checked `renders_identical(...)[0]`
    proves the move.
    """
    _bundle(repo, IGNORES_RESULT, ship_helper=True)
    assert _ui_claims_findings(repo), (
        "an ignored renders_identical() result was accepted as proof")


def test_b2_a_bundle_that_rewrites_a_base_helper_is_not_a_proof(repo):
    """B2: once the base carries the helper, the bundle's rewrite is refused.

    The attack: main already has an intact helper, the bundle replaces it with
    its own copy, and the gate judges the bundle's copy. The base copy is the
    one the move must be measured with; any bundle change to the helper path
    is refused.
    """
    repo.advance_main(HELPER, HELPER_SOURCE)
    _bundle(repo, CALLS_IT, ship_helper=True, helper=REWRITTEN_HELPER_SOURCE)
    assert _ui_claims_findings(repo), (
        "a bundle rewriting the base helper was accepted as proof")


def test_b3_a_locally_defined_same_named_call_is_not_a_proof(repo):
    """B3: a locally defined `assert_renders_identical` is not the helper's.

    The attack: the file imports something from the helper module (so the
    module import check passes) but defines and calls its own same-named
    function; the call must be tied to the imported helper binding.
    """
    _bundle(repo, LOCAL_CALL, ship_helper=True)
    assert _ui_claims_findings(repo), (
        "a locally defined assert_renders_identical was accepted as proof")


def test_b4_a_call_outside_a_collected_unskipped_test_is_not_a_proof(
        tmp_path, monkeypatch):
    """B4: the call must sit in a collected, non-skipped test function.

    The attacks: the helper call is in a module-level function no test calls,
    or in a test pytest skips -- none of those runs during the test.
    """
    for name, source in (("b4-uncalled", UNCALLED_HELPER),
                         ("b4-skipped", SKIPPED_TEST)):
        box = tmp_path / name
        box.mkdir()
        repo = Repo(box, monkeypatch)
        _bundle(repo, source, ship_helper=True)
        assert _ui_claims_findings(repo), (
            f"a helper call in {name} was accepted as proof")


def test_b5_the_render_call_must_name_the_base_and_a_changed_dashboard_module(
        tmp_path, monkeypatch):
    """B5: ref= must be the base, module= a CHANGED dashboard module.

    The attacks: ref='HEAD' compares a landing worktree with itself; the
    default module=tab_settings compares a module the bundle did not change;
    a tui/ change is something the helper cannot render at all.
    """
    for name, source, changed_path in (
            ("b5-head", REF_IS_HEAD, PANEL),
            ("b5-default", DEFAULT_MODULE, PANEL),
            ("b5-tui", TUI_CHANGE_TEST, "tui/app.py")):
        box = tmp_path / name
        box.mkdir()
        repo = Repo(box, monkeypatch)
        if changed_path != PANEL:
            repo.change(changed_path, "def render_ui():\n    return 1\n")
        _bundle(repo, source, ship_helper=True)
        assert _ui_claims_findings(repo), (
            f"the render call in {name} was accepted as proof")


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


def test_a_test_that_merely_names_the_call_in_a_docstring_is_not_a_proof(repo):
    """CONTROL: a docstring that names ``assert_renders_identical`` is prose.

    The input that fails when the rule matches the raw file text: the only
    occurrence of the call name is inside the docstring, while the helper is
    shipped, so text matching accepts the file as a proof.
    """
    _bundle(repo, DOCSTRING_MENTIONS_IT, ship_helper=True)
    assert _ui_claims_findings(repo), ("a docstring mention of the call was "
                                       "accepted as proof")


def test_a_test_that_merely_names_the_call_in_a_comment_is_not_a_proof(repo):
    """CONTROL: a comment naming the call proves nothing either.

    The input that fails when the rule reads raw text: ``# `` before the call
    name does not make it a call.
    """
    _bundle(repo, COMMENT_MENTIONS_IT, ship_helper=True)
    assert _ui_claims_findings(repo), ("a comment mention of the call was "
                                       "accepted as proof")


def test_a_test_that_does_not_parse_is_not_a_proof(repo):
    """FAIL CLOSED: a test file that cannot be parsed has no call in it."""
    _bundle(repo, BROKEN_SYNTAX, ship_helper=True)
    assert _ui_claims_findings(repo), ("a test that does not parse was "
                                       "accepted as proof")


def test_a_gutted_shipped_helper_is_not_a_proof(repo):
    """FAIL CLOSED: a same-named stub at the helper path is not the helper.

    The input that fails when ``helper_available`` only checks the path: a
    bundle shipping ``tests/support/render_equality.py`` with one empty
    function and no normalisation would be accepted as a proof of a move.
    """
    _bundle(repo, CALLS_IT, ship_helper=True, helper=GUTTED_HELPER_SOURCE)
    assert _ui_claims_findings(repo), ("a gutted helper was accepted as proof")


def test_a_helper_without_the_trait_walk_is_not_a_proof(repo):
    """An anchor-free helper proves nothing: the trait walk must be there."""
    helper = HELPER_SOURCE.replace(" get_state", "")
    _bundle(repo, CALLS_IT, ship_helper=True, helper=helper)
    assert _ui_claims_findings(repo), ("a helper without get_state was "
                                       "accepted as proof")


def test_a_helper_without_the_reference_normaliser_is_not_a_proof(repo):
    """An anchor-free helper proves nothing: IPY_MODEL must be there."""
    helper = HELPER_SOURCE.replace("IPY_MODEL", "MODEL")
    _bundle(repo, CALLS_IT, ship_helper=True, helper=helper)
    assert _ui_claims_findings(repo), ("a helper without IPY_MODEL was "
                                        "accepted as proof")


def test_a_comment_naming_the_anchors_is_not_an_intact_helper(repo):
    """Anchors named only in a comment or docstring are prose, not the helper.

    The input that fails when ``_helper_intact`` checks the raw source text
    (``anchor in source``): a stub that defines both public functions and
    mentions IPY_MODEL and get_state only in its docstring and a comment. It
    compares nothing, yet the text check calls it the intact helper.
    """
    _bundle(repo, CALLS_IT, ship_helper=True,
            helper=COMMENT_ANCHOR_HELPER_SOURCE)
    assert _ui_claims_findings(repo), ("a stub naming the anchors only in "
                                        "prose was accepted as the helper")


def test_a_helper_that_does_not_parse_is_not_a_proof(repo):
    """FAIL CLOSED: a helper that does not parse is not the intact helper."""
    _bundle(repo, CALLS_IT, ship_helper=True,
            helper="def assert_renders_identical(:\n    pass\n")
    assert _ui_claims_findings(repo), ("a helper that does not parse was "
                                       "accepted as proof")


def test_a_helper_missing_one_entry_point_is_not_a_proof(repo):
    """The intact helper defines BOTH public functions, not just one.

    The input that fails when ``RENDER_FUNCS`` drops a name: a helper with
    both normalisation anchors and only ``renders_identical``.
    """
    helper = HELPER_SOURCE.replace(
        "def assert_renders_identical(**kwargs):\n    pass\n", "")
    assert "assert_renders_identical" not in helper
    _bundle(repo, CALLS_IT, ship_helper=True, helper=helper)
    assert _ui_claims_findings(repo), ("a helper missing "
                                       "assert_renders_identical was "
                                       "accepted as proof")


def test_a_config_file_naming_the_call_is_not_a_proof(repo):
    """A run-configuration file is not the test that proves the move.

    The input that fails when the loop scans every ``tests/*.py``: the only
    occurrence of the call name is in ``tests/conftest.py``, a file that
    decides how a run REPORTS and is never evidence elsewhere in the gate.
    """
    repo.change(PANEL, PANEL_SOURCE)
    repo.change(HELPER, HELPER_SOURCE)
    repo.change("tests/conftest.py",
                "# the render is proven by assert_renders_identical\n")
    repo.change("tests/test_panel.py", "def test_the_strip_is_built():\n"
                                        "    assert True\n")
    repo.change("scratch/PR.md", CLAIM)
    repo.commit()
    assert _ui_claims_findings(repo), ("a conftest comment silenced the "
                                       "UI rule")


def test_a_test_that_calls_renders_identical_proves_a_move(repo):
    """Both helper entry points count: ``renders_identical`` too, with its
    result checked (``assert ... [0]``).

    The input that fails when the accepted-call set drops the second name, or
    when a checked call is not recognised.
    """
    _bundle(repo, CALLS_RENDERS_IDENTICAL, ship_helper=True)
    assert _findings(repo) == [], _findings(repo)


def test_a_dash_bullet_claim_counts_its_content_not_the_dash():
    """A bullet's dash is formatting, not part of the claimed sentence.

    The input that fails when the strip set drops ``-``: ``- the tab is``
    would become a 12-character claim instead of the 10-character content
    below the floor.
    """
    assert landcheck.ui_claims("- the tab is x"), "a bullet claim at the floor "
    assert landcheck.ui_claims("- the tab is") == []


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


def test_an_unreadable_shipped_helper_is_not_a_shipped_helper(repo, monkeypatch):
    """FAIL CLOSED: a shipped helper that cannot be read is not intact."""
    _bundle(repo, CALLS_IT, ship_helper=True)
    from delfin.agent.swarm import member_files
    real = member_files.read_text

    def refuse(wt, rel, **kwargs):
        if rel == HELPER:
            raise OSError("the helper cannot be read")
        return real(wt, rel, **kwargs)

    monkeypatch.setattr(member_files, "read_text", refuse)
    lines, why = landcheck.ui_findings(repo.wt, repo.base)
    assert lines, ("an unreadable shipped helper counted as shipped "
                   f"(why={why!r})")


#: A page MEANT to change: the branch's render shows the new default, the base
#: tree's render does not, both asserted (2026-12-22, a tab gained defaults).
RENDERS_BEFORE_AFTER = (
    "from tests.support import render_equality as eq\n\n\n"
    "def test_the_panel_shows_its_new_default():\n"
    "    page = eq.render('.', module='delfin.dashboard.panel')\n"
    "    assert 'new default' in page\n\n\n"
    "def test_the_base_panel_lacks_it():\n"
    "    assert 'new default' not in eq.render('base', module='delfin.dashboard.panel')\n")

#: One render, asserted: no before/after, so no proof that the page changed.
RENDERS_ONCE = (
    "from tests.support import render_equality as eq\n\n\n"
    "def test_the_panel_shows_its_new_default():\n"
    "    assert 'new default' in eq.render('.', module='delfin.dashboard.panel')\n")

#: Two renders nobody asserts: pages built and thrown away.
RENDERS_UNASSERTED = (
    "from tests.support import render_equality as eq\n\n\n"
    "def test_the_panel_builds():\n"
    "    page = eq.render('.', module='delfin.dashboard.panel')\n"
    "    other = eq.render('base', module='delfin.dashboard.panel')\n"
    "    assert True\n")


def test_an_asserted_before_after_render_pair_proves_a_page_meant_to_change(repo):
    _bundle(repo, RENDERS_BEFORE_AFTER, ship_helper=True)
    assert _ui_claims_findings(repo) == [], _ui_claims_findings(repo)


def test_a_single_render_is_not_a_proof(repo):
    _bundle(repo, RENDERS_ONCE, ship_helper=True)
    assert _ui_claims_findings(repo), "one render without a base side was accepted"


def test_renders_whose_pages_are_never_asserted_are_not_a_proof(repo):
    _bundle(repo, RENDERS_UNASSERTED, ship_helper=True)
    assert _ui_claims_findings(repo), "unasserted renders were accepted"

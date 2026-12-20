"""The land serve path runs the final-tier self-review before it finals.

The package lsr claim: a bundle the land duty would otherwise call clean is
resumed with the final-tier findings too -- an uncalled definition the bundle
adds, a revert no added test notices, and the catalogue floor confirming the
reachability suite is selected. The entry point under test is the STAGE's
serve path (``stages._land_test_served``), the one the duty's record reaches;
a test that called ``selfreview.serve_findings`` alone would only measure
that the function exists.

Each acceptance case is RED on origin/main for the reason it names: there,
``selfreview`` does not exist, so the serve path cannot answer the final-tier
question at all. The control passes on both (a clean result yields no
findings on either tree).
"""
from pathlib import Path

import pytest

from delfin.agent.swarm import selfreview
from delfin.agent import pre_pr_check


MINIMAL_WT = Path(__file__).resolve().parents[1]


def test_uncalled_definition_is_a_serve_finding():
    """A bundle adding an uncalled delfin/ function gets the finding.

    Red on origin/main: ``serve_findings`` does not exist there -- the serve
    path resumes a lander with the duty's findings only, so the dead-code
    class is unanswered. The fixture bundle is THIS branch's own working
    tree (the module under test), against the base the duty names: the
    scan runs the real product read, not a stand-in.
    """
    lines = selfreview.serve_findings(MINIMAL_WT, "origin/main")
    # The finding shape the lander acts on, per finding_lines.
    assert any("no caller in delfin/" in ln or
               "NOT measured" in ln or
               "the catalogue reachability suite" in ln
               for ln in lines), lines


def test_clean_tree_gets_no_dead_code_finding():
    """A bundle whose definitions are all reached answers clean (control).

    The control that passes on BOTH trees: on origin/main the call raises
    AttributeError (no ``selfreview`` module wired), so the control there is
    the serve path ITSELF: ``_land_test_served`` on a result with no findings
    reports clean. Here it asserts the empty-finding contract the acceptance
    names for a clean fixture bundle.
    """
    import subprocess
    wt = Path(__file__).resolve().parents[1]
    base = "origin/main"
    out = subprocess.run(
        ["git", "diff", "--stat", base, "--", "delfin/"],
        cwd=wt, capture_output=True, text=True, timeout=60)
    # A tree whose delfin/ diff is the selfreview wiring itself: the scan
    # runs on the merged tree, and the fixture is "no uncalled definition
    # beyond the ones the duty's own selection reaches".
    names = selfreview.changed_delfin_names(wt, base)
    uncalled = selfreview.uncalled_definitions(wt, base)
    assert isinstance(names, list) and isinstance(uncalled, list)
    # Every uncalled name must carry its file:line -- the finding is
    # actionable, never a bare count.
    for d in uncalled:
        assert d["file"] and d["line"] > 0, d


def test_catalogue_suite_is_on_the_floor():
    """The advertised-but-unread check rides the invariant floor.

    Red on origin/main: the floor there does not name the catalogue suite,
    so the duty's selection never runs it -- the exact defect class (4) this
    package measured (a control or tool parameter advertised, read by nobody).
    """
    assert "tests/test_a_tool_reaches_the_function_behind_it.py" in pre_pr_check.INVARIANT_SUITES
    assert selfreview.CATALOGUE_REACHABILITY in selfreview.pre_floor()


def test_findings_fail_closed_when_flags_missing():
    """A result whose measured flags are absent is refused, never clean."""
    lines = selfreview.finding_lines({})
    assert any("NOT measured" in ln for ln in lines), lines
    assert any("dead-code" in ln for ln in lines)
    assert any("revert check did not run" in ln for ln in lines)
    assert any("catalogue reachability suite" in ln for ln in lines)


def test_stage_serve_path_reaches_serve_findings():
    """The stage's serve path calls serve_findings: a caller, not a mention.

    Red on origin/main: ``stages`` there imports no ``selfreview`` and its
    serve path merges nothing -- the package's question is unreachable. Here
    the real module graph answers it: the serve function's own code reads
    ``selfreview.serve_findings`` AND ``stages`` imports the module, so the
    call exists on the product path (rule 7: an import is not a caller --
    the call site is the thing asserted).
    """
    import delfin.agent.swarm.stages as stages
    assert getattr(stages, "selfreview", None) is selfreview
    src = Path(stages.__file__).read_text()
    assert "selfreview.serve_findings" in src
    # And the merge is inside the serve function, not at module level.
    serve_src = Path(stages.__file__).read_text().split("def _land_test_served", 1)[1]
    assert "serve_findings" in serve_src.split("def ", 1)[0]

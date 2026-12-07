"""The self-check names a UI behaviour PR.md claims and no test drives.

Field report 2026-12-07: a lander answered "SHOULD LAND: YES" while central
functions of a dashboard feature were missing. Every test it ran passed,
because every one of them checked the Python side -- the panel built its
object -- and none of them drove a page. The claim was in ``scratch/PR.md``
and nothing measured it.

The property: a bundle that changes a UI path AND whose report says what a
person sees or does must carry a test that DRIVES a page (or a terminal
session). Otherwise the self-check reports it, and the lander reads the
sentence.

Driven through the self-check's own entry (``landcheck.run``), on the
published planted-repository fixture, with the real-pytest seam the product
itself accepts -- not through the helper, so what is measured is the finding
a lander reads and not that a function exists.

GREEN on the base for the control case (a bundle with no UI change, and one
whose claim is driven) and RED there for the other two, where the base
reports nothing because it has no such check.
"""

from __future__ import annotations

import pytest

from delfin.agent.swarm import landcheck

# The planted repository, its git helper and the real-pytest seam are the
# harness suite's published fixtures; importing them keeps ONE definition of
# "a bundle" rather than a second, weaker fake that would prove the fake.
from test_the_harness_runs_the_landers_self_check import (   # noqa: F401
    RUN, TID, Repo, _git, _real_pytest)

#: A dashboard module that paints something: the path the change touches.
PANEL = "delfin/dashboard/panel.py"
PANEL_SOURCE = ('def build_status_strip(status):\n'
                '    """The strip a person sees above the chat."""\n'
                '    return {"text": status}\n')

#: What the report claims about it, in the words a report uses for a page.
CLAIM = ("## Item\n\n"
         "| item | decision | test | reason |\n|---|---|---|---|\n"
         "| p1 | the status strip shows on the page | `tests/test_panel.py` | "
         "a person sees it above the chat |\n")

#: A test that only builds the object -- the gap this check is for.
PYTHON_SIDE_ONLY = ("from delfin.dashboard.panel import build_status_strip\n"
                    "\n\n"
                    "def test_the_strip_is_built():\n"
                    "    assert build_status_strip('ok') == {'text': 'ok'}\n")

#: A test that drives a page, as this repository drives one.
DRIVES_THE_PAGE = ("from delfin.dashboard.panel import build_status_strip\n"
                   "\n\n"
                   "def test_the_strip_is_on_the_page():\n"
                   "    # scripts/page_check.py renders the real page; the\n"
                   "    # strip is read out of the rendered DOM.\n"
                   "    page = page_check.render()\n"
                   "    assert build_status_strip('ok')['text'] in page\n")


@pytest.fixture
def repo(tmp_path, monkeypatch):
    return Repo(tmp_path, monkeypatch)


def _bundle(repo, claim: str, test_source: str, *, touches_ui: bool = True):
    """A bundle that changes the panel, ships a test, and reports on itself."""
    if touches_ui:
        repo.change(PANEL, PANEL_SOURCE)
    repo.change("tests/test_panel.py", test_source)
    repo.change("scratch/PR.md", claim)
    repo.commit()


def _run(repo) -> dict:
    return landcheck.run(repo.wt, repo.base, caged_pytest=_real_pytest,
                         cage=(True, ""))


def test_a_ui_claim_no_test_drives_is_a_finding(repo):
    """The field case: the panel changes, the report says what a person sees,
    and every test only builds the object."""
    _bundle(repo, CLAIM, PYTHON_SIDE_ONLY)
    result = _run(repo)
    named = [f for f in result["findings"] if "no test drives it" in f]
    assert named, result["findings"]
    # The sentence carries the CLAIM, so a lander reads what it said rather
    # than a category: the words "on the page" are the report's own.
    assert "on the page" in named[0], named[0]
    # And it names what the bundle changed, so the lander knows where to look.
    assert PANEL in named[0], named[0]
    assert result["ok"] is False


def test_a_claim_a_page_test_drives_is_not_a_finding(repo):
    """CONTROL. The same claim, with a test that drives a page: no finding.

    The input that would make this fail is a check that reports every UI
    change -- the shape of a gate nobody can pass, and one a lander would
    learn to ignore.
    """
    _bundle(repo, CLAIM, DRIVES_THE_PAGE)
    result = _run(repo)
    assert not [f for f in result["findings"] if "no test drives it" in f], \
        result["findings"]


def test_a_bundle_that_touches_no_ui_owes_no_page(repo):
    """CONTROL. The same claim in a report whose bundle changes no UI path.

    A report is prose: it may mention a page it read about. The check needs a
    UI change behind the claim, and this bundle has none.
    """
    _bundle(repo, CLAIM, PYTHON_SIDE_ONLY, touches_ui=False)
    result = _run(repo)
    assert not [f for f in result["findings"] if "no test drives it" in f], \
        result["findings"]


def test_a_report_that_cannot_be_read_is_not_a_clean_answer(repo):
    """FAIL CLOSED. The claim cannot be judged when PR.md cannot be read.

    The input: a bundle that changes a UI path and writes NO report. Reading
    nothing there must say so; returning an empty finding list would report
    "no unproven claim" about a report nobody read, which is the silent pass
    this gate exists to refuse.
    """
    repo.change(PANEL, PANEL_SOURCE)
    repo.change("tests/test_panel.py", PYTHON_SIDE_ONLY)
    repo.commit()
    lines, why = landcheck.ui_findings(repo.wt, repo.base)
    assert lines == [], lines
    assert "PR.md" in why, why


def test_the_claim_words_are_matched_as_whole_words():
    """The rule itself: a sentence claims a UI behaviour only by these words.

    The input that fails a looser rule: "today the day is done" contains "day"
    inside "today" and must claim nothing, while "the button is on the page"
    must claim something.
    """
    assert landcheck.ui_claims("today the day is done and nothing more") == []
    claims = landcheck.ui_claims("the button is on the page for every member")
    assert len(claims) == 1, claims

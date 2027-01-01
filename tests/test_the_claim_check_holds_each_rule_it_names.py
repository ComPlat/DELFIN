"""Every rule of the claim check is pinned by a test that kills its mutant.

The land duty's mutation pass measured 12 of 25 mutants of
``delfin/agent/swarm/claim_gate.py`` surviving the tests the bundle added:
the last entry of ``UI_PATHS``, the last word of ``UI_WORDS``, the last page
driver pattern, the sentence-length cut and its seam, the whole-word match,
the "real run" and "measured" verb conditions, the empty-claims early
return, the page-driver early return, the ``ui`` kind switch, and the
real-run row read in ``record_from_scratch``.

Each test is RED on origin/main (the module is not there) and on the named
mutant of this branch, and GREEN on the branch. The Repo fixture is the
planted repository the harness suite publishes -- one definition of "a
bundle", not a second, weaker fake.
"""

from __future__ import annotations

import json

import pytest

from delfin.agent.swarm import wave

try:
    from delfin.agent.swarm import claim_gate
except ImportError:  # RED on origin/main: no module owns the claim check
    claim_gate = None

from test_the_harness_runs_the_landers_self_check import Repo  # noqa: E402

RUN = "r300"
TID = "clm-int"

UI_PATH = "delfin/dashboard/panel.py"
UI_SOURCE = "def build():\n    return 1\n"

#: A report that claims what a person sees, in the words a report uses.
CLAIM = "the status strip shows on the page for every member\n"

#: A test that only builds the object -- no page driver.
PYTHON_SIDE_ONLY = "def test_panel():\n    assert True\n"

#: A test that drives a page, as this repository does.
DRIVES_THE_PAGE = (
    "import subprocess\n\n\n"
    "def test_panel_on_page():\n"
    "    subprocess.run(['page_check'])\n"
)


@pytest.fixture
def repo(tmp_path, monkeypatch):
    return Repo(tmp_path, monkeypatch)


def _wt_with_pr(tmp_path, text: str):
    wt = tmp_path / "member"
    (wt / "scratch").mkdir(parents=True, exist_ok=True)
    (wt / "scratch" / "PR.md").write_text(text)
    return wt


def _bundle(repo, test_source: str) -> None:
    repo.change(UI_PATH, UI_SOURCE)
    repo.change("tests/test_panel.py", test_source)
    repo.change("scratch/PR.md", CLAIM)
    repo.commit()


def test_the_page_check_path_is_a_ui_path():
    """Kills the mutant that drops ``scripts/page_check.py`` from UI_PATHS."""
    assert claim_gate is not None, "base: no claim check module"
    assert claim_gate.is_ui_path("scripts/page_check.py") is True
    assert claim_gate.is_ui_path("delfin/agent/swarm/wave.py") is False


def test_a_sentence_naming_the_window_claims_a_ui_behaviour():
    """Kills the mutant that drops ``window`` from UI_WORDS, and the one that
    negates the whole-word match (a non-UI sentence must claim nothing)."""
    assert claim_gate is not None, "base: no claim check module"
    claims = claim_gate.ui_claims("the status window shows the result")
    assert claims == ["the status window shows the result"], claims
    assert claim_gate.ui_claims("today the day is done and nothing more") == []


def test_a_sentence_of_exactly_the_cut_length_still_claims():
    """Kills ``len(s) < 12`` flipped to ``<=`` (a 12-char claim is kept) and
    negated (a short sentence with a UI word must still claim nothing)."""
    assert claim_gate is not None, "base: no claim check module"
    # Exactly 12 characters after stripping: ``len < 12`` is false, so it claims.
    assert claim_gate.ui_claims("see the page") == ["see the page"]
    # 8 characters: skipped by the cut; the negated cut would claim it.
    assert claim_gate.ui_claims("in a tab") == []


def test_whole_word_ui_claim_matches_and_unrelated_sentence_does_not():
    """Kills the negated whole-word match in both directions."""
    assert claim_gate is not None, "base: no claim check module"
    claims = claim_gate.ui_claims("the button is on the page for every member")
    assert len(claims) == 1, claims
    assert claim_gate.ui_claims("today the day is done and nothing more") == []


def test_xdotool_drives_a_page():
    """Kills the mutant that drops ``xdotool`` from PAGE_DRIVERS."""
    assert claim_gate is not None, "base: no claim check module"
    assert claim_gate.drives_a_page(
        "subprocess.run(['xdotool', 'type', 'x'])\n") is True
    assert claim_gate.drives_a_page("def test_panel():\n    assert True\n") is False


def test_a_real_run_claim_is_backed_by_its_record(tmp_path):
    """Kills the negated ``real run`` condition in both directions."""
    assert claim_gate is not None, "base: no claim check module"
    wt = _wt_with_pr(tmp_path, "the run has a real run behind it\n")
    backed = {"tests": ["t"], "tests_run": 1, "realrun_rows": 2}
    assert claim_gate.unsupported_claims(wt, backed) == []
    unbacked = {"tests": ["t"], "tests_run": 1, "realrun_rows": 0}
    got = claim_gate.unsupported_claims(wt, unbacked)
    assert len(got) == 1 and got[0]["kind"] == "verb", got
    # A negated sentence is not a claim.
    neg = _wt_with_pr(tmp_path / "neg", "the sample has no real run yet\n")
    assert claim_gate.unsupported_claims(neg, unbacked) == []


def test_a_measured_claim_needs_a_measured_record(tmp_path):
    """Kills the negated ``measured`` condition in both directions."""
    assert claim_gate is not None, "base: no claim check module"
    wt = _wt_with_pr(tmp_path, "the selection measured cleanly\n")
    good = {"tests": ["t"], "tests_run": 1}
    assert claim_gate.unsupported_claims(wt, good) == []
    bad = {"tests": [], "tests_run": 0}
    got = claim_gate.unsupported_claims(wt, bad)
    assert len(got) == 1 and got[0]["claim"].lower() == "measured", got


def test_the_realrun_rows_are_read_for_the_named_member(tmp_path, monkeypatch):
    """Kills the negated ``run and tid`` guard in record_from_scratch."""
    assert claim_gate is not None, "base: no claim check module"
    root = tmp_path / "waves"
    run_dir = root / RUN
    run_dir.mkdir(parents=True)
    (run_dir / "events.jsonl").write_text(
        json.dumps({"kind": "realrun", "id": TID,
                    "rows": [{"probe": "p"}]}) + "\n"
        + json.dumps({"kind": "realrun", "id": "other",
                      "rows": [{"probe": "q"}]}) + "\n")
    monkeypatch.setattr(wave, "root", lambda: root)
    wt = tmp_path / "member"
    (wt / "scratch").mkdir(parents=True)
    rec = claim_gate.record_from_scratch(wt, RUN, TID)
    assert rec["realrun_rows"] == 1, rec
    assert rec["not_measured"] == "", rec


def test_a_ui_claim_with_no_page_driving_test_is_reported(repo):
    """Kills the negated ``ui`` kind switch, the negated empty-claims return
    and the negated page-driver return on the reported side."""
    assert claim_gate is not None, "base: no claim check module"
    _bundle(repo, PYTHON_SIDE_ONLY)
    got = claim_gate.claim_findings(repo.wt, None, base=repo.base,
                                    kinds=("ui",))
    assert got["ui"], got
    assert got["ui_error"] == "", got


def test_a_ui_claim_a_page_driving_test_covers_is_not_reported(repo):
    """Kills the negated page-driver return on the covered side."""
    assert claim_gate is not None, "base: no claim check module"
    _bundle(repo, DRIVES_THE_PAGE)
    got = claim_gate.claim_findings(repo.wt, None, base=repo.base,
                                    kinds=("ui",))
    assert got["ui"] == [], got
    assert got["ui_error"] == "", got


def test_the_ui_class_runs_only_when_asked_for(repo):
    """Kills the negated ``"ui" in kinds`` switch: asking for count/verb must
    skip the UI class, asking for ui must run it."""
    assert claim_gate is not None, "base: no claim check module"
    _bundle(repo, PYTHON_SIDE_ONLY)
    got = claim_gate.claim_findings(repo.wt, None, base=repo.base,
                                    kinds=("count", "verb"))
    assert got["ui"] == [], got
    got = claim_gate.claim_findings(repo.wt, None, base=repo.base,
                                    kinds=("ui",))
    assert got["ui"], got

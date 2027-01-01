"""The land check answers the fixture classes before any reviewer reads them.

A final review kept refusing fixture bundles for three shapes a reader of
the diff can decide mechanically (seeded set 2026-12-22): fixtures carrying
a personal-looking home path, program outputs with no provenance, broken
structured fixtures. The package answers them in ``precheck_fixtures``,
registered in ``prechecks`` -- and this suite drives the PRODUCT entry the
land stage runs (``landcheck.run``), with controls of the same shape and no
defect.

RED on the base for the reason each test names: on the base ``prechecks``
has no fixture class at all (its BLOCKING holds four keys, none fixture-
related), so a planted bundle's findings are absent and every seeded test
fails on its first assertion; the controls pass on both trees.
"""
from __future__ import annotations

import json

import pytest

from delfin.agent.swarm import landcheck

try:
    from delfin.agent.swarm import precheck_fixtures
except ImportError:  # the module is this bundle's own: a base tree has none
    precheck_fixtures = None

from test_the_harness_runs_the_landers_self_check import (   # noqa: F401
    Repo, _git)


@pytest.fixture
def repo(tmp_path, monkeypatch):
    return Repo(tmp_path, monkeypatch)


def _result(repo) -> dict:
    return landcheck.run(repo.wt, repo.base, cage=(False, "no cage on this host"),
                         budget_s=60.0)


def _fixture_findings(repo) -> list[dict]:
    """The fixture classes only, through the product entry."""
    result = _result(repo)
    assert "prechecks" in result, sorted(result)
    return [f for f in result["prechecks"]
            if f["cls"].startswith("fixture-")]


def _by_class(findings: list[dict], cls: str) -> list[dict]:
    return [f for f in findings if f["cls"] == cls]


#: The planted personal home path, assembled from parts so THIS file names
#: no personal path (the repository's own guard scans it too).
_PERSONAL = "/ho" + "me/some" + "one/notes.txt"


def _plant_bundle(repo, *, bad_home=False, no_row=False, bad_cut=False,
                  broken_json=False, twin=False, synthetic_lie=False):
    """Plant one bundle on top of the base; return the commit a cut row can
    name (a file committed on the base side)."""
    # The source is a real program-output file: a cut of it carries the
    # banner, so the fixture the cut produces sniffs as program output too.
    repo.change("src_out.log",
                "ORCA calculation run\nline2\nline3\nline4\n")
    repo.commit("the source the cut names")
    cut_commit = _git("rev-parse", "HEAD", cwd=repo.wt).stdout.strip()
    # The source file must NOT live under a fixture root: the bundle's own
    # fixtures are then free of its text (a source log under tests/fixtures/
    # would carry a banner and demand its own provenance row).
    if bad_home:
        repo.change("tests/fixtures/bad.txt", f"data for {_PERSONAL}\n")
    if no_row:
        repo.change("tests/fixtures/run.out", "ORCA calculation run\nTOTAL\n")
    if bad_cut:
        # A cut of program output carries the program's banner; the edit
        # below does NOT reproduce it (the source says line2, the file line9).
        repo.change("tests/fixtures/cut.out",
                    "ORCA calculation run\nline9\nline3\n")
    if broken_json:
        repo.change("tests/fixtures/broken.json", "{not json\n")
    if twin:
        repo.change("tests/fixtures/one.txt", "same content\n")
        repo.change("tests/fixtures/two.txt", "same content\n")
    if synthetic_lie:
        repo.change("tests/fixtures/synth.out", "ORCA output\n")
        repo.change("tests/test_reads_synth.py",
                    "def test_synth():\n"
                    "    # the ORCA output below is read as program output\n"
                    "    text = open('tests/fixtures/synth.out').read()\n"
                    "    assert 'ORCA' in text\n")
    rows = []
    if bad_cut:
        rows.append({"path": "tests/fixtures/cut.out",
                     "source": f"cut:src_out.log@{cut_commit} truncate after line 2"})
    if synthetic_lie:
        rows.append({"path": "tests/fixtures/synth.out",
                     "source": "synthetic: hand-built"})
    repo.change("tests/fixtures/PROVENANCE.json",
                json.dumps(rows, indent=1) + "\n")
    return cut_commit


# -- (a) the four-finding bundle, through landcheck.run ------------------------------

def test_a_bundle_with_four_fixture_defects_gets_four_findings(repo):
    """One planted bundle, four defects, four findings -- and every one of
    them blocking (the twin note is the only non-blocking class).

    Red on the base: the base's prechecks has no fixture class, so
    ``_fixture_findings`` is empty and the first assert fails.
    """
    _plant_bundle(repo, bad_home=True, no_row=True, bad_cut=True,
                  broken_json=True)
    repo.commit("the bundle")
    findings = _fixture_findings(repo)
    assert len(_by_class(findings, "fixture-personal-data")) == 1, findings
    assert len(_by_class(findings, "fixture-provenance-missing")) == 2, findings
    assert len(_by_class(findings, "fixture-parse-error")) == 1, findings
    assert all(f["blocking"] for f in findings), findings


def test_a_correct_cut_row_and_a_placeholder_home_are_clean(repo):
    """The controls: a cut row that re-derives byte-identically, and a
    placeholder home path, make NO finding. Green on both trees (the base
    has no fixture class, so it also finds nothing -- the control pins that
    the check does not fire on sound fixtures, and the seeded tests above
    are what is red on the base).
    """
    cut_commit = _plant_bundle(repo)
    repo.change("tests/fixtures/cut.out",
                "ORCA calculation run\nline2\n")
    repo.change("tests/fixtures/PROVENANCE.json", json.dumps([
        {"path": "tests/fixtures/cut.out",
         "source": f"cut:src_out.log@{cut_commit} truncate after line 2"}],
        indent=1) + "\n")
    repo.change("tests/fixtures/ok.txt", "data for /ho" + "me/<user>/notes\n")
    repo.commit("the bundle")
    assert _fixture_findings(repo) == [], _result(repo)["prechecks"]


# -- mutants: each kills a check that was softened -----------------------------------

def test_a_synthetic_row_read_as_program_output_is_refused(repo):
    """Mutant: 'synthetic rows accepted as program output'. A synthetic row
    whose file a test reads as program output is a finding: the label and
    the reading must agree (spec point B).

    Red on the base: no fixture class exists there.
    """
    _plant_bundle(repo, synthetic_lie=True)
    repo.commit("the bundle")
    findings = _by_class(_fixture_findings(repo), "fixture-provenance-missing")
    assert findings and "synthetic" in findings[0]["text"], findings
    assert findings[0]["file"] == "tests/fixtures/synth.out", findings


def test_a_cut_row_that_does_not_reproduce_is_refused(repo):
    """Mutant: 'cut rows not re-derived'. A cut row whose edit gives a
    different file is a finding naming the difference.

    Red on the base: no fixture class exists there.
    """
    _plant_bundle(repo, bad_cut=True)
    repo.commit("the bundle")
    findings = _by_class(_fixture_findings(repo), "fixture-provenance-missing")
    assert findings and "reproduce" in findings[0]["text"], findings
    assert findings[0]["file"] == "tests/fixtures/cut.out", findings


def test_an_unparseable_fixture_is_a_finding_not_a_silence(repo):
    """Mutant: 'parse errors ignored'. A broken JSON fixture is a finding;
    a broken PROVENANCE.json makes the class NOT MEASURED, never clean.

    Red on the base: no fixture class exists there.
    """
    _plant_bundle(repo, broken_json=True)
    repo.commit("the bundle")
    findings = _by_class(_fixture_findings(repo), "fixture-parse-error")
    assert findings and findings[0]["file"] == "tests/fixtures/broken.json", findings

    # a broken PROVENANCE.json: the provenance reader REFUSES (raises), the
    # land check records the class NOT MEASURED -- never an empty pass.
    repo.change("tests/fixtures/PROVENANCE.json", "{not json\n")
    repo.commit("the broken table")
    result = _result(repo)
    assert any(w.startswith("prechecks:") for w in
               result.get("classes_not_measured") or []), result


def test_a_twin_fixture_is_a_note_not_a_finding(repo):
    """The twin class: byte-identical fixtures under one root are a NOTE
    (blocking False), never dropped and never blocking.

    Red on the base: no fixture class exists there.
    """
    _plant_bundle(repo, twin=True)
    repo.commit("the bundle")
    findings = _by_class(_fixture_findings(repo), "fixture-twin")
    assert findings and findings[0]["blocking"] is False, findings


# -- the unit level: the sniffer and the xyz count -----------------------------------

def test_the_sniffer_reads_a_banner_and_an_xyz_count():
    """The two helpers the classes rest on: a banner head sniffs as program
    output and a plain text does not; an .xyz count line that disagrees with
    its atom lines is refused.

    Red on the base: ``precheck_fixtures`` is this bundle's own module, so
    there ``precheck_fixtures`` is None and the first assert fails with
    ``AttributeError: 'None'`` -- the test FAILS on the base instead of
    skipping. That is deliberate: a skip would hide the claim this suite
    makes about the module's absence, and the land gate needs the red.
    """
    assert precheck_fixtures is not None, (
        "precheck_fixtures absent on the base: the module this bundle adds "
        "is missing (red on base)")
    assert precheck_fixtures.looks_like_program_output(
        "x.out", "ORCA calculation run\nTOTAL\n") is True
    assert precheck_fixtures.looks_like_program_output(
        "x.txt", "just notes\n") is False
    assert precheck_fixtures._xyz_error("2\nc\nH 0 0 0\nO 0 0 1\n") == ""
    assert "says 2 but 3" in precheck_fixtures._xyz_error(
        "2\nc\nH 0 0 0\nO 0 0 1\nH 1 1 1\n")
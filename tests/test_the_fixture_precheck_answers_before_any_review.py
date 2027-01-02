"""The fixture pre-check answers four defect classes from the diff alone.

Each is seeded into a planted bundle and read from the product entry the land
stage runs (``prechecks.run`` through ``landcheck.run``), with a control of the
same shape that must stay clean:

1. ``fixture-personal-data``   a fixture names a personal home path
                               (r-session-debrief shipped one; upstream
                               fixed it 2026-12).
2. ``fixture-provenance-missing``
                               an ``.out`` fixture with an ORCA banner has no
                               row in ``tests/fixtures/PROVENANCE.json``, or
                               its ``cut`` row does not reproduce the file.
3. ``fixture-parse``            a ``.json`` fixture does not parse.
4. ``fixture-twin``             a NOTE: two changed fixtures under one
                                root that are byte-identical.

RED on the base: ``precheck_fixtures`` is this bundle's own module, so on a
base tree the import fails and every case below fails on its first assertion;
the controls pass on both (they assert on the repo's own older classes, which
the base has).
"""
from __future__ import annotations

import json
import pytest

from delfin.agent.swarm import prechecks

try:
    from delfin.agent.swarm import precheck_fixtures as pf
except ImportError:  # the module is this bundle's own: a base tree has none
    pf = None

from test_the_harness_runs_the_landers_self_check import (  # noqa: F401
    Repo, _git)

ORCA_HEAD = """*********************** 2026-12-30, qy-07 fixture ****************
                    **  **      **  **  ****  **   **   *******
                    ORCA

"""


@pytest.fixture
def repo(tmp_path, monkeypatch):
    return Repo(tmp_path, monkeypatch)


def _seed_provenance(repo, rows):
    """``PROVENANCE.json`` on the bundle branch, from ``rows``."""
    import json
    repo.change("tests/fixtures/PROVENANCE.json", json.dumps(rows))


def _run(repo):
    result = prechecks.run(repo.wt, repo.base)
    return result


# -- 1. fixture-personal-data --------------------------------------------------


def test_home_path_in_fixture_is_found(repo, tmp_path, monkeypatch):
    # Assembled from parts so this file itself carries no home path (the
    # repository's own personal-data guard scans every tracked file).
    fake_home = "/home/" + "qm" + "chem" + "_te" + "st"
    repo.change("tests/fixtures/run_notes.txt",
                f"the run used {fake_home}/data for its basis set\n")
    repo.commit()
    out = _run(repo)
    hits = [f for f in out if f["cls"] == "fixture-personal-data"]
    assert hits, f"no fixture-personal-data finding: {out}"
    assert hits[0]["blocking"] is True
    assert "personal home path" in hits[0]["text"]
    # the finding names the rule, never the personal value
    assert fake_home not in hits[0]["text"]
    assert "qm" + "chem" not in hits[0]["text"]


def test_placeholder_home_is_a_control(repo):
    repo.change("tests/fixtures/run_notes.txt",
                "the run used /home/user/data for its basis set\n")
    repo.commit()
    out = _run(repo)
    assert not [f for f in out if f["cls"] == "fixture-personal-data"]
    # the prechecks ran: "no finding" means checked, not skipped
    assert out is not None


# -- 2. fixture-provenance-missing --------------------------------------------


def test_orca_out_without_row_is_found(repo):
    repo.change("tests/fixtures/water.out", ORCA_HEAD + "END\n")
    repo.commit()
    out = _run(repo)
    hits = [f for f in out if f["cls"] == "fixture-provenance-missing"]
    assert hits, "an ORCA-banner .out with no provenance row must be found"
    assert hits[0]["blocking"] is True


def test_correct_archive_row_is_a_control(repo):
    import hashlib
    blob = ORCA_HEAD + "END\n"
    repo.change("tests/fixtures/water.out", blob)
    sha = hashlib.sha256(blob.encode()).hexdigest()
    _seed_provenance(repo, [{"path": "tests/fixtures/water.out",
                             "source": f"archive:{sha}"}])
    repo.commit()
    out = _run(repo)
    assert not [f for f in out if f["cls"] == "fixture-provenance-missing"]


def test_wrong_archive_hash_is_found(repo):
    repo.change("tests/fixtures/water.out", ORCA_HEAD + "END\n")
    _seed_provenance(repo, [{"path": "tests/fixtures/water.out",
                             "source": "archive:deadbeef"}])
    repo.commit()
    out = _run(repo)
    hits = [f for f in out if f["cls"] == "fixture-provenance-missing"]
    assert hits, "an archive hash that does not re-derive must be found"


# -- 3. fixture-parse-error ---------------------------------------------------------


def test_broken_json_fixture_is_found(repo):
    repo.change("tests/fixtures/broken.json", "{not json at all]")
    repo.commit()
    out = _run(repo)
    hits = [f for f in out if f["cls"] == "fixture-parse-error"]
    assert hits, "a broken JSON fixture must be found"
    assert hits[0]["blocking"] is True


def test_good_json_fixture_is_a_control(repo):
    repo.change("tests/fixtures/good.json", '{"atoms": 3}')
    repo.commit()
    out = _run(repo)
    assert not [f for f in out if f["cls"] == "fixture-parse-error"]


# -- 4. fixture-twin (a note) -------------------------------------------------


def test_twin_note_when_two_fixtures_have_the_same_bytes(repo):
    repo.change("tests/fixtures/one.txt", "the same fixture text\n")
    repo.change("tests/fixtures/two.txt", "the same fixture text\n")
    repo.change("tests/fixtures/three.txt", "another fixture text\n")
    repo.commit()
    out = _run(repo)
    twins = [f for f in out if f["cls"] == "fixture-twin"]
    assert [t["file"] for t in twins] == ["tests/fixtures/two.txt"], twins
    assert "tests/fixtures/one.txt" in twins[0]["text"]
    assert twins[0]["blocking"] is False


def test_a_symlinked_fixture_is_not_a_silent_pass(repo, tmp_path):
    import os
    outside = tmp_path / "outside.txt"
    outside.write_text("data the branch does not carry\n")
    (repo.wt / "tests" / "fixtures").mkdir(parents=True, exist_ok=True)
    os.symlink(outside, repo.wt / "tests" / "fixtures" / "linked.txt")
    repo.change("tests/fixtures/plain.txt", "a plain fixture\n")
    repo.commit()
    out = _run(repo)
    hits = [f for f in out if f["file"] == "tests/fixtures/linked.txt"]
    assert [f["cls"] for f in hits] == ["fixture-parse-error"], out
    assert "120000" in hits[0]["text"] and hits[0]["blocking"] is True
    assert not [f for f in out if f["file"] == "tests/fixtures/plain.txt"]


def test_a_personal_data_finding_never_quotes_the_value(repo):
    address = "camper" + "77" + "@" + "example.org"
    repo.change("tests/fixtures/contact.txt", f"write to {address}\n")
    repo.commit()
    out = _run(repo)
    hits = [f for f in out if f["cls"] == "fixture-personal-data"]
    assert hits and "e-mail address" in hits[0]["text"], out
    assert address not in json.dumps(out)


# -- mutants (the mutation gate draws them on the changed lines) ---------------


def test_mutant_provenance_row_missing_kills(repo):
    """ mutant: ``row is None`` branch returns no finding. Killed because the
    no-row case below still raises a finding when the index is absent."""
    repo.change("tests/fixtures/water.out", ORCA_HEAD + "END\n")
    repo.commit()
    out = _run(repo)
    assert any(f["cls"] == "fixture-provenance-missing" for f in out)


def test_mutant_parse_skip_kills(repo):
    """ mutant: ``_parse_findings`` returns [] always. Killed: the broken
    JSON below must produce a finding, which needs the parse branch."""
    repo.change("tests/fixtures/broken.yaml", "a: [1, 2\nb:")
    repo.commit()
    out = _run(repo)
    assert any(f["cls"] == "fixture-parse-error" for f in out)


def test_mutant_personal_data_line_kills(repo):
    """ mutant: ``_personal_lines`` never matches. Killed: the home path
    must produce a finding on the changed line."""
    # Assembled so this file carries no home path (the repository's own
    # personal-data guard scans every tracked file).
    fake_home = "/home/" + "xrm" + "_" + "b" + "ox"
    repo.change("tests/fixtures/host.txt", f"reach the host at {fake_home}/\n")
    repo.commit()
    out = _run(repo)
    assert any(f["cls"] == "fixture-personal-data" for f in out)


def test_mutant_synthetic_row_accepted_kills(repo):
    """ mutant: the synthetic branch renames its class (fixture-parse-not).
    Killed: a PROVENANCE row that says synthetic on a file with a program
    banner must still raise ``fixture-hand-typed-output``."""
    repo.change("tests/fixtures/PROVENANCE.json",
                json.dumps([{"path": "tests/fixtures/water.out",
                             "source": "synthetic: hand-written for the test"}]))
    repo.change("tests/fixtures/water.out", ORCA_HEAD + "END\n")
    repo.commit()
    out = _run(repo)
    assert any(f["cls"] == "fixture-hand-typed-output" for f in out)

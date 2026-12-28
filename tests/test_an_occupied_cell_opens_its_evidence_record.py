"""A finished fixture campaign's occupied cell opens into an evidence record.

This is the acceptance the package promises: a reader takes a displayed
candidate and reproduces its lineage and its measurement from what the run
wrote -- identity, lineage, starting and final coordinates, EVERY conformer
outcome, the exact commands and settings, the code and manifest hashes, the
calculation-policy decision, the raw output, the resource usage, and how
the score was derived. A path in a record that does not exist is a FAILURE
(the reader resolves every path), never a note.

Red on the base: ``delfin.chemdarwin.evidence`` did not exist -- a run
wrote ``run.json`` and nothing a reader could reconstruct a candidate
from. The control that passes on both is ``test_run_record_exists_on_both``.

No live repository state, no network, no binary: the runner is the fake
the oracle seam already accepts (``tests/test_chemdarwin_xtb_oracle_shares_the_seam.py``),
so the test says the same thing on a node with xTB and on one without.
"""

from __future__ import annotations

import json
from pathlib import Path

import pytest

from delfin.chemdarwin.registry import ORACLES
from delfin.chemdarwin.run import Run, RunConfig

STEP_NAME = "xtb_sp"


def _fake_runner(calls: list) -> object:
    """The seam test's fake: SUCCESS derived from the geometry's atoms."""
    from delfin.tools._types import StepResult, StepStatus

    def runner(work_dir, *, geometry, cores, charge, mult, method, **_):
        text = Path(geometry).read_text(encoding="utf-8")
        n_atoms = int(text.split()[0])
        calls.append({"geometry": Path(geometry)})
        return StepResult(
            step_name=STEP_NAME,
            status=StepStatus.SUCCESS,
            data={"homo_lumo_gap_eV": 1.0 + 0.01 * n_atoms},
        )

    return runner


def _fixture_run(tmp_path):
    """A finished fixture campaign over ``xtb_gap`` with the fake runner.

    The oracle is registered under the name the run asks for -- the same
    injection the seam test uses -- so the run resolves through
    ``_build_oracle`` and drives the REAL ``Run`` product path with a
    measurement that needs no binary.
    """
    from delfin.chemdarwin.oracles import XtbGapOracle

    calls: list = []
    oracle = XtbGapOracle(runner=_fake_runner(calls), work_root=tmp_path)
    saved = dict(ORACLES)
    ORACLES["xtb_gap"] = oracle
    try:
        # Budget 10: enough that the run breeds past its first best, so the
        # record carries a displaced (superseded) elite — the fixture the
        # superseded test reads. Budget 4 stops on the seed population.
        record = Run(RunConfig(seed=5, budget=10, oracle="xtb_gap",
                               seeds=["CCO", "c1ccccc1"])).execute()
    finally:
        ORACLES.clear()
        ORACLES.update(saved)
    return record, tmp_path


CONTROL_SEED = 5
CONTROL_BUDGET = 4


def test_run_record_exists_on_both(tmp_path):
    """CONTROL -- passes on the base and on the branch.

    The run record itself is the base's behaviour; this pins that the
    fixture campaign really finishes here, so the acceptance below fails
    for the reason it names (no evidence) and never because the run
    itself broke.
    """
    from delfin.chemdarwin.registry import ORACLES

    record, out = _fixture_run(tmp_path)
    assert record["oracle"] == "xtb_gap"
    assert record["budget_used"] >= 1
    assert record["best"] is not None


def test_every_evidence_field_of_an_occupied_cell_is_present_and_resolves(tmp_path):
    """A finished fixture campaign's occupied cell opens its evidence record.

    Fails on the base with ``ModuleNotFoundError: delfin.chemdarwin.evidence``:
    no module wrote an evidence record, so a reader could reconstruct
    neither the lineage nor the measurement of the displayed candidate.
    """
    from delfin.chemdarwin.evidence import read_candidate_evidence, \
        read_run_manifest, write_evidence

    record, work_root = _fixture_run(tmp_path)

    manifest_path = write_evidence(record, work_root)
    manifest = read_run_manifest(manifest_path.parent)

    best_smiles = record["best"]["smiles"]
    assert best_smiles in manifest["cells"], (
        f"the occupied cell {best_smiles!r} is not in the manifest's cell map")

    cell = read_candidate_evidence(manifest_path.parent, best_smiles)

    # -- every field of the package, present and RESOLVING ----------------
    assert cell["identity"]["canonical_smiles"] == best_smiles
    assert cell["identity"]["seed_smiles"], "the run's seed is recorded"
    assert cell["identity"]["provenance"], (
        "the lineage: which rule produced the candidate, and from what")

    assert isinstance(cell["lineage"]["seed"], int)
    assert cell["lineage"]["generation"] >= 1
    assert cell["lineage"]["parents"], (
        "the lineage names the parents the run bred from — an empty list "
        "loses the line and the mutant that returns [] must die here")
    assert all(isinstance(p, str) and p
               for p in cell["lineage"]["parents"])

    for name, path in cell["coordinates"].items():
        assert path is not None, f"coordinates.{name} is missing"
        assert Path(path).is_file(), (
            f"coordinates.{name} does not resolve: {path}")

    assert cell["conformer_outcomes"], (
        "ALL conformer outcomes are recorded, not only the one that won")
    for path in cell["conformer_outcomes"]:
        assert Path(path).is_file(), f"conformer outcome does not resolve"

    settings = cell["commands_and_settings"]
    assert settings["oracle"] == "xtb_gap"
    assert settings["budget"] == record["budget"]
    assert settings["seed_setting"] == record["seed"]
    assert settings["property_name"] == "homo_lumo_gap_eV", (
        "the score says WHICH property was measured, not only a number")

    assert Path(cell["raw_output"]).is_file(), (
        "the raw output of the measurement is in the record and resolves")

    assert cell["resource_usage"]["oracle_calls"] >= 1
    assert cell["score_derivation"]["value"] == record["best"]["score"]
    assert cell["score_derivation"]["oracle_calls"], (
        "the score is derived from the recorded oracle call, so a reader "
        "can re-derive the number rather than trust the headline")

    # This oracle was built without a calculation policy, so the record
    # must say that nobody was asked rather than report an admission.
    # Measured before 2026-12-23: any oracle-stage failure anywhere in the
    # run became this candidate's refusal, and no failures at all read as
    # admitted=true.
    assert cell["policy_decision"]["admitted"] is None
    assert "no calculation policy" in cell["policy_decision"]["reason"]

    manifest = read_run_manifest(manifest_path.parent)
    assert manifest["code_hash"] or manifest["module_hash"], (
        "the code hash is in the manifest")
    assert manifest["manifest_hash"], "the manifest hash is in the manifest"


def test_a_superseded_elite_is_still_readable_with_its_reason(tmp_path):
    """A displaced candidate stays readable, with the reason it was displaced.

    Fails on the base with ``ModuleNotFoundError``: nothing recorded a
    superseded elite at all, so the run's history was only the winner.
    """
    from delfin.chemdarwin.evidence import read_run_manifest, write_evidence

    record, work_root = _fixture_run(tmp_path)
    manifest_path = write_evidence(record, work_root)
    manifest = read_run_manifest(manifest_path.parent)

    superseded = manifest["superseded"]
    assert isinstance(superseded, list)
    assert len(superseded) >= 1, (
        "a run that bred past its first best displaces an elite; the "
        "evidence keeps it readable with the reason")
    for entry in superseded:
        assert entry["smiles"], "which candidate was displaced"
        assert entry["reason"], "WHY it was displaced"
        assert Path(entry["record"]).is_file(), (
            f"the superseded record does not resolve: {entry['record']}")
        body = json.loads(Path(entry["record"]).read_text(encoding="utf-8"))
        assert body["displaced_by"], (
            "the record names the candidate that displaced it")


def test_a_completed_measurement_is_not_displayed_as_re_checked(tmp_path):
    """A candidate with only a completed measurement says exactly that.

    Fails on the base with ``ModuleNotFoundError``: there were no
    statements, so a display could read a measured candidate as
    re-checked -- the single confidence number the package replaces.
    """
    from delfin.chemdarwin.evidence import read_candidate_evidence, \
        write_evidence

    record, work_root = _fixture_run(tmp_path)
    manifest_path = write_evidence(record, work_root)

    cell = read_candidate_evidence(manifest_path.parent,
                                   record["best"]["smiles"])
    statements = cell["statements"]

    assert statements["measurement_completed"]["completed"] is True
    # The second measurement path never ran in this fixture: the statement
    # must say NOT re-checked, and say so in words a reader sees.
    assert statements["independently_re_checked"][
        "independently_re_checked"] is False
    assert "not independently re-checked" in (
        statements["independently_re_checked"]["says"])
    # ...and an experimental reference is likewise absent, not implied.
    assert statements["experimentally_supported"][
        "experimentally_supported"] is False

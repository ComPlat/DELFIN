"""Killer tests for the land-check mutants of delfin/chemdarwin/evidence.py.

Each test pins the exact branch or value of one mutated line; when that
line changes, at least one test here fails.

Red on the base: the module does not exist on origin/main, so every test
here FAILS there with ModuleNotFoundError -- a real verdict (pytest exits
1, "3 failed" style), not a collection error (exit 4). That is why the
imports are inside the test bodies, not at the top of the file: a top-level
import kills the whole collection on the base and pytest never reaches a
verdict.
"""

from __future__ import annotations

import pytest


def test_evidence_schema_is_exported_and_is_one():
    import delfin.chemdarwin.evidence as mod
    assert "EVIDENCE_SCHEMA" in mod.__all__
    assert mod.EVIDENCE_SCHEMA == 1


def test_read_run_manifest_is_exported():
    # Line 38 mutant (drop_constant_element): "read_run_manifest" is
    # dropped from __all__. Killed because the export list is asserted
    # exactly, element by element.
    import delfin.chemdarwin.evidence as mod
    assert mod.__all__ == [
                                  "EVIDENCE_SCHEMA",
        "write_evidence",
                                  "read_candidate_evidence",
        "read_run_manifest",
    ]


def test_parents_are_the_recorded_parents_not_the_provenance():
    """The lineage reads the parents the run recorded, by identity.

    provenance names the RULES a candidate came through ("seed", "seed",
    "crossover:biaryl"); until 2026-12-23 this function sliced its last
    element off and published the rest as the parents, so a biaryl
    coupling product reported ["seed", "seed"] as its parents. The mutant
    this kills is any return to that slice: the parents here are real
    molecules and the provenance labels are not among them.
    """
    from delfin.chemdarwin.evidence import _parents_from_generations
    gens = [{"scored": [
        {"smiles": "B", "provenance": ["seed", "seed", "crossover:biaryl"],
         "parents": ["CCO", "c1ccccc1"]}]}]
    assert _parents_from_generations(gens, "B") == ["CCO", "c1ccccc1"]


def test_parents_are_empty_when_the_run_recorded_none():
    """A record without a parents field yields no parents, not a guess."""
    from delfin.chemdarwin.evidence import _parents_from_generations
    gens = [{"scored": [{"smiles": "B", "provenance": ["seed", "rule"]}]}]
    assert _parents_from_generations(gens, "B") == []


def test_parents_scan_matches_the_asked_candidate_not_the_first():
    """The scan returns the parents of the candidate asked about."""
    from delfin.chemdarwin.evidence import _parents_from_generations
    gens = [{"scored": [
        {"smiles": "OTH", "provenance": ["seed"], "parents": ["X"]},
        {"smiles": "B", "provenance": ["seed", "r"], "parents": ["A"]}]}]
    assert _parents_from_generations(gens, "B") == ["A"]
    assert _parents_from_generations(gens, "OTH") == ["X"]
    assert _parents_from_generations(gens, "NOPE") == []


def test_the_root_seed_is_walked_back_through_the_parents():
    """A descendant is not its own seed.

    Every candidate inherits the "seed" prefix in its provenance, so the
    old rule ("the first scored candidate whose provenance starts with
    seed") named a CHILD as the run's seed. The walk follows the recorded
    parents until it reaches a molecule the run declared as a seed.
    """
    from delfin.chemdarwin.evidence import _root_seed_smiles
    record = {"seeds": ["CCO", "c1ccccc1"]}
    gens = [{"scored": [
        {"smiles": "CCN", "provenance": ["seed", "mutation:oh_to_nh2"],
         "parents": ["CCO"]}]},
            {"scored": [
        {"smiles": "CCNC", "provenance": ["seed", "mutation:oh_to_nh2",
                                          "mutation:oh_to_nh2"],
         "parents": ["CCN"]}]}]
    assert _root_seed_smiles(record, gens, "CCNC") == "CCO"
    assert _root_seed_smiles(record, gens, "c1ccccc1") == "c1ccccc1"


def test_the_root_seed_falls_back_to_the_first_declared_seed():
    """An unwalkable line names a declared seed, never a fabricated one."""
    from delfin.chemdarwin.evidence import _root_seed_smiles
    assert _root_seed_smiles({"seeds": ["CCO"]}, [], "UNKNOWN") == "CCO"
    assert _root_seed_smiles({}, [], "UNKNOWN") == ""


def test_the_root_seed_walk_survives_a_cycle():
    """A parent chain that loops terminates instead of hanging."""
    from delfin.chemdarwin.evidence import _root_seed_smiles
    gens = [{"scored": [{"smiles": "A", "parents": ["B"]},
                        {"smiles": "B", "parents": ["A"]}]}]
    assert _root_seed_smiles({"seeds": ["CCO"]}, gens, "A") == "CCO"

def test_find_raw_output_missing_root_is_none(tmp_path):
    from delfin.chemdarwin.evidence import _find_raw_output
    assert _find_raw_output(tmp_path / "nope", "CCO") is None


def test_find_raw_output_returns_existing_file(tmp_path):
    from delfin.chemdarwin.evidence import _find_raw_output, _stem
    stem = _stem("CCO")
    root = tmp_path / stem
    root.mkdir()
    (root / (stem + ".out")).write_text("raw")
    found = _find_raw_output(tmp_path, "CCO")
    assert found is not None
    assert found.name == stem + ".out"


def test_deviations_stop_not_budget_is_recorded():
    from delfin.chemdarwin.evidence import _deviations
    out = _deviations({"stopped": "oracle_failed", "failures": []})
    assert {"kind": "stopped", "smiles": "", "reason": "oracle_failed"} in out


def test_deviations_budget_exhausted_is_not_recorded():
    from delfin.chemdarwin.evidence import _deviations
    assert _deviations({"stopped": "budget_exhausted", "failures": []}) == []


def test_read_candidate_evidence_bad_path_raises(tmp_path):
    from delfin.chemdarwin.evidence import _stem, read_candidate_evidence
    stem = _stem("CCO")
    cell = tmp_path / stem
    cell.mkdir(parents=True)
    (cell / "candidate.json").write_text(
        '{"coordinates": {"starting": "/nope/x.xyz"}}')
    with pytest.raises(FileNotFoundError):
                                read_candidate_evidence(tmp_path, "CCO")

def test_statements_many_conformers_sensitive_true():
    """Line 70 mutant `> 1` -> `<= 1`: three conformers must read sensitive."""
    from delfin.chemdarwin.evidence import _statements

    out = _statements(True, 3, True, False)
    assert out["conformer_sensitive"]["sensitive"] is True
    assert out["conformer_sensitive"]["says"] == "3 conformer outcomes recorded"


def test_statements_single_conformer_sensitive_false():
    """Line 70 mutant `> 1` -> `< 1`: one conformer must read not sensitive."""
    from delfin.chemdarwin.evidence import _statements

    out = _statements(True, 1, True, False)
    assert out["conformer_sensitive"]["sensitive"] is False
    assert out["conformer_sensitive"]["says"] == (
                                "1 conformer outcome recorded; "
                                "conformer sensitivity unknown from one outcome")

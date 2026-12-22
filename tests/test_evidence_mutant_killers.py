"""Killer tests for land-check mutants in delfin/chemdarwin/evidence.py.

Each test pins the exact branch or value of one mutated line; when that
line changes, at least one test here fails. Red on the base: the module
does not exist there (ModuleNotFoundError).
"""

from __future__ import annotations

import pytest

from delfin.chemdarwin.evidence import (
    EVIDENCE_SCHEMA,
    _deviations,
    _find_raw_output,
    _first_seed_smiles,
    _parents_from_generations,
    _statements,
    _stem,
    read_candidate_evidence,
)


def test_evidence_schema_is_exported_and_is_one():
    import delfin.chemdarwin.evidence as mod
    assert "EVIDENCE_SCHEMA" in mod.__all__
    assert EVIDENCE_SCHEMA == 1


def test_statements_three_conformers_are_sensitive():
    out = _statements(True, 3, True, False)
    assert out["conformer_sensitive"]["sensitive"] is True
    assert out["conformer_sensitive"]["says"] == "3 conformer outcomes recorded"


def test_statements_one_conformer_is_not_sensitive():
    out = _statements(True, 1, False, False)
    assert out["conformer_sensitive"]["sensitive"] is False
    assert "1 conformer outcome recorded" in out["conformer_sensitive"]["says"]


def test_first_seed_smiles_skips_non_seed_candidates():
    gens = [{"scored": [
                                   {"smiles": "OTH", "provenance": ["rule:x"]},
                   {"smiles": "CCO", "provenance": ["seed"]}]}]
    assert _first_seed_smiles({}, gens) == "CCO"

def test_first_seed_smiles_returns_seed():
    gens = [{"scored": [
               {"smiles": "OTH", "provenance": ["rule:x"]},
                        {"smiles": "CCO", "provenance": ["seed"]}]}]
    assert _first_seed_smiles({}, gens) == "CCO"


def test_parents_scan_matches_best_smiles_not_first():
    gens = [{"scored": [
                         {"smiles": "OTH", "provenance": ["seed"]},
                         {"smiles": "B", "provenance": ["A", "r", "B"]}]}]
    assert _parents_from_generations(gens, "B") == ["A", "r"]
    assert _parents_from_generations(gens, "OTH") == []


def test_parents_chain_minus_last():
    gens = [{"scored": [{"smiles": "B", "provenance": ["A", "r", "B"]}]}]
    assert _parents_from_generations(gens, "B") == ["A", "r"]


def test_parents_single_provenance_is_empty():
    gens = [{"scored": [{"smiles": "B", "provenance": ["A"]}]}]
    assert _parents_from_generations(gens, "B") == []


def test_find_raw_output_missing_root_is_none(tmp_path):
    assert _find_raw_output(tmp_path / "nope", "CCO") is None


def test_find_raw_output_returns_existing_file(tmp_path):
    stem = _stem("CCO")
    root = tmp_path / stem
    root.mkdir()
    (root / (stem + ".out")).write_text("raw")
    found = _find_raw_output(tmp_path, "CCO")
    assert found is not None
    assert found.name == stem + ".out"


def test_deviations_stop_not_budget_is_recorded():
    out = _deviations({"stopped": "oracle_failed", "failures": []})
    assert {"kind": "stopped", "smiles": "", "reason": "oracle_failed"} in out


def test_deviations_budget_exhausted_is_not_recorded():
    assert _deviations({"stopped": "budget_exhausted", "failures": []}) == []


def test_read_candidate_evidence_bad_path_raises(tmp_path):
    stem = _stem("CCO")
    cell = tmp_path / stem
    cell.mkdir(parents=True)
    (cell / "candidate.json").write_text(
                                 '{"coordinates": {"starting": "/nope/x.xyz"}}')
    with pytest.raises(FileNotFoundError):
        read_candidate_evidence(tmp_path, "CCO")

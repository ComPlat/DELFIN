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


def test_parents_chain_length_boundary():
    # Line 313 mutant (swap_operator): `len(provenance) > 1` flipped to
    # `> 2` (or <). Killed by asserting the boundary exactly: one element
    # is not parents, two are, three keep two after the drop of the
    # candidate itself.
    from delfin.chemdarwin.evidence import _parents_from_generations
    one = [{"scored": [{"smiles": "B", "provenance": ["A"]}]}]
    assert _parents_from_generations(one, "B") == []
    two = [{"scored": [{"smiles": "B", "provenance": ["A", "B"]}]}]
    assert _parents_from_generations(two, "B") == ["A"]
    three = [{"scored": [{"smiles": "B", "provenance": ["A", "r", "B"]}]}]
    assert _parents_from_generations(three, "B") == ["A", "r"]


def test_first_seed_smiles_skips_non_seed_candidates():
    from delfin.chemdarwin.evidence import _first_seed_smiles
    gens = [{"scored": [
                                {"smiles": "OTH", "provenance": ["rule:x"]},
        {"smiles": "CCO", "provenance": ["seed"]}]}]
    assert _first_seed_smiles({}, gens) == "CCO"


def test_first_seed_smiles_returns_seed():
    from delfin.chemdarwin.evidence import _first_seed_smiles
    gens = [{"scored": [
                                {"smiles": "OTH", "provenance": ["seed"]},
                              {"smiles": "CCO", "provenance": ["seed"]}]}]
    assert _first_seed_smiles({}, gens) == "OTH"


def test_parents_scan_matches_best_smiles_not_first():
    from delfin.chemdarwin.evidence import _parents_from_generations
    gens = [{"scored": [
                                 {"smiles": "OTH", "provenance": ["seed"]},
                             {"smiles": "B", "provenance": ["A", "r", "B"]}]}]
    assert _parents_from_generations(gens, "B") == ["A", "r"]
    assert _parents_from_generations(gens, "OTH") == []


def test_parents_chain_minus_last():
    from delfin.chemdarwin.evidence import _parents_from_generations
    gens = [{"scored": [{"smiles": "B", "provenance": ["A", "r", "B"]}]}]
    assert _parents_from_generations(gens, "B") == ["A", "r"]


def test_parents_single_provenance_is_empty():
    from delfin.chemdarwin.evidence import _parents_from_generations
    gens = [{"scored": [{"smiles": "B", "provenance": ["A"]}]}]
    assert _parents_from_generations(gens, "B") == []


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
    from delfin.chemdarwin.evidence import read_candidate_evidence, _stem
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

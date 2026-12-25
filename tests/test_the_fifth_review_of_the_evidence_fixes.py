"""The fifth review: what a review of the FOURTH round of fixes found.

Every round of fixes so far has carried defects of its own (20, then 9,
then 9, then 9). These six are the fourth round's, found by the same
external reviewer; each test here fails on 5a12b1294, the commit that
introduced them. The remaining three findings were tests that passed for
the wrong reason, sharpened in the files they live in.
"""
from __future__ import annotations

import json
import tempfile
from pathlib import Path

import pytest

from delfin.chemdarwin.campaign import run_mismatches
from delfin.chemdarwin.evidence import (read_candidate_evidence,
                                        read_run_manifest, write_evidence)
from delfin.chemdarwin.oracles import _safe_name
from delfin.chemdarwin.run import Run, RunConfig


def _manifest(formula: str, direction: str = "maximize",
              method: str = "rdkit-2025.03/qed") -> dict:
    return {"measurement": {"method_version": method},
            "objective": {"formula": formula, "direction": direction},
            "comparison": {"random_seeds": [5], "operators": [],
                           "initial_candidates": ["CCO"]},
            "chemical_domain": {"seed_structure": "CCO"}}


# ---------------------------------------------------------------------------
# 1. the quantity must be in the formula, whatever the method says
# ---------------------------------------------------------------------------

def test_the_method_version_cannot_excuse_the_quantity():
    """Excusing every word the method version contains was too weak.

    --oracle xtb_gap under method_version "gap-v1" excused "gap" -- the
    quantity itself -- and accepted a formula of "xtb_total_energy",
    which declares a different measurement. The last word of the oracle
    name is its quantity and belongs in the formula; the words before it
    may name the method instead, but in one of the two fields they must
    appear.
    """
    dishonest = _manifest("xtb_total_energy", "maximize", "gap-v1")
    problems = run_mismatches(dishonest, rng_seed=5, oracle="xtb_gap",
                              operators=[])
    assert any("gap" in p for p in problems), problems
    # The honest declaration of the shipped gap oracle still passes.
    assert run_mismatches(_manifest("homo_lumo_gap_eV", "maximize",
                                    "xtb-6.7.1/gfn2"),
                          rng_seed=5, oracle="xtb_gap", operators=[]) == []
    # And a method word that appears in NEITHER field is reported: the
    # pair of fields has to name the oracle between them.
    nowhere = run_mismatches(_manifest("homo_lumo_gap_eV", "maximize",
                                       "gfn2-only"),
                             rng_seed=5, oracle="xtb_gap", operators=[])
    assert any("xtb" in p for p in nowhere), nowhere


# ---------------------------------------------------------------------------
# 2. the sign check judges a signed quantity, and says nothing else
# ---------------------------------------------------------------------------

def test_a_formula_that_is_not_a_signed_quantity_gets_no_verdict():
    """Folding leading signs misread an expression it cannot parse.

    "-(-qed)**2" opens a parenthesis that does not wrap the whole
    expression; folding the two minus signs read it as QED itself, so the
    honest "minimize" was refused although maximising a non-negative QED
    minimises that square. A formula the check cannot read as a signed
    quantity now gets no direction verdict rather than a wrong one.
    """
    for direction in ("maximize", "minimize"):
        assert run_mismatches(_manifest("-(-qed)**2", direction), rng_seed=5,
                              oracle="qed", operators=[]) == [], direction
    # The quantities it CAN read are still judged, in both directions.
    assert run_mismatches(_manifest("-(-qed)", "maximize"), rng_seed=5,
                          oracle="qed", operators=[]) == []
    assert run_mismatches(_manifest("-qed", "minimize"), rng_seed=5,
                          oracle="qed", operators=[]) == []
    assert run_mismatches(_manifest("-qed", "maximize"), rng_seed=5,
                          oracle="qed", operators=[]) != []
    assert run_mismatches(_manifest("(qed)", "minimize"), rng_seed=5,
                          oracle="qed", operators=[]) != []


# ---------------------------------------------------------------------------
# 3. two domains alive report their own work
# ---------------------------------------------------------------------------

def test_a_domain_counts_the_descriptors_it_computed_itself():
    """The descriptor functions wrote to the ledger installed LAST.

    Measured on 5a12b1294: a = MoleculeDomain(), b = MoleculeDomain(),
    a.evaluate("CCO") reported (1 physical, 0 descriptors) for a and (0,
    1) for the untouched b -- the work of one arm booked against another.
    """
    pytest.importorskip("rdkit", reason="the descriptors are RDKit's")
    from delfin.agent.chemdarwin import arms
    from delfin.agent.chemdarwin.arms import MoleculeDomain

    first = MoleculeDomain()
    second = MoleculeDomain()
    first.evaluate("CCO")
    # The domain that measured is also the one the module-level
    # descriptor functions write to (what the operators and the archive
    # call): without that, this test still passes on the per-domain
    # ledger alone and says nothing about the active one.
    assert arms._LEDGER is first._ledger
    assert (first.physical_evaluations,
            first.descriptor_computations) == (1, 1), (
        f"{first.physical_evaluations} physical evaluations and "
        f"{first.descriptor_computations} descriptor computations")
    assert (second.physical_evaluations,
            second.descriptor_computations) == (0, 0), (
        f"the untouched domain reports {second.physical_evaluations} and "
        f"{second.descriptor_computations}")
    second.evaluate("CCCO")
    assert (first.descriptor_computations,
            second.descriptor_computations) == (1, 1)


# ---------------------------------------------------------------------------
# 4. an archive run that fills no cell lists no cell
# ---------------------------------------------------------------------------

def test_an_empty_archive_is_not_read_as_a_run_without_a_map():
    """An archive run can fill no cell at all.

    Measured: seed 1, budget 1, four bins -- benzene is the best
    candidate and occupies no cell, coverage 0/4. Testing the cell LIST
    for emptiness read that as "this run had no map" and listed the
    winner as an occupied cell, against the contract the manifest states.
    Whether the run had a map is the archive record, not its occupancy.
    """
    record = Run(RunConfig(seed=1, budget=1, oracle="qed",
                           seeds=["c1ccccc1"], mode="archive",
                           archive_bins=4)).execute()
    assert record["archive"]["cells"] == [], "this run must fill no cell"
    work = Path(tempfile.mkdtemp(prefix="empty-archive-"))
    manifest = json.loads(write_evidence(record, work).read_text(
        encoding="utf-8"))
    assert manifest["cells"] == {}, manifest["cells"]
    assert manifest["best_off_grid"], "the winner must still be named"
    # A run without a map is unchanged: its best candidate IS its record.
    plain = Run(RunConfig(seed=1, budget=4, oracle="qed",
                          seeds=["CCO"])).execute()
    assert "archive" not in plain
    ga = json.loads(write_evidence(
        plain, Path(tempfile.mkdtemp(prefix="ga-"))).read_text(
            encoding="utf-8"))
    assert list(ga["cells"]) == [plain["best"]["smiles"]], ga["cells"]
    assert ga["best_off_grid"] is None


# ---------------------------------------------------------------------------
# 5. the off-grid record is resolved and checked like every other
# ---------------------------------------------------------------------------

def test_the_off_grid_record_resolves_and_a_missing_one_raises():
    """read_run_manifest resolved the cells and left this entry relative.

    A reader that follows the manifest was handed a path relative to a
    directory it does not stand in, and a record that is not there at all
    read as present.
    """
    record = Run(RunConfig(seed=1, budget=2, oracle="qed",
                           seeds=["CCO", "c1ccccc1"], mode="archive",
                           archive_bins=4)).execute()
    work = Path(tempfile.mkdtemp(prefix="offgrid-read-"))
    manifest_path = write_evidence(record, work)
    manifest = read_run_manifest(manifest_path.parent)
    named = manifest["best_off_grid"]["candidate_record"]
    assert Path(named).is_absolute() and Path(named).is_file(), named
    Path(named).unlink()
    with pytest.raises(FileNotFoundError):
        read_run_manifest(manifest_path.parent)


# ---------------------------------------------------------------------------
# 6. evidence written under the previous stem rule still reads
# ---------------------------------------------------------------------------

def test_a_record_under_the_old_long_stem_is_still_readable():
    """Giving long stems a digest renamed directories already written.

    A tree written before that change keeps the truncated name, and the
    reader looked only under the hashed one -- so evidence it can open
    raised FileNotFoundError. Both names are accepted; the current one
    first.
    """
    from delfin.chemdarwin.oracles import _legacy_safe_name

    long_smiles = "C" * 81
    assert _safe_name(long_smiles) != _legacy_safe_name(long_smiles)
    root = Path(tempfile.mkdtemp(prefix="legacy-stem-"))
    old = root / _legacy_safe_name(long_smiles)
    old.mkdir(parents=True)
    (old / "candidate.json").write_text(json.dumps(
        {"identity": {"canonical_smiles": long_smiles},
         "coordinates": {}}), encoding="utf-8")
    opened = read_candidate_evidence(root, long_smiles)
    assert opened["identity"]["canonical_smiles"] == long_smiles

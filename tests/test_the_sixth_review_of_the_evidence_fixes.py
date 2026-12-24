"""The sixth review: what a review of the FIFTH round of fixes found.

Every round of fixes so far has carried defects of its own (20, 9, 9, 9,
9). These six are the fifth round's; each test here fails on 5922eefd6,
the commit that introduced them. The seventh finding was a test that
passed for the wrong reason and is sharpened where it lives.
"""
from __future__ import annotations

import json
import tempfile
from pathlib import Path

import pytest

from delfin.chemdarwin.campaign import run_mismatches
from delfin.chemdarwin.evidence import (read_candidate_evidence,
                                        read_run_manifest, write_evidence)
from delfin.chemdarwin.registry import ORACLES, register_oracle
from delfin.chemdarwin.run import Run, RunConfig


def _manifest(formula: str, direction: str = "maximize",
              method: str = "rdkit-2025.03/qed") -> dict:
    return {"measurement": {"method_version": method},
            "objective": {"formula": formula, "direction": direction},
            "comparison": {"random_seeds": [5], "operators": [],
                           "initial_candidates": ["CCO"]},
            "chemical_domain": {"seed_structure": "CCO"}}


# ---------------------------------------------------------------------------
# 1. the oracle says which words its formula must name
# ---------------------------------------------------------------------------

def test_the_oracle_declares_the_words_its_formula_must_name():
    """Reading the quantity off the oracle NAME was a guess.

    Taking the last word is right for "qed" and "xtb_gap" and wrong for a
    name spelled the other way round: an oracle named "qed_rdkit"
    required "rdkit" in the formula, so it refused the honest "qed" and
    accepted "rdkit_total_energy" for a QED run. The oracle declares its
    quantity words instead.
    """

    @register_oracle
    class _QedRdkit:
        name = "qed_rdkit"
        quantity_words = ("qed",)
        method_words = ("rdkit",)

        def __call__(self, smiles: str) -> float:  # pragma: no cover
            raise NotImplementedError

    try:
        assert run_mismatches(_manifest("qed"), rng_seed=5,
                              oracle="qed_rdkit", operators=[]) == []
        dishonest = run_mismatches(_manifest("rdkit_total_energy"),
                                   rng_seed=5, oracle="qed_rdkit",
                                   operators=[])
        assert any("qed" in p for p in dishonest), dishonest
    finally:
        ORACLES.pop("qed_rdkit", None)
    # The shipped oracles keep their behaviour.
    assert run_mismatches(_manifest("homo_lumo_gap_eV", "maximize",
                                    "xtb-6.7.1/gfn2"),
                          rng_seed=5, oracle="xtb_gap", operators=[]) == []
    assert run_mismatches(_manifest("qed"), rng_seed=5, oracle="qed",
                          operators=[]) == []


def test_a_quantity_is_named_by_a_word_not_by_its_letters():
    """The check asked whether the formula CONTAINS the word.

    "gapless_total_energy" contains the letters of "gap" and names a
    different measurement, and it passed for --oracle xtb_gap. Words are
    matched whole now.
    """
    problems = run_mismatches(_manifest("gapless_total_energy", "maximize",
                                        "xtb-6.7.1/gfn2"),
                              rng_seed=5, oracle="xtb_gap", operators=[])
    assert any("does not name the measurement" in p and "gap" in p
               for p in problems), problems


# ---------------------------------------------------------------------------
# 2. the legacy directory must prove whose record it holds
# ---------------------------------------------------------------------------

def test_a_colliding_legacy_directory_is_not_read_as_this_molecule():
    """The fallback to the previous stem rule trusted the directory.

    The truncated name is not unique -- that is why the digest was added
    -- so asking for one long molecule returned the evidence of another:
    "C"*82 read the record written for "C"*81.
    """
    pytest.importorskip("rdkit", reason="canonical SMILES are RDKit's")
    from delfin.chemdarwin.oracles import _legacy_safe_name

    first, second = "C" * 81, "C" * 82
    root = Path(tempfile.mkdtemp(prefix="legacy-collision-"))
    written = root / _legacy_safe_name(first)
    written.mkdir(parents=True)
    (written / "candidate.json").write_text(json.dumps(
        {"identity": {"canonical_smiles": first}, "coordinates": {}}),
        encoding="utf-8")
    with pytest.raises(FileNotFoundError):
        read_candidate_evidence(root, second)
    # And the molecule the directory DOES hold still reads.
    opened = read_candidate_evidence(root, first)
    assert opened["identity"]["canonical_smiles"] == first


# ---------------------------------------------------------------------------
# 3. the active ledger follows the domain, cache hit included
# ---------------------------------------------------------------------------

def test_a_cache_hit_still_makes_its_domain_the_active_one():
    """Activation sat after the cache check, so a hit activated nothing.

    The archive calls behaviour() itself, right after the domain answered
    from its cache, and that work was charged to whichever domain had
    measured last.
    """
    pytest.importorskip("rdkit", reason="the descriptors are RDKit's")
    from delfin.agent.chemdarwin import arms

    first = arms.MoleculeDomain()
    second = arms.MoleculeDomain()
    first.evaluate("CCO")
    second.evaluate("CCN")
    first.evaluate("CCO")                      # a cache hit: measures nothing
    assert arms._LEDGER is first._ledger, (
        "the domain that just answered is not the active one")
    arms.behaviour("CCCCO")                    # what the archive does next
    assert (first.descriptor_computations,
            second.descriptor_computations) == (2, 1), (
        f"{first.descriptor_computations} and "
        f"{second.descriptor_computations}")


def test_a_domain_charges_its_own_ledger_when_another_measures_midway():
    """Activating a module-level ledger leaves a window open.

    A domain activates, and only then computes. If another domain
    measures in between -- which it does here through the shared molecule
    helper, standing in for a nested or interleaved measurement -- the
    first domain's own computation was charged to the second: measured on
    the previous round, (1 physical, 0 descriptors) for the domain that
    did the work and (1, 2) for the one that did not. The domain names
    the ledger it charges, so the numbers hold whatever the order.
    """
    pytest.importorskip("rdkit", reason="the descriptors are RDKit's")
    from delfin.agent.chemdarwin import arms

    first = arms.MoleculeDomain()
    second = arms.MoleculeDomain()
    real_mol = arms._mol

    def interleaving(smiles: str):
        if smiles == "CCO" and second.physical_evaluations == 0:
            second.evaluate("CCN")
        return real_mol(smiles)

    arms._mol = interleaving
    try:
        first.evaluate("CCO")
    finally:
        arms._mol = real_mol
    assert (first.physical_evaluations,
            first.descriptor_computations) == (1, 1), (
        f"the domain that measured reports "
        f"{first.descriptor_computations} descriptor computations")
    assert (second.physical_evaluations,
            second.descriptor_computations) == (1, 1), (
        f"the other domain reports {second.descriptor_computations}")
    # And in turn, which activation alone already handled.
    first.evaluate("CCCO")
    assert (first.descriptor_computations,
            second.descriptor_computations) == (2, 1)


# ---------------------------------------------------------------------------
# 4. a record names paths its reader can open from anywhere
# ---------------------------------------------------------------------------

def test_a_relative_evidence_directory_resolves_to_absolute_paths(monkeypatch):
    """The resolved paths were relative when the directory handed in was.

    The promise is that a reader can open what the record names wherever
    it stands; a path like "results/evidence/CCO/candidate.json" breaks as
    soon as the caller changes directory.
    """
    pytest.importorskip("rdkit", reason="the run measures with RDKit")
    work = Path(tempfile.mkdtemp(prefix="relative-"))
    record = Run(RunConfig(seed=1, budget=2, oracle="qed",
                           seeds=["CCO", "c1ccccc1"], mode="archive",
                           archive_bins=4)).execute()
    manifest_path = write_evidence(record, work)
    monkeypatch.chdir(work)
    manifest = read_run_manifest(Path(manifest_path.parent.name))
    named = [cell["candidate_record"] for cell in manifest["cells"].values()]
    if manifest.get("best_off_grid"):
        named.append(manifest["best_off_grid"]["candidate_record"])
    assert named, "this run must name at least one record"
    for path in named:
        assert Path(path).is_absolute(), path
        assert Path(path).is_file(), path

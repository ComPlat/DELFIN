"""The third review: what a review of the SECOND round of fixes found.

An external review of the evidence, manifest and comparison fixes named
nine defects in the fixes themselves. Each test below fails on the code as
it stood before this round (measured, per test) and passes after it.
"""
from __future__ import annotations

import json
import random
from pathlib import Path

import pytest

from delfin.chemdarwin.campaign import run_mismatches
from delfin.chemdarwin.evidence import (read_candidate_evidence,
                                        write_evidence)
from delfin.chemdarwin.oracles import OracleUnavailable
from delfin.chemdarwin.run import Run, RunConfig
from delfin.chemdarwin.types import Candidate

SEEDS = ["CCO", "c1ccccc1", "CC(=O)O", "CCCO"]


def _manifest(formula: str = "qed", direction: str = "maximize",
              method: str = "rdkit-2025.03/qed") -> dict:
    """The two sections run_mismatches reads, nothing else."""
    return {"measurement": {"method_version": method},
            "objective": {"formula": formula, "direction": direction},
            "comparison": {"random_seeds": [5], "operators": [],
                           "initial_candidates": ["CCO"]},
            "chemical_domain": {"seed_structure": "CCO"}}


# ---------------------------------------------------------------------------
# 1. the manifest cannot declare one measurement and optimise another
# ---------------------------------------------------------------------------

def test_the_formula_alone_must_name_the_measurement():
    """A method_version naming the oracle no longer excuses the formula.

    Measured on the fixed round: the two fields were read as ONE string, so
    method_version "rdkit-2025.03/qed" with formula "-homo_lumo_gap_ev"
    passed for --oracle qed -- the record then declared a measurement the
    run never performed.
    """
    # The direction AGREES with this formula (minimize on a negation), so
    # only the name rule can refuse it: under maximize the direction
    # message answered instead, and it quotes "objective.formula" too, so
    # the assertion passed without the name rule being tested at all.
    problems = run_mismatches(_manifest(formula="-homo_lumo_gap_ev",
                                        direction="minimize"),
                              rng_seed=5, oracle="qed", operators=[])
    assert any("does not name the measurement" in p for p in problems), (
        problems)
    # The control: the honest declaration passes.
    assert run_mismatches(_manifest(), rng_seed=5, oracle="qed",
                          operators=[]) == []


def test_the_declared_direction_and_sign_must_match_the_run():
    """"minimize qed" declares a run that searched for the worst molecule.

    The engine keeps the HIGHEST score the oracle returns. Measured on the
    fixed round: formula "-qed" and direction "minimize" both passed, so a
    manifest could declare the opposite objective from the one optimised.
    """
    wrong_sign = run_mismatches(_manifest(formula="-qed"), rng_seed=5,
                                oracle="qed", operators=[])
    assert any("opposite" in p for p in wrong_sign), wrong_sign
    wrong_way = run_mismatches(_manifest(direction="minimize"), rng_seed=5,
                               oracle="qed", operators=[])
    assert any("opposite" in p for p in wrong_way), wrong_way
    # Both honest pairs pass: maximise the quantity, or minimise its
    # negation -- the same run, declared two ways.
    assert run_mismatches(_manifest(formula="-qed", direction="minimize"),
                          rng_seed=5, oracle="qed", operators=[]) == []


# ---------------------------------------------------------------------------
# 2. a run whose seeds all fail records why instead of crashing
# ---------------------------------------------------------------------------

def test_a_run_with_no_measurable_seed_records_no_valid_offspring():
    """_breed returned three values for an empty population while
    _breed_with_retries unpacked four: a run whose seeds all failed raised
    ValueError out of execute() instead of writing the record that says it
    bred nothing. Measured on the fixed round: ValueError.
    """
    record = Run(RunConfig(seed=1, budget=4, oracle="qed",
                           seeds=["not-a-molecule", "also[[not"],
                           operators=["mutation:oh_to_nh2"])).execute()
    assert record["stopped"] == "no_valid_offspring", record["stopped"]
    assert record["generations"], "the record must say it bred nothing"


# ---------------------------------------------------------------------------
# 3. the ancestry walk compares like with like
# ---------------------------------------------------------------------------

def test_the_seed_a_winner_descends_from_is_not_a_different_molecule(
        tmp_path):
    """Seeds keep the caller's spelling, the population is canonical.

    Measured on the fixed round: seeds ["C", "OCC"] with a winner recorded
    as "CCO" walked past its own seed and named methane -- an unrelated
    molecule, and its coordinates, as the start of the line.
    """
    from delfin.chemdarwin.evidence import _root_seed_smiles
    record = {"seeds": ["C", "OCC"]}
    generations = [{"scored": [{"smiles": "CCN", "parents": ["CCO"]},
                               {"smiles": "CCO", "parents": []}]}]
    # Ethanol, written as the run recorded it: the answer feeds the
    # coordinate lookup, which reads the directory the oracle wrote under
    # the canonical name. Methane is the molecule this named before.
    assert _root_seed_smiles(record, generations, "CCN") == "CCO"
    # And with no line back at all, from several declared seeds, it names
    # none rather than guessing the first.
    assert _root_seed_smiles(record, [], "c1ccccc1") == ""


# ---------------------------------------------------------------------------
# 4. a measured child keeps its lineage when the oracle goes away
# ---------------------------------------------------------------------------

def test_a_child_measured_before_the_oracle_went_away_keeps_its_parents():
    """One child measures, the next raises OracleUnavailable.

    Measured on the fixed round: the generation record was dropped whole,
    so the winner -- already in the population -- was reported with no
    parents and a guessed seed. The children measured before the refusal
    stay in the population, so their lineage stays in the record.
    """
    run = Run(RunConfig(seed=1, budget=20, oracle="qed", seeds=SEEDS,
                        operators=["mutation:oh_to_nh2",
                                   "crossover:biaryl"]))
    calls = {"n": 0}
    real = run.oracle.score

    def flaky(candidate: Candidate):
        calls["n"] += 1
        # Call 8: four seeds and three children have measured, and the
        # third child sits in the generation the refusal interrupts.
        if calls["n"] == 8:
            raise OracleUnavailable("the measurement service is down")
        return real(candidate)

    run.oracle.score = flaky            # type: ignore[method-assign]
    record = run.execute()
    assert record["stopped"] == "oracle_unavailable"
    scored = [s for g in record["generations"]
              for s in (g.get("scored") or [])]
    bred = [(s["smiles"], s["parents"]) for s in scored
            if s["provenance"] != ["seed"]]
    # Measured: before this fix the record kept two children and dropped
    # the third -- the one measured in the interrupted generation -- so a
    # winner from that generation was published with no parents at all.
    assert len(bred) == 3, f"a measured child was dropped: {bred}"
    assert all(parents for _smiles, parents in bred), bred


# ---------------------------------------------------------------------------
# 5. the counted work and the work done agree
# ---------------------------------------------------------------------------

def test_a_second_fresh_domain_does_the_same_descriptor_work_as_the_first():
    """The descriptor memo no longer survives into the next arm.

    Measured on the fixed round: the memo was module-wide while the
    physical counter was per domain, so the arm that ran SECOND read the
    first arm's descriptors for free and still reported physical
    evaluations for them -- the number that compares the arms by real work
    depended on run order.
    """
    pytest.importorskip("rdkit", reason="the descriptors are RDKit's")
    from rdkit.Chem import QED

    from delfin.agent.chemdarwin import arms

    first = arms.MoleculeDomain()
    first.evaluate("CCO")
    first.evaluate("c1ccccc1")

    # QED is counted only while the SECOND domain works: the question is
    # whether it does the chemistry itself or reads the first domain's
    # memo. Comparing the two reported counts cannot answer it -- with one
    # shared ledger both read the same number, which is how a no-op reset
    # passed a count-against-count assertion.
    calls = {"n": 0}
    real = QED.qed

    def counted(mol, *args, **kwargs):
        calls["n"] += 1
        return real(mol, *args, **kwargs)

    QED.qed = counted
    try:
        second = arms.MoleculeDomain()
        second.evaluate("CCO")
        second.evaluate("c1ccccc1")
    finally:
        QED.qed = real

    assert calls["n"] == 2, (
        f"the second domain computed {calls['n']} descriptors for two "
        f"molecules: it read the first domain's memo")
    assert second.descriptor_computations == 2, (
        f"and must report them: {second.descriptor_computations}")
    # And the first domain's own number does not move when the second is
    # built and run: a shared counter made it drop to zero and then to one.
    assert first.descriptor_computations == 2
    assert second.physical_evaluations == first.physical_evaluations
    # And the ledgers are separate OBJECTS, not one that is emptied: the
    # first domain measures another molecule while the second is alive,
    # and only its own number moves. With one shared ledger the two
    # numbers cannot come apart -- (2, 3) when the descriptor functions
    # write to the domain built last, (3, 3) when a reset only clears a
    # ledger both domains hold.
    first.evaluate("CCCO")
    assert (first.descriptor_computations,
            second.descriptor_computations) == (3, 2), (
        f"{first.descriptor_computations} and "
        f"{second.descriptor_computations}: the domains share one ledger")
    # And the domain that measured last is the one the module-level
    # descriptor functions write to, which is what the operators and the
    # archive use: the two assertions above hold on their own because the
    # domain NAMES its ledger when it measures.
    assert arms._LEDGER is first._ledger


# ---------------------------------------------------------------------------
# 6. each arm is judged by the thresholds it declared
# ---------------------------------------------------------------------------

def test_each_arm_is_checked_against_its_own_declared_thresholds(tmp_path):
    """The gate read ONE folder's thresholds and applied them to both arms.

    Measured on the fixed round: the demo passed the random arm's folder
    only, so an EI arm declaring a stricter limit could exceed its own and
    still be reported as a clean comparison.
    """
    import sys
    sys.path.insert(0, str(Path("examples/campaign_demo").resolve()))
    import run_demo                     # noqa: E402  (path inserted above)

    def _folder(name: str, limit: float) -> Path:
        sub = tmp_path / f"campaign_{name}"
        sub.mkdir()
        (sub / "CAMPAIGN.json").write_text(json.dumps({
            "halt_thresholds": {"max_unscorable_fraction": limit,
                                "max_arm_difference": 0.95,
                                "min_population": 4}}), encoding="utf-8")
        return sub

    # The EI arm declares 0.10, the random arm 0.90; both arms lose half
    # their candidates, which only the EI declaration refuses.
    def _arm(name: str) -> dict:
        return {"strategy": name, "n_evaluations": 4,
                "failure_table": {
                    "arm": name, "run": name, "requested": 4,
                    "consumed_s": 0.0, "duplicate_candidates": 0,
                    # Four attempted, two of them finally unscorable: a
                    # rate of 0.50, which only the EI declaration refuses.
                    "overall": {"arm": name, "run": name, "stratum": "",
                                "requested": 4, "launched": 4,
                                "success": 2, "skipped": 0, "failed": 2,
                                "unlaunched": 0,
                                "failure_reasons": {"timeout": 2},
                                "descriptor_unavailable": 2},
                    "cells": []}}

    findings = run_demo.comparison_halt_findings(
        _arm("ei"), _arm("random"), _folder("ei", 0.10),
        _folder("random", 0.90))
    assert any("arm='ei'" in str(f.get("message", "")) or
               "arm=ei" in str(f.get("scope", "")) for f in findings), (
        f"the EI arm exceeded ITS OWN declared limit: {findings}")


# ---------------------------------------------------------------------------
# 7. the walk baseline walks
# ---------------------------------------------------------------------------

def test_the_walk_baseline_measures_more_than_its_seeds():
    """A baseline that cannot propose is not a baseline.

    Measured on the fixed round: the walk started at the alphabetically
    first seed, CC(=O)O, which matches neither shipped rule (no sp3 C-OH,
    no aromatic CH), so every proposal failed at every RNG seed and the
    walk measured its four seeds and stopped.
    """
    import sys
    sys.path.insert(0, str(Path("tests").resolve()))
    import importlib
    mod = importlib.import_module(
        "test_chemdarwin_archive_beats_the_baselines_at_equal_budget")
    for seed in mod.SEED_TRIO:
        scored, used = mod._walk_arm(seed, 48)
        assert len(scored) > len(mod.SEEDS), (
            f"seed {seed}: the walk measured {len(scored)} molecules for "
            f"{len(mod.SEEDS)} seeds -- it never stepped")


# ---------------------------------------------------------------------------
# 8. every occupied cell has the record the design document promises
# ---------------------------------------------------------------------------

def test_every_occupied_cell_opens_its_own_candidate_record(tmp_path):
    """One directory per occupied cell, not one for the best alone.

    Measured on the fixed round: an archive run filling seven cells wrote
    candidate evidence for one of them, and opening any other cell raised.
    """
    record = Run(RunConfig(seed=2, budget=48, oracle="qed", seeds=SEEDS,
                           mode="archive", archive_bins=32)).execute()
    cells = record["archive"]["cells"]
    assert len(cells) > 1, "this run must fill several cells"
    manifest_path = write_evidence(record, tmp_path)
    evidence_dir = manifest_path.parent
    for cell in cells:
        elite = cell["elite_smiles"]
        opened = read_candidate_evidence(evidence_dir, elite)
        assert opened["identity"]["canonical_smiles"] == elite
        assert opened["score_derivation"]["value"] == cell["elite_score"]
    manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
    assert len(manifest["cells"]) == len(cells)

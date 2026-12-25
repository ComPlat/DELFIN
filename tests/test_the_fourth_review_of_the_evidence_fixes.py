"""The fourth review: what a review of the THIRD round of fixes found.

Each round of fixes has been reviewed by the same external reviewer, and
each round carried defects of its own. These nine are the third round's;
every test here fails on cc1117647, the commit that introduced them.
"""
from __future__ import annotations

import json
import tempfile
from pathlib import Path

from delfin.chemdarwin.campaign import run_mismatches
from delfin.chemdarwin.evidence import (read_candidate_evidence,
                                        write_evidence)
from delfin.chemdarwin.oracles import _safe_name
from delfin.chemdarwin.run import Run, RunConfig

SEEDS = ["CCO", "c1ccccc1", "CC(=O)O", "CCCO"]


def _manifest(formula: str, direction: str = "maximize",
              method: str = "rdkit-2025.03/qed") -> dict:
    return {"measurement": {"method_version": method},
            "objective": {"formula": formula, "direction": direction},
            "comparison": {"random_seeds": [5], "operators": [],
                           "initial_candidates": ["CCO"]},
            "chemical_domain": {"seed_structure": "CCO"}}


# ---------------------------------------------------------------------------
# 1. an honest xTB declaration is not refused
# ---------------------------------------------------------------------------

def test_a_method_word_in_the_oracle_name_is_not_required_in_the_formula():
    """--oracle xtb_gap names the method in its own name.

    Requiring every word of the oracle name in the formula refused
    method_version "xtb-6.7.1/gfn2" with formula "homo_lumo_gap_eV" -- an
    honest declaration of the shipped gap oracle, because "xtb" is the
    method and belongs in the method version. The quantity words stay
    required, so a formula naming something else still fails.
    """
    honest = _manifest("homo_lumo_gap_eV", "maximize", "xtb-6.7.1/gfn2")
    assert run_mismatches(honest, rng_seed=5, oracle="xtb_gap",
                          operators=[]) == []
    dishonest = _manifest("-qed", "minimize", "xtb-6.7.1/gfn2")
    problems = run_mismatches(dishonest, rng_seed=5, oracle="xtb_gap",
                              operators=[])
    assert any("gap" in p for p in problems), problems
    # And the case the previous round closed stays closed: the quantity
    # "qed" is also a method word here, and the formula must name it all
    # the same. The direction AGREES with this formula (minimize on a
    # negation), so only the name check can refuse it -- with maximize
    # the direction check answered and the name rule was never tested.
    assert run_mismatches(_manifest("-homo_lumo_gap_ev", "minimize"),
                          rng_seed=5, oracle="qed", operators=[]) != []


def test_a_double_negation_is_the_quantity_itself():
    """"-(-qed)" is QED, so maximize is the honest direction for it.

    The sign check read the first character, so a folded double negation
    was taken for a negated quantity and the honest declaration refused.
    """
    assert run_mismatches(_manifest("-(-qed)", "maximize"), rng_seed=5,
                          oracle="qed", operators=[]) == []
    assert run_mismatches(_manifest("-(-qed)", "minimize"), rng_seed=5,
                          oracle="qed", operators=[]) != []


# ---------------------------------------------------------------------------
# 2. two long molecules do not share one evidence directory
# ---------------------------------------------------------------------------

def test_two_long_molecules_get_two_directories():
    """The stem was truncated at 80 characters with nothing to tell the
    truncated names apart, so two long molecules shared one directory and
    the second candidate record written there replaced the first. Now that
    the evidence writes a record per occupied cell, that is an elite
    overwriting another elite.
    """
    first, second = "C" * 81, "C" * 82
    assert _safe_name(first) != _safe_name(second)
    assert len(_safe_name(first)) <= 80
    # Short names, which is every molecule of a normal run, are unchanged.
    assert _safe_name("CCO") == "CCO"


# ---------------------------------------------------------------------------
# 3. the manifest lists the cells that are occupied, and says what is not
# ---------------------------------------------------------------------------

def test_a_winner_off_the_grid_is_not_listed_as_an_occupied_cell():
    """An archive run can end with its best candidate outside every bin.

    Measured on cc1117647: benzene won this run, occupied no cell, and was
    listed among the occupied cells anyway -- against the contract the
    manifest itself states. Its record is still written (it is the run's
    headline), and the manifest names it as what it is.
    """
    record = Run(RunConfig(seed=1, budget=2, oracle="qed",
                           seeds=["CCO", "c1ccccc1"], mode="archive",
                           archive_bins=4)).execute()
    best = record["best"]["smiles"]
    elites = [c["elite_smiles"] for c in record["archive"]["cells"]]
    assert best not in elites, "this run must end off the grid"
    work = Path(tempfile.mkdtemp(prefix="offgrid-"))
    manifest_path = write_evidence(record, work)
    manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
    assert list(manifest["cells"]) == elites, manifest["cells"]
    assert manifest["best_off_grid"], "the winner must still be named"
    # And its record reads back like any other.
    opened = read_candidate_evidence(manifest_path.parent, best)
    assert opened["identity"]["canonical_smiles"] == best


# ---------------------------------------------------------------------------
# 4. every elite reports the generation it came from
# ---------------------------------------------------------------------------

def test_each_elite_reports_its_own_generation():
    """The record carried the run's TOTAL generation count for every
    candidate, so a seed and a late descendant both read generation 9 on
    this run. A seed is None -- it was scored before any generation --
    and a bred elite reads the generation it was first scored in.
    """
    record = Run(RunConfig(seed=2, budget=48, oracle="qed", seeds=SEEDS,
                           mode="archive", archive_bins=32)).execute()
    work = Path(tempfile.mkdtemp(prefix="gens-"))
    manifest_path = write_evidence(record, work)
    seen = {}
    for cell in record["archive"]["cells"]:
        elite = cell["elite_smiles"]
        opened = read_candidate_evidence(manifest_path.parent, elite)
        seen[elite] = opened["lineage"]["generation"]
    # The seeds, scored before the first generation.
    assert seen["CCO"] is None and seen["c1ccccc1"] is None, seen
    bred = {s: g for s, g in seen.items() if g is not None}
    assert bred, "this run must have bred elites"
    assert all(0 <= g < len(record["generations"]) for g in bred.values()), (
        f"{bred} against {len(record['generations'])} generations")
    assert len(set(bred.values())) > 1, (
        f"every bred elite reports the same generation: {bred}")
    # The index itself, not only its range: the elite must be among the
    # molecules that generation scored, and among no earlier one. An
    # index off by one reports a generation the molecule is not in.
    def _scored(index: int) -> list:
        generation = record["generations"][index]
        return [str(s.get("smiles")) for s in generation.get("scored") or []]

    for smiles, index in bred.items():
        assert smiles in _scored(index), (
            f"{smiles} reports generation {index}, which did not score it: "
            f"{_scored(index)}")
        earlier = [i for i in range(index) if smiles in _scored(i)]
        assert not earlier, (
            f"{smiles} was first scored in generation {earlier[0]}, not "
            f"{index}")
    # And the index itself for EVERY elite, seeds included: a generation
    # that is reported as "no generation" hides a descendant among the
    # seeds, which the checks above never look at.
    for smiles, reported in seen.items():
        expected = next((i for i in range(len(record["generations"]))
                         if smiles in _scored(i)), None)
        assert reported == expected, (
            f"{smiles} reports generation {reported}, but generation "
            f"{expected} scored it first")
    # And a seed is None because no generation scored it.
    for seed in ("CCO", "c1ccccc1"):
        assert not [i for i in range(len(record["generations"]))
                    if seed in _scored(i)], f"{seed} was bred after all"

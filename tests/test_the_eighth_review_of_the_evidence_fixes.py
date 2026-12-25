"""The eighth review: what a verification of the SEVENTH round found.

An independent reviewer read 93846a622 and edaf88591 and found fourteen
more defects, six of them in the fixes of the seventh round itself. These
nine tests cover the code half; each fails on edaf88591.
"""
from __future__ import annotations

import json
import tempfile
from pathlib import Path

import pytest

from delfin.agent.chemdarwin.arms import format_arms_report
from delfin.chemdarwin.campaign import run_mismatches
from delfin.chemdarwin.evidence import write_evidence
from delfin.chemdarwin.registry import ORACLES, register_oracle


def _manifest(formula: str, direction: str = "maximize",
              method: str = "rdkit-2025.03/qed") -> dict:
    return {"measurement": {"method_version": method},
            "objective": {"formula": formula, "direction": direction},
            "comparison": {"random_seeds": [5], "operators": [],
                           "initial_candidates": ["CCO"]},
            "chemical_domain": {"seed_structure": "CCO"}}


# ---------------------------------------------------------------------------
# 1. the method version names the instrument, and the formula cannot do it
# ---------------------------------------------------------------------------

def test_a_method_word_in_the_formula_does_not_name_the_instrument():
    """Accepting a method word in EITHER field left the instrument free.

    --oracle qed with a formula of "rdkit_qed" satisfied the "rdkit"
    requirement, so measurement.method_version could still declare
    "xtb-6.7.1/gfn2" -- the defect the round before this one claimed to
    close. The method words are required of the method version alone.
    """
    problems = run_mismatches(_manifest("rdkit_qed", "maximize",
                                        "xtb-6.7.1/gfn2"),
                              rng_seed=5, oracle="qed", operators=[])
    assert any("method_version" in p and "rdkit" in p for p in problems), (
        problems)
    # And the other way round for the gap oracle.
    problems = run_mismatches(_manifest("xtb_homo_lumo_gap", "maximize",
                                        "rdkit-2025.03"),
                              rng_seed=5, oracle="xtb_gap", operators=[])
    assert any("method_version" in p and "xtb" in p for p in problems), (
        problems)
    # The honest declarations still pass.
    assert run_mismatches(_manifest("qed"), rng_seed=5, oracle="qed",
                          operators=[]) == []
    assert run_mismatches(_manifest("homo_lumo_gap_eV", "maximize",
                                    "xtb-6.7.1/gfn2"),
                          rng_seed=5, oracle="xtb_gap", operators=[]) == []


# ---------------------------------------------------------------------------
# 2. a distance objective has to name the distance, however it is written
# ---------------------------------------------------------------------------

def test_a_distance_objective_is_not_declared_by_the_quantity_alone():
    """Refusing a bare signed quantity was a proxy for the real rule.

    "logp + 0" and "1.0*logp" are not signed quantities, so they passed
    while declaring exactly what the bare "logp" declares. The formula has
    to NAME the distance.
    """
    for formula in ("logp", "logp + 0", "1.0*logp", "logp*1"):
        problems = run_mismatches(_manifest(formula, "minimize",
                                            "rdkit-2025.03/crippen"),
                                  rng_seed=5, oracle="penalised_logp",
                                  operators=[])
        assert any("not the distance" in p for p in problems), (formula,
                                                                problems)


def test_a_formula_that_names_the_distance_is_accepted():
    """Refusing every judgeable formula refused honest ones too.

    "logp_distance_to_2" and "abs_logp_minus_target" name the distance in
    one identifier, and the rule that read "is this a signed quantity"
    refused them.
    """
    for formula in ("logp_distance_to_2", "abs_logp_minus_target",
                    "negative_logp_distance"):
        direction = "maximize" if formula.startswith("negative") else (
            "minimize")
        assert run_mismatches(_manifest(formula, direction,
                                        "rdkit-2025.03/crippen"),
                              rng_seed=5, oracle="penalised_logp",
                              operators=[]) == [], formula


def test_the_direction_of_a_distance_objective_is_judged():
    """With every judgeable formula refused, the direction was unchecked.

    The engine keeps the HIGHEST score, so the negative distance is
    maximised and the distance itself minimised; "minimize -abs(logp -
    2.0)" declares the opposite and passed.
    """
    honest = run_mismatches(_manifest("-abs(logp - 2.0)", "maximize",
                                      "rdkit-2025.03/crippen"),
                            rng_seed=5, oracle="penalised_logp",
                            operators=[])
    assert honest == [], honest
    dishonest = run_mismatches(_manifest("-abs(logp - 2.0)", "minimize",
                                         "rdkit-2025.03/crippen"),
                               rng_seed=5, oracle="penalised_logp",
                               operators=[])
    assert any("declare the opposite" in p for p in dishonest), dishonest
    # And without the leading sign the honest direction is the other one.
    assert run_mismatches(_manifest("abs_logp_minus_target", "minimize",
                                    "rdkit-2025.03/crippen"),
                          rng_seed=5, oracle="penalised_logp",
                          operators=[]) == []
    flipped = run_mismatches(_manifest("abs_logp_minus_target", "maximize",
                                       "rdkit-2025.03/crippen"),
                             rng_seed=5, oracle="penalised_logp",
                             operators=[])
    assert any("declare the opposite" in p for p in flipped), flipped


# ---------------------------------------------------------------------------
# 3. the check certifies only a run the engine can start
# ---------------------------------------------------------------------------

def test_an_oracle_name_the_engine_cannot_resolve_is_refused():
    """The check resolved the name case-insensitively, the engine does not.

    --oracle QED was certified and then refused by get_oracle, so the
    manifest check passed for a run that cannot start.
    """
    from delfin.chemdarwin.registry import get_oracle

    problems = run_mismatches(_manifest("qed"), rng_seed=5, oracle="QED",
                              operators=[])
    assert any("not a registered oracle name" in p for p in problems), (
        problems)
    with pytest.raises(KeyError):
        get_oracle("QED")


def test_an_unreadable_declaration_is_not_called_an_unknown_oracle():
    """The refusal named the wrong cause.

    An oracle this package DOES know, whose declaration cannot be read,
    was refused with "this package does not know that oracle".
    """

    @register_oracle
    class _KnownButBroken:
        name = "known_but_broken"
        quantity_words = None

    try:
        problems = run_mismatches(_manifest("nothing_here"), rng_seed=5,
                                  oracle="known_but_broken", operators=[])
        assert any("own declaration cannot be read" in p for p in problems), (
            problems)
        assert not any("does not know that oracle" in p for p in problems), (
            problems)
    finally:
        ORACLES.pop("known_but_broken", None)


def test_a_declaration_without_an_order_is_not_read():
    """A set has no order, so the refusal text differed between runs.

    The words are read from an ordered sequence only; a set falls back to
    the name, like any other declaration this check cannot read.
    """

    @register_oracle
    class _SetWords:
        name = "set_words_oracle"
        quantity_words = frozenset({"alpha", "beta"})

    try:
        problems = run_mismatches(_manifest("nothing_here"), rng_seed=5,
                                  oracle="set_words_oracle", operators=[])
        assert any("own declaration cannot be read" in p for p in problems), (
            problems)
        assert not any("alpha" in p or "beta" in p for p in problems), problems
    finally:
        ORACLES.pop("set_words_oracle", None)


# ---------------------------------------------------------------------------
# 4. the evidence tree holds only what the manifest names
# ---------------------------------------------------------------------------

def test_a_run_without_a_best_candidate_writes_no_candidate_directory():
    """Dropping the empty cell from the manifest left its DIRECTORY.

    evidence/molecule/candidate.json was still written -- a full record
    whose canonical_smiles is the empty string, named nowhere, in a tree
    that promises one directory per occupied cell.
    """
    record = {"seed": 1, "best": {"smiles": "", "score": None},
              "generations": [], "oracle_calls": [], "seeds": [],
              "config": {"oracle": "qed", "budget": 0, "seeds": []}}
    work = Path(tempfile.mkdtemp(prefix="no-best-tree-"))
    manifest_path = write_evidence(record, work)
    written = sorted(p.name for p in manifest_path.parent.iterdir())
    assert written == ["manifest.json"], written
    manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
    assert manifest["cells"] == {}


def test_a_record_path_that_leaves_the_evidence_root_is_refused():
    """abspath made the path absolute and still let it leave the tree.

    A record naming "../../etc/passwd" resolved to a file outside the
    evidence directory and the reader opened it.
    """
    from delfin.chemdarwin.evidence import _against

    root = Path(tempfile.mkdtemp(prefix="escape-"))
    with pytest.raises(FileNotFoundError):
        _against(root, "../../etc/passwd")
    # A path inside the tree still resolves, absolute.
    inside = _against(root, "CCO/candidate.json")
    assert inside.is_absolute()
    assert str(inside).startswith(str(root))


# ---------------------------------------------------------------------------
# 5. the report prints what the docstring says it prints
# ---------------------------------------------------------------------------

def test_the_arms_report_prints_the_descriptor_column():
    """The record carried the second counter and the TABLE did not.

    The fix that published descriptor_computations was tested through
    as_dict alone, so the report half shipped untested.
    """
    from delfin.agent.chemdarwin.arms import (ARCHIVE_ABLATION, ARM_ORDER,
                                              ArmsReport)
    from delfin.agent.chemdarwin.benchmark import BenchmarkRecord

    report = ArmsReport(budget=4, seeds=[1])
    for index, arm in enumerate(ARM_ORDER):
        report.records.append(BenchmarkRecord(
            problem="molecules", strategy=arm, seed=1, budget=4,
            best_of_run=0.5, top10_mean=None, n_distinct=1,
            physical_evaluations=3, descriptor_computations=7 + index))
        report.coverage.append(0.0)
        report.cells.append(1)
        report.run_order.append((arm, 1))
    text = format_arms_report(report)
    header = [line for line in text.splitlines() if "strategy" in line][0]
    assert "desc" in header, header
    row = [line for line in text.splitlines()
           if line.startswith(ARCHIVE_ABLATION)][0]
    expected = str(7 + list(ARM_ORDER).index(ARCHIVE_ABLATION))
    assert expected in row.split(), (expected, row)
    # The physical count is still there beside it, and they differ.
    assert "3" in row.split(), row

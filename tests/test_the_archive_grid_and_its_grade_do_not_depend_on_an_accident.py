"""The archive grid and its grade do not depend on an accident.

Two defects an independent review of this branch found, both reproduced
before they were fixed:

* the behaviour grid declared four QED bins with edges (0.25, 0.5, 0.75)
  but assigned them by int(q * 3), which puts QED 0.3 in bin 0 and leaves
  the top bin unreachable for every molecule below QED 1.0;
* the QD-score curve integrated two entries for one cell at the same
  budget as two points, so the same two measurements gave AUC 73 or 76
  depending on which line came first in the file.

Both change the numbers a comparison is decided on, which is why they are
pinned here rather than left to a reader of the record.
"""
from __future__ import annotations

import json

import pytest

pytest.importorskip("rdkit", reason="the behaviour grid is RDKit's QED")

from rdkit import Chem  # noqa: E402 -- after the guard
from rdkit.Chem import QED  # noqa: E402 -- after the guard

from delfin.agent.chemdarwin.arms import ATOM_EDGES, QED_EDGES, behaviour  # noqa: E402
from delfin.chemdarwin import qdscore  # noqa: E402

# Measured 2026-12-23 (RDKit 2025.03): 0.41, 0.44, 0.55, 0.59, 0.73, 0.82 --
# at least one molecule per declared bin, and three of them in the range
# where int(q * 3) and the declared edges disagree.
MOLECULES = ("CCO", "c1ccccc1", "CC(=O)Oc1ccccc1C(=O)O",
             "c1ccc(-c2ccccc2)cc1", "CCN(CC)CCNC(=O)c1ccc(N)cc1",
             "CC(C)Cc1ccc(C(C)C(=O)O)cc1")
IBUPROFEN = "CC(C)Cc1ccc(C(C)C(=O)O)cc1"


def _declared_bin(value: float, edges) -> int:
    """The bin the DECLARED edges put value in: the number of edges below it."""
    return next((i for i, edge in enumerate(edges) if value < edge), len(edges))


@pytest.mark.parametrize("smiles", MOLECULES)
def test_the_qed_axis_puts_a_molecule_where_its_edges_say(smiles):
    """Every molecule lands in the bin QED_EDGES names for its QED.

    The expectation is derived from the same QED the grid reads, so a new
    RDKit moves both sides together and the test stays machine-independent.
    It fails on this branch's base for biphenyl (QED 0.59: bin 1 instead of
    2), aspirin (0.55) and ibuprofen (0.82: bin 2 instead of 3).
    """
    q = float(QED.qed(Chem.MolFromSmiles(smiles)))
    assert behaviour(smiles)[1] == _declared_bin(q, QED_EDGES), (
        f"{smiles} has QED {q:.4f}, which the declared edges {QED_EDGES} put "
        f"in bin {_declared_bin(q, QED_EDGES)}")


def test_the_top_qed_bin_is_reachable_by_a_real_molecule():
    """A declared cell no molecule can enter is a cell that is not there.

    Measured with ibuprofen (QED 0.82), the one molecule of the set above
    the last edge; the guard names the measured value, so a future RDKit
    that moves its QED reads as that and not as a binning defect.
    """
    q = float(QED.qed(Chem.MolFromSmiles(IBUPROFEN)))
    assert q >= QED_EDGES[-1], (
        f"this test needs a molecule above the last edge {QED_EDGES[-1]}; "
        f"ibuprofen now measures {q:.4f}")
    assert behaviour(IBUPROFEN)[1] == len(QED_EDGES)


def test_control_the_atom_axis_agreed_with_its_edges_all_along():
    """Control: the heavy-atom axis was never wrong, the QED axis was.

    Passes before and after the fix. It is here because the defect was one
    axis of one function disagreeing with the other, and a reader who sees
    only the fix cannot tell which half was broken.

    The two axes read their edges differently, which is itself worth having
    written down: ATOM_EDGES (5, 9, 13, 17) are four dividers for four bins,
    the last of which holds everything from 13 upwards (17 and above is
    clamped into it), while QED_EDGES (0.25, 0.5, 0.75) are three dividers
    for four bins. Molecules at or above the last atom edge are therefore
    checked against the clamp, not against the divider.
    """
    for smiles in MOLECULES:
        n = Chem.MolFromSmiles(smiles).GetNumHeavyAtoms()
        expected = min(_declared_bin(n, ATOM_EDGES), len(ATOM_EDGES) - 1)
        assert behaviour(smiles)[0] == expected, (
            f"{smiles} has {n} heavy atoms")


def _archive(root, name, rows, *, dims=(1, 1), budget_total=100):
    """One reporting archive on disk, written in the ORDER given."""
    path = root / name
    path.mkdir()
    (path / "archive_manifest.json").write_text(json.dumps(
        {"schema_version": 1, "dims": list(dims), "budget_total": budget_total,
         "normalisation": {"lo": 0.0, "hi": 1.0}}), encoding="utf-8")
    (path / "archive.jsonl").write_text(
        "".join(json.dumps(row) + "\n" for row in rows), encoding="utf-8")
    return path


def test_the_grade_does_not_depend_on_the_line_order_within_one_budget(tmp_path):
    """Two entries for one cell at one budget are one state, not two points.

    Reproduced on the base: values 0.2 and 0.8 at budget 10 of 100 grade to
    AUC 73.0 in that order and 76.0 reversed, because the worse entry was
    integrated as a point of its own before the better one replaced it. The
    elite at budget 10 is 0.8 either way, so 76.0 is the answer both orders
    must give.
    """
    rising = _archive(tmp_path, "rising",
                      [{"cell": [0, 0], "value": 0.2, "budget_used": 10},
                       {"cell": [0, 0], "value": 0.8, "budget_used": 10}])
    falling = _archive(tmp_path, "falling",
                       [{"cell": [0, 0], "value": 0.8, "budget_used": 10},
                        {"cell": [0, 0], "value": 0.2, "budget_used": 10}])
    first, second = qdscore.grade(rising), qdscore.grade(falling)
    assert first["auc"] == second["auc"] == pytest.approx(76.0)
    assert first["qd_score"] == second["qd_score"] == pytest.approx(0.8)


def test_control_a_later_budget_still_moves_the_curve(tmp_path):
    """Control: grouping per budget does not flatten the curve.

    Two cells measured at two different budgets must still give two points,
    so the AUC rewards reaching a score EARLY. Passes before and after.
    """
    early = _archive(tmp_path, "early",
                     [{"cell": [0, 0], "value": 1.0, "budget_used": 10},
                      {"cell": [0, 1], "value": 1.0, "budget_used": 20}],
                     dims=(1, 2))
    late = _archive(tmp_path, "late",
                    [{"cell": [0, 0], "value": 1.0, "budget_used": 80},
                     {"cell": [0, 1], "value": 1.0, "budget_used": 90}],
                    dims=(1, 2))
    assert qdscore.grade(early)["auc"] > qdscore.grade(late)["auc"]
    assert qdscore.grade(early)["qd_score"] == qdscore.grade(late)["qd_score"]

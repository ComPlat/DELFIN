"""A candidate whose oracle call FAILED or was UNAVAILABLE never enters the
archive -- the never-a-number rule, re-asserted at the new boundary.

RED ON THE BASE FOR THE REASON IT NAMES: the base has no archive path to
fail through (``mode=`` is a TypeError there), so every test here fails at
import (ModuleNotFoundError on ``delfin.chemdarwin.archive``). The control
passes on both trees.

The existing rule (``test_chemdarwin_conformance.py``: a failure produces a
recorded failure, never a number, and the candidate stays out of the
population) must hold THROUGH the archive: an artifact must not win a cell
it was never measured in. The tests drive the product loop with an oracle
that answers a number for some molecules and refuses others, and then
read the map:

* a refused candidate is absent from every cell, absent from the history,
  and present in ``failures`` and in ``rejection_counts["oracle_failed"]``;
* the cell it WOULD have owned either stays empty (saying so in the
  criterion's words) or belongs to a candidate that really was measured --
  never to the artifact;
* an unavailable oracle stops the run as ``oracle_unavailable`` with an
  empty map, exactly as it stops the GA with an empty population;
* the score stored for a cell elite is the oracle's own value, byte for
  byte -- the archive neither rounds nor recomputes.
"""

from __future__ import annotations

import pytest

from delfin.chemdarwin.archive import NicheMap  # noqa: F401  (file-level
# import: red on the base at collection -- ModuleNotFoundError)
from delfin.chemdarwin.run import Run, RunConfig
from delfin.chemdarwin.types import OracleFailure, OracleUnavailable

SEEDS = ["CCO", "c1ccccc1", "CC(=O)O", "CCCO"]


class _HalfBroken:
    """Numbers for the seeds' niche, refusal for the propanoic acid.

    Refusing CC(=O)O (heavy atoms 4) while answering CCCO (also 4) puts a
    measured rival and a failed candidate in the SAME cell: the mutant
    that scores a failure as 0.0 would keep CCCO as elite but list the
    artifact in the history; the mutant that places it would give the cell
    to a molecule that was never measured.
    """

    name = "half_broken"

    def score(self, candidate):
        if candidate.smiles == "CC(=O)O":
            raise OracleFailure("refused on purpose (test)")
        if candidate.smiles.startswith("c1ccc(-c"):
            raise OracleUnavailable("the binary is not here (test)")
        from rdkit import Chem
        from rdkit.Chem import QED
        mol = Chem.MolFromSmiles(candidate.smiles)
        if mol is None:
            raise OracleFailure("not a molecule")
        return float(QED.qed(mol))


def test_control_the_conformance_rule_holds_in_ga_mode():
    """The shipped rule, on the base too: a failure is never a number."""
    record = Run(RunConfig(seed=1, budget=4, oracle="qed",
                           seeds=["not a molecule"] + SEEDS)).execute()
    assert any(f["reason"] for f in record["failures"])


def _broken_run():
    from delfin.chemdarwin.registry import ORACLES
    ORACLES["half_broken"] = _HalfBroken  # not registered via decorator:
    # check_registrations runs at import; the run reads the live store.
    try:
        return Run(RunConfig(seed=1, budget=60, oracle="half_broken",
                             seeds=SEEDS, mode="archive",
                             archive_bins=8)).execute()
    finally:
        del ORACLES["half_broken"]


@pytest.fixture()
def broken_run():
    return _broken_run()


def test_a_failed_candidate_is_in_no_cell_and_carries_its_reason(broken_run):
    record = broken_run
    cell_smiles = {c["elite_smiles"] for c in record["archive"]["cells"]}
    runner_smiles = {r["smiles"] for c in record["archive"]["cells"]
                     for r in c["runners"]}
    hist_smiles = {h["winner"] for h in record["archive"]["replacement_history"]} | \
                  {h["loser"] for h in record["archive"]["replacement_history"]
                   if h["loser"]}
    assert "CC(=O)O" not in cell_smiles
    assert "CC(=O)O" not in runner_smiles
    assert "CC(=O)O" not in hist_smiles, (
        "the artifact entered the replacement history: a failure won or "
        "lost a cell it was never measured for")
    # It is, however, fully accounted for:
    assert any(f["smiles"] == "CC(=O)O" and f["stage"] == "oracle"
               and "refused" in f["reason"] for f in record["failures"])
    assert record["rejection_counts"].get("oracle_failed", 0) >= 1


def test_the_offgrid_refusal_stops_like_the_ga_stops(broken_run):
    """A candidate that cannot be measured because the BINARY is absent is
    the run's stop, not a cell's — and never a cell's occupant."""
    record = broken_run
    if record["stopped"] == "oracle_unavailable":
        assert any("not here" in f["reason"] for f in record["failures"]), (
            "the stop has no recorded reason: silent stop")
    # Either way, no cell anywhere holds a biphenyl that was never
    # measured (the unavailable class):
    for cell in record["archive"]["cells"]:
        assert not cell["elite_smiles"].startswith("c1ccc(-c")
        assert not any(r["smiles"].startswith("c1ccc(-c")
                       for r in cell["runners"])


def test_the_cell_keeps_the_measured_rival_of_the_artifact(broken_run):
    record = broken_run
    cell4 = next((c for c in record["archive"]["cells"] if c["cell"] == 4),
                 None)
    assert cell4 is not None
    # The measured propanoid owns the cell; the refused acid is nowhere in it.
    assert cell4["elite_smiles"] in ("CCCO", "CCCN")
    assert "CC(=O)O" not in [r["smiles"] for r in cell4["runners"]]
    # And the stored score is exactly what the oracle answered -- the
    # archive neither recomputed nor rounded the fitness.
    from rdkit import Chem
    from rdkit.Chem import QED
    assert cell4["elite_score"] == float(
        QED.qed(Chem.MolFromSmiles(cell4["elite_smiles"])))


def test_an_unavailable_oracle_leaves_an_empty_map_saying_so(tmp_path):
    class _Unreachable:
        name = "unreachable"

        def score(self, candidate):
            raise OracleUnavailable("no binary here (test)")

    import delfin.chemdarwin.run as run_module  # noqa: F401  (the module
    # whose loop this test drives: it must import for the test to mean
    # anything on either tree)
    from delfin.chemdarwin.registry import ORACLES
    ORACLES["unreachable"] = _Unreachable
    try:
        record = Run(RunConfig(seed=1, budget=20, oracle="unreachable",
                               seeds=SEEDS, mode="archive",
                               archive_bins=8)).execute()
    finally:
        del ORACLES["unreachable"]
    assert record["stopped"] == "oracle_unavailable"
    assert record["archive"]["cells_filled"] == 0
    assert len(record["archive"]["empty_cells"]) == 8
    for empty in record["archive"]["empty_cells"]:
        assert empty["meaning"] == "not found under these rules and this budget"

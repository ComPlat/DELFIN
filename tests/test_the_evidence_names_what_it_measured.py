"""The evidence record names what was measured, not what was inferred.

Five findings from an independent review of this branch, each reproduced
before it was fixed. The evidence record is the package's product: a reader
who cannot follow it is holding a claim, not evidence.

* the lineage published operator LABELS as parents (["seed", "seed"] for a
  biaryl coupling product) and named a descendant as the run's own seed,
  because every candidate inherits the "seed" prefix in its provenance;
* the raw output was looked for under the molecule's own name only, while
  the registered xtb_sp adapter writes xtb_sp.out, so a real measurement
  fell through to the oracle call record -- the already-parsed score;
* the starting coordinates were looked for one directory away from where
  the oracle writes them, so a measured starting structure was always
  recorded as a SMILES string;
* any oracle failure anywhere in the run became the winning candidate's
  policy refusal, and no failures at all read as an admission nobody made;
* the paths were written as the caller typed them, so evidence under a
  relative --out could not be read from any other directory.
"""
from __future__ import annotations

import json
from pathlib import Path

import pytest

pytest.importorskip("rdkit", reason="the run route needs RDKit")

from delfin.chemdarwin.evidence import (  # noqa: E402 -- after the guard
    _find_raw_output,
    _policy_decision,
    _stem,
    read_candidate_evidence,
    read_run_manifest,
    write_evidence,
)
from delfin.chemdarwin.run import Run, RunConfig  # noqa: E402

SEEDS = ["CCO", "c1ccccc1"]


def _ga_record(work_root: Path) -> dict:
    """A real GA run over the two seeds, scored by QED (no binary)."""
    return Run(RunConfig(seed=0, budget=8, oracle="qed", seeds=list(SEEDS),
                         work_root=work_root)).execute()


def test_the_lineage_names_molecules_and_the_seed_it_descends_from(tmp_path):
    """Parents are molecules; the seed is a molecule the run declared.

    Measured on the base: parents read ["seed", "seed"] and seed_smiles was
    the first scored CHILD.
    """
    record = _ga_record(tmp_path)
    manifest_path = write_evidence(record, tmp_path)
    best = record["best"]["smiles"]
    cell = read_candidate_evidence(manifest_path.parent, best)

    parents = cell["lineage"]["parents"]
    assert parents, "a bred candidate records the molecules it came from"
    assert "seed" not in parents
    assert not any(":" in parent for parent in parents), (
        f"operator labels in the parent list: {parents}")
    from delfin.chemdarwin.operators import canonical  # noqa: PLC0415
    assert all(canonical(parent) is not None for parent in parents), (
        f"a parent that is not a molecule: {parents}")

    assert cell["identity"]["seed_smiles"] in SEEDS, (
        f"the run started from {SEEDS} and the record names "
        f"{cell['identity']['seed_smiles']!r}")


def test_the_raw_output_prefers_the_adapters_own_file(tmp_path):
    """xtb_sp.out IS the raw output, whatever the molecule is called."""
    stem = _stem("CCO")
    root = tmp_path / stem
    root.mkdir(parents=True)
    (root / "xtb_sp.out").write_text("total energy -42\n", encoding="utf-8")
    found = _find_raw_output(tmp_path, "CCO")
    assert found is not None and found.name == "xtb_sp.out"


def test_control_a_file_named_after_the_molecule_still_wins(tmp_path):
    """Control: the molecule-named output keeps its precedence."""
    stem = _stem("CCO")
    root = tmp_path / stem
    root.mkdir(parents=True)
    (root / "xtb_sp.out").write_text("adapter\n", encoding="utf-8")
    (root / f"{stem}.out").write_text("molecule\n", encoding="utf-8")
    found = _find_raw_output(tmp_path, "CCO")
    assert found is not None and found.name == f"{stem}.out"


def test_the_start_coordinates_are_the_seeds_own_geometry(tmp_path):
    """A measured seed geometry is copied, not replaced by its SMILES.

    The oracle writes work_root/<stem>/<stem>.xyz; the evidence looked
    under work_root/evidence/<stem>/ and therefore always wrote
    start.smiles, even here where the geometry exists.
    """
    seed = "CCO"
    stem = _stem(seed)
    geometry_dir = tmp_path / stem
    geometry_dir.mkdir(parents=True)
    (geometry_dir / f"{stem}.xyz").write_text(
        "3\nethanol\nC 0.0 0.0 0.0\n", encoding="utf-8")
    record = {
        "seed": 1, "budget": 2, "budget_used": 2, "oracle": "qed",
        "seeds": [seed],
        "best": {"smiles": "CCN", "score": 0.5,
                 "provenance": ["seed", "mutation:oh_to_nh2"]},
        "generations": [{"index": 0, "best_smiles": "CCN",
                         "scored": [{"smiles": "CCN", "score": 0.5,
                                     "provenance": ["seed",
                                                    "mutation:oh_to_nh2"],
                                     "parents": [seed]}]}],
        "oracle_calls": [{"smiles": "CCN", "oracle": "qed", "cached": False,
                          "value": 0.5}],
        "failures": [],
    }
    manifest_path = write_evidence(record, tmp_path)
    cell = read_candidate_evidence(manifest_path.parent, "CCN")
    assert Path(cell["coordinates"]["start"]).name == "start.xyz"
    assert "ethanol" in Path(cell["coordinates"]["start"]).read_text()


def test_the_policy_decision_belongs_to_this_candidate():
    """Another molecule's failure is not this molecule's refusal."""
    record = {
        "failures": [{"stage": "oracle", "smiles": "CCO",
                      "reason": "parse_or_nonfinite_output"}],
    }
    assert _policy_decision(record, "CCN")["admitted"] is None
    assert _policy_decision(record, "CCO")["admitted"] is None, (
        "a parse failure is not a policy refusal")


def test_the_policy_decision_is_the_recorded_one():
    """What the policy answered about THIS launch, as the oracle recorded."""
    admitted = {"policy_decisions": {"CCO": {"admitted": True,
                                             "reason": "admitted by the "
                                                       "calculation policy"}}}
    refused = {"policy_decisions": {"CCO": {"admitted": False,
                                            "reason": "the calculation policy "
                                                      "refused: no cores"}}}
    assert _policy_decision(admitted, "CCO")["admitted"] is True
    assert _policy_decision(refused, "CCO")["admitted"] is False
    assert "no cores" in _policy_decision(refused, "CCO")["reason"]
    assert _policy_decision(refused, "CCN")["admitted"] is None


def test_the_oracle_records_what_the_policy_answered(tmp_path):
    """The decision comes from the oracle that asked, not from silence."""
    from delfin.chemdarwin.oracles import XtbGapOracle

    asked = []

    def gate(geometry, work_dir):
        asked.append(Path(str(geometry)).name)
        return "the calculation policy refused: not on a login node"

    oracle = XtbGapOracle(runner=lambda *a, **k: None, work_root=tmp_path,
                          gate=gate)
    assert oracle.policy_decisions == {}, (
        "nothing is claimed before the policy is asked")

    from delfin.chemdarwin.types import (
        Candidate,  # noqa: PLC0415
        OracleUnavailable,  # noqa: PLC0415
    )

    with pytest.raises(OracleUnavailable):
        oracle.score(Candidate("CCO", ("seed",)))
    assert asked, "the policy was asked about the geometry"
    decision = oracle.policy_decisions["CCO"]
    assert decision["admitted"] is False
    assert "login node" in decision["reason"]


def test_the_evidence_reads_from_another_directory(tmp_path, monkeypatch):
    """Paths are relative to the evidence root, so the tree travels.

    Measured on the base: with a relative --out every path in the record
    carried that prefix, and a reader handed the evidence directory
    resolved them against its own working directory and found nothing.
    """
    monkeypatch.chdir(tmp_path)
    record = _ga_record(Path("results"))
    manifest_path = write_evidence(record, Path("results"))
    best = record["best"]["smiles"]

    raw = json.loads((manifest_path.parent / _stem(best) /
                      "candidate.json").read_text(encoding="utf-8"))
    assert not Path(raw["coordinates"]["start"]).is_absolute(), (
        "a stored path must not depend on where the run was started")
    assert "results" not in raw["coordinates"]["start"]

    moved = tmp_path / "elsewhere"
    (tmp_path / "results" / "evidence").rename(moved)
    monkeypatch.chdir(Path(tmp_path).parent)
    manifest = read_run_manifest(moved)
    cell = read_candidate_evidence(moved, best)
    assert Path(cell["coordinates"]["start"]).is_file()
    assert Path(list(manifest["cells"].values())[0]
                ["candidate_record"]).is_file()

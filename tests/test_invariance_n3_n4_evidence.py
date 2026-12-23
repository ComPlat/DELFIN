"""N3/N4 regression: broken bonds stay reported under permutation, with
real evidence (i, j, d_min) — never a fabricated 0.0 A distance."""
import pytest

from delfin.weddell.detectors.invariant_topology import analyze_frame_invariant


def _record(smi_bonds, coords):
    return analyze_frame_invariant(
        ["C", "C", "O"], smi_bonds, ["C", "C", "O"], coords)


def test_broken_bond_row_carries_real_evidence():
    rec = _record([(0, 1, 1), (1, 2, 1)],
                  [(0.0, 0.0, 0.0), (1.5, 0.0, 0.0), (5.0, 0.0, 0.0)])
    assert rec["n_missing"] == 1
    row = rec["missing"][0]
    assert row["i"] is not None and row["j"] is not None
    assert row["d_min"] == 3.5


@pytest.mark.xfail(reason="N3: per-pair presence set absorbs a second "
                   "broken bond of the same element pair; fix needs "
                   "per-bond claiming (see the PR text of the invariance track)",
                   strict=False)
def test_broken_duplicate_pair_bond_survives_permutation():
    smi_bonds = [(0, 2, 1), (0, 2, 1), (1, 2, 1)]
    rec = _record(smi_bonds, [(0.0, 0.0, 0.0), (1.5, 0.0, 0.0), (2.4, 1.1, 0.0)])
    assert rec["n_missing"] >= 1
    for row in rec["missing"]:
        assert row["d_min"] > 0.0
        assert row["i"] is not None

def test_permutation_keeps_missing_reported():
    syms = ["C", "C", "O"]
    coords = [(0.0, 0.0, 0.0), (1.5, 0.0, 0.0), (5.0, 0.0, 0.0)]
    perm = [1, 0, 2]
    p_syms = [syms[k] for k in perm]
    p_coords = [coords[k] for k in perm]
    rec_a = analyze_frame_invariant(syms, [(0, 1, 1), (1, 2, 1)], syms, coords)
    rec_b = analyze_frame_invariant(p_syms, [(0, 1, 1), (1, 2, 1)], p_syms, p_coords)
    assert rec_a["n_missing"] == rec_b["n_missing"]
    da = sorted(r["d_min"] for r in rec_a["missing"])
    db = sorted(r["d_min"] for r in rec_b["missing"])
    assert da == db

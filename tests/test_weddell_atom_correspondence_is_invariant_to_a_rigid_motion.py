"""The build -> crystal atom correspondence does not depend on where the build sits in space.

Crystal-anchored fields (coord_angle_realized, the M-L axis fallback, conjugated torsions, the hydride
donor, graph geometry) pair every build atom with a crystal atom through
``find_csd_vs_delfin_diff._atom_correspondence``.  Historically its final Hungarian-Kabsch ICP started
from the identity rotation, although the multi-start alignment before it had already found the best
orientation: a build in the crystal's own frame was paired correctly by accident, the same build
rigidly moved could lock into a wrong pairing (identical geometry, different verdict).
``WEDDELL2_CORR_SEEDED=1`` (WEDDELL2 K1) starts the ICP from the rotation of the best start instead;
the default 0 keeps the historical behaviour byte for byte.  The multi-start alignment itself
started only from fixed LAB-frame rotations, so which start reached the optimum also depended on the
orientation; ``WEDDELL2_HKI_PRINCIPAL_STARTS=1`` (WEDDELL2 K1b) puts four principal-axis starts, which
rotate with the molecules, in front of them.

Data: one public crystal structure from the Crystallography Open Database (COD 2201505, CC0; a
Cu(II) chloride terpyridine complex, CN 4), in ``tests/fixtures/weddell_cod``.  The crystal is the
reference, a rigidly rotated and translated copy is the "build".  No CSD data, no calibration table.
"""
from __future__ import annotations

import os
import sys

import numpy as np
import pytest

from delfin.weddell.detectors import find_coord_angle as FCA
from delfin.weddell.detectors.csd_rmsd_best_isomer import heavy_only, hungarian_kabsch_iter
from delfin.weddell.detectors.find_csd_vs_delfin_diff import _atom_correspondence

pytest.importorskip("rdkit")

COD = os.path.join(os.path.dirname(__file__), "fixtures", "weddell_cod", "2201505.xyz")
SMILES = "Cl[Cu]23[n+]4ccccc4-c4cccc(-c5cccc[n+]53)[n+]42"
N_MOTIONS = 24
# Motions (of the 24 below) the historical identity start pairs correctly; measured with the code of
# version F (stamp 7f75025a34445ade) before the switch existed.
HISTORICAL_IDENTITY = {0, 2, 4, 5, 7, 9, 10, 13}


@pytest.fixture(autouse=True)
def _no_crystal_data(monkeypatch, tmp_path):
    monkeypatch.setitem(sys.modules, "ccdc", None)
    monkeypatch.setenv("WEDDELL_CALIBRATION_DIR", str(tmp_path / "no_tables"))
    monkeypatch.setenv("WEDDELL_CRYSTAL_DIR", str(tmp_path / "no_crystals"))
    monkeypatch.delenv("WEDDELL2_CORR_SEEDED", raising=False)
    monkeypatch.delenv("WEDDELL2_HKI_PRINCIPAL_STARTS", raising=False)


def _axis_angle_rotation(axis, angle):
    a = np.asarray(axis, float) / np.linalg.norm(axis)
    K = np.array([[0, -a[2], a[1]], [a[2], 0, -a[0]], [-a[1], a[0], 0]])
    return np.eye(3) + np.sin(angle) * K + (1 - np.cos(angle)) * (K @ K)


def _rigid_motions():
    rng = np.random.default_rng(20261128)
    return [(_axis_angle_rotation(rng.normal(size=3), rng.uniform(0.3, 3.0)), rng.uniform(-5, 5, size=3))
            for _ in range(N_MOTIONS)]


def _cod_crystal():
    syms, P = FCA._read_xyz_single(COD)
    return list(syms), np.asarray(P, float)


def _rigidly_moved(P, R, t):
    c = P.mean(axis=0)
    return (P - c) @ R.T + c + t


def _pairs_are_identity(corr, n):
    return corr is not None and sorted(corr["pairs"]) == [(j, j) for j in range(n)]


def test_seeded_correspondence_and_coord_angle_verdict_are_rigid_invariant(monkeypatch):
    monkeypatch.setenv("WEDDELL2_CORR_SEEDED", "1")
    syms, P = _cod_crystal()
    heavy = heavy_only(list(zip(syms, P)))
    assert _pairs_are_identity(_atom_correspondence(heavy, heavy), len(heavy))
    verdict0 = FCA.manifold_worst_coord_angle([(syms, P)], SMILES, syms, P)
    assert verdict0["coord_angle_realized"] is True and verdict0["coord_angle_n_pairs"] == 6
    for R, t in _rigid_motions():
        Q = _rigidly_moved(P, R, t)
        assert _pairs_are_identity(_atom_correspondence(heavy, heavy_only(list(zip(syms, Q)))), len(heavy))
        assert FCA.manifold_worst_coord_angle([(syms, Q)], SMILES, syms, P) == verdict0


def test_switch_off_keeps_the_historical_identity_start():
    syms, P = _cod_crystal()
    heavy = heavy_only(list(zip(syms, P)))
    got = {k for k, (R, t) in enumerate(_rigid_motions())
           if _pairs_are_identity(_atom_correspondence(heavy, heavy_only(list(zip(syms, _rigidly_moved(P, R, t))))),
                                  len(heavy))}
    assert got == HISTORICAL_IDENTITY      # the orientation dependence K1 removes, pinned as it was


def test_best_start_motion_maps_the_build_onto_the_crystal():
    syms, P = _cod_crystal()
    heavy = heavy_only(list(zip(syms, P)))
    plain = hungarian_kabsch_iter(heavy, heavy)
    assert set(plain) == {"rmsd", "n_matched", "iters", "matched_by_elem"}   # historical result unchanged
    R, t = _rigid_motions()[1]
    moved = heavy_only(list(zip(syms, _rigidly_moved(P, R, t))))
    a = hungarian_kabsch_iter(heavy, moved, return_transform=True)
    b = hungarian_kabsch_iter(heavy, moved, return_transform=True)
    assert {k: a[k] for k in plain} == hungarian_kabsch_iter(heavy, moved)  # same alignment, motion added
    np.testing.assert_array_equal(a["rotation"], b["rotation"])             # deterministic
    np.testing.assert_allclose(np.linalg.det(a["rotation"]), 1.0, atol=1e-9)
    back = np.array([p for _, p in moved]) @ a["rotation"].T + a["translation"]
    np.testing.assert_allclose(back, np.array([p for _, p in heavy]), atol=1e-6)


def test_principal_axis_starts_make_the_alignment_rigid_invariant(monkeypatch):
    syms, P = _cod_crystal()
    heavy = heavy_only(list(zip(syms, P)))
    moved = [heavy_only(list(zip(syms, _rigidly_moved(P, R, t)))) for R, t in _rigid_motions()]
    old = [hungarian_kabsch_iter(heavy, m)["rmsd"] for m in moved]
    monkeypatch.setenv("WEDDELL2_HKI_PRINCIPAL_STARTS", "1")
    new = [hungarian_kabsch_iter(heavy, m)["rmsd"] for m in moved]
    assert all(n <= o + 1e-12 for n, o in zip(new, old))     # a superset of starts: never worse
    assert max(new) < 1e-6                                   # every moved copy found on the crystal
    monkeypatch.setenv("WEDDELL2_CORR_SEEDED", "1")
    verdict0 = FCA.manifold_worst_coord_angle([(syms, P)], SMILES, syms, P)
    for (R, t), m in zip(_rigid_motions(), moved):
        assert _pairs_are_identity(_atom_correspondence(heavy, m), len(heavy))
        assert FCA.manifold_worst_coord_angle([(syms, _rigidly_moved(P, R, t))], SMILES, syms, P) == verdict0


def test_principal_axis_starts_find_what_the_lab_frame_seeds_miss(monkeypatch):
    """COD 4070168 (CC0, an Os phosphine complex, 24 heavy atoms): the ten lab-frame seeds miss the
    optimum on 12 of the 24 rigid motions; with the principal-axis starts every moved copy aligns onto
    the unmoved one and the seeded correspondence is the identity."""
    syms, P = FCA._read_xyz_single(os.path.join(os.path.dirname(COD), "4070168.xyz"))
    P = np.asarray(P, float)
    heavy = heavy_only(list(zip(syms, P)))
    moved = [heavy_only(list(zip(syms, _rigidly_moved(P, R, t)))) for R, t in _rigid_motions()]
    old = [hungarian_kabsch_iter(heavy, m)["rmsd"] for m in moved]
    assert sum(r > 1e-3 for r in old) == 12                  # historical seeds, pinned as measured
    monkeypatch.setenv("WEDDELL2_HKI_PRINCIPAL_STARTS", "1")
    monkeypatch.setenv("WEDDELL2_CORR_SEEDED", "1")
    assert max(hungarian_kabsch_iter(heavy, m)["rmsd"] for m in moved) < 1e-6
    assert all(_pairs_are_identity(_atom_correspondence(heavy, m), len(heavy)) for m in moved)


def test_principal_axis_starts_are_proper_rotations_and_off_by_default(monkeypatch):
    from delfin.weddell.detectors.csd_rmsd_best_isomer import _principal_axis_starts
    syms, P = _cod_crystal()
    X = np.array([p for _, p in heavy_only(list(zip(syms, P)))])
    X = X - X.mean(axis=0)
    starts = _principal_axis_starts(X, X)
    assert len(starts) == 4
    for S in starts:
        np.testing.assert_allclose(S @ S.T, np.eye(3), atol=1e-9)
        np.testing.assert_allclose(np.linalg.det(S), 1.0, atol=1e-9)
    np.testing.assert_allclose(starts[0], np.eye(3), atol=1e-9)  # identical sets: first start = identity
    heavy = heavy_only(list(zip(syms, P)))
    moved = heavy_only(list(zip(syms, _rigidly_moved(P, *_rigid_motions()[3]))))
    off = hungarian_kabsch_iter(heavy, moved)
    monkeypatch.setenv("WEDDELL2_HKI_PRINCIPAL_STARTS", "0")
    assert hungarian_kabsch_iter(heavy, moved) == off                 # "0" = unset = historical seeds

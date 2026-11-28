"""Two more places where the judge depended on things that are not chemistry (WEDDELL2 K1c, K1d).

K1c, ``WEDDELL2_POLY_INVARIANT_STARTS``: for CN >= 8 the vertex search of find_isomer_coverage
(``_kabsch_best_perm``) started from the identity and seven seeded random rotations of the LAB frame,
so the best vertex assignment of a rigidly rotated donor cloud could be a different one.  With the
switch, the starts are defined by the donor cloud itself.

K1d, ``WEDDELL2_ML_ANCHOR_VIA_STRUCTURE_MAP``: the geometric M-L anchor of find_ml_bond_length
(``_build_anchored_mapping``) took the k-th heavy atom of the build as RDKit atom k.  A build in
another atom order (metal first) had its reference distances read between the wrong atoms.  With the
switch and a SMILES, the map goes through ``_structure_mapping``.

Data: public COD structures (CC0) in ``tests/fixtures/weddell_cod``: 1512927 (a La(III) complex, CN 8,
square antiprism) and 2201505 (Cu terpyridine chloride, atom order metal first).  No CSD data.
"""
from __future__ import annotations

import os
import sys

import numpy as np
import pytest

from delfin.weddell.detectors import csd_rmsd_best_isomer as CR
from delfin.weddell.detectors import find_isomer_coverage as ISO
from delfin.weddell.detectors import find_ml_bond_length as FML

pytest.importorskip("rdkit")

FIX = os.path.join(os.path.dirname(__file__), "fixtures", "weddell_cod")
TERPY = "Cl[Cu]23[n+]4ccccc4-c4cccc(-c5cccc[n+]53)[n+]42"


@pytest.fixture(autouse=True)
def _no_crystal_data(monkeypatch, tmp_path):
    monkeypatch.setitem(sys.modules, "ccdc", None)
    monkeypatch.setenv("WEDDELL_CALIBRATION_DIR", str(tmp_path / "no_tables"))
    monkeypatch.setenv("WEDDELL_CRYSTAL_DIR", str(tmp_path / "no_crystals"))
    for k in ("WEDDELL2_CORR_SEEDED", "WEDDELL2_HKI_PRINCIPAL_STARTS", "WEDDELL2_POLY_INVARIANT_STARTS",
              "WEDDELL2_ML_ANCHOR_VIA_STRUCTURE_MAP"):
        monkeypatch.delenv(k, raising=False)


def _rotations(n=24):
    rng = np.random.default_rng(20261128)
    out = []
    for _ in range(n):
        a = rng.normal(size=3)
        a /= np.linalg.norm(a)
        t = rng.uniform(0.3, 3.0)
        K = np.array([[0, -a[2], a[1]], [a[2], 0, -a[0]], [-a[1], a[0], 0]])
        out.append(np.eye(3) + np.sin(t) * K + (1 - np.cos(t)) * (K @ K))
    return out


def _la_donor_units():
    at = CR.parse_xyz_single(__import__("pathlib").Path(FIX, "1512927.xyz"))
    mi = next(i for i, (s, _p) in enumerate(at) if s == "La")
    M = np.asarray(at[mi][1])
    don = [np.asarray(p) - M for i, (s, p) in enumerate(at) if i != mi and s != "H"
           and np.linalg.norm(np.asarray(p) - M) <= 1.25 * (CR.COV_R.get("La", 1.5) + CR.COV_R.get(s, 0.8))]
    assert len(don) == 8
    return np.array([v / np.linalg.norm(v) for v in don])


def test_high_cn_vertex_search_is_rotation_invariant(monkeypatch):
    P, Q = _la_donor_units(), ISO._GEOM_REF["square_antiprism"]
    _p0, r_old = ISO._kabsch_best_perm(P, Q)
    old = [ISO._kabsch_best_perm(P @ R.T, Q)[1] for R in _rotations()]
    assert sum(abs(r - r_old) > 1e-9 for r in old) == 1          # historical lab-frame starts, pinned as measured
    monkeypatch.setenv("WEDDELL2_POLY_INVARIANT_STARTS", "1")
    _p1, r_new = ISO._kabsch_best_perm(P, Q)
    assert r_new <= r_old + 1e-12
    assert all(abs(ISO._kabsch_best_perm(P @ R.T, Q)[1] - r_new) < 1e-9 for R in _rotations())


def test_invariant_starts_are_deterministic_proper_rotations(monkeypatch):
    P, Q = _la_donor_units(), ISO._GEOM_REF["square_antiprism"]
    a = ISO._rotation_invariant_poly_starts(P, Q)
    b = ISO._rotation_invariant_poly_starts(P, Q)
    assert len(a) == 4 + 8 * 7
    for x, y in zip(a, b):
        np.testing.assert_array_equal(x, y)
        np.testing.assert_allclose(x @ x.T, np.eye(3), atol=1e-9)
        np.testing.assert_allclose(np.linalg.det(x), 1.0, atol=1e-9)
    monkeypatch.setenv("WEDDELL2_POLY_INVARIANT_STARTS", "0")
    off = ISO._kabsch_best_perm(P, Q)
    monkeypatch.delenv("WEDDELL2_POLY_INVARIANT_STARTS")
    assert ISO._kabsch_best_perm(P, Q) == off                     # "0" = unset = historical search


def _terpy():
    at = CR.parse_xyz_single(__import__("pathlib").Path(FIX, "2201505.xyz"))   # file order: Cu, Cl, N, C ...
    heavy = CR.heavy_only(at)
    return [s for s, _ in heavy], np.array([p for _, p in heavy])


def _ml_reference_is_bonded(mp, syms, P):
    """every SMILES M-L bond lands on the right elements at a bonding distance (< 2.5 A)"""
    from rdkit import Chem
    m = Chem.MolFromSmiles(TERPY)
    ok = []
    for b in FML.ml_bonds_from_smiles(TERPY):
        if b["m"] not in mp or b["l"] not in mp:
            ok.append(False)
            continue
        cm, cl = mp[b["m"]], mp[b["l"]]
        ok.append(syms[cm] == m.GetAtomWithIdx(b["m"]).GetSymbol() and syms[cl] == b["donor"]
                  and np.linalg.norm(P[cm] - P[cl]) < 2.5)
    return ok


def test_ml_anchor_goes_through_the_structure_map(monkeypatch):
    syms, P = _terpy()
    bonds = FML.ml_bonds_from_smiles(TERPY)
    assert len(bonds) == 4
    old = FML._build_anchored_mapping(bonds, syms, P, syms, P, smi=TERPY)
    assert not all(_ml_reference_is_bonded(old, syms, P))        # historical identity assumption: wrong atoms
    monkeypatch.setenv("WEDDELL2_ML_ANCHOR_VIA_STRUCTURE_MAP", "1")
    new = FML._build_anchored_mapping(bonds, syms, P, syms, P, smi=TERPY)
    assert all(_ml_reference_is_bonded(new, syms, P))
    assert FML._build_anchored_mapping(bonds, syms, P, syms, P) == old   # no SMILES -> historical map

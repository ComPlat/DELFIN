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

import itertools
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


def test_anchor_starts_come_before_the_principal_axis_starts():
    """Re-registered start order: the 8*7 anchor starts first, in (a, b) order, then the 4 principal-axis starts."""
    P, Q = _la_donor_units(), ISO._GEOM_REF["square_antiprism"]
    starts = ISO._rotation_invariant_poly_starts(P, Q)
    for R0 in starts[:8 * 7:7]:                                   # starts 0, 7, 14, ...: anchor a = 0, 1, 2, ...
        assert np.isclose(min(np.linalg.norm(P[0] @ R0.T - Q, axis=1)), 0.0, atol=1e-9)
    for k, R0 in enumerate(starts[:8]):                           # a = 0 for the first 7, then a = 1
        assert np.allclose(P[0] @ R0.T, Q[0 if k < 7 else 1], atol=1e-9)
    tail = list(CR._principal_axis_starts(np.asarray(Q, float), np.asarray(P, float)))
    assert len(tail) == 4
    for x, y in zip(starts[-4:], tail):
        np.testing.assert_array_equal(x, y)


def _moved_atoms(atoms, n=24):
    """24 rigid motions (rotation + translation), coordinates rounded to 6 decimals as in an xyz file."""
    rng = np.random.default_rng(20261129)
    out = []
    for _ in range(n):
        a = rng.normal(size=3)
        a /= np.linalg.norm(a)
        t = rng.uniform(0.3, 3.0)
        K = np.array([[0, -a[2], a[1]], [a[2], 0, -a[0]], [-a[1], a[0], 0]])
        R = np.eye(3) + np.sin(t) * K + (1 - np.cos(t)) * (K @ K)
        sh = rng.uniform(-8, 8, size=3)
        out.append([(s, *np.round(R @ np.asarray(p) + sh, 6)) for s, p in atoms])
    return out


@pytest.mark.parametrize("cod, metal, geom, n_old", [
    ("1512927", "La", "square_antiprism", 4),           # CN 8
    ("1501781", "Zr", "tricapped_trigonal_prism", 10),  # CN 9
])
def test_high_cn_fingerprint_of_a_rigidly_moved_copy_is_unchanged(monkeypatch, cod, metal, geom, n_old):
    """The coordination-isomer fingerprint of a COD complex with CN >= 8 is the same for 24 rigidly moved copies
    (6-decimal coordinates) with the switch; the historical lab-frame starts change it, pinned as measured."""
    at = CR.parse_xyz_single(__import__("pathlib").Path(FIX, f"{cod}.xyz"))
    mi = next(i for i, (s, _p) in enumerate(at) if s == metal)
    M = np.asarray(at[mi][1])
    don = [i for i, (s, p) in enumerate(at) if i != mi and s != "H"
           and np.linalg.norm(np.asarray(p) - M) <= 1.25 * (CR.COV_R.get(metal, 1.5) + CR.COV_R.get(s, 0.8))]
    assert len(don) == len(ISO._GEOM_REF[geom]) >= 8
    base = [(s, *np.asarray(p)) for s, p in at]
    copies = _moved_atoms(at)
    fp_old = ISO._realized_fingerprint(base, mi, don, [], geom)[0]
    assert fp_old is not None
    assert sum(ISO._realized_fingerprint(c, mi, don, [], geom)[0] != fp_old for c in copies) == n_old
    monkeypatch.setenv("WEDDELL2_POLY_INVARIANT_STARTS", "1")
    fp_new = ISO._realized_fingerprint(base, mi, don, [], geom)[0]
    assert all(ISO._realized_fingerprint(c, mi, don, [], geom)[0] == fp_new for c in copies)


def test_tied_vertex_assignments_go_to_the_earliest_start(monkeypatch):
    """An ideal square antiprism, rigidly moved and rounded to 6 decimals, has 8 equivalent vertex assignments whose
    residuals differ only by rounding noise; with the tie tolerance the same (earliest-start) assignment wins in every
    orientation."""
    monkeypatch.setenv("WEDDELL2_POLY_INVARIANT_STARTS", "1")
    Q = ISO._GEOM_REF["square_antiprism"]
    perms = set()
    for R in _rotations():
        P = np.round(Q @ R.T, 6)
        perm, resid = ISO._kabsch_best_perm(P, Q)
        assert resid < 1e-6
        perms.add(perm)
    assert len(perms) == 1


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


def _cod_atoms(cod):
    at = CR.parse_xyz_single(__import__("pathlib").Path(FIX, f"{cod}.xyz"))
    return [(s, *np.asarray(p, float)) for s, p in at]


def _k1c3_isomer_keys(atoms):
    """(realized fingerprint, orbit key) of a complex, read in its own polyhedron (as for the crystal)."""
    mi = ISO._find_metal(atoms)
    donors = ISO._find_donors(atoms, mi)
    geom = ISO._crystal_geometry(atoms, len(donors))
    assert geom is not None
    fp = ISO._realized_fingerprint(atoms, mi, donors, [], geom)[0]
    return fp, ISO._crystal_okey(atoms, geom, len(donors), False)


@pytest.mark.parametrize("cod", ["1512927", "1501781", "2201505", "4070168"])
def test_isomer_keys_do_not_depend_on_atom_order(monkeypatch, cod):
    """V5-perm on public COD complexes (CN 8, 9, 4 and the Os complex): 16 random atom orders (seed 20261129),
    each also rigidly moved with 6-decimal coordinates, give the same fingerprint and orbit key as the file order,
    with the K1c3 rule (canonically smallest key over the tied vertex assignments)."""
    monkeypatch.setenv("WEDDELL2_POLY_INVARIANT_STARTS", "1")
    atoms = _cod_atoms(cod)
    ref = _k1c3_isomer_keys(atoms)
    assert ref[0] is not None
    rng = np.random.default_rng(20261129)
    moved = _moved_atoms([(a[0], a[1:]) for a in atoms], n=16)
    for k in range(16):
        perm = rng.permutation(len(atoms))
        assert _k1c3_isomer_keys([atoms[i] for i in perm]) == ref
        assert _k1c3_isomer_keys([moved[k][i] for i in perm]) == ref


def test_tie_set_and_canonical_key():
    """The tie set keeps every assignment within 1e-6 of the smallest residual once, in order; the canonical key is
    the smallest key, equal keys resolved by the smaller residual."""
    ties = ISO._vertex_tie_set([(0.5, (1, 0)), (0.2, (0, 1)), (0.2000005, (1, 0)), (0.2000001, (0, 1)), (0.3, (2, 3))])
    assert ties == [(0.2, (0, 1)), (0.2000005, (1, 0))]
    keys = {(0, 1): ("b",), (1, 0): ("a",)}
    assert ISO._canonical_key_over_ties(ties, keys.get) == (("a",), 0.2000005)
    assert ISO._canonical_key_over_ties(ties, lambda p: ("same",)) == (("same",), 0.2)
    assert ISO._canonical_key_over_ties(ties, lambda p: None) is None


def _k1c3_cube_complex(order, R):
    """Synthetic exact tie: a metal with 8 donors on a cube (O on one tetrahedron, N on the other), read in the
    square antiprism.  The cube has rotations the antiprism group lacks, so non-equivalent vertex assignments tie
    exactly in residual."""
    verts = [np.array(v, float) for v in itertools.product((-1, 1), repeat=3)]
    don = [("O" if (v > 0).sum() % 2 == 0 else "N", 2.0 * (R @ v) / np.sqrt(3.0)) for v in verts]
    don = [don[i] for i in order]
    return [("Zr", 0.0, 0.0, 0.0)] + [(s, *np.round(p, 6)) for s, p in don]


def test_exact_tie_fingerprint_does_not_depend_on_donor_order(monkeypatch):
    rng = np.random.default_rng(20261129)
    cases = [(rng.permutation(8), R) for R in _rotations(16)]
    donors = list(range(1, 9))
    fps = {}
    for sw in ("0", "1"):
        monkeypatch.setenv("WEDDELL2_POLY_INVARIANT_STARTS", sw)
        fps[sw] = {ISO._realized_fingerprint(_k1c3_cube_complex(o, R), 0, donors, [], "square_antiprism")[0]
                   for o, R in cases}
    assert len(fps["1"]) == 1                                     # K1c3: one fingerprint for every order and pose
    assert len(fps["0"]) > 1                                      # historical search: the order/pose decides


# ---- WEDDELL2 K13: the isomer specification does not depend on the atom order ------------------------------------

def _k13_smiles_ordered_terpy():
    """COD 2201505 with its heavy atoms put into the RDKit order of TERPY (hydrogens after them)."""
    from rdkit import Chem
    at = CR.parse_xyz_single(__import__("pathlib").Path(FIX, "2201505.xyz"))
    syms = [s for s, _ in at]
    P = np.array([p for _, p in at], float)
    m = Chem.MolFromSmiles(TERPY)
    mp = FML._structure_mapping(syms, P, TERPY, m)
    heavy = [mp[k] for k in range(m.GetNumAtoms())]
    order = heavy + [j for j in range(len(syms)) if j not in set(heavy)]
    return [(syms[j], *P[j]) for j in order], m


def _k13_torn(atoms, m):
    """tear one CH ring carbon out of its ring (moved 1.8 A along z): two SMILES bonds are no longer perceived"""
    k = next(a.GetIdx() for a in m.GetAtoms() if a.GetSymbol() == "C" and a.GetDegree() == 2
             and all(n.GetSymbol() == "C" for n in a.GetNeighbors()))
    out = list(atoms)
    s, x, y, z = out[k]
    out[k] = (s, x, y, z + 1.8)
    return out


def _k13_spec(atoms, ccdc=None):
    g = ISO._graph_spec_from_smiles(TERPY, [("f0", atoms)], ccdc_xyz=ccdc)
    if "error" in g:
        return g["error"], None
    key = sorted((atoms[d][0], tuple(np.round(atoms[d][1:4], 4))) for d in g["donors"])
    return g["mapping"].rstrip("0123456789"), (g["cn"], key, tuple(np.round(atoms[g["mi"]][1:4], 4)))


def test_spec_identity_partial_only_in_smiles_order_without_switch(monkeypatch):
    monkeypatch.setenv("DELFIN_EYE_ISO_BUDGET", "1")
    atoms, m = _k13_smiles_ordered_terpy()
    torn = _k13_torn(atoms, m)
    assert _k13_spec(atoms)[0] == "identity"
    assert _k13_spec(torn)[0] == "identity_partial"
    perm = np.random.default_rng(20261129).permutation(len(torn))
    assert _k13_spec([torn[i] for i in perm])[0] == "no_isomorphic_frame"     # the historical asymmetry


def test_spec_is_the_same_for_every_atom_order_with_k13(monkeypatch):
    monkeypatch.setenv("DELFIN_EYE_ISO_BUDGET", "1")
    monkeypatch.setenv("WEDDELL2_SPEC_ORDER_FREE", "1")
    ccdc = os.path.join(FIX, "2201505.xyz")
    atoms, m = _k13_smiles_ordered_terpy()
    torn = _k13_torn(atoms, m)
    how0, ref = _k13_spec(atoms)
    howt, reft = _k13_spec(torn, ccdc)
    assert how0 == "monomorphism" and howt == "crystal_partial"
    assert reft == ref                                            # the tear does not change donors, CN or metal
    rng = np.random.default_rng(20261129)
    for _ in range(12):
        perm = rng.permutation(len(atoms))
        assert _k13_spec([atoms[i] for i in perm]) == (how0, ref)
        assert _k13_spec([torn[i] for i in perm], ccdc) == (howt, reft)
    assert _k13_spec([torn[i] for i in perm])[0] == "no_isomorphic_frame"   # no crystal: no partial route

"""The COD coordinate likelihood does not depend on the atom order (coordinator finding F-INV-1).

A torsion over a (near-)linear fragment has no defined dihedral: its value is rounding noise and
changed s under an atom renumbering (1 of 2000 COD dev crystals).  The member leaves every torsion
whose inner angle is above LINEAR_DEG out of the scorer and the table builder alike, and reads
every other torsion in both directions.  Red before the fix: the per-coordinate s of a nitrile and
an alkyne frame differed between permutations; green after: identical to 1e-9 (in fact to the bit).
Small table: built from jittered copies of the two CC0 COD frames (tests/_weddell2_fine_support).
"""
from __future__ import annotations

import numpy as np
import pytest

import _weddell2_fine_support as sup
from delfin.weddell.detectors import cod_coord_likelihood as L


@pytest.fixture(scope="module")
def table(tmp_path_factory):
    return L.CodCoordTable(sup.build_small_table(str(tmp_path_factory.mktemp("codlik_inv"))))


def _cl_frames():
    """Cu-N#C-C(-C)-O (a linear N#C-C) and Cu-C#C-C (a linear alkyne), plus a golden crystal."""
    nitrile = (["Cu", "N", "C", "C", "C", "O", "N", "N"],
               np.array([[0.0, 0.0, 0.0], [1.95, 0.0, 0.0], [3.10, 0.0, 0.0], [4.56, 0.0, 0.0],
                         [5.08, 1.44, 0.0], [6.45, 1.60, 0.35], [-1.95, 0.0, 0.0], [0.0, 2.0, 0.1]]))
    alkyne = (["Cu", "C", "C", "C", "C", "N", "N"],
              np.array([[0.0, 0.0, 0.0], [1.90, 0.0, 0.0], [3.11, 0.0, 0.0], [4.57, 0.0, 0.0],
                        [5.10, 1.42, 0.0], [0.0, 1.98, 0.0], [0.0, -1.98, 0.05]]))
    return {"nitrile": nitrile, "alkyne": alkyne, "crystal": sup.read_frame(sup.LOCAL_FRAMES[0])}


def _cl_canon(typ, atoms):
    atoms = tuple(atoms)
    if typ in ("B",):
        return tuple(sorted(atoms))
    if typ in ("A", "LML", "T"):
        return min(atoms, atoms[::-1])
    return atoms


def _cl_per_coordinate(table, syms, pts, perm=None):
    """{(typ, original atoms): s} -- atoms mapped back to the unpermuted numbering."""
    if perm is None:
        perm = np.arange(len(syms))
    rows, _ = L.score_frame(table, [syms[i] for i in perm], pts[perm])
    out = {}
    for typ, at, _val, s, _lv in rows:
        key = (typ, _cl_canon(typ, [int(perm[a]) for a in at]))
        assert key not in out, key
        out[key] = s
    return out


@pytest.mark.parametrize("name", ["nitrile", "alkyne", "crystal"])
def test_per_coordinate_s_is_the_same_under_five_permutations(table, name):
    syms, pts = _cl_frames()[name]
    ref = _cl_per_coordinate(table, syms, pts)
    assert ref
    for seed in range(5):
        perm = np.random.RandomState(seed).permutation(len(syms))
        got = _cl_per_coordinate(table, syms, pts, perm)
        assert set(got) == set(ref), (name, seed)
        assert max(abs(got[k] - ref[k]) for k in ref) <= 1e-9, (name, seed)


@pytest.mark.parametrize("name", ["nitrile", "alkyne"])
def test_the_linear_torsions_are_left_out_and_counted(table, name):
    syms, pts = _cl_frames()[name]
    seen = []
    tors = [c for c in L.rx_coords(syms, pts, ill_defined=seen) if c[0] == "T"]
    assert seen, "the frame carries a torsion over a linear fragment"
    for at in seen:
        assert max(L.coord_angle(pts, *at[:3]), L.coord_angle(pts, *at[1:])) > L.LINEAR_DEG
    for _typ, _keys, _val, at in tors:
        assert max(L.coord_angle(pts, *at[:3]), L.coord_angle(pts, *at[1:])) <= L.LINEAR_DEG
    assert L.score_frame_detail(table, syms, pts)["ill_defined"] == len(seen)


def test_a_torsion_reads_the_same_from_both_ends():
    syms, pts = _cl_frames()["crystal"]
    for typ, _keys, val, at in L.rx_coords(syms, pts):
        if typ == "T":
            assert val == L._cod_torsion(pts, *at[::-1])


def test_the_frame_score_is_invariant_under_permutation_rotation_and_mirror(table):
    syms, pts = _cl_frames()["crystal"]
    ref = L.frame_score(syms, pts, table, threshold=0.5)
    assert ref["n_beyond"] > 0          # a low line, so the score is not trivially 0
    for label, (s2, p2) in sup.variants(syms, pts).items():
        got = L.frame_score(s2, p2, table, threshold=0.5)
        assert got["score"] == ref["score"] and got["n_beyond"] == ref["n_beyond"], label
        assert abs(got["max_s"] - ref["max_s"]) <= 1e-9, label

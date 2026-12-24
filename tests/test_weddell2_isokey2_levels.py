"""isomer_key2: the two levels (full, coordination only), the heavy-atom graph, double bonds, groups.

Constructed structures only (tests/_weddell2_isokey2_support.py).
"""
from __future__ import annotations

import math

import numpy as np

from delfin.weddell.bench import isomer_key2 as K
from tests import _weddell2_isokey2_support as S


def _with_stereocentre(flip=False, with_h=True):
    """[Co Cl5 (N-CH(F)(Br))]: one organic stereocentre on a monodentate donor; flip = its mirror form."""
    syms, P = S.mono("Co", S.OCT, ["N", "Cl", "Cl", "Cl", "Cl", "Cl"])
    v, e1, e2 = S.OCT[0], S.OCT[2], S.OCT[4]
    c = 3.45 * v
    syms, P = list(syms) + ["C"], list(P) + [c]
    subs = [("F", 1.35), ("Br", 1.94), ("H", 1.09)]
    if flip:
        subs[0], subs[1] = subs[1], subs[0]
    for k, (el, d) in enumerate(subs):
        if el == "H" and not with_h:
            continue
        phi = 2 * math.pi * k / 3
        syms.append(el)
        P.append(c + d * (v / 3 + math.sqrt(8) / 3 * (math.cos(phi) * e1 + math.sin(phi) * e2)))
    return syms, np.array(P)


def _difluoroethene(cis=True):
    s3 = math.sqrt(3) / 2
    syms = ["C", "C", "F", "H", "F", "H"]
    up = 1.0 if cis else -1.0
    P = [[-0.665, 0, 0], [0.665, 0, 0], [-0.665 - 0.675, 1.35 * s3, 0], [-0.665 - 0.54, -1.08 * s3, 0],
         [0.665 + 0.675, up * 1.35 * s3, 0], [0.665 + 0.54, -up * 1.08 * s3, 0]]
    return syms, np.array(P, float)


def test_an_organic_stereocentre_splits_the_full_key_but_not_the_coordination_key():
    a, b = K.read_frame(*_with_stereocentre()), K.read_frame(*_with_stereocentre(flip=True))
    assert a["n_stereo"] == b["n_stereo"] == 1
    assert a["strict"] != b["strict"] and a["mirror"] == b["mirror"]      # enantiomers
    assert a["coord"] == b["coord"] and not a["coord_chiral"]
    assert a["chiral"] and K.same_isomer(a, b, coord=True) and not K.same_isomer(a, b)
    m = K.read_frame(*S.mirrored(*_with_stereocentre()))
    assert m["strict"] == b["strict"] == a["image"]


def test_the_coordination_key_still_tells_delta_from_lambda():
    d, l = K.read_frame(*S.tris(delta=True)), K.read_frame(*S.tris(delta=False))
    assert d["coord"] != l["coord"] and d["coord_mirror"] == l["coord_mirror"]
    assert d["coord_chiral"] and l["coord_chiral"]


def test_hydrogen_atoms_and_metal_free_fragments_do_not_enter_the_key():
    syms, P = S.tris()
    ref = K.read_frame(syms, P)
    keep = [i for i, s in enumerate(syms) if s != "H"]
    bare = K.read_frame([syms[i] for i in keep], P[keep])
    assert (bare["strict"], bare["mirror"], bare["coord"]) == (ref["strict"], ref["mirror"], ref["coord"])
    water = [[9.0, 9.0, 9.0], [9.96, 9.0, 9.0], [8.76, 9.93, 9.0]]
    wet = K.read_frame(syms + ["O", "H", "H"], np.vstack([P, water]))
    assert (wet["strict"], wet["mirror"]) == (ref["strict"], ref["mirror"])


def test_cis_and_trans_at_a_double_bond_are_read_from_the_graph():
    c, t = K.read_frame(*_difluoroethene(True)), K.read_frame(*_difluoroethene(False))
    assert c["n_ez"] == t["n_ez"] == 1
    assert c["strict"] != t["strict"] and not c["chiral"] and not t["chiral"]
    syms, P = _difluoroethene(True)
    for seed in range(20):                                  # bond lengths move, the reading does not
        assert K.read_frame(*S.noisy(syms, P, 0.05, seed))["strict"] == c["strict"]
    assert K.read_frame(*S.moved(syms, P, 4))["strict"] == c["strict"]


def test_an_ideal_polyhedron_has_no_alternative_and_a_wide_margin():
    c = K.read_frame(*S.mono("Co", S.OCT, ["Cl", "N", "Cl", "N", "Cl", "N"]))["centres"][0]
    assert c["n_alt"] == 0 and c["margin"] > 10.0 and c["cost"] < 1e-6


def test_frames_are_grouped_by_isomer():
    fac = S.mono("Co", S.OCT, ["Cl", "N", "Cl", "N", "Cl", "N"])
    mer = S.mono("Co", S.OCT, ["Cl", "Cl", "Cl", "N", "N", "N"])
    recs = [K.read_frame(*fac), K.read_frame(*mer), K.read_frame(*S.noisy(*fac, 0.05, 1)),
            K.read_frame(*S.moved(*mer, 2)), None]
    assert K.group_frames(recs) == [0, 1, 0, 1, None]
    d, l = K.read_frame(*S.tris(delta=True)), K.read_frame(*S.tris(delta=False))
    assert K.group_frames([d, l]) == [0, 1] and K.group_frames([d, l], mirror=True) == [0, 0]


def test_a_donor_at_the_edge_of_the_eye_reading_is_an_alternative_not_another_isomer():
    """An M-C bond at the eye's carbon cut: the frame just inside and the frame just outside
    read different donors, but each carries the other reading as an alternative."""
    import delfin.manta._bond_decollapse as bd
    cut = 1.25 * bd._ideal_bond("Co", "C")
    syms, P = S.mono("Co", S.OCT, ["N", "N", "N", "N", "N", "N"])
    syms[1] = "C"
    inside, outside = P.copy(), P.copy()
    inside[1] = 0.985 * cut * S.OCT[0]
    outside[1] = 1.015 * cut * S.OCT[0]
    a, b = K.read_frame(syms, inside), K.read_frame(syms, outside)
    assert a["centres"][0]["CN"] == 6 and b["centres"][0]["CN"] == 5
    assert a["strict"] != b["strict"] and not a["cn_stable"] and not b["cn_stable"]
    assert K.same_isomer(a, b) and K.same_isomer(a, b, coord=True)

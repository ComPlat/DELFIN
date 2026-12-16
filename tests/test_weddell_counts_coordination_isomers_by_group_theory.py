"""Weddell's group-theoretic axis counts coordination isomers the way the
textbook does.

The theoretical isomer count is a Burnside/Polya orbit count over the point
group of the coordination polyhedron.  The classic cases pin it: cis/trans and
fac/mer on the octahedron, cis/trans on the square, one enantiomer pair on the
tetrahedron.  No crystal data, no SMILES pool -- pure group theory.
"""
from __future__ import annotations

import pytest

from delfin.weddell.detectors import _polya_isomer_count as pic
from delfin.weddell.detectors import _polya_theory as pt


@pytest.mark.parametrize(
    "geom, labels, achiral, expected",
    [
        ("OH", list("AAAABB"), True, 2),   # cis / trans
        ("OH", list("AAABBB"), True, 2),   # fac / mer
        ("OH", list("AABBCC"), True, 5),   # five geometric isomers
        ("OH", list("AABBCC"), False, 6),  # ... one of them is a Lambda/Delta pair
        ("SQ", list("AABB"), True, 2),     # cis / trans square planar
        ("TH", list("ABCD"), True, 1),     # one tetrahedral arrangement up to mirror
        ("TH", list("ABCD"), False, 2),    # ... which is an enantiomer pair
        ("OH", list("AAAAAA"), True, 1),   # homoleptic
    ],
)
def test_the_textbook_counts(geom, labels, achiral, expected):
    n_iso, _n_perms = pt.count_isomers(geom, labels, achiral=achiral)
    assert n_iso == expected


def test_a_chelate_constraint_removes_the_trans_arrangement():
    # two identical bidentate ligands on an octahedron with two monodentates:
    # the chelate pairs must stay cis, so trans-spanning labellings are illegal
    free, _ = pt.count_isomers("OH", list("AABBCC"), achiral=True)
    chelated, _ = pt.count_isomers("OH", list("AABBCC"),
                                   chelate_pairs=[frozenset({0, 1}), frozenset({2, 3})], achiral=True)
    assert chelated < free


@pytest.mark.parametrize(
    "geometry, spec, expected",
    [
        ("octahedron", {"A": 4, "B": 2}, 2),
        ("octahedron", {"A": 3, "B": 3}, 2),
        ("square_planar", {"A": 2, "B": 2}, 2),
        ("tetrahedron", {"A": 2, "B": 2}, 1),
        ("trigonal_bipyramid", {"A": 3, "B": 2}, 3),
    ],
)
def test_the_burnside_counter_agrees(geometry, spec, expected):
    assert pic.count_isomers(geometry, spec) == expected


def test_the_two_counters_agree_on_the_octahedron():
    for labels, spec in ((list("AAAABB"), {"A": 4, "B": 2}), (list("AAABBB"), {"A": 3, "B": 3})):
        n_theory, _ = pt.count_isomers("OH", labels, achiral=True)
        assert n_theory == pic.count_isomers("octahedron", spec)


def test_every_polyhedron_has_a_consistent_trans_table():
    for geom, pairs in pt._TRANS_POSITIONS.items():
        for a, b in pairs:
            assert a != b
        flat = [i for p in pairs for i in p]
        assert len(flat) == len(set(flat)), geom

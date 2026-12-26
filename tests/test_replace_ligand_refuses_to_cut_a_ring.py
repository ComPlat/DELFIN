"""replace_ligand replaces a pendant ligand and refuses to cut a ring.

The ligand was the first non-carbon neighbour of ``connect`` (else the
smallest side), with no check that it hangs off ``connect`` at all.  On a
ring atom the neighbour's "component" is the rest of the ring: replacing
on a pyridine carbon removed five of six ring atoms and returned C-Cl as a
successful edit.  A ring neighbour is never the ligand of a ring atom; only
at a metal centre a chelate ring is the ligand.
"""

from __future__ import annotations

import pytest

from delfin.tools.geometry_edit import GeometryError, parse_xyz, replace_ligand

PYRIDINE_HEAVY = """6
pyridine heavy atoms
N 0.000 1.400 0.000
C 1.212 0.700 0.000
C 1.212 -0.700 0.000
C 0.000 -1.400 0.000
C -1.212 -0.700 0.000
C -1.212 0.700 0.000
"""

PYRIDINE = """11
pyridine
N 0.000 1.400 0.000
C 1.212 0.700 0.000
C 1.212 -0.700 0.000
C 0.000 -1.400 0.000
C -1.212 -0.700 0.000
C -1.212 0.700 0.000
H 2.156 1.245 0.000
H 2.156 -1.245 0.000
H 0.000 -2.490 0.000
H -2.156 -1.245 0.000
H -2.156 1.245 0.000
"""

CHLOROMETHANE = """5
CH3Cl
C 0.000 0.000 0.000
Cl 0.000 0.000 1.780
H 1.027 0.000 -0.363
H -0.513 0.889 -0.363
H -0.513 -0.889 -0.363
"""


def test_a_ring_atom_without_a_pendant_is_refused():
    g = parse_xyz(PYRIDINE_HEAVY)
    with pytest.raises(GeometryError, match="ring"):
        replace_ligand(g, 2, "Cl")


def test_a_ring_carbon_next_to_the_ring_nitrogen_replaces_its_hydrogen():
    g = parse_xyz(PYRIDINE)
    out, change = replace_ligand(g, 1, "Cl")
    assert change["removed"] == [6]
    assert sorted(out.symbols) == sorted(["N"] + ["C"] * 5 + ["H"] * 4 + ["Cl"])


def test_a_pendant_heteroatom_is_still_the_preferred_ligand():
    g = parse_xyz(CHLOROMETHANE)
    out, change = replace_ligand(g, 0, "Br")
    assert change["removed"] == [1]
    assert sorted(out.symbols) == ["Br", "C", "H", "H", "H"]

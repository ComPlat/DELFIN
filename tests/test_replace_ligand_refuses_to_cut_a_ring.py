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


# Fe with an ethylenediamine-like chelate (heavy atoms only) and a chloride.
FE_CHELATE_CL = """6
Fe(N-C-C-N)Cl
Fe 0.000 0.000 0.000
N 2.000 0.000 0.000
N 0.000 2.000 0.000
C 2.300 1.400 0.000
C 1.400 2.300 0.000
Cl -2.200 0.000 0.000
"""

FE_CHELATE_ONLY = """5
Fe(N-C-C-N)
Fe 0.000 0.000 0.000
N 2.000 0.000 0.000
N 0.000 2.000 0.000
C 2.300 1.400 0.000
C 1.400 2.300 0.000
"""


def test_at_a_metal_the_monodentate_ligand_is_replaced_not_the_chelate():
    g = parse_xyz(FE_CHELATE_CL)
    out, change = replace_ligand(g, 0, "Br")
    assert change["removed"] == [5]
    assert sorted(out.symbols) == ["Br", "C", "C", "Fe", "N", "N"]


def test_at_a_metal_with_only_a_chelate_the_chelate_is_the_ligand():
    g = parse_xyz(FE_CHELATE_ONLY)
    out, change = replace_ligand(g, 0, "Cl")
    assert sorted(change["removed"]) == [1, 2, 3, 4]
    assert sorted(out.symbols) == ["Cl", "Fe"]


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

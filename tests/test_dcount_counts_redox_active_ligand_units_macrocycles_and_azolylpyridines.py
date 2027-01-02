"""OCCUPIER_candidates=dcount: redox-active ligand UNITS, macrocycles and N-heteroaryl chelates (user decisions 29.12.2026).

* Porphyrins, phthalocyanines and corroles are redox-active: their ligand
  radicals (pi anion or cation) compete with the metal states (Roemelt 2017,
  Tarrago 2021 for iron porphyrins; Ghosh 2017 for corroles; Lever 1999 for
  phthalocyanines).  So are the N^N chelates of two N-heteroaromatics or of a
  heteroaromatic and an imine; the N-linked azolylpyridine
  (2-(pyrazol-1-yl)pyridine) is new, bipyrimidine, pyridyl-imine and the
  C-linked pyridyl-triazole were already read as diimines.
* Counted per redox-active UNIT, not per molecule: a bridged
  bis(phenanthroline) is two units, terpy and a porphyrin one each.  The
  auto cap is min(units, 3).
* The ligand-to-ligand states at the start (a radical anion and a radical
  cation on the same d^n, the pairs and triples) follow the cap: under auto
  only with two (three) units, under yes always, under no never.
"""

from __future__ import annotations

import pytest

from delfin.occupier_dcount import dcount_candidates
from delfin.occupier_dcount_source import dcount_resolution, parent_from_smiles

# built from the free-base textbook ligands (N-H donors covalent, the others dative)
FE_PORPHINE = ("C1=CC2=[N+]3C1=Cc1ccc4[n]1[Fe-2]31[n]3c(ccc3=CC3=[N+]1C(=C4)C=C3)=C2", 0)
MN_PC_CL = ("[Cl][Mn-2]123[n]4c5c6ccccc6c4N=C4c6ccccc6C(=[N+]41)N=c1c4ccccc4c([n]12)=NC1=[N+]3C(=N5)c2ccccc21", 0)
FE_CORROLE = ("C1=CC2=[N+]3C1=Cc1ccc4[n]1[Fe-]31[n]3c(ccc32)C=c2ccc([n]21)=C4", 0)
NI_PZPY_CL2 = ("[Cl][Ni-2]1([Cl])[n+]2ccccc2-n2ccc[n+]21", 0)
NI_BIS_PZPY_KETONE = ("Cc1ccc2c3[n+]1[Ni-4]1([Cl])([Cl])([n+]4c(C)ccc(c4-n4ccc[n+]41)C2=O)[n+]1cccn1-3", 0)
FE3_BRIDGED_BIS_PHEN = ("[Cl][Fe-3]123([Cl])[n+]4cccc5ccc6ccc([n+]1c6c54)CCc1ccc4ccc5ccc[n+]2c5c4[n+]13", 1)
FE_BRIDGED_BIS_PYIM = ("Cl[Fe-4]14(Cl)2[n+]3ccccc3C=[N+]1CC[N+]2=Cc1cccc[n+]14", 0)
FE_TERPY_CL3 = ("[Cl][Fe-3]12([Cl])([Cl])[n+]3ccccc3-c3cccc([n+]31)-c1cccc[n+]12", 0)
CU_BIPYRIMIDINE = ("Cl[Cu-2]1(Cl)[n+]2cccnc2-c2nccc[n+]21", 0)
CU_PYRIDYL_IMINE = ("Cl[Cu-2]1(Cl)[n+]2ccccc2C=[N+]1C", 0)
CU_PYRIDYL_TRIAZOLE = ("Cl[Cu-2]1(Cl)[n+]2ccccc2-c2cn(C)n[n+]21", 0)


def _units(case):
    info = parent_from_smiles(*case)
    assert info["status"] == "ok", info
    return info["redox_ligands"]


def _initial(case, mode=None):
    smiles, charge = case
    info = parent_from_smiles(smiles, charge)
    assert info["status"] == "ok", info
    config = {"OCCUPIER_candidates": "dcount", "_occupier_dcount_parent": info, "charge": charge}
    if mode is not None:
        config["OCCUPIER_initial_bs"] = mode
    seq, note = dcount_resolution(config, 0, None)
    assert seq is not None, note
    return info, seq, note


def _pairs(seq):
    return {(e["m"], e["BS"]) for e in seq}


@pytest.mark.parametrize("case, expected", [
    (FE_PORPHINE, ["porphyrin"]),            # four N, one unit
    (MN_PC_CL, ["phthalocyanine"]),
    (FE_CORROLE, ["corrole"]),
    (NI_PZPY_CL2, ["azolylpyridine"]),
])
def test_macrocycles_and_the_azolylpyridine_are_redox_active_units(case, expected):
    # red before: none of the four was on the list
    assert _units(case) == expected


@pytest.mark.parametrize("case, expected", [
    (FE3_BRIDGED_BIS_PHEN, ["diimine", "diimine"]),
    (FE_BRIDGED_BIS_PYIM, ["diimine", "diimine"]),
    (NI_BIS_PZPY_KETONE, ["azolylpyridine", "azolylpyridine"]),
])
def test_two_chelating_units_in_one_molecule_count_twice(case, expected):
    # red before: counted per molecule (one diimine) or not at all
    assert _units(case) == expected


@pytest.mark.parametrize("case", [FE_TERPY_CL3, CU_BIPYRIMIDINE, CU_PYRIDYL_IMINE, CU_PYRIDYL_TRIAZOLE])
def test_overlapping_matches_are_one_unit_and_the_diimine_class_keeps_its_members(case):
    # pin (green before as well): terpy's two N^N bites share the middle N, one unit;
    # bipyrimidine, pyridyl-imine and C-linked pyridyl-triazole stay diimines
    assert _units(case) == ["diimine"]


def test_manganese_phthalocyanine_gets_the_ligand_radical_states():
    # Mn(III)PcCl, even electrons: a Pc radical on high-spin d5 (m6), ferro m7 and antiferro BS 5,1;
    # before, auto gave the metal spins m1 m3 m5 only
    info, seq, note = _initial(MN_PC_CL)
    assert (info["metal"], info["d"]) == ("Mn", 4)
    assert 7 in {e["m"] for e in seq if e["BS"] == ""}
    assert (5, "5,1") in _pairs(seq)
    assert "1 redox-active ligand unit (phthalocyanine)" in note


def test_nickel_azolylpyridine_gets_the_antiferro_ligand_radical():
    _info, seq, _note = _initial(NI_PZPY_CL2)
    assert (1, "1,1") in _pairs(seq)


def test_bridged_bis_phenanthroline_iron_three_gets_its_diimine_radical_anion_pair():
    # two units count twice: the pair of phen radical anions on Fe d3 (BS 3,2).  BS 5,2 on d5 would
    # need a phen radical cation, which a diimine is not (review C5, user decision 29.12.2026:
    # acceptor only; the one archived BS 5,2 winner of this kind is given up)
    info, seq, note = _initial(FE3_BRIDGED_BIS_PHEN)
    assert (info["metal"], info["d"]) == ("Fe", 5)
    assert (2, "3,2") in _pairs(seq) and (4, "5,2") not in _pairs(seq)
    assert "2 redox-active ligand units (diimine x2)" in note


# Fe(III) with one amidophenolate (gives an electron) and one iminobenzoquinone (takes one)
FE_AP_IBQ_CL = ("Cl[Fe-2]12(Oc3ccccc3N1c1ccccc1)[O+]=C1C=CC=CC1=[N+]2c1ccccc1", 0)


def _same_dn_pair(d, seq_n, directions=None):
    origins = dcount_candidates(d_parent=d, delta=0, metal="Fe", parent_ligand_radicals=seq_n,
                                ligand_unit_directions=directions).origins
    return any(f"parent-ligand-pair-bs:d{d}:" in o or f"parent-ligand-pair-ferro:d{d}:" in o
               for row in origins for o in row)


def test_the_same_dn_ligand_to_ligand_pair_needs_two_units_that_can_carry_it():
    # Fe(III)(AP)(IBQ)Cl: the AP gives, the IBQ takes an electron, so the pair on d5 is offered
    info, seq, _note = _initial(FE_AP_IBQ_CL)
    assert info["d"] == 5 and info["redox_directions"] == ["cation", "anion"]
    assert seq == dcount_candidates(d_parent=5, delta=0, metal="Fe", parent_ligand_radicals=2,
                                    ligand_unit_directions=["cation", "anion"]).sequence
    assert (4, "5,2") in _pairs(seq) and _same_dn_pair(5, 2, ["cation", "anion"])
    # two diimines cannot: no same-d^n pair
    assert not _same_dn_pair(5, 2, ["anion", "anion"])



def test_one_unit_gets_no_ligand_to_ligand_pair_under_auto_but_under_yes():
    # pin of decision 3 for one unit: auto none, yes the pairs and triples, no not even one radical
    info, auto, _n = _initial(FE_TERPY_CL3)
    _i, yes, _n = _initial(FE_TERPY_CL3, "yes")
    _i, no, _n = _initial(FE_TERPY_CL3, "no")
    d = info["d"]
    assert auto == dcount_candidates(d_parent=d, delta=0, metal="Fe", parent_ligand_radicals=1).sequence
    assert not _same_dn_pair(d, 1)
    assert yes == dcount_candidates(d_parent=d, delta=0, metal="Fe", parent_ligand_radicals=3).sequence
    assert no == dcount_candidates(d_parent=d, delta=0, metal="Fe", parent_ligand_radical=False).sequence

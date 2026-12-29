"""OCCUPIER_candidates=dcount: the parent of a complex with redox-active ligands (user decision 29.12.2026).

A redox-active (non-innocent) ligand drawn closed-shell hides ligand radicals
the formal oxidation state cannot show: Fe(III) with two iminosemiquinonate
radicals drawn as Fe(I) with two iminobenzoquinones, [Cr(bpy)3]0 drawn as
Cr(0) with three neutral bpy, Cr(III)(SQ)3 drawn as Cr(VI) with three
catecholates.  With such a ligand on the metal the parent (delta 0) also gets
two and three ligand radicals, ferro and antiferro, with the pair and triple
rules of the redox loop.  Without one nothing changes.
"""

from __future__ import annotations

import pytest

from delfin.config import occupier_sequence_problems
from delfin.occupier_dcount import dcount_candidates
from delfin.occupier_dcount_source import dcount_resolution, parent_from_smiles

BPY3 = "[{M}]123([n+]4ccccc4-c4cccc[n+]14)([n+]1ccccc1-c1cccc[n+]21)[n+]1ccccc1-c1cccc[n+]31"
FE_IBQ2_CL = "Cl[Fe-4]12([O+]=C3C=CC=CC3=[N+]1c1ccccc1)[O+]=C1C=CC=CC1=[N+]2c1ccccc1"
CR_CAT3 = "[Cr]123(Oc4ccccc4O1)(Oc4ccccc4O2)Oc1ccccc1O3"
FE_AQUA = "[OH2+][Fe-4]([OH2+])([OH2+])([OH2+])([OH2+])[OH2+]"
CISPLATIN = "[NH3+][Pt-2]([NH3+])(Cl)Cl"


def _parent_list(smiles, charge, stated=None):
    info = parent_from_smiles(smiles, charge, stated)
    assert info["status"] == "ok", info
    seq, note = dcount_resolution({"OCCUPIER_candidates": "dcount", "_occupier_dcount_parent": info,
                                   "charge": charge}, 0, None)
    assert seq is not None, note
    return info, seq, note


def _pairs(seq):
    return {(e["m"], e["BS"]) for e in seq}


@pytest.mark.parametrize("smiles, charge, expected", [
    (FE_IBQ2_CL, 0, ["iminosemiquinone", "iminosemiquinone"]),
    (CR_CAT3, 0, ["dioxolene"] * 3),
    (BPY3.format(M="Cr-6"), 0, ["diimine"] * 3),
    ("c1ccc2c(c1)S[Ni-2]1(S2)Sc2ccccc2S1", -2, ["dithiolene"] * 2),
    ("C1=CS[Ni-2](S1)([P+](C)(C)C)[P+](C)(C)C", 0, ["dithiolene"]),
    ("c1ccc(cc1)N1N=C(C)N=[N+](c2ccccc2)[Fe-2]12N(c1ccccc1)N=C(C)N=[N+]2c1ccccc1", 0, ["formazanate"] * 2),
    (FE_AQUA, 2, []),
    (CISPLATIN, 0, []),
    ("[NH3+][Co-3]([NH3+])([NH3+])([NH3+])([NH3+])[NH3+]", 3, []),
    ("CC1=CC(C)=[O+][Cu-2]2(O1)OC(C)=CC(C)=[O+]2", 0, []),     # acac is not on the list
])
def test_the_redox_active_ligand_units_are_found_by_class(smiles, charge, expected):
    info = parent_from_smiles(smiles, charge)
    assert info["redox_ligands"] == expected


def test_iron_three_bis_iminosemiquinonate_drawn_closed_shell_gets_bs52():
    # Fe(I)(IBQ)2Cl as drawn, Fe(III) d5 high spin with two ISQ radicals as it is
    info, seq, note = _parent_list(FE_IBQ2_CL, 0)
    assert (info["metal"], info["d"]) == ("Fe", 7)
    assert (4, "5,2") in _pairs(seq)
    assert "iminosemiquinone x2" in note


def test_neutral_chromium_tris_bipyridine_gets_bs33():
    info, seq, _note = _parent_list(BPY3.format(M="Cr-6"), 0)
    assert (info["d"], (1, "3,3") in _pairs(seq)) == (6, True)


def test_neutral_chromium_tris_catecholate_gets_bs33_from_a_stated_chromium_six():
    # read from the SMILES it is Cr(VI) d0 without an oxo donor (item F falls back);
    # stated, the parent list holds Cr(III) d3 with three semiquinone radicals
    info, seq, _note = _parent_list(CR_CAT3, 0, "+6")
    assert info["d"] == 0
    assert (1, "3,3") in _pairs(seq)


@pytest.mark.parametrize("smiles, charge, d, metal", [(FE_AQUA, 2, 6, "Fe"), (CISPLATIN, 0, 8, "Pt")])
def test_innocent_complexes_get_no_ligand_radical_pairs_or_triples(smiles, charge, d, metal):
    # E adds nothing without a redox-active ligand; since OCCUPIER_initial_bs=auto (G) such a
    # parent gets its metal spins only, not even the single ligand radical of decision 1
    _info, seq, _note = _parent_list(smiles, charge)
    assert seq == dcount_candidates(d_parent=d, delta=0, metal=metal, electrons_even=d % 2 == 0,
                                    parent_ligand_radical=False).sequence


@pytest.mark.parametrize("d", range(11))
@pytest.mark.parametrize("radicals", [2, 3])
def test_parent_pairs_and_triples_pass_the_orca_convention_check(d, radicals):
    result = dcount_candidates(d_parent=d, delta=0, metal="Fe", electrons_even=d % 2 == 0,
                               parent_ligand_radicals=radicals)
    seq = result.sequence
    assert not occupier_sequence_problems({"even_seq" if d % 2 == 0 else "odd_seq": seq})
    by_index = {e["index"]: e for e in seq}
    for e in seq:
        if e["BS"]:
            na, nb = (int(x) for x in e["BS"].split(","))
            assert abs(na - nb) + 1 == e["m"] and na >= nb >= 1
            assert by_index[e["from"]]["m"] == na + nb + 1 and not by_index[e["from"]]["BS"]


# F. a high oxidation state needs an oxo, imido, nitrido or fluoride donor ------

MN_AP2_CL = "Cl[Mn]12(Oc3ccccc3N1c1ccccc1)Oc1ccccc1N2c1ccccc1"   # Mn(V) d2 as drawn: two amidophenolates


@pytest.mark.parametrize("smiles, charge", [
    (MN_AP2_CL, 0),                       # radical ligands drawn as dianions
    ("Cl[Mn]123Oc4ccccc4C=[N+]1CC[N+]2=Cc1ccccc1O3", 2),
    ("Cl[Fe](Cl)(Cl)Cl", 0),              # Fe(IV) without a hard donor
    (CR_CAT3, 0),                         # Cr(VI) d0: Cr(III)(SQ)3 drawn closed-shell
])
def test_a_high_oxidation_state_without_a_hard_donor_falls_back(smiles, charge):
    info = parent_from_smiles(smiles, charge)
    assert info["status"] == "high_os_without_hard_donor", info
    assert "without an oxo/imido/nitrido/fluoride donor; likely a closed-shell drawing of radical ligands; " \
           "fixed sequence used" in info["reason"]
    seq, note = dcount_resolution({"OCCUPIER_candidates": "dcount", "_occupier_dcount_parent": info,
                                   "charge": charge}, 0, None)
    assert seq is None and "oxo/imido/nitrido/fluoride" in note


@pytest.mark.parametrize("smiles, charge, metal, os_", [
    ("N#[Mn-3](C#N)(C#N)(C#N)(C#N)C#N", -3, "Mn", 5),                 # Mn(V) nitrido
    ("O=[Cr-](Cl)(Cl)(Cl)Cl", -1, "Cr", 5),                           # Cr(V) oxo
    ("O=[Fe-3]([NH3+])([NH3+])([NH3+])([NH3+])[NH3+]", 2, "Fe", 4),   # Fe(IV)=O
    ("CC(C)N=[Mn](Cl)(Cl)Cl", 0, "Mn", 5),                            # Mn(V) imido
    ("F[Mn-](F)(F)(F)(F)F", -1, "Mn", 5),                             # Mn(V) fluoride
])
def test_a_high_oxidation_state_with_a_hard_donor_stays(smiles, charge, metal, os_):
    info = parent_from_smiles(smiles, charge)
    assert (info["status"], info["metal"], info["os"]) == ("ok", metal, os_), info


def test_a_stated_high_oxidation_state_is_not_gated():
    info = parent_from_smiles(MN_AP2_CL, 0, "+5")
    assert (info["status"], info["d"]) == ("ok", 2)


def test_neutral_iron_tris_catecholate_still_falls_back():
    # Fe(VI) d2 read from three catecholates: since the review of 29.12 (C1, gate first) it falls
    # back through the hard-donor gate, before the plausibility window
    info = parent_from_smiles("[Fe]123(Oc4ccccc4O1)(Oc4ccccc4O2)Oc1ccccc1O3", 0)
    assert info["status"] == "high_os_without_hard_donor"

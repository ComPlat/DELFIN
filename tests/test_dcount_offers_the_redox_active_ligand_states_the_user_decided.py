"""OCCUPIER_candidates=dcount: the five chemistry decisions of the user (29.12.2026).

After the independent spin review of 27.12.2026 the user decided:

1. the parent (delta 0) also offers d(n+1) and d(n-1) with one ligand radical
   (formal and physical oxidation state differ for a redox-active ligand);
2. three ligand radicals at |delta| = 3 ([Cr(bpy)3]0 = Cr(III) d3 with three
   bpy radical anions, S = 0, BrokenSym 3,3);
3. a CONTROL charge other than the SMILES charge is one more redox step of the
   SMILES species, metal- and ligand-centred, never all on the metal;
4. a lone alkali / alkaline-earth counter-ion is not a second metal;
5. a C donor with implicit hydrogens on a plain bond is not trusted (an NHC
   drawn as an sp3 carbon reads as an alkyl anion).
"""

from __future__ import annotations

import pytest

from delfin.config import occupier_sequence_problems
from delfin.occupier_dcount import dcount_candidates
from delfin.occupier_dcount_source import dcount_resolution, parent_from_smiles


def _pairs(seq):
    return {(e["m"], e["BS"]) for e in seq}


def _origins_of(result, m, bs):
    return [o for e, o in zip(result.sequence, result.origins) if (e["m"], e["BS"]) == (m, bs)]


# 1. parent ligand radical ---------------------------------------------------

def test_nickel_two_parent_offers_the_open_shell_singlet_with_a_ligand_radical():
    # archive: 16 Ni(II) d8 parents won as BrokenSym 1,1, which the plain d8 ladder (1, 3) cannot offer
    plain = dcount_candidates(d_parent=8, delta=0, metal="Ni", electrons_even=True, parent_ligand_radical=False)
    assert (1, "1,1") not in _pairs(plain.sequence)
    full = dcount_candidates(d_parent=8, delta=0, metal="Ni", electrons_even=True)
    assert (1, "1,1") in _pairs(full.sequence)
    assert any(x.startswith("parent-ligand-radical-bs:d") for x in _origins_of(full, 1, "1,1")[0])


def test_a_formal_manganese_four_parent_offers_manganese_three_with_a_ligand_radical_sextet():
    # archive: a formal Mn(IV) d3 macrocycle whose winner was the sextet, 25 kcal/mol below the quartet
    plain = dcount_candidates(d_parent=3, delta=0, metal="Mn", electrons_even=False, parent_ligand_radical=False)
    assert max(e["m"] for e in plain.sequence) == 4
    full = dcount_candidates(d_parent=3, delta=0, metal="Mn", electrons_even=False)
    assert (6, "") in _pairs(full.sequence)
    assert "parent-ligand-radical-ferro:d4:m5" in _origins_of(full, 6, "")[0]
    assert (4, "4,1") in _pairs(full.sequence)          # antiferro Mn(III) S=2 with the radical


def test_the_parent_ligand_radical_is_offered_at_delta_zero_only():
    for delta in (-2, -1, 1, 2):
        result = dcount_candidates(d_parent=6, delta=delta, metal="Fe", electrons_even=(6 + delta) % 2 == 0)
        assert not any(x.startswith("parent-ligand-radical") for o in result.origins for x in o)


# 2. three ligand radicals ----------------------------------------------------

def test_chromium_three_third_reduction_offers_three_ligand_radicals_bs33():
    full = dcount_candidates(d_parent=3, delta=-3, metal="Cr", electrons_even=True)
    assert (1, "3,3") in _pairs(full.sequence)
    assert "ligand-triple-bs:d3:m4" in _origins_of(full, 1, "3,3")[0]
    assert (7, "") in _pairs(full.sequence)             # ferro: Cr S=3/2 parallel to a ligand quartet
    off = dcount_candidates(d_parent=3, delta=-3, metal="Cr", electrons_even=True, ligand_radical_triples=False)
    assert (1, "3,3") not in _pairs(off.sequence)


def test_three_ligand_radicals_on_a_closed_shell_metal():
    full = dcount_candidates(d_parent=6, delta=-3, metal="Fe", electrons_even=False)
    assert "ligand-triple-bs:d6:m1" in _origins_of(full, 2, "2,1")[0]
    assert "ligand-triple-ferro:d6:m1" in _origins_of(full, 4, "")[0]


def test_three_ligand_radicals_only_at_the_third_redox_step():
    for delta in (-2, -1, 0, 1, 2):
        result = dcount_candidates(d_parent=3, delta=delta, metal="Cr", electrons_even=(3 + delta) % 2 == 0)
        assert not any(x.startswith("ligand-triple") for o in result.origins for x in o)


@pytest.mark.parametrize("metal", ["Fe", "Ru", "Pt"])
@pytest.mark.parametrize("d", range(11))
@pytest.mark.parametrize("delta", [-3, 0, 3])
def test_the_new_states_pass_the_orca_convention_check(metal, d, delta):
    even = (d + delta) % 2 == 0
    result = dcount_candidates(d_parent=d, delta=delta, metal=metal, electrons_even=even)
    if result.sequence is None:
        return
    assert occupier_sequence_problems({"even_seq" if even else "odd_seq": result.sequence}) == []


# 3. charge difference = redox step ------------------------------------------

def test_a_charge_difference_offers_the_metal_and_the_ligand_centred_step():
    info = parent_from_smiles("Cl[Fe](Cl)Cl", -1)       # SMILES Fe(III), CONTROL one electron more
    config = {"OCCUPIER_candidates": "dcount", "_occupier_dcount_parent": info, "charge": -1}
    seq, note = dcount_resolution(config, 0, "even")
    expected = dcount_candidates(d_parent=5, delta=-1, metal="Fe", electrons_even=True).sequence
    assert seq == expected
    pairs = _pairs(seq)
    assert {(1, ""), (5, "")} <= pairs                  # Fe(II) d6 at the metal
    assert (5, "5,1") in pairs                         # Fe(III) with a ligand radical anion, antiferro
    assert "differs from the SMILES charge by -1" in note


def test_without_a_charge_difference_nothing_moves():
    info = parent_from_smiles("Cl[Fe-](Cl)(Cl)Cl", -1)  # SMILES charge -1 = CONTROL charge
    assert info["charge_shift"] == 0
    config = {"OCCUPIER_candidates": "dcount", "_occupier_dcount_parent": info, "charge": -1}
    seq, note = dcount_resolution(config, 0, "odd")
    # FeCl4- has no redox-active ligand: under OCCUPIER_initial_bs=auto the parent gets its metal spins only
    assert seq == dcount_candidates(d_parent=5, delta=0, metal="Fe", electrons_even=False,
                                    parent_ligand_radical=False).sequence
    assert "differs" not in note


# 4. counter-ions ------------------------------------------------------------

@pytest.mark.parametrize("ion", ["[Na+]", "[K+]", "[Li+]", "[Cs+]"])
def test_a_lone_alkali_counter_ion_is_not_a_second_metal(ion):
    info = parent_from_smiles(f"Cl[Fe-](Cl)(Cl)Cl.{ion}", 0)
    assert info["status"] == "ok", info
    assert (info["metal"], info["d"]) == ("Fe", 5)


def test_a_lone_alkaline_earth_counter_ion_is_not_a_second_metal():
    info = parent_from_smiles("Cl[Fe-](Cl)(Cl)Cl.Cl[Fe-](Cl)(Cl)Cl.[Ca+2]", 0)
    assert info["status"] == "multinuclear"            # two iron centres still fall back
    info = parent_from_smiles("Cl[Fe-2](Cl)(Cl)(Cl)Cl.[Ca+2]", 0)
    assert info["status"] == "ok", info


def test_an_s_block_metal_bound_to_the_complex_still_counts():
    info = parent_from_smiles("Cl[Fe](Cl)(Cl)(Cl)[Na]", 0)
    assert info["status"] == "multinuclear"


@pytest.mark.parametrize("smiles", [
    "[K].[K].[K].N#C[Fe-3](C#N)(C#N)(C#N)(C#N)C#N",   # neutral K atoms, not K+
    "[Mg].Cl[Fe](Cl)Cl",
    "[Na-].Cl[Fe-](Cl)(Cl)Cl",
])
def test_a_lone_s_block_atom_that_is_no_cation_still_counts(smiles):
    # Only a cation is a counter-ion.  Dropping a neutral [K] would also drop it
    # from the SMILES charge: ferricyanide with [K].[K].[K] at CONTROL charge 0
    # then read as three oxidations of [Fe(CN)6]3-.
    info = parent_from_smiles(smiles, 0)
    assert info["status"] == "multinuclear", info
    assert "charge_shift" not in info


def test_a_lone_d_block_or_f_block_ion_still_counts():
    assert parent_from_smiles("Cl[Fe-](Cl)(Cl)Cl.[Gd+3]", 0)["status"] == "multinuclear"
    assert parent_from_smiles("Cl[Fe-](Cl)(Cl)Cl.[Cu+]", 0)["status"] == "multinuclear"


# 5. carbon donor with implicit hydrogens -------------------------------------

@pytest.mark.parametrize("smiles", ["C[Pt](C)(Cl)Cl", "C1N(C)C=CN1C[Pd](Cl)Cl", "C(N)(N)[Pd](Cl)Cl"])
def test_a_carbon_donor_with_implicit_hydrogens_is_not_trusted(smiles):
    info = parent_from_smiles(smiles, 0)
    assert info["status"] == "donor_unreadable", info
    assert "C donor" in info["reason"] and "metal_oxidation_state" in info["reason"]


@pytest.mark.parametrize("smiles, order", [
    ("C[Pt](C)(Cl)Cl", "single"),
    ("C=[Fe](Cl)(Cl)Cl", "double"),
])
def test_the_carbon_donor_reason_names_the_bond_order_it_saw(smiles, order):
    info = parent_from_smiles(smiles, 0)
    assert info["status"] == "donor_unreadable", info
    assert f"by a {order} bond" in info["reason"]
    assert "plain bond" not in info["reason"]


def test_a_carbon_donor_without_hydrogens_is_still_read():
    info = parent_from_smiles("[Ni]([C-]#[O+])([C-]#[O+])([C-]#[O+])[C-]#[O+]", 0)
    assert info["status"] == "ok", info


def test_a_stated_oxidation_state_rescues_a_carbon_donor():
    info = parent_from_smiles("C[Pt](C)(Cl)Cl", 0, "+4")
    assert (info["status"], info["d"]) == ("ok", 6)

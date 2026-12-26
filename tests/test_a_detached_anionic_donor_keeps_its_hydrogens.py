"""A donor detached from the metal as an anion keeps the hydrogens its SMILES states.

``extract_ligands_from_complex`` reads an unbracketed metal-bonded atom as
RDKit does: the metal bond counts towards its valence, so ``[Fe](N)`` is an
Fe-NH2 amido and ``[Fe]O`` an Fe-OH hydroxo.  Detached, these are NH2- and
OH-.  The anionic branch reset the donor's hydrogens to zero, so the free
ligand came out as a bare ``[N-]`` / ``[O-]`` (and Cp ``[cH-]`` as C5H4-),
a different species handed to the ligand build.  The charges do not change.
"""

from __future__ import annotations

import pytest

pytest.importorskip("rdkit")

from delfin.build_up_complex import extract_ligands_from_complex, get_ligand_charge


@pytest.mark.parametrize(
    "complex_smiles, ligands, charges",
    [
        ("[Fe+2](N)(N)", ["[NH2-]", "[NH2-]"], [-1, -1]),
        ("[Fe+2]O", ["[OH-]"], [-1]),
        ("[Fe+2](Nc1ccccc1)", ["[NH-]c1ccccc1"], [-1]),
        ("[Fe+3][NH-]C", ["C[NH-]"], [-1]),
        ("[Fe+2]1234([cH-]5[cH]1[cH]2[cH]3[cH]45)", ["c1cc[cH-]c1"], [-1]),
    ],
)
def test_an_anionic_donor_keeps_its_hydrogens(complex_smiles, ligands, charges):
    _metals, found, error = extract_ligands_from_complex(complex_smiles)
    assert error is None
    assert found == ligands
    assert [get_ligand_charge(s) for s in found] == charges


@pytest.mark.parametrize(
    "complex_smiles, ligands, charges",
    [
        # neutral donors written with their hydrogens, or valence-saturated
        ("[Pt+2](Cl)(Cl)([NH3])[NH3]", ["[Cl-]", "[Cl-]", "N", "N"], [-1, -1, 0, 0]),
        ("[Fe+2](n1ccccc1)(n1ccccc1)", ["c1ccncc1", "c1ccncc1"], [0, 0]),
        ("[Fe+2]([C-]#[O+])", ["[C-]#[O+]"], [0]),
        ("[Fe+2]([C-]#N)", ["[C-]#N"], [-1]),
        # a piperidine N bonded to Fe and two ring C has no H: piperidide
        ("[Fe+2](N1CCCCC1)", ["C1CC[N-]CC1"], [-1]),
    ],
)
def test_donors_without_hydrogens_to_keep_are_unchanged(complex_smiles, ligands, charges):
    _metals, found, error = extract_ligands_from_complex(complex_smiles)
    assert error is None
    assert found == ligands
    assert [get_ligand_charge(s) for s in found] == charges


# Review 2026-12-26: a donor bonded to the metal by a dative bond (L->M) is
# neutral.  The saturation test used the explicit hydrogen count, 0 for an
# implicit-H N, so N->[Ru+2] detached as [NH3-] (Ru(NH3)6 2+ resolved to
# Ru(+8)), and cisplatin written N->[Pt](<-N)(Cl)Cl to Pt(+4); the DMSO
# rule then picked O for both.
@pytest.mark.parametrize(
    "complex_smiles, ligands, charges",
    [
        ("N->[Ru+2](<-N)(<-N)(<-N)(<-N)<-N", ["N"] * 6, [0] * 6),
        ("[NH3]->[Ru+2](<-[NH3])(<-[NH3])(<-[NH3])(<-[NH3])<-[NH3]", ["N"] * 6, [0] * 6),
        ("N->[Pt](<-N)(Cl)Cl", ["N", "N", "[Cl-]", "[Cl-]"], [0, 0, -1, -1]),
        ("Cl[Pt]1(Cl)<-NCC[NH2]->1", ["[Cl-]", "[Cl-]", "NCCN"], [-1, -1, 0]),
        ("Cl[Pd](Cl)(<-P(c1ccccc1)(c1ccccc1)c1ccccc1)<-P(c1ccccc1)(c1ccccc1)c1ccccc1",
         ["[Cl-]", "[Cl-]", "c1ccc(P(c2ccccc2)c2ccccc2)cc1", "c1ccc(P(c2ccccc2)c2ccccc2)cc1"],
         [-1, -1, 0, 0]),
        ("O->[Cu+2]", ["O"], [0]),
        # an N-heterocyclic carbene: the carbene C has no H and two bonds, so
        # only the dative bond tells it from a carbanion; it stays [C], not CH2
        ("Cl[Pd](Cl)<-[C]1N(C)C=CN1C", ["[Cl-]", "[Cl-]", "CN1[C]N(C)C=C1"], [-1, -1, 0]),
    ],
)
def test_a_dative_donor_leaves_the_metal_neutral_with_its_hydrogens(complex_smiles, ligands, charges):
    _metals, found, error = extract_ligands_from_complex(complex_smiles)
    assert error is None
    assert found == ligands
    assert [get_ligand_charge(s) for s in found] == charges


@pytest.mark.parametrize(
    "complex_smiles, metal, donor",
    [
        ("N->[Ru+2](<-N)(<-N)(<-N)(<-N)<-N", ("Ru", 2), "S"),
        ("N->[Pt](<-N)(Cl)Cl", ("Pt", 2), "S"),
        ("Cl[Pt]1(Cl)<-NCC[NH2]->1", ("Pt", 2), "S"),
        ("Cl[Ru](Cl)(Cl)(<-N)(<-N)<-N", ("Ru", 3), "O"),
    ],
)
def test_the_dmso_rule_sees_the_oxidation_state_of_a_dative_complex(complex_smiles, metal, donor):
    from delfin.stability_constant import analyze_complex

    analysis = analyze_complex(complex_smiles, "dmso", 6)
    assert analysis.metals == [metal]
    assert analysis.solvent_donor == donor

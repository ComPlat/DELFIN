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

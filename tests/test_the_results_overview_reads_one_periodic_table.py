"""The results overview and the chat cards read one periodic table.

Input: a terbium complex (TbCl3 + NH3) and the element data the structure
code uses -- metal membership, atomic masses, covalent radii.

Output: Tb is a metal for the SMILES derivation (its ligands are bound
dative and the NH3 at 2.55 A is bonded), Ru and Pt weigh what the periodic
table says, and neither module keeps a private copy of these tables: no
``_SMILES_METALS`` (it missed most lanthanides and actinides), no
``_XYZ_MASS`` (Ru, Pd and Pt fell back to carbon's 12.011), no second
``_parse_smiles_keep_metals`` and no unused ``_METAL_SYMBOLS`` /
``_mol_has_metal`` in the agent tab. ``delfin.atom_mapping`` is the source.
"""

from __future__ import annotations

import pytest

pytest.importorskip("rdkit")

from delfin import atom_mapping  # noqa: E402
from delfin.analysis import results_overview as ro  # noqa: E402
from delfin.dashboard import tab_agent  # noqa: E402

TB_COMPLEX = [
    ("Tb", 0.0, 0.0, 0.0), ("Cl", 2.6, 0.0, 0.0), ("Cl", -1.3, 2.25, 0.0),
    ("Cl", -1.3, -2.25, 0.0), ("N", 0.0, 0.0, 2.55), ("H", 0.94, 0.0, 2.9),
    ("H", -0.47, 0.81, 2.9), ("H", -0.47, -0.81, 2.9),
]


def test_a_lanthanide_is_a_coordination_centre():
    smiles = ro._smiles_from_atoms(TB_COMPLEX, charge=0)
    assert smiles and "Tb" in smiles, smiles
    # One fragment: every ligand, the NH3 included, is bound to the metal.
    assert "." not in smiles, smiles
    assert smiles.count("->") + smiles.count("<-") == 4, smiles


def test_lanthanides_and_actinides_are_metals():
    metals = atom_mapping.metal_symbols()
    for sym in ("Tb", "Nd", "Dy", "Yb", "Lu", "U", "Th", "Ru", "Pt"):
        assert sym in metals, sym
    for sym in ("C", "N", "O", "Cl", "Si", "Se", "Te"):
        assert sym not in metals, sym


def test_masses_come_from_the_periodic_table():
    assert atom_mapping.atomic_mass("Ru") == pytest.approx(101.07, abs=0.01)
    assert atom_mapping.atomic_mass("Pt") == pytest.approx(195.08, abs=0.01)
    assert atom_mapping.atomic_mass("Pd") == pytest.approx(106.42, abs=0.01)
    assert atom_mapping.atomic_mass("C") == pytest.approx(12.011, abs=0.001)


def test_bond_detection_uses_the_real_radius_of_an_unlisted_element():
    assert ro._xyz_cov("Tb") == pytest.approx(atom_mapping.cov_radius("Tb"))
    # The tuned table still wins where it has a value.
    assert ro._xyz_cov("Fe") == ro._XYZ_COVALENT["Fe"]


def test_no_private_copy_of_the_element_tables_is_left():
    for name in ("_SMILES_METALS", "_XYZ_MASS", "_XYZ_COVALENT_DEFAULT"):
        assert not hasattr(ro, name), name
    for name in ("_METAL_SYMBOLS", "_mol_has_metal",
                 "_parse_smiles_keep_metals", "_metal_skip_flags"):
        assert not hasattr(tab_agent, name), name

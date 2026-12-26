"""The solvated-metal reference complex binds each solvent through its donor atom.

``build_solvation_complex_smiles`` wrapped the solvent's SMILES in a branch
after the metal, so the metal bonded to whatever atom the SMILES starts
with: C for DMSO (``CS(=O)C``), MeCN, THF, pyridine, MeOH, acetone, Et2O.
Water was O-bound but written ``(O)``, which as a metal-bonded atom has one
hydrogen: the converter built [Cu(OH)2] (5 atoms) instead of
[Cu(H2O)2] (7 atoms); DMSO came out C-bound with a CH2 (19 atoms instead of
21).  That species' energy enters the log K cycle as G(solv_complex).
"""

from __future__ import annotations

import pytest

pytest.importorskip("rdkit")
from rdkit import Chem

from delfin.stability_constant import SOLVENT_DB, build_solvation_complex_smiles


def _metal_bonded(smiles: str):
    mol = Chem.MolFromSmiles(smiles, sanitize=False)
    mol.UpdatePropertyCache(strict=False)
    metal = next(a for a in mol.GetAtoms() if a.GetSymbol() == "Cu")
    n_atoms = sum(1 + a.GetTotalNumHs() for a in mol.GetAtoms())
    return sorted(n.GetSymbol() for n in metal.GetNeighbors()), n_atoms


@pytest.mark.parametrize("name", sorted(SOLVENT_DB))
def test_every_solvent_binds_through_its_donor_with_all_its_atoms(name):
    info = SOLVENT_DB[name]
    smiles = build_solvation_complex_smiles([("Cu", 2)], info["smiles"], info["donor"], 2)
    neighbours, n_atoms = _metal_bonded(smiles)
    free = Chem.AddHs(Chem.MolFromSmiles(info["smiles"])).GetNumAtoms()
    assert neighbours == [info["donor"]] * 2
    assert n_atoms == 2 * free + 1


def test_water_is_water():
    assert build_solvation_complex_smiles([("Cu", 2)], "O", "O", 2) == "[Cu+2]([OH2])([OH2])"

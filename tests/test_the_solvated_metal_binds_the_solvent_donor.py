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

import math

import pytest

pytest.importorskip("rdkit")
from rdkit import Chem

from delfin.stability_constant import (
    SOLVENT_DB,
    SpeciesEnergy,
    analyze_complex,
    bare_ion_reference_blocker,
    build_solvation_complex_smiles,
    compute_stability_constant,
    solvent_donor_for,
    write_stability_report,
)


def _metal_bonded(smiles: str):
    mol = Chem.MolFromSmiles(smiles, sanitize=False)
    mol.UpdatePropertyCache(strict=False)
    metal = next(a for a in mol.GetAtoms() if a.GetSymbol() == "Cu")
    n_atoms = sum(1 + a.GetTotalNumHs() for a in mol.GetAtoms())
    return sorted(n.GetSymbol() for n in metal.GetNeighbors()), n_atoms


_COORDINATING = sorted(k for k, v in SOLVENT_DB.items() if v["donor"] is not None)
_NON_COORDINATING = sorted(k for k, v in SOLVENT_DB.items() if v["donor"] is None)


@pytest.mark.parametrize("name", _COORDINATING)
def test_every_solvent_binds_through_its_donor_with_all_its_atoms(name):
    info = SOLVENT_DB[name]
    smiles = build_solvation_complex_smiles([("Cu", 2)], info["smiles"], info["donor"], 2)
    neighbours, n_atoms = _metal_bonded(smiles)
    free = Chem.AddHs(Chem.MolFromSmiles(info["smiles"])).GetNumAtoms()
    assert neighbours == [info["donor"]] * 2
    assert n_atoms == 2 * free + 1


def test_water_is_water():
    assert build_solvation_complex_smiles([("Cu", 2)], "O", "O", 2) == "[Cu+2]([OH2])([OH2])"


# User decision 2026-12-26: DMSO binds the soft ions Ru(II), Rh(III), Pd(II)
# and Pt(II) through S, every other ion through O (Calligaris, Coord. Chem.
# Rev. 248, 351 (2004), doi:10.1016/j.ccr.2004.02.005).
@pytest.mark.parametrize(
    "ion, donor",
    [(("Ru", 2), "S"), (("Rh", 3), "S"), (("Pd", 2), "S"), (("Pt", 2), "S"),
     (("Ru", 3), "O"), (("Rh", 1), "O"), (("Cu", 2), "O"), (("Fe", 3), "O"),
     (("Zn", 2), "O")],
)
def test_dmso_binds_soft_ions_through_s_and_all_others_through_o(ion, donor):
    assert solvent_donor_for("dmso", ion) == donor


@pytest.mark.parametrize("symbol, charge", [("Ru", 2), ("Rh", 3), ("Pd", 2), ("Pt", 2)])
def test_s_bound_dmso_keeps_its_twelve_hydrogens(symbol, charge):
    smiles = build_solvation_complex_smiles(
        [(symbol, charge)], SOLVENT_DB["dmso"]["smiles"], "S", 2)
    mol = Chem.MolFromSmiles(smiles, sanitize=False)
    mol.UpdatePropertyCache(strict=False)
    metal = next(a for a in mol.GetAtoms() if a.GetSymbol() == symbol)
    assert sorted(n.GetSymbol() for n in metal.GetNeighbors()) == ["S", "S"]
    # an unbracketed S bonded to M, 2 C and =O has five bonds; RDKit would
    # give it a sixth (an H): 14 instead of 12 hydrogens
    assert sum(a.GetTotalNumHs() for a in mol.GetAtoms()) == 12


def test_the_analysis_takes_the_donor_from_the_resolved_oxidation_state():
    pt = analyze_complex("[Pt](Cl)(Cl)([NH3])[NH3]", "dmso", 2)
    assert pt.metals == [("Pt", 2)]
    assert pt.solvent_donor == "S"
    ru3 = analyze_complex("[Ru+3]([NH3])([NH3])([NH3])([NH3])([NH3])[NH3]", "dmso", 2)
    assert ru3.solvent_donor == "O"


# User decisions 2026-12-26: toluene, DCM, CHCl3 and nitromethane do not coordinate.
def test_toluene_dcm_and_chloroform_are_the_non_coordinating_solvents():
    assert _NON_COORDINATING == ["chloroform", "dichloromethane", "nitromethane", "toluene"]


@pytest.mark.parametrize("name", _NON_COORDINATING)
def test_a_non_coordinating_solvent_leaves_the_bare_ion(name):
    a = analyze_complex("[Cu+2]([NH3])([NH3])([NH3])[NH3]", name, 6)
    assert a.solvent_coordinating is False
    assert a.solv_complex_smiles == "[Cu+2]"
    assert (a.n_explicit_solvent, a.n_displaced, a.solvent_donor) == (0, 0, "none")
    # User decision 2026-12-26: OCCUPIER computes a single atom as single
    # points, so one bare ion is a reference that can be computed.
    assert bare_ion_reference_blocker(a) is None


def test_several_bare_ions_are_no_single_reference():
    a = analyze_complex("Cl[Cu+]1Cl[Cu+]Cl1", "toluene", 6)
    assert len(a.metals) == 2 and a.solvent_coordinating is False
    blocker = bare_ion_reference_blocker(a)
    assert "Several separate ions are no single reference species" in blocker


def test_a_coordinating_solvent_has_no_blocker():
    a = analyze_complex("[Cu+2]([NH3])([NH3])([NH3])[NH3]", "water", 6)
    assert a.solvent_coordinating is True
    assert bare_ion_reference_blocker(a) is None


def _species(label, g):
    return SpeciesEnergy(label=label, folder=label, charge=0, multiplicity=1,
                         e_el=g, g_rrho=0.0, g_total=g)


def test_the_bare_ion_cycle_has_no_solvent_term_and_says_so(tmp_path):
    a = analyze_complex("[Cu+2]([NH3])([NH3])([NH3])[NH3]", "toluene", 6)
    ligands = {lig.smiles: _species(lig.label, -56.5) for lig in a.unique_ligands}
    result = compute_stability_constant(
        a, _species("complex", -1866.0), _species("ion", -1639.5), ligands, None)
    expected = -1866.0 - (-1639.5) - 4 * (-56.5)
    assert result.delta_g_hartree_1atm == pytest.approx(expected)
    # four ligands bind, no solvent is released: dn = -4 (standard state)
    assert result.standard_state_correction_kcal == pytest.approx(-4 * 0.001987204 * 298.15 * math.log(0.082057366 * 298.15))
    report = tmp_path / "STABILITY.txt"
    write_stability_report(report, result)
    text = report.read_text(encoding="utf-8")
    assert "Toluene is non-coordinating: no solvent molecule binds the metal" in text
    assert "solvated by the implicit model only" in text
    assert "  [M]^2+ + " in text
    assert "Solv" not in text.split("Energy Balance")[1]


def test_pyridine_is_bonded_dative_and_the_quick_converter_builds_it():
    # Coordinator decision 2026-12-26: the ring N as a covalent metal bond
    # left pyridine without a Kekule structure; QUICK refused it.
    from collections import Counter

    from delfin.smiles_converter import smiles_to_xyz_quick

    smiles = build_solvation_complex_smiles(
        [("Cu", 2)], SOLVENT_DB["pyridine"]["smiles"], "N", 2)
    assert smiles == "[Cu+2](<-n1ccccc1)(<-n1ccccc1)"
    xyz, error = smiles_to_xyz_quick(smiles)
    assert error is None
    elements = Counter(line.split()[0] for line in xyz.splitlines() if line.split())
    assert elements == {"C": 10, "H": 10, "N": 2, "Cu": 1}

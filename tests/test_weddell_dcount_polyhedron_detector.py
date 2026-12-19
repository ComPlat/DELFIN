"""The WEDDELL2 W2 d-count / polyhedron-CLASS detector, on hand-built examples.

WEDDELL does not test the polyhedron against the d-electron count, so a d8 Pt(II)
center built tetrahedral passed with no hard finding and the clean share of
four-coordinate d8 / d10 molecules was overstated (paper 1, weakness W2).  The
detector (``dcount_polyhedron``) closes that hole: from the SMILES (metal, formal
charges -> oxidation state -> d-electron count) and the frame (tau4 / shape of a
four-coordinate center) it flags a square-planar-expected center (d8 of Pd(II),
Pt(II), Au(III), Rh(I), Ir(I)) built TETRAHEDRAL and a tetrahedral-expected d10
center (Zn(II), Cd(II), Hg(II), Cu(I), Ag(I)) built SQUARE PLANAR.  First-row
Ni(II) and anything ambiguous are NOT flagged.  Hydrides count in the oxidation
state, and a d10 center whose ligands impose the square plane (one tetradentate,
non-tripodal ligand, or a chelated N2O2 donor set) is not flagged.

Fixtures are built on the spot as ideal square-planar / tetrahedral CN4 frames;
no crystal structure, no calibration table, no CSD licence.
"""
from __future__ import annotations

import sys

import numpy as np
import pytest

pytest.importorskip("rdkit")

from delfin.weddell.detectors import dcount_polyhedron as DCP  # noqa: E402


@pytest.fixture(autouse=True)
def _no_crystal_data(monkeypatch, tmp_path):
    monkeypatch.setitem(sys.modules, "ccdc", None)
    monkeypatch.setenv("WEDDELL_CALIBRATION_DIR", str(tmp_path / "no_tables"))
    monkeypatch.setenv("WEDDELL_CRYSTAL_DIR", str(tmp_path / "no_crystals"))
    for k in ("EYE_CCDC_DIR", "EYE_SMILES_POOL", "WEDDELL_SMILES_POOL"):
        monkeypatch.delenv(k, raising=False)


def frame(metal: str, donor: str, kind: str, d: float = 2.30):
    """A clean CN4 frame: metal at index 0, four ``donor`` atoms in an ideal
    ``kind`` in {sp4, td4} geometry (tau4 0.0 / 1.0)."""
    if kind == "sp4":
        pts = [(d, 0, 0), (-d, 0, 0), (0, d, 0), (0, -d, 0)]
    else:
        t = d / np.sqrt(3.0)
        pts = [(t, t, t), (t, -t, -t), (-t, t, -t), (-t, -t, t)]
    return [metal] + [donor] * len(pts), np.array([[0, 0, 0]] + pts, float)


def flagged(syms, P, smiles):
    return DCP.analyze_dcount_poly(syms, P, smiles)["n_flagged"] > 0


# --- d8: square-planar-expected -> built tetrahedral FLAG, built planar no flag ---
@pytest.mark.parametrize("smiles,metal,donor", [
    ("[Pt-2](Cl)(Cl)(Cl)Cl", "Pt", "Cl"),   # [PtCl4]2-  Pt(II) d8
    ("[Pd-2](Cl)(Cl)(Cl)Cl", "Pd", "Cl"),   # [PdCl4]2-  Pd(II) d8
    ("[Au-1](Cl)(Cl)(Cl)Cl", "Au", "Cl"),   # [AuCl4]-   Au(III) d8
    ("Cl[Pt](Cl)(N)N", "Pt", "N"),          # cisplatin  Pt(II) d8 (mixed N)
    ("Cl[Pd](Cl)(N)N", "Pd", "N"),          # cisplatin-Pd Pd(II) d8
    ("[Rh-3](Cl)(Cl)(Cl)Cl", "Rh", "Cl"),   # [RhCl4]3-  Rh(I) d8
    ("[Ir-3](Cl)(Cl)(Cl)Cl", "Ir", "Cl"),   # [IrCl4]3-  Ir(I) d8
])
def test_d8_square_planar_expected_built_tetrahedral_is_flagged(smiles, metal, donor):
    syms, P = frame(metal, donor, "td4")
    assert flagged(syms, P, smiles), f"{metal} d8 built Td must be flagged"


@pytest.mark.parametrize("smiles,metal,donor", [
    ("[Pt-2](Cl)(Cl)(Cl)Cl", "Pt", "Cl"),
    ("[Pd-2](Cl)(Cl)(Cl)Cl", "Pd", "Cl"),
    ("[Au-1](Cl)(Cl)(Cl)Cl", "Au", "Cl"),
    ("Cl[Pt](Cl)(N)N", "Pt", "N"),
])
def test_d8_square_planar_expected_built_planar_is_not_flagged(smiles, metal, donor):
    syms, P = frame(metal, donor, "sp4")
    assert not flagged(syms, P, smiles), f"{metal} d8 built SP is correct -> no flag"


# --- d10: tetrahedral-expected -> built square planar FLAG, built tetrahedral no flag ---
@pytest.mark.parametrize("smiles,metal,donor", [
    ("[Zn-2](Cl)(Cl)(Cl)Cl", "Zn", "Cl"),   # [ZnCl4]2-  Zn(II) d10
    ("Cl[Zn](Cl)(N)N", "Zn", "Cl"),         # ZnCl2(NH3)2 Zn(II) d10
    ("[Cu-3](Cl)(Cl)(Cl)Cl", "Cu", "Cl"),   # [CuCl4]3-  Cu(I) d10
    ("Cl[Cu](N)(N)N", "Cu", "Cl"),          # CuCl(NH3)3 Cu(I) d10
    ("[Cd-2](Cl)(Cl)(Cl)Cl", "Cd", "Cl"),   # [CdCl4]2-  Cd(II) d10
    ("[Hg-2](Cl)(Cl)(Cl)Cl", "Hg", "Cl"),   # [HgCl4]2-  Hg(II) d10
    ("[Ag-3](Cl)(Cl)(Cl)Cl", "Ag", "Cl"),   # [AgCl4]3-  Ag(I) d10
])
def test_d10_tetrahedral_expected_built_square_planar_is_flagged(smiles, metal, donor):
    syms, P = frame(metal, donor, "sp4")
    assert flagged(syms, P, smiles), f"{metal} d10 built SP must be flagged"


@pytest.mark.parametrize("smiles,metal,donor", [
    ("[Zn-2](Cl)(Cl)(Cl)Cl", "Zn", "Cl"),
    ("[Cu-3](Cl)(Cl)(Cl)Cl", "Cu", "Cl"),
    ("Cl[Cu](N)(N)N", "Cu", "Cl"),
])
def test_d10_tetrahedral_expected_built_tetrahedral_is_not_flagged(smiles, metal, donor):
    syms, P = frame(metal, donor, "td4")
    assert not flagged(syms, P, smiles), f"{metal} d10 built Td is correct -> no flag"


# --- first-row Ni(II) d8: ligand-field-dependent, NEVER flagged (either geometry) ---
@pytest.mark.parametrize("kind", ["td4", "sp4"])
def test_first_row_ni_ii_d8_is_never_flagged(kind):
    for smiles, donor in [("[Ni-2](Cl)(Cl)(Cl)Cl", "Cl"), ("Cl[Ni](Cl)(N)N", "N")]:
        syms, P = frame("Ni", donor, kind)
        assert not flagged(syms, P, smiles), f"Ni(II) d8 ({kind}) must NOT be flagged"


# --- the wrong d-count is not in a target set -> not flagged ---
def test_d6_pt_iv_is_not_flagged():
    # neutral Cl4Pt is a Pt(IV) d6 species (the eye's ionic balance): not d8/d10
    syms, P = frame("Pt", "Cl", "td4")
    assert not flagged(syms, P, "Cl[Pt](Cl)(Cl)Cl")


# --- ambiguity -> silent, never flagged ---
def test_no_smiles_is_silent():
    syms, P = frame("Pt", "Cl", "td4")
    r = DCP.analyze_dcount_poly(syms, P, None)
    assert r["flags"] == [] and r["n_flagged"] == 0
    assert r["note"]


def test_unparseable_smiles_is_silent():
    syms, P = frame("Pt", "Cl", "td4")
    r = DCP.analyze_dcount_poly(syms, P, "Pt(Cl)(Cl)(Cl)Cl")  # missing brackets
    assert r["flags"] == [] and "unparseable" in r["note"]


def test_undeterminable_dcount_is_silent():
    # a silanide Si donor is not classified by the oxidation-state eye -> d-count
    # None -> silent, even though the Pt(II)/tetrahedral geometry would otherwise be
    # a d8-built-tetrahedral flag.  The frame still has 4 heavy donors (3 Cl + 1 Si).
    syms, P = frame("Pt", "Cl", "td4")
    r = DCP.analyze_dcount_poly(syms, P, "[Pt-2](Cl)(Cl)(Cl)[Si](C)(C)C")
    assert r["flags"] == [], "an undeterminable d-count must stay silent"


# --- the flag is localised to the metal + its four donors ---
def test_flag_names_metal_and_donors():
    syms, P = frame("Pt", "Cl", "td4")
    r = DCP.analyze_dcount_poly(syms, P, "[Pt-2](Cl)(Cl)(Cl)Cl")
    assert len(r["flags"]) == 1
    f = r["flags"][0]
    assert f["metal_sym"] == "Pt" and f["os"] == 2 and f["d"] == 8
    assert f["expected"] == "square_planar" and f["built"].startswith("T-4")
    assert set(f["atoms"]) == {0, 1, 2, 3, 4}      # metal + the four donors


def test_d10_flag_carries_its_state():
    syms, P = frame("Zn", "Cl", "sp4")
    f = DCP.analyze_dcount_poly(syms, P, "[Zn-2](Cl)(Cl)(Cl)Cl")["flags"][0]
    assert f["metal_sym"] == "Zn" and f["os"] == 2 and f["d"] == 10
    assert f["expected"] == "tetrahedral" and f["built"].startswith("SP-4")


# --- thresholds are named and respected (a distorted intermediate is not mis-read) ---
def test_thresholds_are_named_and_effective():
    # ideal Td = tau4 1.0: the default 0.60 fires; a 0.99 floor still fires
    syms, P = frame("Pt", "Cl", "td4")
    assert DCP.analyze_dcount_poly(syms, P, "[Pt-2](Cl)(Cl)(Cl)Cl",
                                   tau4_td_min=0.99)["n_flagged"] == 1
    # but an absurdly high floor suppresses it (the parameter is live)
    assert DCP.analyze_dcount_poly(syms, P, "[Pt-2](Cl)(Cl)(Cl)Cl",
                                   tau4_td_min=1.50)["n_flagged"] == 0


# --- (b) hydrides count in the oxidation state ---
# A dihydride with four heavy donors: the geometry does not count H as a donor, so the
# centre reads CN4.  Without the hydrides the ionic balance says Rh(I) d8 (square planar
# expected); with them it is Rh(III) d6, which this check does not judge.
_RH_DIHYDRIDE = "[RhH2-3]([P+](C)(C)C)([P+](C)(C)C)([N+]1=CC=CC=C1)[N+]1=CC=CC=C1"
_RH_NO_HYDRIDE = "[Rh-3]([P+](C)(C)C)([P+](C)(C)C)([N+]1=CC=CC=C1)[N+]1=CC=CC=C1"


def _mixed_frame(metal, donors, kind, d=2.20):
    syms, P = frame(metal, donors[0], kind, d)
    return [metal] + list(donors), P


def test_hydrides_raise_the_oxidation_state():
    from rdkit import Chem
    from delfin.weddell.detectors import _oxidation_state_eye as OX
    mol = Chem.MolFromSmiles(_RH_DIHYDRIDE)
    assert OX.oxidation_state(mol, 0) == (1, 8)          # the shared eye sums heavy donors only
    assert DCP.dcount_state(mol, 0) == (3, 6)            # two H-: Rh(III) d6
    # trans-[PtHCl(PMe3)2]: Pt(II) d8 only when the hydride counts
    pt = Chem.MolFromSmiles("[PtH](Cl)([P](C)(C)C)[P](C)(C)C")
    assert DCP.dcount_state(pt, 0) == (2, 8)
    # no hydride: exactly the shared eye
    cis = Chem.MolFromSmiles("Cl[Pt](Cl)(N)N")
    assert DCP.dcount_state(cis, 1) == OX.oxidation_state(cis, 1) == (2, 8)


def test_a_dihydride_built_with_a_tetrahedral_heavy_shell_is_not_flagged():
    syms, P = _mixed_frame("Rh", ["P", "P", "N", "N"], "td4")
    assert not flagged(syms, P, _RH_DIHYDRIDE), "Rh(III) d6 dihydride is not a d8 centre"
    # the same heavy shell without the hydrides is a Rh(I) d8 built tetrahedral: flagged
    assert flagged(syms, P, _RH_NO_HYDRIDE)


# --- (a) a d10 centre whose ligands impose the square plane is not flagged ---
# Zn(salen): one tetradentate N2O2 ligand, not tripodal.
_ZN_SALEN = "C1=CC=C2C(=C1)C=[N+]3CC[N+]4=CC5=CC=CC=C5O[Zn-2]34O2"
# bis(N-methylsalicylaldiminato)Zn: two chelating N,O ligands -> a chelated N2O2 set.
_ZN_BIS_SALIMINE = "C[N+]1=CC2=CC=CC=C2O[Zn-2]13OC4=CC=CC=C4C=[N+]3C"
# controls that stay judged: a TRIPODAL tetradentate (tren) and a chelated N4 set (bis-en)
_ZN_TREN = "[Zn-2]123[N+](CC[NH2+]1)(CC[NH2+]2)CC[NH2+]3"
_ZN_BIS_EN = "[Zn-2]12([NH2+]CC[NH2+]1)[NH2+]CC[NH2+]2"


@pytest.mark.parametrize("smiles,donors,why", [
    (_ZN_SALEN, ["N", "N", "O", "O"], "tetradentate_nontripodal"),
    (_ZN_BIS_SALIMINE, ["N", "N", "O", "O"], "chelated_N2O2"),
])
def test_d10_with_a_ligand_imposed_plane_is_not_flagged(smiles, donors, why):
    from rdkit import Chem
    mol = Chem.MolFromSmiles(smiles)
    zn = next(a.GetIdx() for a in mol.GetAtoms() if a.GetSymbol() == "Zn")
    assert DCP.dcount_state(mol, zn) == (2, 10)
    assert DCP.d10_plane_imposed(mol, zn) == why
    syms, P = _mixed_frame("Zn", donors, "sp4", 2.0)
    r = DCP.analyze_dcount_poly(syms, P, smiles)
    assert r["n_flagged"] == 0 and r["n_exempt"] == 1


@pytest.mark.parametrize("smiles", [_ZN_TREN, _ZN_BIS_EN])
def test_d10_tripodal_or_non_n2o2_chelates_built_planar_are_still_flagged(smiles):
    from rdkit import Chem
    mol = Chem.MolFromSmiles(smiles)
    zn = next(a.GetIdx() for a in mol.GetAtoms() if a.GetSymbol() == "Zn")
    assert DCP.dcount_state(mol, zn) == (2, 10)
    assert DCP.d10_plane_imposed(mol, zn) is None
    syms, P = _mixed_frame("Zn", ["N"] * 4, "sp4", 2.0)
    r = DCP.analyze_dcount_poly(syms, P, smiles)
    assert r["n_flagged"] == 1 and r["n_exempt"] == 0


def test_a_monodentate_donor_is_never_exempted():
    # ZnCl2(NH3)2 has the right element count for nothing and no chelate: flagged planar
    from rdkit import Chem
    mol = Chem.MolFromSmiles("Cl[Zn](Cl)(N)N")
    assert DCP.d10_plane_imposed(mol, 1) is None


def test_the_exemption_is_only_for_d10():
    # a d8 Pd(salen) built tetrahedral is still a d8 built tetrahedral: flagged
    smi = "C1=CC=C2C(=C1)C=[N+]3CC[N+]4=CC5=CC=CC=C5O[Pd-2]34O2"
    syms, P = _mixed_frame("Pd", ["N", "N", "O", "O"], "td4", 2.0)
    assert flagged(syms, P, smi)

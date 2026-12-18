"""The WEDDELL2 W2 d-count / polyhedron-CLASS detector, on hand-built examples.

WEDDELL does not test the polyhedron against the d-electron count, so a d8 Pt(II)
center built tetrahedral passed with no hard finding and the clean share of
four-coordinate d8 / d10 molecules was overstated (paper 1, weakness W2).  The
detector (``dcount_polyhedron``) closes that hole: from the SMILES (metal, formal
charges -> oxidation state -> d-electron count) and the frame (tau4 / shape of a
four-coordinate center) it flags a square-planar-expected center (d8 of Pd(II),
Pt(II), Au(III), Rh(I), Ir(I)) built TETRAHEDRAL and a tetrahedral-expected d10
center (Zn(II), Cd(II), Hg(II), Cu(I), Ag(I)) built SQUARE PLANAR.  First-row
Ni(II) and anything ambiguous are NOT flagged.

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

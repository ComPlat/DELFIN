"""WEDDELL2_FALSEALARM2: the judge does not call a real structure broken for a reading it got wrong.

On 2117 crystal structures the judge gave 15.2 % a hard finding.  Most of that is the input's
doing (the structure file lacks atoms or hydrogens of its SMILES) and stays reported.  The rest
were readings of the judge, each replaced by a general rule behind ONE switch that is off by
default (delfin/weddell/detectors/falsealarm2.py):

* which rings must be flat is read from the SMILES on any atom order (a saturated ring without
  its hydrogens is not an aromatic ring);
* a carbon with three substituents (alkylidene) is not an sp3 donor;
* a two-coordinate oxygen is bent near 109.5 degrees, whatever its conjugation label;
* ligand rings are the rings of the graph without the metal; partial eta coordination and rings
  of more than six atoms carry no planarity demand;
* a carbon ring is a decoordinated eta-ring only if the SMILES binds such a ring to a metal;
* a mapping that does not realise the SMILES bonds is no mapping.

Every case below is hand-built or RDKit-embedded: no crystal data.  For each rule the test
shows the verdict CHANGING with the switch on (the switch has a reader on the public path,
``run_full`` and ``judge_xyz``), the verdict being UNCHANGED with the switch off or unset, and
the judge NOT going blind: the genuine defect next to each false alarm is still found.
"""
from __future__ import annotations

import math
import os
import sys
from pathlib import Path

import numpy as np
import pytest

pytest.importorskip("rdkit")
from rdkit import Chem  # noqa: E402
from rdkit.Chem import AllChem  # noqa: E402

from delfin.weddell.detectors import falsealarm2 as FA2  # noqa: E402
from delfin.weddell.detectors.full_verdict import run_full  # noqa: E402

SWITCH = "WEDDELL2_FALSEALARM2"
REPO = Path(__file__).resolve().parents[1]
BEST = REPO / "delfin/weddell/configs/best_2026_12.env"


@pytest.fixture(autouse=True)
def fa2t_best_judge_without_crystal_data(monkeypatch, tmp_path):
    """The shipped best configuration, no local tables, no crystal folder, the switch unset."""
    monkeypatch.setitem(sys.modules, "ccdc", None)
    for raw in BEST.read_text(encoding="utf-8").splitlines():
        line = raw.strip()
        if line and not line.startswith("#") and "=" in line:
            key, value = line.split("=", 1)
            monkeypatch.setenv(key.strip(), value.strip())
    monkeypatch.setenv("WEDDELL_CALIBRATION_DIR", str(tmp_path / "no_tables"))
    monkeypatch.setenv("WEDDELL_CRYSTAL_DIR", str(tmp_path / "no_crystals"))
    monkeypatch.delenv(SWITCH, raising=False)


def fa2t_hard_findings(syms, P, smiles, monkeypatch, switch):
    if switch is None:
        monkeypatch.delenv(SWITCH, raising=False)
    else:
        monkeypatch.setenv(SWITCH, switch)
    rec = run_full(list(syms), np.asarray(P, float), smiles)
    return sorted((f["type"], tuple(f["atoms"])) for f in rec["findings"] if f["hard"])


def fa2t_kinds(hard):
    return {t for t, _ in hard}


def fa2t_embedded(smiles, seed=7, keep_h=True):
    mol = Chem.AddHs(Chem.MolFromSmiles(smiles))
    assert AllChem.EmbedMolecule(mol, randomSeed=seed) == 0
    AllChem.MMFFOptimizeMolecule(mol, maxIters=2000)
    syms = [a.GetSymbol() for a in mol.GetAtoms()]
    P = np.array(mol.GetConformer().GetPositions(), float)
    if not keep_h:
        keep = [i for i, s in enumerate(syms) if s != "H"]
        syms, P = [syms[i] for i in keep], P[keep]
    return syms, P


def fa2t_carbon_donor(angle_deg, n_h):
    """Mo-C(H_n)-CH3 with the given M-C-C angle in a MoCl5 fragment: n_h = 1 is an alkylidene
    (trigonal carbon), n_h = 2 an alkyl carbon."""
    a = math.radians(angle_deg)
    c1 = np.array((1.90, 0.0, 0.0))
    c2 = c1 + 1.50 * np.array((-math.cos(a), math.sin(a), 0.0))
    atoms = [("Mo", np.zeros(3)), ("C", c1), ("C", c2)]
    if n_h == 1:
        b = math.radians((360.0 - angle_deg) / 2.0)
        atoms.append(("H", c1 + 1.08 * np.array((-math.cos(b), -math.sin(b), 0.0))))
    else:
        atoms += [("H", c1 + np.array((0.35, -0.50, z))) for z in (0.88, -0.88)]
    u = (c2 - c1) / np.linalg.norm(c2 - c1)
    w = np.cross(u, (0.0, 0.0, 1.0))
    w /= np.linalg.norm(w)
    for k in range(3):
        phi = 2.0 * math.pi * k / 3.0
        atoms.append(("H", c2 + 0.36 * u + 1.03 * (math.cos(phi) * w + math.sin(phi) * np.array((0.0, 0.0, 1.0)))))
    atoms += [("Cl", np.array(x, float)) for x in ((0, 2.3, 0), (0, -2.3, 0), (0, 0, 2.3), (0, 0, -2.3), (-2.3, 0, 0))]
    return [s for s, _ in atoms], np.array([p for _, p in atoms], float)


def fa2t_oxime(noh_deg):
    """Acetone oxime with the N-O-H angle set (an X-ray hydrogen is often this far off)."""
    mol = Chem.AddHs(Chem.MolFromSmiles("CC(C)=NO"))
    assert AllChem.EmbedMolecule(mol, randomSeed=7) == 0
    AllChem.MMFFOptimizeMolecule(mol)
    syms = [a.GetSymbol() for a in mol.GetAtoms()]
    P = np.array(mol.GetConformer().GetPositions(), float)
    o = next(a.GetIdx() for a in mol.GetAtoms() if a.GetSymbol() == "O")
    n = next(a.GetIdx() for a in mol.GetAtoms() if a.GetSymbol() == "N")
    h = next(nb.GetIdx() for nb in mol.GetAtomWithIdx(o).GetNeighbors() if nb.GetSymbol() == "H")
    u = (P[n] - P[o]) / np.linalg.norm(P[n] - P[o])
    v = P[h] - P[o]
    v -= u * np.dot(v, u)
    v /= np.linalg.norm(v)
    t = math.radians(noh_deg)
    P[h] = P[o] + 0.96 * (math.cos(t) * u + math.sin(t) * v)
    return syms, P


def fa2t_judge_xyz_hard(text):
    """(n_hard, hard finding types) of the first frame through the public judge (a child process)."""
    from delfin.common import weddell_judge as wj
    rec = wj.judge_xyz(text, "", config="best")
    assert "error" not in rec, rec.get("error")
    frame = rec["frames"][0]
    return frame["n_hard"], {f["type"] for f in frame["findings"] if f.get("hard")}


# ---------------------------------------------------------------------------
# the switch
# ---------------------------------------------------------------------------
def test_the_switch_is_off_by_default_and_not_in_the_shipped_best_judge(monkeypatch):
    monkeypatch.delenv(SWITCH, raising=False)
    assert FA2.fa2_on() is False
    monkeypatch.setenv(SWITCH, "0")
    assert FA2.fa2_on() is False
    monkeypatch.setenv(SWITCH, "1")
    assert FA2.fa2_on() is True
    assert SWITCH not in BEST.read_text(encoding="utf-8")


# ---------------------------------------------------------------------------
# a saturated ring without hydrogens, atoms not in SMILES order (every crystal)
# ---------------------------------------------------------------------------
def test_a_saturated_ring_without_its_hydrogens_is_not_a_puckered_aromatic_ring(monkeypatch):
    syms, P = fa2t_embedded("C1CCCCC1", keep_h=False)
    perm = [3, 0, 5, 1, 4, 2]
    syms, P = [syms[i] for i in perm], P[perm]
    unset = fa2t_hard_findings(syms, P, "C1CCCCC1", monkeypatch, None)
    off = fa2t_hard_findings(syms, P, "C1CCCCC1", monkeypatch, "0")
    on = fa2t_hard_findings(syms, P, "C1CCCCC1", monkeypatch, "1")
    assert off == unset                                   # off is the judge as shipped
    assert "core_planar" in fa2t_kinds(off)               # the chair read as an aromatic ring
    assert "smiles_hyb-angle" in fa2t_kinds(off)          # angles read through a map that realises no bond
    assert on == []                                       # the verdict changes: the chair is sound


def test_a_truly_puckered_aromatic_ring_is_still_found_on_any_atom_order(monkeypatch):
    syms, P = fa2t_embedded("c1ccccc1")
    ring = [i for i, s in enumerate(syms) if s == "C"]
    centre = P[ring].mean(0)
    normal = np.linalg.svd(P[ring] - centre)[2][2]
    for n, i in enumerate(ring):
        P[i] += normal * (0.35 if n % 2 == 0 else -0.35)
    perm = list(range(len(syms)))[::-1]
    syms, P = [syms[i] for i in perm], P[perm]
    on = fa2t_hard_findings(syms, P, "c1ccccc1", monkeypatch, "1")
    assert {"core_planar", "smiles_aromatic-nonplanar"} <= fa2t_kinds(on)


# ---------------------------------------------------------------------------
# a carbon with three substituents is not an sp3 donor
# ---------------------------------------------------------------------------
def test_an_alkylidene_carbon_is_not_a_linearised_sp3_donor(monkeypatch):
    syms, P = fa2t_carbon_donor(140.0, n_h=1)
    off = fa2t_hard_findings(syms, P, None, monkeypatch, "0")
    on = fa2t_hard_findings(syms, P, None, monkeypatch, "1")
    assert "core_sp3donor" in fa2t_kinds(off)
    assert "core_sp3donor" not in fa2t_kinds(on)
    assert len(on) < len(off)


def test_a_linearised_alkyl_donor_is_still_found(monkeypatch):
    syms, P = fa2t_carbon_donor(170.0, n_h=2)
    assert "core_sp3donor" in fa2t_kinds(fa2t_hard_findings(syms, P, None, monkeypatch, "0"))
    assert "core_sp3donor" in fa2t_kinds(fa2t_hard_findings(syms, P, None, monkeypatch, "1"))


# ---------------------------------------------------------------------------
# a hydroxyl oxygen is bent near 109.5 degrees
# ---------------------------------------------------------------------------
def test_an_oxime_hydroxyl_at_93_degrees_is_not_27_degrees_off(monkeypatch):
    syms, P = fa2t_oxime(93.0)
    off = fa2t_hard_findings(syms, P, "CC(C)=NO", monkeypatch, "0")
    on = fa2t_hard_findings(syms, P, "CC(C)=NO", monkeypatch, "1")
    assert "smiles_xh-angle" in fa2t_kinds(off)           # judged against 120 degrees
    assert on == []                                       # 16.5 degrees from 109.5: sound


def test_a_hydroxyl_hydrogen_folded_to_60_degrees_is_still_found(monkeypatch):
    syms, P = fa2t_oxime(60.0)
    assert "smiles_xh-angle" in fa2t_kinds(fa2t_hard_findings(syms, P, "CC(C)=NO", monkeypatch, "1"))


# ---------------------------------------------------------------------------
# the readings themselves
# ---------------------------------------------------------------------------
ARENE_CR = "[O+]#[C][Cr]12345([C]#[O+])([C]#[O+])<-[CH]6=[CH]->1[CH]->2=[CH]->3[CH]->4=[CH]->56"   # (benzene)Cr(CO)3
DIENE_FE = "[O+]#[C][Fe]123([C]#[O+])([C]#[O+])<-[CH]4=[CH]->1[CH]->2=[CH]->3CC4"                   # (cyclohexadiene)Fe(CO)3


def test_ligand_rings_are_the_rings_without_the_metal():
    m = Chem.MolFromSmiles(ARENE_CR)
    rings = FA2.fa2_organic_rings(m)
    carbons = {a.GetIdx() for a in m.GetAtoms() if a.GetSymbol() == "C" and a.GetTotalNumHs() == 1}
    assert carbons in rings                               # the arene ring itself, not six metal triangles
    assert not any(any(m.GetAtomWithIdx(i).GetSymbol() == "Cr" for i in r) for r in rings)
    # the metal over the face of a fully bound ring is no fourth sigma substituent ...
    assert all(FA2.fa2_sigma_connectivity(m.GetAtomWithIdx(i), rings) == 3 for i in carbons)
    # ... an eta-2 olefin carbon keeps it
    m2 = Chem.MolFromSmiles("[Cl][Pt-2]1([Cl])<-[CH2]=[CH2]->1")
    c = next(a for a in m2.GetAtoms() if a.GetSymbol() == "C")
    assert FA2.fa2_sigma_connectivity(c, FA2.fa2_organic_rings(m2)) == 4


def test_partial_eta_coordination_and_large_rings_carry_no_planarity_demand():
    m6 = Chem.MolFromSmiles(ARENE_CR)
    arene = next(r for r in FA2.fa2_organic_rings(m6) if len(r) == 6)
    assert FA2.fa2_partial_hapto(m6, arene) is False       # eta-6: flat
    assert FA2.fa2_ring_planarity_judged(m6, arene) is True
    m4 = Chem.MolFromSmiles(DIENE_FE)
    ring = next(r for r in FA2.fa2_organic_rings(m4) if len(r) == 6)
    assert FA2.fa2_partial_hapto(m4, ring) is True         # eta-4 of a six-ring: folded
    assert FA2.fa2_ring_planarity_judged(m4, ring) is False
    aryl = Chem.MolFromSmiles("[Cl][Pd-2]([Cl])([c]1ccccc1)[N+]1=CC=CC=C1")
    for r in FA2.fa2_organic_rings(aryl):
        assert FA2.fa2_partial_hapto(aryl, r) is False     # sigma aryl and pyridine: one atom each
    seven = Chem.MolFromSmiles("c1ccc2c(c1)C=Cc1ccccc1N2")
    azepine = next(r for r in FA2.fa2_organic_rings(seven) if len(r) == 7)
    assert FA2.fa2_ring_planarity_judged(seven, azepine) is False


def test_a_ring_the_smiles_does_not_bind_to_a_metal_is_no_decoordinated_eta_ring():
    assert FA2.fa2_eta_ring_sizes("[Cl][Cu-2]([Cl])([N+](C1CC1)=CC)[N+](C1CC1)=CC") == set()   # cyclopropyl
    assert FA2.fa2_eta_ring_sizes(ARENE_CR) == {6}
    assert FA2.fa2_eta_ring_sizes(DIENE_FE) == {4, 6}                                            # the run and its ring
    assert FA2.fa2_eta_ring_sizes("[Cl][Pt-2]1([Cl])<-[CH2]=[CH2]->1") == {2}                   # an olefin
    assert FA2.fa2_eta_ring_sizes("not a smiles") is None


def test_a_carbon_with_three_substituents_and_a_hydroxyl_oxygen():
    m = Chem.MolFromSmiles("CC(C)(C)[CH-][Mo+2]([Cl])([Cl])[Cl]")
    alkylidene = next(a for a in m.GetAtoms() if a.GetFormalCharge() == -1)
    assert FA2.fa2_three_substituent_carbon(alkylidene) is True
    assert not any(FA2.fa2_three_substituent_carbon(a) for a in m.GetAtoms() if a.GetIdx() != alkylidene.GetIdx())
    ox = Chem.MolFromSmiles("CC(C)=NO")
    assert FA2.fa2_bent_oxygen(next(a for a in ox.GetAtoms() if a.GetSymbol() == "O")) is True
    aqua = Chem.MolFromSmiles("[OH2+][Zn-2]([Cl])[Cl]")
    assert FA2.fa2_bent_oxygen(next(a for a in aqua.GetAtoms() if a.GetSymbol() == "O")) is False


def test_the_kinds_of_flat_ring_come_from_the_smiles():
    assert FA2.fa2_flat_ring_kinds("C1CCNCC1") == set()                         # piperidine: none
    assert FA2.fa2_flat_ring_kinds("c1ccncc1C1CCCCC1") == {("C", "C", "C", "C", "C", "N")}
    assert FA2.fa2_flat_ring_kinds("not a smiles") is None


# ---------------------------------------------------------------------------
# the public path: judge_xyz in a child process
# ---------------------------------------------------------------------------
def test_judge_xyz_changes_its_verdict_with_the_switch(monkeypatch):
    syms, P = fa2t_carbon_donor(140.0, n_h=1)
    text = f"{len(syms)}\nalkylidene\n" + "".join(
        f"{s} {x:.6f} {y:.6f} {z:.6f}\n" for s, (x, y, z) in zip(syms, P))
    monkeypatch.delenv(SWITCH, raising=False)
    n_off, t_off = fa2t_judge_xyz_hard(text)
    monkeypatch.setenv(SWITCH, "1")
    n_on, t_on = fa2t_judge_xyz_hard(text)
    assert "core_sp3donor" in t_off
    assert "core_sp3donor" not in t_on
    assert n_on < n_off
    assert os.environ.get(SWITCH) == "1"


# ---------------------------------------------------------------------------
# the free lone pair of a coordinated oxygen and the donor's own 1,3 neighbour
# ---------------------------------------------------------------------------
def fa2t_flat_ether_donor(occupant):
    """Zn-O(C)(C) with a nearly planar, unsymmetric oxygen (C-O-C 125, C-O-Zn 135 and 100 degrees), plus
    one more carbon: '13' = bonded to the second carbon (a 1,3 neighbour of O, 2.45 A away), 'free' = a
    carbon bonded to nothing, 2.85 A from O.  Both sit inside the cone of the free lone pair."""
    rad = math.radians
    o = np.zeros(3)
    c1 = 1.43 * np.array((math.cos(rad(125.0)), math.sin(rad(125.0)), 0.0))
    c2 = np.array((1.45, 0.0, 0.0))
    zn = 2.10 * np.array((math.cos(rad(-135.0)), math.sin(rad(-135.0)), 0.0))
    x = (2.45 * np.array((math.cos(rad(-30.0)), math.sin(rad(-30.0)), 0.0)) if occupant == "13"
         else 2.85 * np.array((math.cos(rad(-45.0)), math.sin(rad(-45.0)), 0.0)))
    return ["Zn", "O", "C", "C", "C"], [tuple(p) for p in (zn, o, c1, c2, x)]


def test_a_1_3_neighbour_does_not_occupy_the_free_lone_pair_but_a_foreign_atom_does(monkeypatch):
    from delfin.weddell.detectors import find_sp3_carbon_donor_geometry as G
    syms, coords = fa2t_flat_ether_donor("13")
    monkeypatch.setenv(SWITCH, "0")
    assert G._lone_pair_occupied(coords, syms, 0, 1) is not None     # the shipped reading: a clash
    monkeypatch.setenv(SWITCH, "1")
    assert G._lone_pair_occupied(coords, syms, 0, 1) is None         # set by the bond angle at the carbon
    syms, coords = fa2t_flat_ether_donor("free")
    found = G._lone_pair_occupied(coords, syms, 0, 1)
    assert found is not None and found["X_idx"] == 4                 # a foreign atom in the cone: still found

"""WEDDELL2_FALSEALARM2: the judge does not call a real structure broken for a reading it got wrong.

On 2117 crystal structures the judge gave 15.2 % a hard finding.  Most of that is the input's
doing (the structure file lacks atoms or hydrogens of its SMILES) and stays reported.  The rest
were readings of the judge, each replaced by a general rule behind ONE switch that is off by
default (delfin/weddell/detectors/falsealarm2.py):

* which rings must be flat is read from the SMILES on any atom order (a saturated ring without
  its hydrogens is not an aromatic ring);
* a carbon with three substituents (alkylidene) is not an sp3 donor;
* a two-coordinate oxygen is bent near 109.5 degrees, whatever its conjugation label;
* ligand rings are the rings of the graph without the metal; partial eta coordination and
  macrocycles (more than eight atoms) carry no planarity demand; a ring of sp2 atoms is flat;
* a carbon group is a decoordinated eta-ring only if the SMILES bonds one of its carbons to a metal;
* an X-O-H angle is judged against the band of real crystals for its class (alcohol, phenol,
  acid, other), measured on license-free COD structures (FA2_HYDROXYL_BAND);
* atoms that are twins of the bare graph -- the two oxygens of an acid, a bound ring and its
  free twin -- are told apart by their hydrogens and metal contacts, so the verdict does not
  depend on the atom order of the frame;
* a mapping that realises the SMILES bonds is preferred to one that does not.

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
    """The shipped best configuration with its shipped tables, no crystal folder, the switch unset."""
    monkeypatch.setitem(sys.modules, "ccdc", None)
    for raw in BEST.read_text(encoding="utf-8").splitlines():
        line = raw.strip()
        if line and not line.startswith("#") and "=" in line:
            key, value = line.split("=", 1)
            monkeypatch.setenv(key.strip(), value.strip())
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


def fa2t_judge_xyz_hard(text, config="paper_2026"):
    """(n_hard, hard finding types) of the first frame through the public judge (a child process).
    paper_2026 leaves the switch to the environment; best_2026_12 sets it."""
    from delfin.common import weddell_judge as wj
    rec = wj.judge_xyz(text, "", config=config)
    assert "error" not in rec, rec.get("error")
    frame = rec["frames"][0]
    return frame["n_hard"], {f["type"] for f in frame["findings"] if f.get("hard")}


# ---------------------------------------------------------------------------
# the switch
# ---------------------------------------------------------------------------
def test_the_switch_is_off_by_default_and_on_in_the_shipped_best_judge(monkeypatch):
    monkeypatch.delenv(SWITCH, raising=False)
    assert FA2.fa2_on() is False
    monkeypatch.setenv(SWITCH, "0")
    assert FA2.fa2_on() is False
    monkeypatch.setenv(SWITCH, "1")
    assert FA2.fa2_on() is True
    assert f"{SWITCH}=1" in BEST.read_text(encoding="utf-8").splitlines()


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


def test_partial_eta_coordination_and_macrocycles_carry_no_planarity_demand():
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
    assert FA2.fa2_ring_planarity_judged(seven, azepine) is False     # a seven-ring with a lone-pair atom: a boat
    assert FA2.fa2_ring_planarity_judged(seven, range(FA2.FA2_MACROCYCLE_MIN)) is False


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
    monkeypatch.delenv(SWITCH, raising=False)
    assert fa2t_judge_xyz_hard(text, config="best") == (n_on, t_on)   # the best judge carries it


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


# ---------------------------------------------------------------------------
# rework after independent review (23.12.2026): the switch must not make the judge blind
# ---------------------------------------------------------------------------
def fa2t_puckered(smiles, size, keep_order=True, d=0.30):
    """RDKit-embedded molecule with its ring of `size` atoms displaced alternately +-d along the ring
    normal (substituents carried along); optionally in a shuffled atom order."""
    mol = Chem.AddHs(Chem.MolFromSmiles(smiles))
    assert AllChem.EmbedMolecule(mol, randomSeed=11) == 0
    AllChem.UFFOptimizeMolecule(mol, maxIters=2000)
    syms = [a.GetSymbol() for a in mol.GetAtoms()]
    P = np.array(mol.GetConformer().GetPositions(), float)
    ring = next(r for r in mol.GetRingInfo().AtomRings() if len(r) == size)
    normal = np.linalg.svd(P[list(ring)] - P[list(ring)].mean(0))[2][2]
    for k, i in enumerate(ring):
        shift = (d if k % 2 == 0 else -d) * normal
        P[i] += shift
        for nb in mol.GetAtomWithIdx(i).GetNeighbors():
            if nb.GetDegree() == 1:
                P[nb.GetIdx()] += shift
    if not keep_order:
        perm = np.random.default_rng(5).permutation(len(syms))
        syms, P = [syms[i] for i in perm], P[perm]
    return syms, P


def test_a_puckered_seven_ring_aromatic_is_still_found_and_a_macrocycle_is_not_held_flat(monkeypatch):
    syms, P = fa2t_puckered("c1cc[cH+]ccc1", 7)                       # tropylium, RMS 0.3 A
    assert "smiles_aromatic-nonplanar" in fa2t_kinds(fa2t_hard_findings(syms, P, "c1cc[cH+]ccc1", monkeypatch, "0"))
    assert "smiles_aromatic-nonplanar" in fa2t_kinds(fa2t_hard_findings(syms, P, "c1cc[cH+]ccc1", monkeypatch, "1"))
    ring18 = "c1ccccccccccccccccc1"                                    # an 18-ring: not flat because it is drawn aromatic
    syms, P = fa2t_embedded(ring18, seed=11)
    assert "smiles_aromatic-nonplanar" in fa2t_kinds(fa2t_hard_findings(syms, P, ring18, monkeypatch, "0"))
    assert "smiles_aromatic-nonplanar" not in fa2t_kinds(fa2t_hard_findings(syms, P, ring18, monkeypatch, "1"))
    m = Chem.MolFromSmiles("c1cc[cH+]ccc1")
    assert FA2.fa2_ring_planarity_judged(m, range(7)) is True
    assert FA2.fa2_ring_planarity_judged(Chem.MolFromSmiles(ring18), range(18)) is False


def test_without_a_verified_mapping_the_shipped_fallback_mapping_still_judges(monkeypatch):
    """A frame the graph match cannot map (broken bonds) must not silence the SMILES geometry checks:
    the judge falls back to the mapping it uses with the switch off."""
    syms, P = fa2t_puckered("c1ccccc1", 6, keep_order=False)
    off = fa2t_hard_findings(syms, P, "c1ccccc1", monkeypatch, "0")
    assert "smiles_aromatic-nonplanar" in fa2t_kinds(off)
    monkeypatch.setattr(FA2, "fa2_ring_map", lambda *a, **k: None)     # as on a frame with broken bonds
    on = fa2t_hard_findings(syms, P, "c1ccccc1", monkeypatch, "1")
    assert {t for t in fa2t_kinds(off) if t.startswith("smiles_")} <= fa2t_kinds(on)


def fa2t_detached_arene(height):
    """(benzene)Cr(CO)3 in the atom order of ARENE_CR, the arene `height` A above the metal."""
    atoms = []
    co = [(math.sin(math.radians(125.0)) * math.cos(a), math.sin(math.radians(125.0)) * math.sin(a),
           math.cos(math.radians(125.0))) for a in (0.0, 2.0944, 4.1888)]
    atoms += [("O", 2.99 * np.array(co[0])), ("C", 1.84 * np.array(co[0])), ("Cr", np.zeros(3))]
    for u in co[1:]:
        atoms += [("C", 1.84 * np.array(u)), ("O", 2.99 * np.array(u))]
    ring = [np.array((1.40 * math.cos(k * math.pi / 3.0), 1.40 * math.sin(k * math.pi / 3.0), height)) for k in range(6)]
    atoms += [("C", p) for p in ring]
    atoms += [("H", np.array((p[0] * 2.48 / 1.40, p[1] * 2.48 / 1.40, height))) for p in ring]
    return [s for s, _ in atoms], np.array([p for _, p in atoms], float)


def test_a_detached_eta_ring_stays_hard_and_a_ring_the_smiles_never_bound_does_not(monkeypatch):
    from delfin.weddell.detectors import find_hapto_integrity as HI
    from delfin.weddell.detectors import full_verdict as FV
    syms, P = fa2t_detached_arene(3.3)
    part = [7, 8, 9]                                                   # three carbons of the eta-6 ring

    def fa2t_finder(_atoms):
        return {"rings": [{"is_clean": False, "ring_idxs": list(part), "metal_idx": 2, "metal_sym": "Cr",
                           "flags": ["decoordinated"], "centroid_dist": 3.3}]}
    monkeypatch.setattr(HI, "analyze_frame", fa2t_finder)
    for switch in ("0", "1"):
        monkeypatch.setenv(SWITCH, switch)
        found = FV.adapt_hapto_integrity(syms, P, ARENE_CR)
        assert [f["type"] for f in found] == ["hapto_decoord"], switch   # every SMILES-bonded M-C is broken: detached
    # the reading itself: a group is a possible eta group only if the SMILES bonds one of its carbons to a metal
    m = Chem.MolFromSmiles(ARENE_CR)
    assert FA2.fa2_group_has_metal_bound_carbon(m, [7, 8, 9]) is True
    assert FA2.fa2_group_has_metal_bound_carbon(m, [1, 3]) is True     # carbonyl carbons are bound too
    cp = Chem.MolFromSmiles("[Cl][Cu-2]([Cl])([N+](C1CC1)=CC)[N+](C1CC1)=CC")
    ring3 = [a.GetIdx() for a in cp.GetAtoms() if a.IsInRingSize(3)][:3]
    assert FA2.fa2_group_has_metal_bound_carbon(cp, ring3) is False    # cyclopropyl on an N donor
    # a SMILES without any M-C bond: no mapping needed, no ring can have left the metal
    monkeypatch.setenv(SWITCH, "1")
    assert FV.adapt_hapto_integrity(syms, P, "[Cl][Cu-2]([Cl])([N+](C1CC1)=CC)[N+](C1CC1)=CC") == []
    monkeypatch.setenv(SWITCH, "0")
    assert len(FV.adapt_hapto_integrity(syms, P, "[Cl][Cu-2]([Cl])([N+](C1CC1)=CC)[N+](C1CC1)=CC")) == 1


def test_a_ring_of_sp2_atoms_is_flat_even_when_it_is_neither_aromatic_nor_all_double_bonded(monkeypatch):
    smi = "O=C1C=CC(=O)N1"                                             # maleimide: the N carries no double bond
    syms, P = fa2t_puckered(smi, 5)
    assert "core_planar" not in fa2t_kinds(fa2t_hard_findings(syms, P, smi, monkeypatch, "0"))   # shipped: not read as flat
    assert "core_planar" in fa2t_kinds(fa2t_hard_findings(syms, P, smi, monkeypatch, "1"))
    syms, P = fa2t_puckered(smi, 5, keep_order=False)                  # any atom order
    assert "core_planar" in fa2t_kinds(fa2t_hard_findings(syms, P, smi, monkeypatch, "1"))
    syms, P = fa2t_embedded(smi, seed=11)                              # the flat molecule is sound
    assert fa2t_hard_findings(syms, P, smi, monkeypatch, "1") == []
    assert FA2.fa2_flat_ring_kinds(smi) == {("C", "C", "C", "C", "N")}
    assert FA2.fa2_flat_ring_kinds("C1CCC(=O)NC1") == set()            # a lactam with sp3 carbons: not flat


def fa2t_anisole(coc_deg):
    from rdkit.Chem import rdMolTransforms as T
    mol = Chem.AddHs(Chem.MolFromSmiles("COc1ccccc1"))
    assert AllChem.EmbedMolecule(mol, randomSeed=7) == 0
    AllChem.MMFFOptimizeMolecule(mol)
    conf = mol.GetConformer()
    T.SetDihedralDeg(conf, 0, 1, 2, 3, 90.0)                           # methyl out of the ring plane: no contact
    T.SetAngleDeg(conf, 0, 1, 2, coc_deg)
    return [a.GetSymbol() for a in mol.GetAtoms()], np.array(conf.GetPositions(), float)


def test_an_aryl_ether_oxygen_is_judged_near_117_degrees_and_a_hydroxyl_near_109(monkeypatch):
    m = Chem.MolFromSmiles("COc1ccccc1")
    assert FA2.fa2_bent_oxygen_angle(m.GetAtomWithIdx(1)) == 117.0     # C(sp3)-O-C(aryl)
    assert FA2.fa2_bent_oxygen_angle(Chem.MolFromSmiles("CC(=O)OC").GetAtomWithIdx(3)) == 117.0   # ester
    assert FA2.fa2_bent_oxygen_angle(Chem.MolFromSmiles("CC(C)=NO").GetAtomWithIdx(4)) == 109.5   # hydroxyl
    assert FA2.fa2_bent_oxygen_angle(Chem.MolFromSmiles("COC").GetAtomWithIdx(1)) == 109.5        # dialkyl ether
    syms, P = fa2t_anisole(117.0)
    assert fa2t_hard_findings(syms, P, "COc1ccccc1", monkeypatch, "1") == []
    syms, P = fa2t_anisole(90.0)                                       # crushed: 27 degrees off 117
    assert "smiles_hyb-angle" in fa2t_kinds(fa2t_hard_findings(syms, P, "COc1ccccc1", monkeypatch, "0"))
    assert "smiles_hyb-angle" in fa2t_kinds(fa2t_hard_findings(syms, P, "COc1ccccc1", monkeypatch, "1"))


def test_second_review_step_heteroatom_seven_rings_folding_sp2_rings_and_twin_rings():
    # a seven-ring with heteroatoms that a valence model draws aromatic is a twisted biaryl, not a flat ring
    phosphepine = Chem.MolFromSmiles("CP1Oc2ccccc2-c2ccccc2O1")
    seven = next(r for r in FA2.fa2_organic_rings(phosphepine) if len(r) == 7)
    assert FA2.fa2_ring_planarity_judged(phosphepine, seven) is False
    azulene = Chem.MolFromSmiles("c1ccc2cccc2cc1")
    assert all(FA2.fa2_ring_planarity_judged(azulene, r) for r in FA2.fa2_organic_rings(azulene))
    # a six-ring of sp2 atoms with 4n pi electrons folds (phenoxazine: 8); with 6 it is flat
    assert ("C", "C", "C", "C", "N", "O") not in FA2.fa2_flat_ring_kinds("c1ccc2c(c1)Nc1ccccc1O2")
    assert ("C", "C", "C", "C", "N", "N") not in FA2.fa2_flat_ring_kinds("CN1c2ccccc2N(C)c2ccccc12")
    assert ("C", "C", "C", "N", "N") in FA2.fa2_flat_ring_kinds("CN1C=CN(C)C1=S")        # imidazole-2-thione
    acridone = Chem.MolFromSmiles("O=C1c2ccccc2Nc2ccccc12")
    middle = next(r for r in FA2.fa2_organic_rings(acridone) if any(acridone.GetAtomWithIdx(i).GetSymbol() == "N" for i in r))
    assert FA2.fa2_ring_is_4n(acridone, middle) is False and FA2.fa2_ring_is_flat(acridone, sorted(middle), set()) is True
    assert ("C", "C", "C", "C", "S", "S") not in FA2.fa2_flat_ring_kinds("c1ccc2c(c1)Sc1ccccc1S2")
    # the free phenyl of a biphenyl whose other ring is eta-6 bound is the bound ring's twin once the
    # metal bonds are gone: a detached ring mapped onto it must not be read as never bound
    twin = Chem.MolFromSmiles(
        "[O+]#[C][Cr]12345([C]#[O+])([C]#[O+])<-[CH]6=[CH]->1[CH]->2=[CH]->3[CH]->4=[C]->56C1=CC=CC=C1")
    free = [a.GetIdx() for a in twin.GetAtoms() if a.GetSymbol() == "C" and a.GetIsAromatic()
            and not any(nb.GetSymbol() == "Cr" for nb in a.GetNeighbors())]
    assert len(free) == 6 and FA2.fa2_group_has_metal_bound_carbon(twin, free) is True
    methyl = Chem.MolFromSmiles(
        "[O+]#[C][Cr]12345([C]#[O+])([C]#[O+])<-[CH]6=[CH]->1[CH]->2=[CH]->3[CH]->4=[C]->56C1CC1")
    ring3 = [a.GetIdx() for a in methyl.GetAtoms() if a.IsInRingSize(3) and a.GetSymbol() == "C"
             and not any(nb.GetSymbol() == "Cr" for nb in a.GetNeighbors())]
    assert FA2.fa2_group_has_metal_bound_carbon(methyl, ring3[-2:]) is False   # cyclopropyl CH2: no twin of a bound carbon


# ---------------------------------------------------------------------------
# hydroxyl rework (24.12.2026): the X-O-H band comes from COD crystal structures, and which
# oxygen carries the hydrogen does not depend on the atom order of the frame
# ---------------------------------------------------------------------------
def fa2t_hydroxyl(smiles, xoh_deg, seed=7):
    """The molecule with the X-O-H angle of its (first) hydroxyl set in the X-O-H plane."""
    mol = Chem.AddHs(Chem.MolFromSmiles(smiles))
    assert AllChem.EmbedMolecule(mol, randomSeed=seed) == 0
    AllChem.MMFFOptimizeMolecule(mol, maxIters=2000)
    syms = [a.GetSymbol() for a in mol.GetAtoms()]
    P = np.array(mol.GetConformer().GetPositions(), float)
    o = next(a for a in mol.GetAtoms() if a.GetSymbol() == "O" and a.GetTotalNumHs(includeNeighbors=True) == 1)
    x = next(nb.GetIdx() for nb in o.GetNeighbors() if nb.GetSymbol() != "H")
    h = next(nb.GetIdx() for nb in o.GetNeighbors() if nb.GetSymbol() == "H")
    oi = o.GetIdx()
    u = (P[x] - P[oi]) / np.linalg.norm(P[x] - P[oi])
    v = P[h] - P[oi]
    v -= u * np.dot(v, u)
    v /= np.linalg.norm(v)
    t = math.radians(xoh_deg)
    P[h] = P[oi] + 0.84 * (math.cos(t) * u + math.sin(t) * v)       # an X-ray O-H length
    return syms, P


def fa2t_crystal_orders(syms, smiles, n=12, seed=11):
    """Atom orders that are NOT the SMILES order (heavy-atom element sequence changed), as a
    crystal file has them: the judge must reach every one through its graph mapping."""
    ref = [a.GetSymbol() for a in Chem.MolFromSmiles(smiles).GetAtoms()]
    rng = np.random.default_rng(seed)
    out = []
    while len(out) < n:
        perm = rng.permutation(len(syms))
        if [syms[i] for i in perm if syms[i] != "H"] != ref:
            out.append(perm)
    return out


@pytest.mark.parametrize("smiles", ["CC(=O)O", "OC(=O)c1ccccc1"])
def test_a_folded_acid_hydroxyl_is_found_on_every_atom_order(monkeypatch, smiles):
    # the two oxygens of a carboxylic acid are twins in the heavy-atom graph: the graph match alone
    # puts the SMILES hydroxyl on either of them, depending on the atom order
    syms, P = fa2t_hydroxyl(smiles, 60.0)
    for perm in fa2t_crystal_orders(syms, smiles):
        on = fa2t_hard_findings([syms[i] for i in perm], P[perm], smiles, monkeypatch, "1")
        assert "smiles_xh-angle" in fa2t_kinds(on), perm.tolist()


@pytest.mark.parametrize("smiles", ["CC(=O)O", "OC(=O)c1ccccc1", "Oc1ccccc1"])
def test_a_sound_hydroxyl_gives_the_same_verdict_on_every_atom_order(monkeypatch, smiles):
    syms, P = fa2t_hydroxyl(smiles, 112.0)
    verdicts = {tuple(fa2t_hard_findings([syms[i] for i in perm], P[perm], smiles, monkeypatch, "1"))
                for perm in fa2t_crystal_orders(syms, smiles)}
    assert verdicts == {()}


def test_the_mapping_puts_the_hydrogen_on_the_hydroxyl_oxygen_on_every_atom_order(monkeypatch):
    monkeypatch.setenv(SWITCH, "1")
    smiles = "OC(=O)c1ccccc1"
    m = Chem.MolFromSmiles(smiles)
    oh = next(a.GetIdx() for a in m.GetAtoms() if a.GetSymbol() == "O" and a.GetTotalNumHs() == 1)
    syms, P = fa2t_hydroxyl(smiles, 112.0)
    for perm in fa2t_crystal_orders(syms, smiles):
        s, Q = [syms[i] for i in perm], P[perm]
        mp = FA2.fa2_ring_map(s, Q, smiles, m)
        assert mp is not None
        assert FA2.fa2_frame_h_count(s, Q)[mp[oh]] == 1, perm.tolist()


def test_the_hydroxyl_band_is_the_cod_band_of_its_class(monkeypatch):
    assert FA2.fa2_hydroxyl_class(Chem.MolFromSmiles("CCO").GetAtomWithIdx(2)) == "alcohol"
    assert FA2.fa2_hydroxyl_class(Chem.MolFromSmiles("Oc1ccccc1").GetAtomWithIdx(0)) == "phenol"
    assert FA2.fa2_hydroxyl_class(Chem.MolFromSmiles("CC(=O)O").GetAtomWithIdx(3)) == "acid"
    assert FA2.fa2_hydroxyl_class(Chem.MolFromSmiles("CC(C)=NO").GetAtomWithIdx(4)) == "other"
    assert FA2.fa2_hydroxyl_class(Chem.MolFromSmiles("COC").GetAtomWithIdx(1)) is None        # ether
    assert FA2.fa2_hydroxyl_class(Chem.MolFromSmiles("O").GetAtomWithIdx(0)) is None          # water
    for lo, hi in FA2.FA2_HYDROXYL_BAND.values():
        assert 80.0 < lo < 109.5 < hi < 170.0


def test_a_phenol_hydrogen_at_136_degrees_is_inside_the_crystal_band(monkeypatch):
    # an X-ray hydroxyl hydrogen at 136 degrees: inside the COD phenol band (94.4 ... 147.1), and the
    # paper's judge (120 +- 25) did not flag it either -- the switch adds no crystal alarm here
    syms, P = fa2t_hydroxyl("Oc1ccccc1", 136.0)
    perm = fa2t_crystal_orders(syms, "Oc1ccccc1", n=1)[0]
    s, Q = [syms[i] for i in perm], P[perm]
    assert "smiles_xh-angle" not in fa2t_kinds(fa2t_hard_findings(s, Q, "Oc1ccccc1", monkeypatch, "0"))
    assert "smiles_xh-angle" not in fa2t_kinds(fa2t_hard_findings(s, Q, "Oc1ccccc1", monkeypatch, "1"))
    for deg in (80.0, 155.0):                                  # outside the band: still found
        syms, P = fa2t_hydroxyl("Oc1ccccc1", deg)
        s, Q = [syms[i] for i in perm], P[perm]
        assert "smiles_xh-angle" in fa2t_kinds(fa2t_hard_findings(s, Q, "Oc1ccccc1", monkeypatch, "1")), deg


def test_a_twin_mapping_is_moved_onto_the_atoms_the_smiles_binds_to_the_metal(monkeypatch):
    # acetate on Pd: without the metal the two oxygens are twins; a mapping that puts the bound
    # SMILES oxygen on the free frame oxygen (what the ligand map does on some atom orders) is moved
    # back onto the oxygen that touches the metal
    smiles = "CC(=O)O[Pd](Cl)(Cl)Cl"
    m = Chem.MolFromSmiles(smiles)
    syms = ["C", "C", "O", "O", "Pd", "Cl", "Cl", "Cl"]
    P = np.array([(0.0, 0.0, 0.0), (1.50, 0.0, 0.0), (2.20, 1.10, 0.0), (2.20, -1.10, 0.0),
                  (4.10, -1.60, 0.0), (4.10, -3.90, 0.0), (6.40, -1.60, 0.0), (4.10, 0.70, 1.20)])
    right = {i: i for i in range(8)}
    wrong = dict(right)
    wrong[2], wrong[3] = 3, 2
    assert FA2.fa2_twin_resolved(syms, P, m, right) == right
    assert FA2.fa2_twin_resolved(syms, P, m, wrong)[3] == 3

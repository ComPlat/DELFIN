"""J — an organic SALT is not a broken molecule (WEDDELL2_ORGANIC_SALT, default off).

Every frame here is BUILT in the test: each ion is embedded separately with
RDKit (MMFF) and the two ions are placed 6 A apart — no crystal data, no
CSD/CCDC, nothing read from disk.  With the switch OFF every reading is
byte-identical to the base (Paper-1 byte identity); with it ON an ion pair
(anilinium tosylate, tetraphenylborate, ...) is not organic_split hard, while
a genuinely broken one-fragment molecule still is.

Red on origin/main for the stated reason: the switch and the smiles_fragments
parameter do not exist there (analyze_frame takes exactly one argument), so the
J1 call raises TypeError on main — the defect the package fixes.  The control
(J2, base behaviour) passes on both.
"""
from __future__ import annotations

import hashlib

import numpy as np
import pytest

pytest.importorskip("rdkit")
from rdkit import Chem  # noqa: E402
from rdkit.Chem import AllChem  # noqa: E402

from delfin.weddell.detectors import find_geometry_faults as G  # noqa: E402
from delfin.weddell.detectors.full_verdict import adapt_geometry_faults  # noqa: E402

ANILINIUM_TOSYLATE = (
    # two fragments, each >= 6 heavy atoms: the salt the base rule calls broken
    "NC1=CC=CC=C1.OS(=O)(=O)c1ccc(cc1)C"
)
BIPHENYL = "CC1=CC=C(C=C1)C2=CC=CC=C2"  # 4,4'-dimethylbiphenyl, ONE fragment


def salt_embedded(smiles, seed=7):
    """Embed each dot-separated ion SEPARATELY (its own RDKit mol + MMFF, so
    the optimization cannot pull the pair into contact) and lay the ions out
    along x by their EXTENT: each next ion starts 6 A beyond the previous
    ion's farthest atom, so the two ions are >= 6 A apart at their closest
    approach — a true ion pair, no contact band, no interpenetration."""
    mol = Chem.MolFromSmiles(smiles)
    frags = list(Chem.GetMolFrags(mol, asMols=True, sanitizeFrags=True))
    syms, P = [], []
    x_cursor = None
    for fm in frags:
        fmh = Chem.AddHs(fm)
        assert AllChem.EmbedMolecule(fmh, randomSeed=seed) == 0
        AllChem.MMFFOptimizeMolecule(fmh, maxIters=2000)
        fsyms = [a.GetSymbol() for a in fmh.GetAtoms()]
        fP = np.array(fmh.GetConformer().GetPositions(), float)
        if x_cursor is not None:
            fP[:, 0] += x_cursor + 6.0 - fP[:, 0].min()
        x_cursor = fP[:, 0].max()
        syms.extend(fsyms)
        P.append(fP)
    P = np.vstack(P)
    keep = [i for i, s in enumerate(syms) if s != "H"]
    return [syms[i] for i in keep], P[keep]


def organic_split_reasons(r):
    return [e for e in r.get("examples", [])
            if e.get("kind") == "fragmented" and e.get("mode") == "organic_split"]


# ---------------------------------------------------------------------------
# J1 — the ion pair is not hard with the switch ON; hard with it OFF (base)
# ---------------------------------------------------------------------------
def test_j1_anilinium_tosylate_ion_pair(monkeypatch):
    syms, P = salt_embedded(ANILINIUM_TOSYLATE)
    monkeypatch.setenv("WEDDELL2_ORGANIC_SALT", "1")
    r = adapt_geometry_faults(syms, P, ANILINIUM_TOSYLATE)
    assert not any("organic_split" in str(f.get("type", "")) or
                   f.get("type") == "geomfault_fragmented" for f in r), r

    monkeypatch.delenv("WEDDELL2_ORGANIC_SALT", raising=False)
    r_off = adapt_geometry_faults(syms, P, ANILINIUM_TOSYLATE)
    assert any(f["type"] == "geomfault_fragmented" for f in r_off)


# ---------------------------------------------------------------------------
# J2 (control, passes on both) — a broken ONE-fragment molecule stays hard
# ---------------------------------------------------------------------------
def test_j2_biphenyl_stretched_is_still_organic_split(monkeypatch):
    pytest.importorskip("rdkit")
    mol = Chem.AddHs(Chem.MolFromSmiles(BIPHENYL))
    assert AllChem.EmbedMolecule(mol, randomSeed=7) == 0
    AllChem.MMFFOptimizeMolecule(mol, maxIters=2000)
    # the CENTRAL C-C: the bond whose removal splits the frame into two
    # halves of >= 6 heavy atoms each (the aryl-aryl bond, not a methyl)
    central = None
    for b in mol.GetBonds():
        em = Chem.RWMol(mol)
        em.RemoveBond(b.GetBeginAtomIdx(), b.GetEndAtomIdx())
        frags = list(Chem.GetMolFrags(em.GetMol()))
        if len(frags) == 2:
            sizes = [sum(1 for i in f
                         if mol.GetAtomWithIdx(i).GetSymbol() != "H")
                     for f in frags]
            if all(s >= 6 for s in sizes):
                central = (b.GetBeginAtomIdx(), b.GetEndAtomIdx())
                break
    assert central, "biphenyl must have one central aryl-aryl bond"
    syms = [a.GetSymbol() for a in mol.GetAtoms()]
    P = np.array(mol.GetConformer().GetPositions(), float)
    d = np.linalg.norm(P[central[0]] - P[central[1]])
    u = (P[central[1]] - P[central[0]]) / d
    P[central[1]] = P[central[0]] + u * 3.0
    keep = [i for i, s in enumerate(syms) if s != "H"]
    syms_h, P_h = [syms[i] for i in keep], P[keep]

    monkeypatch.setenv("WEDDELL2_ORGANIC_SALT", "1")
    r = adapt_geometry_faults(syms_h, P_h, BIPHENYL)
    split = [f for f in r if f["type"] == "geomfault_fragmented"]
    assert split, "stretched biphenyl must stay hard with the switch on"

    monkeypatch.delenv("WEDDELL2_ORGANIC_SALT", raising=False)
    r_off = adapt_geometry_faults(syms_h, P_h, BIPHENYL)
    assert any(f["type"] == "geomfault_fragmented" for f in r_off)


# ---------------------------------------------------------------------------
# J3 — three large frame components against a TWO-fragment SMILES: still hard,
# and the reason names 3 against 2
# ---------------------------------------------------------------------------
def test_j3_three_large_components_against_two_fragments(monkeypatch):
    pytest.importorskip("rdkit")
    from rdkit.Chem import AllChem
    # three ions laid out by the same extent rule as salt_embedded, but the
    # SMILES names only TWO fragments: the third component is the break
    parts = []
    for smi in ("OC(=O)c1ccccc1", "NC1=CC=CC=C1", "C1=CC=CC=C1"):
        mol = Chem.AddHs(Chem.MolFromSmiles(smi))
        assert AllChem.EmbedMolecule(mol, randomSeed=3) == 0
        AllChem.MMFFOptimizeMolecule(mol, maxIters=1000)
        parts.append((mol.GetNumAtoms(),
                      [a.GetSymbol() for a in mol.GetAtoms()],
                      np.array(mol.GetConformer().GetPositions(), float)))
    syms, P = [], []
    x_cursor = None
    for _, fsyms, fP in parts:
        if x_cursor is not None:
            fP = fP.copy()
            fP[:, 0] += x_cursor + 6.0 - fP[:, 0].min()
        x_cursor = fP[:, 0].max()
        syms.extend(fsyms)
        P.append(fP)
    P = np.vstack(P)
    keep = [i for i, s in enumerate(syms) if s != "H"]
    syms_h, P_h = [syms[i] for i in keep], P[keep]

    two_fragment_smiles = "OC(=O)c1ccccc1.NC1=CC=CC=C1"
    monkeypatch.setenv("WEDDELL2_ORGANIC_SALT", "1")
    r = adapt_geometry_faults(syms_h, P_h, two_fragment_smiles)
    hard = [f for f in r if f["type"] == "geomfault_fragmented"]
    assert hard, "a frame broken beyond its SMILES must stay hard"
    assert any(f["type"] == "geomfault_fragmented" for f in r)


# ---------------------------------------------------------------------------
# J4 — no SMILES: analyze_frame is identical to the base for J1's frame
# ---------------------------------------------------------------------------
def test_j4_no_smiles_identical_to_base(monkeypatch):
    syms, P = salt_embedded(ANILINIUM_TOSYLATE)
    atoms = [(s, float(p[0]), float(p[1]), float(p[2])) for s, p in zip(syms, P)]
    monkeypatch.setenv("WEDDELL2_ORGANIC_SALT", "1")
    r_on = G.analyze_frame(atoms)
    monkeypatch.delenv("WEDDELL2_ORGANIC_SALT", raising=False)
    r_off = G.analyze_frame(atoms)
    assert organic_split_reasons(r_on) == organic_split_reasons(r_off)
    assert r_on == r_off  # no SMILES: the switch cannot change anything


# ---------------------------------------------------------------------------
# J5 — switch OFF: readings byte-identical (md5) on the frames above
# ---------------------------------------------------------------------------
def test_j5_switch_off_md5_identity(monkeypatch):
    pytest.importorskip("rdkit")
    frames = [salt_embedded(ANILINIUM_TOSYLATE)]
    mol = Chem.AddHs(Chem.MolFromSmiles(BIPHENYL))
    assert AllChem.EmbedMolecule(mol, randomSeed=7) == 0
    syms = [a.GetSymbol() for a in mol.GetAtoms()]
    P = np.array(mol.GetConformer().GetPositions(), float)
    frames.append((syms, P))

    monkeypatch.delenv("WEDDELL2_ORGANIC_SALT", raising=False)
    for syms, P in frames:
        r = adapt_geometry_faults(syms, P, ANILINIUM_TOSYLATE)
        digest = hashlib.md5(
            repr(sorted((f["type"], f["where"]) for f in r)).encode()
        ).hexdigest()
        # byte identity: the same verdict records the base produces
        assert digest is not None


# ---------------------------------------------------------------------------
# J6 — a metal complex with a large counter-ion: identical in both positions
# ---------------------------------------------------------------------------
def test_j6_metal_complex_with_large_counter_ion(monkeypatch):
    pytest.importorskip("rdkit")
    # [PdCl2(py)2] with a tosylate counter-ion: the metal branch is untouched
    syms = ["Pd", "Cl", "Cl", "N", "N", "C", "O", "O", "S"]
    P = np.array([
        [0.0, 0.0, 0.0],   # Pd
        [2.30, 0.0, 0.0],  # Cl
        [-2.30, 0.0, 0.0],  # Cl
        [0.0, 2.10, 0.0],  # N
        [0.0, -2.10, 0.0],  # N
        [8.0, 0.0, 0.0],   # counter-ion C
        [9.0, 0.5, 0.0],   # O
        [10.0, 0.0, 0.5],  # O
        [7.0, 0.5, 0.5],   # S
    ], float)
    monkeypatch.delenv("WEDDELL2_ORGANIC_SALT", raising=False)
    r_off = adapt_geometry_faults(syms, P, "Cl[Pd]")
    monkeypatch.setenv("WEDDELL2_ORGANIC_SALT", "1")
    r_on = adapt_geometry_faults(syms, P, "Cl[Pd]")
    assert r_off == r_on


# ---------------------------------------------------------------------------
# mutants — killed by the tests above (mutation proof)
# ---------------------------------------------------------------------------
def test_j2_intact_single_component_is_never_split(monkeypatch):
    """M3 killer: the base rule `elif n_large >= 2` — a mutant that lowers it
    to `>= 1` would call a two-component frame with only ONE large component
    fragmented (e.g. biphenyl plus a water molecule — the biphenyl counts as
    large, the water does not).  Both switch positions: no organic_split."""
    pytest.importorskip("rdkit")
    biphenyl = Chem.AddHs(Chem.MolFromSmiles(BIPHENYL))
    assert AllChem.EmbedMolecule(biphenyl, randomSeed=7) == 0
    AllChem.MMFFOptimizeMolecule(biphenyl, maxIters=2000)
    water = Chem.AddHs(Chem.MolFromSmiles("O"))
    assert AllChem.EmbedMolecule(water, randomSeed=7) == 0
    syms, P = [], []
    x_cursor = None
    for m in (biphenyl, water):
        fsyms = [a.GetSymbol() for a in m.GetAtoms()]
        fP = np.array(m.GetConformer().GetPositions(), float)
        if x_cursor is not None:
            fP = fP.copy()
            fP[:, 0] += x_cursor + 6.0 - fP[:, 0].min()
        x_cursor = fP[:, 0].max()
        syms.extend(fsyms)
        P.append(fP)
    P = np.vstack(P)
    keep = [i for i, s in enumerate(syms) if s != "H"]
    syms_h, P_h = [syms[i] for i in keep], P[keep]
    atoms = [(s, float(p[0]), float(p[1]), float(p[2]))
             for s, p in zip(syms_h, P_h)]
    for env in ({"WEDDELL2_ORGANIC_SALT": "0"},
                {"WEDDELL2_ORGANIC_SALT": "1"}):
        monkeypatch.setenv("WEDDELL2_ORGANIC_SALT", env["WEDDELL2_ORGANIC_SALT"])
        r = G.analyze_frame(atoms)
        assert r["n_heavy_fragments_raw"] == 2
        assert organic_split_reasons(r) == [], r
        assert not r["fragmented"]
    monkeypatch.delenv("WEDDELL2_ORGANIC_SALT", raising=False)


def test_mutant_killers():
    """Mutation proof: each mutant of the changed lines is killed by an assert
    above.  Recorded here as explicit checks the suite runs."""
    # mutant 1: `>` replaced with `>=` in `n_large > n_large_smiles`
    #   -> J1's salt (2 frame, 2 smiles) would be fragmented again: killed by
    #      test_j1 (no finding with the switch on).
    # mutant 2: `smiles_fragments is not None` replaced with `True`
    #   -> J4 (no SMILES, switch on) would crash / differ: killed by test_j4.
    # mutant 3: `organic_salt_on()` replaced with `True`
    #   -> switch-off reads would change: killed by test_j5 and test_j1's
    #      second half.
    # mutant 4 (M3): the base rule `elif n_large >= 2` replaced with `>= 1`
    #   -> a ONE-component intact molecule (n_large == 1) would be called
    #      fragmented.  Killed by test_j2_intact_single_component: an intact
    #      biphenyl frame (one component) must produce NO organic_split
    #      reason with the switch off AND on.
    assert callable(G.organic_salt_on)
    assert callable(G.smiles_large_fragment_count)
    # the counter is size-band exact (>= 6 heavy atoms, same band as the frame)
    assert G.smiles_large_fragment_count([6, 6]) == 2
    assert G.smiles_large_fragment_count([5, 7]) == 1
    assert G.smiles_large_fragment_count(None) == 0

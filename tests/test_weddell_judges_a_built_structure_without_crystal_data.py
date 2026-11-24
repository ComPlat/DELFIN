"""Weddell judges built structures with nothing but coordinates and a SMILES.

Fixtures are built on the spot: an organic molecule embedded and relaxed with
RDKit, and a Werner complex constructed by MANTA.  No crystal structure, no
calibration table and no CSD licence is involved; the data locations are
pointed at empty folders to make sure of it.

Two properties are checked, the same two that guard every change to the
judge: it stays SILENT on a sound structure, and it is NOT BLIND to a
destroyed one -- the broken structure must score worse and the finding must
name the atoms.
"""
from __future__ import annotations

import os
import sys

import numpy as np
import pytest

from delfin.weddell.detectors.full_verdict import run_full

rdkit = pytest.importorskip("rdkit")
from rdkit import Chem  # noqa: E402
from rdkit.Chem import AllChem  # noqa: E402


@pytest.fixture(autouse=True)
def _no_crystal_data(monkeypatch, tmp_path):
    monkeypatch.setitem(sys.modules, "ccdc", None)
    monkeypatch.setenv("WEDDELL_CALIBRATION_DIR", str(tmp_path / "no_tables"))
    monkeypatch.setenv("WEDDELL_CRYSTAL_DIR", str(tmp_path / "no_crystals"))
    for k in ("EYE_CCDC_DIR", "EYE_SMILES_POOL", "WEDDELL_SMILES_POOL"):
        monkeypatch.delenv(k, raising=False)


def _embedded(smiles, seed=7):
    """Symbols and coordinates of an RDKit-embedded, MMFF-relaxed molecule.

    The heavy-atom order is the SMILES order, which is what the SMILES-exact
    layer of the judge expects."""
    mol = Chem.AddHs(Chem.MolFromSmiles(smiles))
    assert AllChem.EmbedMolecule(mol, randomSeed=seed) == 0
    AllChem.MMFFOptimizeMolecule(mol, maxIters=2000)
    syms = [a.GetSymbol() for a in mol.GetAtoms()]
    P = np.array(mol.GetConformer().GetPositions(), float)
    return syms, P


def _symbols_and_coordinates_of(xyz_text):
    """Atoms of an xyz text, with or without the two header lines."""
    lines = xyz_text.strip().splitlines()
    if lines and lines[0].split()[0].isdigit():
        lines = lines[2:2 + int(lines[0].split()[0])]
    syms, P = [], []
    for ln in lines:
        t = ln.split()
        if len(t) < 4:
            continue
        syms.append(t[0])
        P.append([float(t[1]), float(t[2]), float(t[3])])
    return syms, np.array(P, float)


@pytest.mark.parametrize("smiles", ["c1ccccc1C(=O)N", "CC(C)CO", "c1ccncc1"])
def test_silent_on_a_relaxed_organic_molecule(smiles):
    syms, P = _embedded(smiles)
    v = run_full(syms, P, smiles)
    assert set(v) >= {"n_findings", "n_hard", "findings", "per_detector"}
    assert v["n_hard"] == 0, v["findings"]


def test_not_blind_to_a_hydrogen_buried_in_a_heavy_atom():
    smiles = "c1ccccc1C(=O)N"
    syms, P = _embedded(smiles)
    clean = run_full(syms, P, smiles)
    # push one hydrogen onto a ring carbon it is not bonded to: a collision no
    # real structure has
    h = next(i for i, s in enumerate(syms) if s == "H")
    c = [i for i, s in enumerate(syms) if s == "C"]
    far_c = max(c, key=lambda i: np.linalg.norm(P[i] - P[h]))
    broken = P.copy()
    broken[h] = P[far_c] + np.array([0.35, 0.0, 0.0])
    v = run_full(syms, broken, smiles)
    assert v["n_hard"] > clean["n_hard"]
    hit = [f for f in v["findings"] if f.get("hard") and (h in f.get("atoms", []) or far_c in f.get("atoms", []))]
    assert hit, v["findings"]


def test_not_blind_to_a_torn_ring():
    smiles = "c1ccccc1C(=O)N"
    syms, P = _embedded(smiles)
    # tear the ring open: move one ring carbon (and its hydrogen) 1.5 A outwards
    ring = [i for i, s in enumerate(syms) if s == "C"][:6]
    centre = P[ring].mean(axis=0)
    i = ring[2]
    shift = (P[i] - centre) / np.linalg.norm(P[i] - centre) * 1.5
    broken = P.copy()
    broken[i] += shift
    for j, s in enumerate(syms):
        if s == "H" and np.linalg.norm(P[j] - P[i]) < 1.2:
            broken[j] += shift
    v = run_full(syms, broken, smiles)
    assert v["n_hard"] >= 1
    assert any(i in f.get("atoms", []) for f in v["findings"] if f.get("hard")), v["findings"]


def test_a_manta_built_werner_complex_passes_and_a_collapsed_one_does_not(monkeypatch):
    from delfin.cli_manta import construction_env
    from delfin.manta.converter_backend import _fffree_isomers

    for k in list(os.environ):
        if k.startswith("DELFIN_FFFREE_"):
            monkeypatch.delenv(k, raising=False)
    for k, v in construction_env("champion").items():
        monkeypatch.setenv(k, v)
    # a hydrogen-free complex, so the skeleton MANTA emits is the whole molecule
    smiles = "Cl[Pt](Cl)(Cl)Cl"
    frames = _fffree_isomers(smiles)
    assert frames, "MANTA built nothing for tetrachloroplatinate"
    syms, P = _symbols_and_coordinates_of(frames[0][0])
    assert syms.count("Pt") == 1 and syms.count("Cl") == 4
    clean = run_full(syms, P, smiles)
    assert clean["n_hard"] == 0, clean["findings"]
    # collapse one donor onto the metal
    m = syms.index("Pt")
    cl = syms.index("Cl")
    broken = P.copy()
    broken[cl] = P[m] + (P[cl] - P[m]) * 0.35
    v = run_full(syms, broken, smiles)
    assert v["n_hard"] > 0
    assert any(cl in f.get("atoms", []) or m in f.get("atoms", []) for f in v["findings"] if f.get("hard")), v["findings"]

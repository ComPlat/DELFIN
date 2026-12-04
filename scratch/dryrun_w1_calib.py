#!/usr/bin/env python
"""Dry-run the W1 calibration script on a SYNTHETIC crystal pool (no real crystal data):
RDKit-embedded organics + a hand-built Ni(N-donor)4, written as <id>.xyz + a SMILES pool file.
Verifies: flag rate ~0 on clean structures, sensitivity (one 0.35 A typical-bond shortening per
structure) ~100 %, and a deliberately crushed structure is counted.  Run from the worktree root
(PYTHONPATH set)."""
from __future__ import annotations

import os
import sys
import tempfile

import numpy as np

sys.path.insert(0, os.path.abspath(os.path.join(os.path.dirname(__file__), "..")))

from rdkit import Chem  # noqa: E402
from rdkit.Chem import AllChem  # noqa: E402

from delfin.weddell.tools.calibration import calibrate_short_bond_w1 as CAL  # noqa: E402
from delfin.weddell.detectors import too_short_bond_w1 as W1  # noqa: E402


def embed_xyz(smiles, seed=11):
    mol = Chem.AddHs(Chem.MolFromSmiles(smiles))
    assert AllChem.EmbedMolecule(mol, randomSeed=seed) == 0
    AllChem.MMFFOptimizeMolecule(mol, maxIters=2000)
    syms = [a.GetSymbol() for a in mol.GetAtoms()]
    P = np.array(mol.GetConformer().GetPositions(), float)
    return syms, P


def write_xyz(path, syms, P):
    with open(path, "w") as fh:
        fh.write(f"{len(syms)}\nW1 synthetic crystal\n")
        for i, s in enumerate(syms):
            fh.write(f"{s:<2s} {P[i][0]:15.8f} {P[i][1]:15.8f} {P[i][2]:15.8f}\n")


def main():
    pool = os.path.join(tempfile.mkdtemp(prefix="w1calib_"), "crystals")
    os.makedirs(pool)
    entries = []

    # clean organics (the typical bonds the task names)
    for i, smi in enumerate(["c1ccncc1", "CCO", "c1ccccc1C(=O)N", "CC(=O)O"]):
        syms, P = embed_xyz(smi)
        write_xyz(os.path.join(pool, f"org{i}.xyz"), syms, P)
        entries.append((f"org{i}", smi))

    # clean Ni(N)4 at the shipped median
    mu = W1.ml_median("Ni", "N", "sigma")
    dirs = np.array([[1, 1, 1], [1, -1, -1], [-1, 1, -1], [-1, -1, 1]], float)
    dirs /= np.linalg.norm(dirs, axis=1, keepdims=True)
    syms = ["Ni"] + ["N"] * 4
    P = np.zeros((5, 3))
    for k in range(4):
        P[1 + k] = dirs[k] * mu
    write_xyz(os.path.join(pool, "ni0.xyz"), syms, P)
    entries.append(("ni0", "[Ni](N)(N)(N)(N)"))

    # one deliberately crushed C-C (an injected defect): the flag rate must count it
    syms, P = embed_xyz("CCO")
    c = [i for i, s in enumerate(syms) if s == "C"]
    d0 = float(np.linalg.norm(P[c[0]] - P[c[1]]))
    u = (P[c[1]] - P[c[0]]) / d0
    P[c[1]] = P[c[0]] + u * (d0 - 0.35)
    write_xyz(os.path.join(pool, "org_crushed.xyz"), syms, P)
    entries.append(("org_crushed", "CCO"))

    pool_file = os.path.join(os.path.dirname(pool), "pool.txt")
    with open(pool_file, "w") as fh:
        for k, v in entries:
            fh.write(f"{k}|{v}\n")

    sys.argv = ["calibrate_short_bond_w1.py", pool, "--smiles-pool", pool_file]
    CAL.main()


if __name__ == "__main__":
    main()

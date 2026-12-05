#!/usr/bin/env python
"""W1b dry-run: the EXTENDED W1 calibration script on a SYNTHETIC pool (no real crystal data).
Exercises the new split: organic false alarms vs M-L false alarms, and the SEPARATE organic /
M-L sensitivity denominators (every metal crystal contributes an M-L case, hit and miss).
Run from the worktree root (PYTHONPATH set)."""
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


def w1b_embed_xyz(smiles, seed=11):
    mol = Chem.AddHs(Chem.MolFromSmiles(smiles))
    assert AllChem.EmbedMolecule(mol, randomSeed=seed) == 0
    AllChem.MMFFOptimizeMolecule(mol, maxIters=2000)
    syms = [a.GetSymbol() for a in mol.GetAtoms()]
    P = np.array(mol.GetConformer().GetPositions(), float)
    return syms, P


def w1b_write_xyz(path, syms, P):
    with open(path, "w") as fh:
        fh.write(f"{len(syms)}\nW1b synthetic crystal\n")
        for i, s in enumerate(syms):
            fh.write(f"{s:<2s} {P[i][0]:15.8f} {P[i][1]:15.8f} {P[i][2]:15.8f}\n")


def ml_centre(metal, donor, n, dist):
    """A hand-built (metal)(donor)n, heavy order metal-first (the identity map)."""
    dirs = np.array([[1, 1, 1], [1, -1, -1], [-1, 1, -1], [-1, -1, 1]], float)
    dirs /= np.linalg.norm(dirs, axis=1, keepdims=True)
    syms = [metal] + [donor] * n
    P = np.zeros((n + 1, 3))
    for k in range(n):
        P[1 + k] = dirs[k] * dist
    return syms, P


def main():
    pool = os.path.join(tempfile.mkdtemp(prefix="w1bcalib_"), "crystals")
    os.makedirs(pool)
    entries = []

    # clean organics (the typical bonds the task names) -> organic sensitivity cases, all hit
    for i, smi in enumerate(["c1ccncc1", "CCO", "c1ccccc1C(=O)N", "CC(=O)O"]):
        syms, P = w1b_embed_xyz(smi)
        w1b_write_xyz(os.path.join(pool, f"org{i}.xyz"), syms, P)
        entries.append((f"org{i}", smi))

    # one deliberately crushed C-C (an injected organic defect) -> counted as an ORGANIC false alarm
    syms, P = w1b_embed_xyz("CCO")
    c = [i for i, s in enumerate(syms) if s == "C"]
    d0 = float(np.linalg.norm(P[c[0]] - P[c[1]]))
    u = (P[c[1]] - P[c[0]]) / d0
    P[c[1]] = P[c[0]] + u * (d0 - 0.35)
    w1b_write_xyz(os.path.join(pool, "org_crushed.xyz"), syms, P)
    entries.append(("org_crushed", "CCO"))

    # clean Ni(N)4 at the shipped median -> M-L sensitivity case that MISSES (wide sigma band:
    # a 0.35 A shortening of the median is still a real crystal bond; the documented exception)
    mu = W1.ml_median("Ni", "N", "sigma")
    syms, P = ml_centre("Ni", "N", 4, mu)
    w1b_write_xyz(os.path.join(pool, "ni0.xyz"), syms, P)
    entries.append(("ni0", "[Ni](N)(N)(N)(N)"))

    # Ni(N)4 slightly inside the band -> the 0.35 A M-L shortening lands below the floor: a HIT
    syms, P = ml_centre("Ni", "N", 4, 1.80)
    w1b_write_xyz(os.path.join(pool, "ni1.xyz"), syms, P)
    entries.append(("ni1", "[Ni](N)(N)(N)(N)"))

    # Fe(C)2 at the shipped median -> an M-L sensitivity case that MISSES (wide M-C band)
    fmu = W1.ml_median("Fe", "C", "sigma")
    syms, P = ml_centre("Fe", "C", 2, fmu)
    w1b_write_xyz(os.path.join(pool, "f1.xyz"), syms, P)
    entries.append(("f1", "[Fe](C)(C)"))

    # an injected M-L defect (all four M-N below the floor) -> counted as an M-L false alarm
    syms, P = ml_centre("Ni", "N", 4, 1.50)
    w1b_write_xyz(os.path.join(pool, "ni2.xyz"), syms, P)
    entries.append(("ni2", "[Ni](N)(N)(N)(N)"))

    pool_file = os.path.join(os.path.dirname(pool), "pool.txt")
    with open(pool_file, "w") as fh:
        for k, v in entries:
            fh.write(f"{k}|{v}\n")

    sys.argv = ["calibrate_short_bond_w1.py", pool, "--smiles-pool", pool_file]
    CAL.main()


if __name__ == "__main__":
    main()

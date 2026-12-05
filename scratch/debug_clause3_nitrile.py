#!/usr/bin/env python
"""Debug the clause-3 nitrile case: why no flag on a 0.810 A C#N bond?

Prints the detector's own report fields -- mapped, n_checked, the bond list with
floors -- plus the shipped band for the pair, so the cause is visible instead of
guessed.  Run from the worktree root (PYTHONPATH set inside).
"""
import os, sys
import numpy as np
sys.path.insert(0, sys.argv[1])
import delfin as _d
assert _d.__file__.startswith(os.path.realpath(sys.argv[1])), _d.__file__
from delfin.weddell.detectors import too_short_bond_w1 as W1
from delfin.weddell.detectors.find_organic_bond_length import organic_bonds_from_smiles

from rdkit import Chem
from rdkit.Chem import AllChem

def embed(smiles, seed=11):
    mol = Chem.AddHs(Chem.MolFromSmiles(smiles))
    ok = AllChem.EmbedMolecule(mol, randomSeed=seed)
    if ok != 0:
        ok = AllChem.EmbedMolecule(mol, useRandomCoords=True, randomSeed=seed)
    AllChem.MMFFOptimizeMolecule(mol, maxIters=2000)
    return [a.GetSymbol() for a in mol.GetAtoms()], np.array(mol.GetConformer().GetPositions(), float)

smi = "CC#N"
syms, P = embed(smi)
n_i = syms.index("N")
c_i = n_i - 1
d0 = float(np.linalg.norm(P[c_i] - P[n_i]))
u = (P[c_i] - P[n_i]) / d0
broken = P.copy()
broken[n_i] = P[n_i] + u * 0.35
print(f"normal C-N distance {d0:.3f}, broken {float(np.linalg.norm(broken[c_i]-broken[n_i])):.3f}")

print("\nbond list from organic_bonds_from_smiles:")
for bd in organic_bonds_from_smiles(smi):
    print("  ", bd)

r = W1.analyze_too_short_bond_w1(syms, broken, smi)
print("\ndetector report on the broken structure:")
print("  mapped:", r["mapped"], "  n_checked:", r["n_checked"])
print("  too_short:", r["too_short"])
print("  ml_systematic:", len(r["ml_systematic"]))

print("\norganic_floor C,N,3 =", W1.organic_floor("C", "N", "3"))
b = W1._org_bands()
print("C|N|3 band (mu, lo, hi, n):", b.get("C|N|3"))
print("band table size:", len(b))

r2 = W1.analyze_too_short_bond_w1(syms, P, smi)
print("\nnormal structure report: mapped", r2["mapped"], "n_checked", r2["n_checked"],
      "flags", len(r2["too_short"]))
print("delfin measured:", _d.__file__)

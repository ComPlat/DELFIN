#!/usr/bin/env python
"""Dump raw merged verdicts for the four clause-3 cases (switch ON), showing
type/sources/types per finding, so the merged entry is visible directly."""
import os, sys
import numpy as np
sys.path.insert(0, sys.argv[1])
import delfin as _d
assert _d.__file__.startswith(os.path.realpath(sys.argv[1])), _d.__file__
assert os.environ.get("WEDDELL2_SHORT_BOND", "0") == "1"
import delfin.weddell.detectors.full_verdict as FV
from delfin.weddell.detectors import too_short_bond_w1 as W1
from rdkit import Chem
from rdkit.Chem import AllChem

def embed(smiles, seed=11):
    mol = Chem.AddHs(Chem.MolFromSmiles(smiles))
    ok = AllChem.EmbedMolecule(mol, randomSeed=seed)
    if ok != 0:
        ok = AllChem.EmbedMolecule(mol, useRandomCoords=True, randomSeed=seed)
    AllChem.MMFFOptimizeMolecule(mol, maxIters=2000)
    return [a.GetSymbol() for a in mol.GetAtoms()], np.array(mol.GetConformer().GetPositions(), float)

def ml4(dist):
    syms = ["Ni"] + ["N"] * 4
    return syms, np.array([[0,0,0]] + [(dist,0,0),(0,dist,0),(0,0,dist),(dist,dist,0)], float)

mu = W1.ml_median("Ni", "N", "sigma")
n_syms, n_P = embed("CC#N")
n_i = n_syms.index("N"); n_j = n_i - 1
ni_syms, ni_P = ml4(mu)
cases = [("nitrile", "CC#N", n_syms, n_P, n_j, n_i),
         ("Ni-N sphere", "[Ni](N)(N)(N)(N)", ni_syms, ni_P, 0, 1)]

for name, smi, syms, P, i, j in cases:
    d = float(np.linalg.norm(P[i]-P[j]))
    u = (P[i]-P[j])/d
    broken = P.copy(); broken[j] = P[j] + u*0.35
    v = FV.run_full(syms, broken, smi)
    print(f"=== {name}: {d:.3f} -> {float(np.linalg.norm(broken[i]-broken[j])):.3f} A")
    print("  per_detector too_short_bond_w1:", v["per_detector"].get("too_short_bond_w1"))
    for f in v["findings"]:
        if set(f.get("atoms", [])) & {i, j} or f["type"].startswith("w1_") \
                or "too_short_bond_w1" in f.get("sources", []):
            print(f"  type={f['type']}  sources={f.get('sources')}  types={f.get('types')}")
            print(f"    sev={f['severity']:.2f} atoms={f.get('atoms')}")
            print(f"    detail={f['detail'][:100]}")
print("delfin measured:", _d.__file__)

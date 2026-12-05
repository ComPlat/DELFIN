#!/usr/bin/env python
"""Where does the nitrile finding go? Detector vs adapter vs run_full, switch ON."""
import os, sys, traceback
import numpy as np
sys.path.insert(0, sys.argv[1])
import delfin as _d
assert _d.__file__.startswith(os.path.realpath(sys.argv[1])), _d.__file__
assert os.environ.get("WEDDELL2_SHORT_BOND", "0") == "1"
import delfin.weddell.detectors.full_verdict as FV
from delfin.weddell.detectors import too_short_bond_w1 as W1

from rdkit import Chem
from rdkit.Chem import AllChem

print("registry entries:", [e[0] for e in FV._REGISTRY][-3:])
print("w1 registered:", "too_short_bond_w1" in [e[0] for e in FV._REGISTRY])

mol = Chem.AddHs(Chem.MolFromSmiles("CC#N"))
ok = AllChem.EmbedMolecule(mol, randomSeed=11)
AllChem.MMFFOptimizeMolecule(mol, maxIters=2000)
syms = [a.GetSymbol() for a in mol.GetAtoms()]
P = np.array(mol.GetConformer().GetPositions(), float)
n_i = syms.index("N"); c_i = n_i - 1
d0 = float(np.linalg.norm(P[c_i] - P[n_i]))
u = (P[c_i] - P[n_i]) / d0
broken = P.copy(); broken[n_i] = P[n_i] + u * 0.35

r = W1.analyze_too_short_bond_w1(syms, broken, "CC#N")
print("detector too_short:", r["too_short"])

# call the adapter DIRECTLY -- what run_full calls
try:
    out = FV.adapt_too_short_bond_w1(list(syms), np.asarray(broken, float), "CC#N")
    print("adapter output:", out)
except Exception:
    traceback.print_exc()

v = FV.run_full(syms, broken, "CC#N")
print("run_full per_detector:", v["per_detector"])
w1f = [f for f in v["findings"] if str(f["type"]).startswith("w1_")]
print("run_full w1 findings:", w1f)
print("delfin measured:", _d.__file__)

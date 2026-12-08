"""W4 probe: the paper-1 false positive on a COMPLETE frame (the real use case).

Embed ethanol (CCO); displace one methyl H to sit next to the CH2 carbon (C1) so that C1 has
3 H within 1.30 A geometrically.  Check:
  * geometric membership (switch off): C1 counted as a 'methyl', violation fires;
  * graph membership (switch on): C1 is a CH2 in the graph -> not counted; C0 lost an H -> not
    counted either; nothing fires.
Also check the displaced H stays clear of C0 and O (no accidental extra H neighbours).

Run from the worktree root:
    PYTHONPATH=. nice -n 15 ~/micromamba/envs/delfin-ci/bin/python scratch/probe_w4_ch2_design.py
"""
from __future__ import annotations
import importlib
import os
import sys
from pathlib import Path

import numpy as np

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO))
os.environ.pop("WEDDELL_METHYL_BY_GRAPH", None)
os.environ.pop("WEDDELL_SMILES_POOL", None)

from rdkit import Chem  # noqa: E402
from rdkit.Chem import AllChem  # noqa: E402
from delfin.weddell.detectors import find_methyl_angle_quality as M  # noqa: E402

SMI = "CCO"
mol = Chem.AddHs(Chem.MolFromSmiles(SMI))
assert AllChem.EmbedMolecule(mol, randomSeed=11) == 0
AllChem.MMFFOptimizeMolecule(mol, maxIters=2000)
syms = [a.GetSymbol() for a in mol.GetAtoms()]
P = np.array(mol.GetConformer().GetPositions(), float)
print("syms:", syms)

# identity heavy order C,C,O (fast path); rdkit idx 0=C(methyl), 1=C(CH2), 2=O
c0, c1, o = 0, 1, 2
h_of_c0 = [j for j, s in enumerate(syms) if s == "H" and np.linalg.norm(P[c0] - P[j]) < 1.30]
h_of_c1 = [j for j, s in enumerate(syms) if s == "H" and np.linalg.norm(P[c1] - P[j]) < 1.30]
print("H of methyl C0:", h_of_c0, " H of CH2 C1:", h_of_c1)

# displace one methyl H (h_of_c0[0]) to 1.1 A along the bisector of C1's two C-H vectors
v1 = P[h_of_c1[0]] - P[c1]
v2 = P[h_of_c1[1]] - P[c1]
bis = (v1 / np.linalg.norm(v1)) + (v2 / np.linalg.norm(v2))
bis /= np.linalg.norm(bis)
h_displaced = h_of_c0[0]
P2 = P.copy()
P2[h_displaced] = P[c1] + 1.1 * bis

d_c0 = np.linalg.norm(P2[h_displaced] - P[c0])
d_o = np.linalg.norm(P2[h_displaced] - P[o])
d_c1 = np.linalg.norm(P2[h_displaced] - P[c1])
print(f"displaced H: d(C1)={d_c1:.2f} d(C0)={d_c0:.2f} d(O)={d_o:.2f}  (must be <1.30 to C1, >1.30 to C0/O)")

def n_h_within(i):
    return sum(1 for j, s in enumerate(syms) if s == "H" and np.linalg.norm(P2[i] - P[j]) < 1.30)

print("H within 1.30 A after displacement: C0:", n_h_within(c0), " C1:", n_h_within(c1))

os.environ.pop("WEDDELL_METHYL_BY_GRAPH", None)
mod_off = importlib.reload(M)
r_off = mod_off.detect_broken_methyls(list(syms), np.asarray(P2, float), smiles=SMI)
print("switch OFF (geometric):", r_off)

os.environ["WEDDELL_METHYL_BY_GRAPH"] = "1"
mod_on = importlib.reload(M)
r_on = mod_on.detect_broken_methyls(list(syms), np.asarray(P2, float), smiles=SMI)
print("switch ON  (graph):    ", r_on)
os.environ.pop("WEDDELL_METHYL_BY_GRAPH", None)

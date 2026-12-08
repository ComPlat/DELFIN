"""W4 probe: RDKit semantics needed by the W4 test design.

Run from the worktree root:
    PYTHONPATH=. nice -n 15 ~/micromamba/envs/delfin-ci/bin/python scratch/probe_w4_test_design.py
"""
from __future__ import annotations
import numpy as np
from rdkit import Chem
from rdkit.Chem import AllChem
from delfin.weddell.detectors.find_ml_bond_length import _structure_mapping

print("=== AddHs on explicit-H SMILES: does it duplicate H? ===")
for smi in ["[H]C([H])([H])C", "C[Ni](N)(N)(N)", "[CH3]C"]:
    mol = Chem.AddHs(Chem.MolFromSmiles(smi))
    syms = [a.GetSymbol() for a in mol.GetAtoms()]
    print(f"  {smi!r}: n={len(syms)} syms={syms}")
    P = np.array(mol.GetConformer().GetPositions()) if mol.GetNumConformers() else None
    if P is None:
        ok = AllChem.EmbedMolecule(mol, randomSeed=11) == 0
        print(f"    embed={ok}")
        P = np.array(mol.GetConformer().GetPositions())
    mp = _structure_mapping(list(syms), np.asarray(P, float), smi, Chem.MolFromSmiles(smi))
    print(f"    mapped={mp is not None}", end="")
    if mp is not None:
        mol2 = Chem.MolFromSmiles(smi)
        ok = all(syms[mp[k]] == mol2.GetAtomWithIdx(k).GetSymbol() for k in range(mol2.GetNumAtoms()) if k in mp)
        print(f" symbols_ok={ok} map={dict(sorted(mp.items()))}")
    else:
        print()

print("\n=== CH3-on-Ni frame: methyl C mapped to frame idx ===")
smi = "C[Ni](N)(N)(N)"
mol = Chem.AddHs(Chem.MolFromSmiles(smi))
assert AllChem.EmbedMolecule(mol, randomSeed=11) == 0
AllChem.MMFFOptimizeMolecule(mol, maxIters=2000)
syms = [a.GetSymbol() for a in mol.GetAtoms()]
P = np.array(mol.GetConformer().GetPositions(), float)
mp = _structure_mapping(list(syms), np.asarray(P, float), smi, Chem.MolFromSmiles(smi))
print(f"  syms={syms}")
print(f"  methyl rdkit idx 0 -> frame {mp.get(0)} (syms[mp[0]]={syms[mp[0]]})")
# methyl H neighbours of the frame methyl C
ci = mp[0]
hs = [j for j, s in enumerate(syms) if s == "H" and np.linalg.norm(P[ci] - P[j]) < 1.30]
print(f"  frame methyl C idx {ci}, its H within 1.30 A: {hs}")

print("\n=== CH2-with-displaced-H frame: geometric methyl, graph says CH2 ===")
# ethanol frame; move one methyl H far away -> the carbon still has 3 H within 1.30? no: 2.
smi = "CCO"
mol = Chem.AddHs(Chem.MolFromSmiles(smi))
assert AllChem.EmbedMolecule(mol, randomSeed=11) == 0
AllChem.MMFFOptimizeMolecule(mol, maxIters=2000)
syms = [a.GetSymbol() for a in mol.GetAtoms()]
P = np.array(mol.GetConformer().GetPositions(), float)
mp = _structure_mapping(list(syms), np.asarray(P, float), smi, Chem.MolFromSmiles(smi))
c0 = mp[0]  # rdkit methyl C
print(f"  syms={syms} methyl C frame idx {c0}")
hs = [j for j, s in enumerate(syms) if s == "H" and np.linalg.norm(P[c0] - P[j]) < 1.30]
print(f"  H of frame methyl within 1.30: {hs}")
# displace ONE methyl H by moving it 1.5 A away from the carbon (keep it near the molecule)
Q = P.copy()
u = (P[hs[0]] - P[c0]) / np.linalg.norm(P[hs[0]] - P[c0])
Q[hs[0]] = P[c0] + u * 2.5
hs2 = [j for j, s in enumerate(syms) if s == "H" and np.linalg.norm(Q[c0] - P[j]) < 1.30]
print(f"  after displacing H {hs[0]}: H within 1.30 of C: {hs2} (geometric methyl gone)")
# and a CH2 that gains a 4th nearby H (displaced H parked near the CH2 carbon):
c1 = mp[1]
hs1 = [j for j, s in enumerate(syms) if s == "H" and np.linalg.norm(Q[c1] - P[j]) < 1.30]
print(f"  H near CH2 carbon {c1} after displacement: {hs1}")

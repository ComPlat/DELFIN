"""W4 probe: RDKit graph-membership semantics + the _structure_mapping machinery.

Throwaway probe for scratch/PR_W4.md; run from the worktree root:
    PYTHONPATH=. nice -n 15 ~/micromamba/envs/delfin-ci/bin/python scratch/probe_w4_graph_semantics.py
"""
from __future__ import annotations
import numpy as np
from rdkit import Chem
from rdkit.Chem import AllChem
from delfin.weddell.detectors.find_ml_bond_length import _structure_mapping

print("=== GetTotalNumHs vs explicit-H neighbours on a handful of SMILES ===")
for smi in ["CC", "CCO", "C[Ni](N)(N)(N)", "[CH3]C", "[H]C([H])([H])C", "CCC", "COC(C)(C)C"]:
    m = Chem.MolFromSmiles(smi)
    if m is None:
        print(f"  {smi!r}: PARSE FAIL")
        continue
    for a in m.GetAtoms():
        nH_nb = sum(1 for nb in a.GetNeighbors() if nb.GetSymbol() == "H")
        nheavy_nb = sum(1 for nb in a.GetNeighbors() if nb.GetSymbol() != "H")
        print(f"  {smi!r} atom {a.GetIdx()} {a.GetSymbol():2s} "
              f"totalHs={a.GetTotalNumHs()} expH_nb={nH_nb} heavy_nb={nheavy_nb} deg={a.GetDegree()}")

print("\n=== _structure_mapping on a clean embed (identity fast-path) ===")


def embed(smi, seed=11):
    mol = Chem.AddHs(Chem.MolFromSmiles(smi))
    assert AllChem.EmbedMolecule(mol, randomSeed=seed) == 0
    AllChem.MMFFOptimizeMolecule(mol, maxIters=2000)
    syms = [a.GetSymbol() for a in mol.GetAtoms()]
    P = np.array(mol.GetConformer().GetPositions(), float)
    return syms, P


for smi in ["CCO", "C[Ni](N)(N)(N)", "COC(C)(C)C"]:
    syms, P = embed(smi)
    mol = Chem.MolFromSmiles(smi)
    mp = _structure_mapping(list(syms), np.asarray(P, float), smi, mol)
    heavy = [i for i, s in enumerate(syms) if s != "H"]
    print(f"  {smi!r}: n_heavy={len(heavy)} mapped={mp is not None}", end="")
    if mp is not None:
        ok = all(syms[mp[k]] == mol.GetAtomWithIdx(k).GetSymbol()
                 for k in range(mol.GetNumAtoms()) if k in mp)
        ident = all(heavy[k] == mp[k] for k in range(mol.GetNumAtoms()))
        print(f"  symbols_ok={ok} identity={ident}")
    else:
        print()

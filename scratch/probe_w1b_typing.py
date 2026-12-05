#!/usr/bin/env python3
"""W1b probe 2: read the provenance markers of the two shipped band tables and test the
RDKit typing of representative SMILES for every flagged class.  Read-only."""
import json

print("=== _org_bond_prior.json header ===")
d = json.load(open("delfin/weddell/calibration/_org_bond_prior.json"))
for k in d:
    if k != "pair":
        print(f"  {k}: {d[k]}")
print("  pair count:", len(d.get("pair", {})))

print("\n=== _ml_prior.json header ===")
d = json.load(open("delfin/weddell/calibration/_ml_prior.json"))
for k in d:
    if k != "pair":
        print(f"  {k}: {d[k]}")
print("  pair count:", len(d.get("pair", {})))

print("\n=== RDKit bond typing of representative SMILES (the detector's own typing path) ===")
from rdkit import Chem
from rdkit import RDLogger
RDLogger.DisableLog("rdApp.*")

CASES = [
    # (label, SMILES, expected chemical reality for the bond of interest)
    ("nitrile (acetonitrile)", "CC#N", "C#N triple, ~1.16 A"),
    ("nitrile (benzonitrile)", "c1ccc(C#N)cc1", "C#N triple"),
    ("benzene C-C (aromatic)", "c1ccccc1", "aromatic C-C, 1.39"),
    ("benzene C-C (Kekule)", "C1=CC=CC=C1", "double in Kekule form"),
    ("amide C-N", "CC(=O)N", "C-N amide, partial double ~1.33"),
    ("pyridine C-N (aromatic)", "c1ccncc1", "aromatic C-N, 1.33-1.41"),
    ("phosphate P-O(-) (monoester)", "O=[P](O)(O)O", "P-O(-) ~1.60, P=O ~1.43"),
    ("phosphate P=O", "O=[P](O)(O)O", "P=O ~1.43-1.48"),
    ("phosphoryl (diester)", "O=[P](OC)(OC)OC", "P-O ~1.61, P=O ~1.43"),
    ("N-N (hydrazine)", "NN", "N-N single, 1.45"),
    ("N-N (azo)", "N=N", "N=N double, 1.25"),
    ("N-N (nitroso amine)", "C[N+](=O)N", "N-N single in nitroxide"),
    ("S-N (sulfoximine)", "C[S](=O)=N", "S-N ~1.54 (partial double)"),
    ("S-N (sulfonamide)", "CCS(=O)(=O)N", "S-N ~1.57-1.61"),
    ("B-C (borane)", "[BH3]C", "B-C single, 1.58"),
    ("B-C (boronate)", "OB(B)C", "B-C ~1.58"),
    ("B-C (cyclopentadienyl B)", "B1C=CC=CC1", "B-C aromatic-ish, 1.55"),
]


def bonds_of(smi):
    m = Chem.MolFromSmiles(smi)
    if m is None:
        return [("UNPARSED",)]
    out = []
    for b in m.GetBonds():
        a1, a2 = b.GetBeginAtom(), b.GetEndAtom()
        bt = b.GetBondType()
        if bt == Chem.BondType.AROMATIC or b.GetIsAromatic():
            order = "ar"
        elif bt == Chem.BondType.TRIPLE:
            order = "3"
        elif bt == Chem.BondType.DOUBLE:
            order = "2"
        else:
            order = "1"
        out.append((a1.GetSymbol(), a2.GetSymbol(), order))
    return out


for label, smi, truth in CASES:
    bs = bonds_of(smi)
    print(f"  {label:<28} {smi:<18} -> {sorted(bs)}")
    print(f"  {'':28} truth: {truth}")

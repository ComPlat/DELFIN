#!/usr/bin/env python
"""Clause 3 probe: hand-built bonds at NORMAL length are not flagged; the SAME bond
shortened by 0.35 A IS flagged (switch ON).

Bond classes: nitrile (C#N), aromatic (ar C-C), phosphoryl (P=O), metal-ligand
(Ni-N sigma, whole-sphere).  Run from the worktree root: the runner sets
PYTHONPATH to the tree under test and asserts delfin.__file__ is under it.
"""
import json
import os
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, ".."))
CI = os.path.expanduser("~/micromamba/envs/delfin-ci/bin/python")

RUNNER = r'''
import json, os, sys
import numpy as np
sys.path.insert(0, sys.argv[1])
import delfin as _d
assert _d.__file__.startswith(os.path.realpath(sys.argv[1])), _d.__file__
import delfin.weddell.detectors.full_verdict as FV
from delfin.weddell.detectors import too_short_bond_w1 as W1
assert os.environ.get("WEDDELL2_SHORT_BOND", "0") == "1"   # switch ON

from rdkit import Chem
from rdkit.Chem import AllChem

def embed(smiles, seed=11):
    mol = Chem.AddHs(Chem.MolFromSmiles(smiles))
    ok = AllChem.EmbedMolecule(mol, randomSeed=seed)
    if ok != 0:
        ok = AllChem.EmbedMolecule(mol, useRandomCoords=True, randomSeed=seed)
        assert ok == 0, smiles
    AllChem.MMFFOptimizeMolecule(mol, maxIters=2000)
    return [a.GetSymbol() for a in mol.GetAtoms()], np.array(mol.GetConformer().GetPositions(), float)

def shorten(syms, P, i, j, shift=0.35):
    """Move atom j 0.35 A toward atom i along the bond."""
    d = float(np.linalg.norm(P[i] - P[j]))
    u = (P[i] - P[j]) / d
    out = P.copy()
    out[j] = P[j] + u * shift
    return out

def ml4(dist):
    """Tetrahedral Ni(N)4 -- every N exactly `dist` from Ni (the test-suite layout;
    a flat square leaves one N at sqrt(2)*dist, a geometry bug, not a detector bug)."""
    dirs = np.array([[1, 1, 1], [1, -1, -1], [-1, 1, -1], [-1, -1, 1]], float)
    dirs /= np.linalg.norm(dirs, axis=1, keepdims=True)
    syms = ["Ni"] + ["N"] * 4
    P = np.zeros((5, 3))
    for k in range(4):
        P[1 + k] = dirs[k] * dist
    return syms, P

def w1(v):
    """W1 findings in a merged verdict: type OR sources/types carry the w1 axis
    (dedup merges a w1 finding with a same-atom always-on finding; the merged
    entry keeps the max-severity type but lists all sources)."""
    out = []
    for f in v["findings"]:
        if str(f.get("type", "")).startswith("w1_"):
            out.append(f)
        elif "too_short_bond_w1" in (f.get("sources") or []) or \
                any(str(t).startswith("w1_") for t in (f.get("types") or [])):
            out.append(f)
    return out

report = []
cases = []

# --- organic: acetonitrile C#N (nitrile) ---
smi = "CC#N"
syms, P = embed(smi)
n_idx = syms.index("N")
c_idx = n_idx - 1                                  # the C the nitrile N is bonded to
cases.append(("nitrile C#N", smi, syms, P, c_idx, n_idx, False))

# --- organic: benzene aromatic C-C ---
smi = "c1ccccc1"
syms, P = embed(smi)
cases.append(("aromatic C-C", smi, syms, P, 0, 1, False))

# --- organic: trimethylphosphine oxide P=O (phosphoryl) ---
smi = "CP(C)(C)=O"
syms, P = embed(smi)
o_idx = syms.index("O")
p_idx = syms.index("P")
cases.append(("phosphoryl P=O", smi, syms, P, p_idx, o_idx, False))

# --- metal-ligand: Ni(N)4 whole sphere -- the M-L 0.35 A defect is a COORDINATED
# shortening of the whole sphere (part b), not a single bond: Ni-N mu-lo = 0.406 A,
# so one median bond shortened 0.35 A is above the floor 1.639 and stays silent BY
# DESIGN (a real bond; the wide-band limitation PR_W1.md documents).
mu = W1.ml_median("Ni", "N", "sigma")
assert mu is not None
syms_ml, P_ml = ml4(mu)
cases.append(("Ni-N sigma sphere", "[Ni](N)(N)(N)(N)", syms_ml, P_ml, 0, 1, True))

for name, smi, syms, P, i, j, whole_sphere in cases:
    r_norm = W1.analyze_too_short_bond_w1(syms, P, smi)
    v_norm = FV.run_full(syms, P, smi)
    n_flags_norm = len(r_norm["too_short"]) + len(r_norm["ml_systematic"])
    w1_norm = w1(v_norm)
    d_norm = float(np.linalg.norm(P[i] - P[j]))

    if whole_sphere:
        # the coordinated defect: EVERY Ni-N shortened by 0.35 A (part b)
        broken = P.copy()
        for k in range(1, 5):
            broken = shorten(syms, broken, 0, k, 0.35)
    else:
        broken = shorten(syms, P, i, j, 0.35)
    r_short = W1.analyze_too_short_bond_w1(syms, broken, smi)
    v_short = FV.run_full(syms, broken, smi)
    w1_short = w1(v_short)
    d_short = float(np.linalg.norm(broken[i] - broken[j]))

    ok_norm = (n_flags_norm == 0 and w1_norm == [])
    # the merged finding carries the w1 axis in sources/types (dedup merges same-atom
    # findings; the max-severity type wins the label).  Either means the W1 axis fired.
    ok_short = bool(w1_short)
    floors = sorted({b["floor"] for b in r_short["too_short"]})
    report.append({
        "bond": name, "smiles": smi,
        "d_normal": round(d_norm, 3), "flags_normal": n_flags_norm,
        "w1_normal": len(w1_norm),
        "d_short": round(d_short, 3), "w1_short_types": sorted({f["type"] for f in w1_short}),
        "floors_fired": floors,
        "normal_silent_ok": ok_norm, "short_flagged_ok": ok_short,
    })

json.dump(report, open(sys.argv[2], "w"), indent=1)
print("delfin measured:", _d.__file__)
'''

runner_path = os.path.join(HERE, "clause3_runner.py")
open(runner_path, "w").write(RUNNER)

env = dict(os.environ)
env["WEDDELL2_SHORT_BOND"] = "1"                     # switch ON for this clause
env["PYTHONPATH"] = ROOT
r = subprocess.run([CI, runner_path, ROOT, os.path.join(HERE, "clause3_bonds.json")],
                   env=env, cwd=ROOT, capture_output=True, text=True, timeout=600)
print(r.stdout.strip())
if r.returncode != 0:
    print(f"RUNNER FAILED: {r.stderr[-1500:]}")
    sys.exit(1)

res = json.load(open(os.path.join(HERE, "clause3_bonds.json")))
ok = True
for row in res:
    verdict = "PASS" if (row["normal_silent_ok"] and row["short_flagged_ok"]) else "FAIL"
    ok &= verdict == "PASS"
    print(f"  {row['bond']:<20} normal {row['d_normal']:.3f} A -> {row['flags_normal']} flags"
          f" | short {row['d_short']:.3f} A -> {', '.join(sorted(row['w1_short_types'])) or 'none'}"
          f" {verdict}")
print("CLAUSE 3:", "PASS - normal silent, shortened flagged, all four classes" if ok
      else "FAIL - a class behaved wrongly")
sys.exit(0 if ok else 1)

#!/usr/bin/env python
"""Clause 1 probe: switch OFF -> run_full verdicts byte-identical between this branch
(w13, W1 detector added behind the switch) and weddell2/dev (no W1 detector).

Run from the WORKTREE ROOT so the worktree package is what a `delfin` import
resolves to (PYTHONPATH=. is set by this script for each runner subprocess, to the
tree root it must measure -- the runner asserts delfin.__file__ is under it).
"""
import hashlib
import json
import os
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, ".."))          # this worktree
DEV = os.path.join(HERE, "dev_snapshot")                  # weddell2/dev snapshot
CI = os.path.expanduser("~/micromamba/envs/delfin-ci/bin/python")

RUNNER = r'''
import hashlib, json, os, sys
import numpy as np
sys.path.insert(0, sys.argv[1])                # the tree under test, FIRST on sys.path
import delfin as _d                    # noqa: E402
assert _d.__file__.startswith(os.path.realpath(sys.argv[1])), _d.__file__
import delfin.weddell.detectors.full_verdict as FV
assert os.environ.get("WEDDELL2_SHORT_BOND", "0") == "0"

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

def ml4(dist):
    syms = ["Ni"] + ["N"] * 4
    P = np.array([[0,0,0]] + [(dist,0,0),(0,dist,0),(0,0,dist),(dist,dist,0)], float)
    return syms, P

cases = [
    ("ethanol", "CCO", embed("CCO")),
    ("acetic", "CC(=O)O", embed("CC(=O)O")),
    ("ni_m4_normal", "[Ni](N)(N)(N)(N)", ml4(1.98)),
    ("ni_m4_short", "[Ni](N)(N)(N)(N)", ml4(1.60)),
]
out = {}
for name, smi, (syms, P) in cases:
    v = FV.run_full(syms, P, smi)
    out[name] = hashlib.sha256(json.dumps(v, sort_keys=True, default=str).encode()).hexdigest()
json.dump(out, open(sys.argv[2], "w"), indent=1)
print("delfin measured:", _d.__file__)
'''

runner_path = os.path.join(HERE, "clause1_runner.py")
open(runner_path, "w").write(RUNNER)

hashes = {}
for label, root in [("branch", ROOT), ("dev", DEV)]:
    env = dict(os.environ)
    env["WEDDELL2_SHORT_BOND"] = "0"                    # switch OFF, both sides
    env["PYTHONPATH"] = root                            # absolute tree root, not "."
    r = subprocess.run([CI, runner_path, root, os.path.join(HERE, f"clause1_{label}.json")],
                       env=env, cwd=root, capture_output=True, text=True, timeout=300)
    if r.returncode != 0:
        print(f"FAIL {label}: {r.stderr[-800:]}")
        sys.exit(1)
    print(r.stdout.strip())
    hashes[label] = json.load(open(os.path.join(HERE, f"clause1_{label}.json")))

ok = True
for case in hashes["branch"]:
    same = hashes["branch"][case] == hashes["dev"][case]
    print(f"  {case}: {'IDENTICAL' if same else 'DIFFERS'}")
    ok &= same
print("CLAUSE 1:", "PASS - verdict bytes identical with the switch off" if ok
      else "FAIL - a verdict differs with the switch off")
sys.exit(0 if ok else 1)

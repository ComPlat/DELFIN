"""W4 probe: WHY do the shipped-example frames fall back to geometry with the switch on?

_classify splits the fallback frames of aggregate_w4_examples.py into the reasons
_graph_methyl_frames can return None: (a) no SMILES, (b) unparsable SMILES, (c) no graph methyl
carbon at all, (d) the frame cannot be mapped to the graph.  Aggregates only.

Run from the worktree root:
    PYTHONPATH=. nice -n 15 ~/micromamba/envs/delfin-ci/bin/python scratch/probe_w4_fallback_reasons.py
"""
from __future__ import annotations

import os
import sys
from collections import Counter
from pathlib import Path

import numpy as np

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO))
os.environ.pop("WEDDELL_SMILES_POOL", None)
os.environ.pop("WEDDELL_METHYL_BY_GRAPH", None)

from rdkit import Chem  # noqa: E402
from delfin.weddell.detectors import find_methyl_angle_quality as M  # noqa: E402

index_tsv = REPO / "examples/manta_constructions/index.tsv"
smiles_by_id = {}
with index_tsv.open() as fh:
    fh.readline()
    for line in fh:
        parts = line.rstrip("\n").split("\t")
        if len(parts) >= 2 and parts[1]:
            smiles_by_id[parts[0]] = parts[1]

frames = []
for xyz in sorted((REPO / "examples/manta_constructions/structures").glob("*.xyz")):
    for label, atoms, coords in M.parse_xyz_frames(xyz):
        frames.append((xyz.stem, list(atoms), coords, smiles_by_id.get(xyz.stem)))

reasons = Counter()
for name, atoms, coords, smi in frames:
    gm = M._graph_methyl_frames(list(atoms), np.asarray(coords, float), smi)
    if gm is not None:
        reasons["mapped"] += 1
        continue
    if not smi:
        reasons["no_smiles"] += 1
        continue
    mol = Chem.MolFromSmiles(smi)
    if mol is None:
        reasons["unparsable"] += 1
        continue
    has_methyl = any(a.GetSymbol() == "C" and a.GetTotalNumHs() == 3
                     for a in mol.GetAtoms())
    if not has_methyl:
        reasons["graph_has_no_methyl_carbon"] += 1
        continue
    reasons["map_failed"] += 1

total = sum(reasons.values())
print(f"frames: {total}")
for k, v in reasons.most_common():
    print(f"  {k}: {v} ({100.0 * v / total:.1f} %)")

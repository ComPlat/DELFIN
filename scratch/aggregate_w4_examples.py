"""W4 aggregate (for scratch/PR_W4.md): switch ON (graph) vs switch OFF (geometric) over the
SHIPPED BUILT STRUCTURES (examples/manta_constructions, SMILES from index.tsv).

Aggregates only (principle 5): how many methyl groups the graph membership counts, on how many
frames the graph mapped, and how many frames fell back to geometry.  All numbers reproducible by
this script; no crystal data.

Run from the worktree root:
    PYTHONPATH=. nice -n 15 ~/micromamba/envs/delfin-ci/bin/python scratch/aggregate_w4_examples.py
"""
from __future__ import annotations

import json
import os
import sys
from collections import Counter
from pathlib import Path

import numpy as np

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO))
os.environ.pop("WEDDELL_SMILES_POOL", None)

from delfin.weddell.detectors import find_methyl_angle_quality as M  # noqa: E402

SMI = "WEDDELL_METHYL_BY_GRAPH"

index_tsv = REPO / "examples/manta_constructions/index.tsv"
smiles_by_id = {}
with index_tsv.open() as fh:
    header = fh.readline()
    assert header.split("\t")[:2] == ["id", "smiles"]
    for line in fh:
        parts = line.rstrip("\n").split("\t")
        if len(parts) >= 2 and parts[1]:
            smiles_by_id[parts[0]] = parts[1]

frames = []
for xyz in sorted((REPO / "examples/manta_constructions/structures").glob("*.xyz")):
    for label, atoms, coords in M.parse_xyz_frames(xyz):
        frames.append((xyz.stem, label, list(atoms), coords, smiles_by_id.get(xyz.stem)))

print(f"files: {len(set(f[0] for f in frames))}  frames: {len(frames)}  "
      f"with SMILES: {sum(1 for f in frames if f[4])}")

# ---- geometric membership (switch off) ----------------------------------------------------------
os.environ.pop(SMI, None)
g_methyls = g_broken = 0
g_membership = Counter()
for name, label, atoms, coords, smi in frames:
    r = M.detect_broken_methyls(list(atoms), coords)
    g_methyls += r["n_methyl_groups"]
    g_broken += r["n_broken_methyls"]
    for v in r["violations"]:
        g_membership[v.get("membership", "geometry")] += 1
print(f"[off] methyls counted: {g_methyls}  violations: {g_broken}  membership: {dict(g_membership)}")

# ---- graph membership (switch on) ---------------------------------------------------------------
os.environ[SMI] = "1"
graph_methyls = graph_broken = 0
mapped_frames = 0
fallback_frames = 0
n_viol_frames = 0
membership = Counter()
per_frame_delta = []
for name, label, atoms, coords, smi in frames:
    r = M.detect_broken_methyls(list(atoms), coords, smiles=smi)
    graph_methyls += r["n_methyl_groups"]
    graph_broken += r["n_broken_methyls"]
    if r["n_broken_methyls"] > 0:
        n_viol_frames += 1
    for v in r["violations"]:
        membership[v.get("membership", "geometry")] += 1
    # a frame used the graph when it counted at least one methyl with membership=graph; it fell
    # back when the graph was usable but unmappable (we can detect fallback via membership labels)
    has_graph = any(v.get("membership") == "graph" for v in r["violations"])
    # no-violation frames: decide mapped vs fallback by re-running the map helper
    if not has_graph:
        gm = M._graph_methyl_frames(list(atoms), np.asarray(coords, float), smi) if smi else None
        if gm is not None:
            mapped_frames += 1
        else:
            fallback_frames += 1
print(f"[on]  methyls counted: {graph_methyls}  violations: {graph_broken}  "
      f"membership: {dict(membership)}  frames with violations: {n_viol_frames}")
print(f"[on]  no-violation frames: graph-mapped {mapped_frames}, fallback-to-geometry {fallback_frames}")
os.environ.pop(SMI, None)
print("DONE")

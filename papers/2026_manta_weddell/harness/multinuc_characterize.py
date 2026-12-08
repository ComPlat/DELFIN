"""Characterize the multinuclear classes (multi-sigma / multi-hapto / cluster).
Key questions:
 1. Are the 'metals' genuine TM-TM (cluster) or TM + heavy MAIN-GROUP donor
    (Sb stibine / Sn stannyl / Bi) = pseudo-multinuclear?
 2. M-M distances (genuine clusters: should be ~bonded 2.4-3.0 A; TM-MainGroup
    donor: a real M-Sb/M-Sn bond ~2.5-2.8 A).
 3. Where are the HARD overlaps (<0.90 A, true atom-on-atom collapse, the
    multinuclear C-C defect)? intra vs inter fragment, element pairs, and whether
    a main-group-metal donor is involved.
argv: <pool_dir>
"""

# Paths of the paper's working tree: PAPER_WORKSPACE (default ~/agent_workspace) and PAPER_HOME
# (default ~) replace the absolute locations of the original runs (see papers/2026_manta_weddell/README.md).
def _paper_path(rel, workspace=False):
    import os as _os
    if workspace:
        base = _os.environ.get('PAPER_WORKSPACE') or _os.path.expanduser('~/agent_workspace')
    else:
        base = _os.environ.get('PAPER_HOME') or _os.path.expanduser('~')
    return _os.path.join(base, rel)

import os, sys, glob, json
from pathlib import Path
from collections import Counter, defaultdict
import numpy as np
sys.path.insert(0, _paper_path("quality_framework/scripts", workspace=True))
import find_inter_ligand_clash as F

POOL = sys.argv[1]
cm = json.load(open(_paper_path("MANTA/SMILES_POOLS/class_map_50k_flat.json", workspace=True)))
_TM = set(range(21, 31)) | set(range(39, 49)) | set(range(57, 81)) | set(range(89, 104))
SYMZ = F._SYMBOL_TO_Z
COV = F._COV_RADII


def is_tm(s):
    return SYMZ.get(s, 0) in _TM


def is_mg_metal(s):
    z = SYMZ.get(s, 0)
    return z in F._METAL_Z and z not in _TM


def components(syms, P, metals):
    n = len(syms); parent = list(range(n))
    def find(x):
        while parent[x] != x: parent[x] = parent[parent[x]]; x = parent[x]
        return x
    for i in range(n):
        for j in range(i + 1, n):
            if i in metals or j in metals: continue
            d = float(np.linalg.norm(P[i] - P[j]))
            if d < 1.15 * (COV.get(syms[i], .9) + COV.get(syms[j], .9)):
                ri, rj = find(i), find(j)
                if ri != rj: parent[ri] = rj
    return [find(i) for i in range(n)]


cls_tmcount = defaultdict(Counter)      # class -> Counter(n_TM)
cls_mgcount = defaultdict(Counter)      # class -> Counter(n_mainGroupMetal)
cls_mm = defaultdict(list)              # class -> list of TM-TM distances
cls_tmmg = defaultdict(list)           # class -> list of TM-mainGroup distances
cls_hard = defaultdict(Counter)        # class -> Counter(element-pair) of <0.90 overlaps
cls_hardloc = defaultdict(Counter)     # class -> Counter(intra/inter/near-mgmetal)
cls_frames = defaultdict(lambda: [0, 0])  # class -> [frames-with-hard, total]

for fp in sorted(glob.glob(f"{POOL}/*.xyz")):
    rid = Path(fp).name[:-4]; cls = cm.get(rid, "?")
    for _h, atoms in F.parse_multiframe_xyz(Path(fp)):
        syms = [a[0] for a in atoms]
        P = np.array([[a[1], a[2], a[3]] for a in atoms], float)
        n = len(syms)
        tms = [i for i in range(n) if is_tm(syms[i])]
        mgs = [i for i in range(n) if is_mg_metal(syms[i])]
        metals = set(tms) | set(mgs)
        cls_tmcount[cls][len(tms)] += 1
        cls_mgcount[cls][len(mgs)] += 1
        for a in range(len(tms)):
            for b in range(a + 1, len(tms)):
                cls_mm[cls].append(float(np.linalg.norm(P[tms[a]] - P[tms[b]])))
        for t in tms:
            for g in mgs:
                cls_tmmg[cls].append(float(np.linalg.norm(P[t] - P[g])))
        comp = components(syms, P, metals)
        mg_set = set(mgs)
        cls_frames[cls][1] += 1
        had = False
        for a in range(n):
            if syms[a] in ("H",) or a in metals: continue
            for b in range(a + 1, n):
                if syms[b] in ("H",) or b in metals: continue
                d = float(np.linalg.norm(P[a] - P[b]))
                if d < 0.90:
                    had = True
                    cls_hard[cls]["-".join(sorted([syms[a], syms[b]]))] += 1
                    near_mg = any(np.linalg.norm(P[a] - P[g]) < 2.9 or np.linalg.norm(P[b] - P[g]) < 2.9 for g in mgs)
                    loc = "near-mainGroupMetal" if near_mg else ("intra" if comp[a] == comp[b] else "inter")
                    cls_hardloc[cls][loc] += 1
        if had: cls_frames[cls][0] += 1

for cls in ["multi-hapto", "multi-sigma", "cluster"]:
    if cls not in cls_frames: continue
    hf, tf = cls_frames[cls]
    print(f"\n========== [{cls}]  frames={tf}  frames-with-hard-overlap={hf} ({100*hf/max(tf,1):.0f}%) ==========")
    print(f"  TM-count per frame:        {dict(cls_tmcount[cls].most_common())}")
    print(f"  mainGroup-metal per frame: {dict(cls_mgcount[cls].most_common())}")
    mm = cls_mm[cls]; tg = cls_tmmg[cls]
    if mm: print(f"  TM-TM dist: n={len(mm)} median={np.median(mm):.2f} min={min(mm):.2f} max={max(mm):.2f}")
    if tg: print(f"  TM-mainGroup dist: n={len(tg)} median={np.median(tg):.2f} (real M-Sb/M-Sn ~2.5-2.8)")
    print(f"  hard-overlap (<0.90) location: {dict(cls_hardloc[cls].most_common())}")
    print(f"  hard-overlap element pairs:    {dict(cls_hard[cls].most_common(8))}")

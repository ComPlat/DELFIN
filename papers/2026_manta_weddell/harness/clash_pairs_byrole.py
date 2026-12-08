"""WHICH ligand-pairs clash in the piano-stools (the real hapto problem).
Reuses the F26 find_inter_ligand_clash fragmentation + vdW clash detection, but
CLASSIFIES each clashing fragment by chemical ROLE so we see the SEATING defect:

  role of a metal-bond-removed fragment:
    CO        : 2 heavy atoms == {C,O}             (carbonyl)
    areneCp   : ring of >=5 carbons                (eta-face: arene / Cp / Cb)
    Xsmall    : 1-2 heavy atoms, not CO            (halide, CN, etc.)
    sigma     : everything else                    (phosphine / bulky sigma)

Clash pair-types (sorted role tuple):  areneCp-CO, CO-CO, areneCp-sigma, CO-sigma ...
That tells us whether the 3.8x over-clash is the eta-face crowding the carbonyls
(areneCp-CO), the carbonyls colliding with each other (CO-CO = cone too tight),
or bulky sigma-donors (sigma-*). Reports per-pool aggregate + per-refcode worst.

argv: <pool_dir> [threshold=0.85] [n_max]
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

import os, sys, glob
from pathlib import Path
from collections import Counter, defaultdict
sys.path.insert(0, _paper_path("quality_framework/scripts", workspace=True))
import find_inter_ligand_clash as F

POOL = sys.argv[1]
THR = float(sys.argv[2]) if len(sys.argv) > 2 else 0.85
NMAX = int(sys.argv[3]) if len(sys.argv) > 3 else 99999

def frag_atoms(atoms):
    """Return (metal_idxs, frag_id_per_atom, {frag_id: [atom_idx...]})."""
    bonds = F.derive_bonds(atoms)
    metal_idxs, frag_id, sizes = F.identify_ligand_fragments(atoms, bonds)
    members = defaultdict(list)
    for ai, fid in enumerate(frag_id):
        if fid >= 0:
            members[fid].append(ai)
    return metal_idxs, frag_id, members, bonds

def _metal_dist(atoms, idxs, metal_idxs):
    """min distance from any atom of the fragment to any metal."""
    best = 1e9
    for i in idxs:
        for m in metal_idxs:
            dx = atoms[i][1]-atoms[m][1]; dy = atoms[i][2]-atoms[m][2]; dz = atoms[i][3]-atoms[m][3]
            d = (dx*dx+dy*dy+dz*dz) ** 0.5
            if d < best: best = d
    return best

def classify(atoms, member_idxs, bonds, metal_idxs=()):
    """role for one fragment given its atom indices.
    areneCp split into ETA (ring face seated on the metal, min C-M < 2.6 A) vs
    PEND (>=5-carbon ring NOT coordinated = pendant aryl substituent)."""
    syms = [atoms[i][0] for i in member_idxs]
    heavy = [s for s in syms if s != "H"]
    nh = len(heavy)
    # ring detection: build intra-fragment heavy adjacency, count ring carbons
    mset = set(member_idxs)
    adj = defaultdict(set)
    for i, j, _ in bonds:
        if i in mset and j in mset and atoms[i][0] != "H" and atoms[j][0] != "H":
            adj[i].add(j); adj[j].add(i)
    ring_c = [i for i in member_idxs if atoms[i][0] == "C" and len(adj[i]) >= 2]
    if nh == 2 and sorted(heavy) == ["C", "O"]:
        return "CO"
    if len(ring_c) >= 5:
        # is the ring seated on the metal (eta-coordinated) or a pendant aryl?
        ring_m = min((_metal_dist(atoms, [i], metal_idxs) for i in ring_c), default=9.9)
        return "etaRing" if ring_m < 2.7 else "pendAryl"
    if nh <= 2:
        return "Xsmall"
    return "sigma"

pool_pairtypes = Counter()
pool_frames = [0, 0]   # [frames_with_clash, total]
worst_per_rid = {}
role_count = Counter()

for fp in sorted(glob.glob(f"{POOL}/*.xyz"))[:NMAX]:
    rid = Path(fp).name[:-4]
    worst = None
    for header, atoms in F.parse_multiframe_xyz(Path(fp)):
        pool_frames[1] += 1
        rep = F.find_inter_ligand_clashes(atoms, threshold=THR)
        if rep["n_clashes"] == 0:
            continue
        pool_frames[0] += 1
        metal_idxs, frag_id, members, bonds = frag_atoms(atoms)
        # classify every fragment that appears
        role = {}
        for fid, idxs in members.items():
            role[fid] = classify(atoms, idxs, bonds, metal_idxs)
        for c in rep["clashes"]:
            ra = role.get(c["lig_a"], "sigma")
            rb = role.get(c["lig_b"], "sigma")
            pt = "-".join(sorted([ra, rb]))
            pool_pairtypes[pt] += 1
            role_count[ra] += 1; role_count[rb] += 1
            r = c["ratio"]
            if worst is None or r < worst:
                worst = r
    if worst is not None:
        worst_per_rid[rid] = worst

cf, tf = pool_frames
total = sum(pool_pairtypes.values())
print(f"=== CLASH PAIRS BY ROLE ({Path(POOL).name}, thr={THR}) ===")
print(f"frames-with-clash {cf}/{tf} = {100.0*cf/max(tf,1):.0f}%   total clash-pairs {total}   (={1000.0*total/max(tf,1):.0f} /1k frames)")
print("pair-type distribution (which ROLES collide):")
for pt, n in pool_pairtypes.most_common():
    print(f"   {pt:20s} {n:6d}  {100.0*n/max(total,1):.0f}%")
print(f"role involvement: {dict(role_count.most_common())}")
print("worst 12 refcodes (lowest vdW ratio = most severe overlap):")
for rid, w in sorted(worst_per_rid.items(), key=lambda kv: kv[1])[:12]:
    print(f"   {rid:12s} worst-ratio {w:.3f}")

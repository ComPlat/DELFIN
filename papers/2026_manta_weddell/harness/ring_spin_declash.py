"""PROOF-OF-CONCEPT: the missing piano-stool DOF = eta-RING ROTATION about its
M->centroid axis. joint_declash does single-axis M-D spins + torsions but an
eta-ring is MULTIPLY bonded to M, so it cannot be spun as a sub-tree. Yet ring
rotation about the centroid axis is a perfect isometry: every ring atom keeps its
(radius, height) cylindrical coords -> ALL M-C(ring) distances EXACTLY preserved,
metal + legs fixed. It is the natural staggered/eclipsed DOF that relieves
CO-etaRing (ring C between carbonyls) and etaRing-sigma/pendAryl (the ring body
crowding the other ligands).

This standalone post-pass: for each eta-ring, grid-search the centroid-axis spin
(carrying the ring + its hanging substituents, the metal-bond-removed component)
to minimise inter-fragment vdW overlap (0.85*sum_vdW). Donor-frozen, never-worse
floor on the worst inter-fragment contact, M-C invariance asserted. Deterministic.
Handicap vs in-builder: on SEVERE overlaps (<1.7 A) bond-perception merges the two
clashing fragments so they look intra-ligand -> those are under-counted here (the
in-builder version threads true bond_pairs and is not handicapped). argv: <in> <out> [grid=36]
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

import os, sys, glob, math
from pathlib import Path
import numpy as np
sys.path.insert(0, _paper_path("quality_framework/scripts", workspace=True))
import find_inter_ligand_clash as F

INP, OUT = sys.argv[1], sys.argv[2]
GRID = int(sys.argv[3]) if len(sys.argv) > 3 else 36
os.makedirs(OUT, exist_ok=True)
_VDW = F._VDW_RADII

def frames(path):
    out = []
    for hdr, atoms in F.parse_multiframe_xyz(Path(path)):
        syms = [a[0] for a in atoms]
        P = np.array([[a[1], a[2], a[3]] for a in atoms], float)
        out.append((hdr, syms, P))
    return out

def components_no_metal(syms, bonds, metals):
    n = len(syms); parent = list(range(n))
    def find(x):
        while parent[x] != x: parent[x] = parent[parent[x]]; x = parent[x]
        return x
    for i, j, _ in bonds:
        if i in metals or j in metals: continue
        ri, rj = find(i), find(j)
        if ri != rj: parent[ri] = rj
    comp = {}
    for i in range(n):
        if i in metals: continue
        comp.setdefault(find(i), []).append(i)
    return list(comp.values())

def eta_rings(syms, P, bonds, metals):
    """list of (ring_atom_idxs, ligand_component_idxs, metal_idx) for eta-coordinated
    >=5-carbon rings; only if the ligand component carries NO other donor (safe to spin)."""
    n = len(syms)
    # heavy adjacency excluding metal
    adj = {i: set() for i in range(n)}
    for i, j, _ in bonds:
        if i in metals or j in metals: continue
        if syms[i] != "H" and syms[j] != "H":
            adj[i].add(j); adj[j].add(i)
    comps = components_no_metal(syms, bonds, metals)
    # which non-metal atoms bond to a metal (donors)
    donor = set()
    md = {}
    for i, j, d in bonds:
        a, b = (i, j) if i in metals else (j, i)
        if a in metals and b not in metals:
            donor.add(b); md.setdefault(a, []).append(b)
    out = []
    for comp in comps:
        cset = set(comp)
        ring_c = [i for i in comp if syms[i] == "C" and len(adj[i] & cset) >= 2]
        if len(ring_c) < 5: continue
        # the eta ring = ring carbons that are donors (bonded to a metal)
        for m in metals:
            seated = [i for i in ring_c if i in md.get(m, [])]
            if len(seated) < 4:   # need a real face (>=4 ring C on the metal)
                continue
            # safety: the component must carry NO donor to a DIFFERENT metal and no
            # NON-ring donor (else spinning breaks that coordination)
            other_donor = [i for i in comp if i in donor and i not in seated]
            if other_donor:
                continue
            out.append((seated, comp, m))
    return out

def inter_overlap(P, syms, comps_atoms, vdw, f=0.85):
    """sum of (f*sum_vdw - d) over inter-fragment heavy+H pairs below f*sum_vdw, and worst ratio."""
    loss = 0.0; worst = 9.9
    for a_idx in range(len(comps_atoms)):
        A = comps_atoms[a_idx]
        for b_idx in range(a_idx + 1, len(comps_atoms)):
            B = comps_atoms[b_idx]
            for a in A:
                pa = P[a]; va = vdw[a]
                for b in B:
                    sv = va + vdw[b]
                    dx = pa[0]-P[b][0]; dy = pa[1]-P[b][1]; dz = pa[2]-P[b][2]
                    d = math.sqrt(dx*dx+dy*dy+dz*dz)
                    r = d / sv
                    if r < worst: worst = r
                    thr = f * sv
                    if d < thr:
                        loss += (thr - d)
    return loss, worst

def spin_ring(P, ring, comp, m, ang):
    """rotate comp atoms about axis (m -> ring centroid) by ang."""
    cen = P[ring].mean(axis=0)
    axis = cen - P[m]
    nrm = np.linalg.norm(axis)
    if nrm < 1e-6: return P
    u = axis / nrm
    c, s = math.cos(ang), math.sin(ang)
    Pn = P.copy()
    for i in comp:
        v = P[i] - P[m]
        # Rodrigues
        Pn[i] = P[m] + v*c + np.cross(u, v)*s + u*(u.dot(v))*(1-c)
    return Pn

nfix = 0; nframe = 0
for fp in sorted(glob.glob(f"{INP}/*.xyz")):
    rid = Path(fp).name[:-4]
    blocks = []
    for hdr, syms, P in frames(fp):
        nframe += 1
        n = len(syms)
        atoms = [(syms[i], P[i][0], P[i][1], P[i][2]) for i in range(n)]
        bonds = F.derive_bonds(atoms)
        metals = {i for i in range(n) if F.is_metal_symbol(syms[i])}
        if not metals:
            blocks.append((hdr, syms, P)); continue
        rings = eta_rings(syms, P, bonds, metals)
        if not rings:
            blocks.append((hdr, syms, P)); continue
        vdw = np.array([_VDW.get(s, 1.7) for s in syms], float)
        comps = components_no_metal(syms, bonds, metals)
        Pcur = P.copy()
        base_loss, base_worst = inter_overlap(Pcur, syms, comps, vdw)
        if base_loss <= 1e-9:
            blocks.append((hdr, syms, Pcur)); continue
        angles = [2*math.pi*k/GRID for k in range(GRID)]
        for (ring, comp, m) in rings:
            # verify centroid-axis invariance precondition: ring is around the axis
            best_loss, best_worst = inter_overlap(Pcur, syms, comps, vdw)
            best_P = None
            md0 = [np.linalg.norm(Pcur[c] - Pcur[m]) for c in ring]
            for a in angles:
                if abs(a) < 1e-9: continue
                T = spin_ring(Pcur, ring, comp, m, a)
                # M-C invariance guard
                md1 = [np.linalg.norm(T[c] - T[m]) for c in ring]
                if max(abs(x-y) for x, y in zip(md0, md1)) > 1e-4:
                    continue
                tl, tw = inter_overlap(T, syms, comps, vdw)
                if tw < base_worst - 1e-6:   # never-worse on worst contact
                    continue
                if tl < best_loss - 1e-9:
                    best_loss = tl; best_worst = tw; best_P = T
            if best_P is not None:
                Pcur = best_P; nfix += 1
        blocks.append((hdr, syms, Pcur))
    with open(f"{OUT}/{rid}.xyz", "w") as fh:
        for hdr, syms, P in blocks:
            fh.write(f"{len(syms)}\n{hdr}\n")
            for i in range(len(syms)):
                fh.write(f"{syms[i]} {P[i][0]:.6f} {P[i][1]:.6f} {P[i][2]:.6f}\n")
print(f"ring-spin: {nfix} ring-spins applied across {nframe} frames; wrote {len(glob.glob(OUT+'/*.xyz'))} files to {OUT}")

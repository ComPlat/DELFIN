#!/usr/bin/env python3
"""find_chelate_planarity.py — multi-dentate ligand donor-plane check.

For each metal, identify chelate ligands (≥3 donors connected through one
graph component). For meridional tridentates the metal must lie in the
donor plane (< 0.3 Å OOP). For higher denticity ligands all donors should
share one plane.

Donor identification by graph: starting from metal, BFS through atoms
within bonding distance. Atoms covalently bonded to the metal are donors.
Donors that share a connected non-metal subgraph belong to the same ligand.

Output JSONL: {file, metal_idx, donors, oop_distance, n_donors, planar_rms}.
"""
import sys, os, json, math
from pathlib import Path

METALS = set("Sc Ti V Cr Mn Fe Co Ni Cu Zn "
             "Y  Zr Nb Mo Tc Ru Rh Pd Ag Cd "
             "Hf Ta W  Re Os Ir Pt Au Hg "
             "La Ce Pr Nd Pm Sm Eu Gd Tb Dy Ho Er Tm Yb Lu".split())
DONOR_CUT = {"N":2.40,"O":2.30,"P":2.70,"S":2.70,"C":2.55,"Cl":2.80,"Br":2.95,"I":3.10,"F":2.20}
BOND_CUT  = 1.85  # generic non-metal-non-metal cutoff


def parse_xyz_frames(path):
    """Yield (atoms, header_line) for each frame in multi-frame XYZ."""
    with open(path) as fh:
        while True:
            n_line = fh.readline()
            if not n_line: return
            try:
                n = int(n_line.strip())
            except ValueError: return
            header = fh.readline().rstrip("\n")
            atoms = []
            for _ in range(n):
                parts = fh.readline().split()
                if len(parts) < 4: return
                el = parts[0]
                x,y,z = float(parts[1]), float(parts[2]), float(parts[3])
                atoms.append((el, x, y, z))
            yield atoms, header


def dist(a,b):
    return math.sqrt((a[1]-b[1])**2 + (a[2]-b[2])**2 + (a[3]-b[3])**2)


def find_donors(atoms, metal_idx):
    """Return list of donor atom indices (covalently coordinated to metal)."""
    m = atoms[metal_idx]
    donors = []
    for i,a in enumerate(atoms):
        if i == metal_idx: continue
        if a[0] in METALS: continue
        cut = DONOR_CUT.get(a[0], 2.30)
        if dist(m, a) < cut:
            donors.append(i)
    return donors


def build_nonmetal_graph(atoms, donors):
    """Build adjacency over non-metal atoms via covalent distance."""
    n = len(atoms)
    nbrs = {i:set() for i in range(n) if atoms[i][0] not in METALS}
    keys = list(nbrs.keys())
    for i_idx, i in enumerate(keys):
        for j in keys[i_idx+1:]:
            if dist(atoms[i], atoms[j]) < BOND_CUT:
                # H is bonded ~1.1, heavy 1.2-1.8
                cut_pair = 1.30 if (atoms[i][0] == "H" or atoms[j][0] == "H") else BOND_CUT
                if dist(atoms[i], atoms[j]) < cut_pair:
                    nbrs[i].add(j); nbrs[j].add(i)
    return nbrs


def cluster_donors(donors, nbrs):
    """Group donors by connected component in the non-metal graph."""
    seen = set()
    groups = []
    for d in donors:
        if d in seen: continue
        # BFS through non-metal atoms; collect any other donors reached
        stack = [d]; comp_donors = []
        local_seen = set([d])
        while stack:
            cur = stack.pop()
            if cur in donors: comp_donors.append(cur)
            for nb in nbrs.get(cur, ()):
                if nb not in local_seen:
                    local_seen.add(nb); stack.append(nb)
        for c in comp_donors: seen.add(c)
        groups.append(sorted(comp_donors))
    return groups


def plane_oop(metal, donors_xyz):
    """Distance of metal to best-fit plane of ≥3 donor atoms (Å)."""
    if len(donors_xyz) < 3: return None
    # centroid + SVD-like via cross of (d1-d0) and (d2-d0)
    d0 = donors_xyz[0]
    v1 = [donors_xyz[1][k]-d0[k] for k in range(3)]
    v2 = [donors_xyz[2][k]-d0[k] for k in range(3)]
    n  = [v1[1]*v2[2]-v1[2]*v2[1],
          v1[2]*v2[0]-v1[0]*v2[2],
          v1[0]*v2[1]-v1[1]*v2[0]]
    norm = math.sqrt(n[0]**2+n[1]**2+n[2]**2)
    if norm < 1e-9: return None
    n = [c/norm for c in n]
    v_m = [metal[k]-d0[k] for k in range(3)]
    return abs(v_m[0]*n[0] + v_m[1]*n[1] + v_m[2]*n[2])


def donor_plane_rms(donors_xyz):
    """RMS deviation of ≥4 donors from their best-fit plane (Å)."""
    if len(donors_xyz) < 4: return 0.0
    d0 = donors_xyz[0]
    v1 = [donors_xyz[1][k]-d0[k] for k in range(3)]
    v2 = [donors_xyz[2][k]-d0[k] for k in range(3)]
    n  = [v1[1]*v2[2]-v1[2]*v2[1],
          v1[2]*v2[0]-v1[0]*v2[2],
          v1[0]*v2[1]-v1[1]*v2[0]]
    norm = math.sqrt(n[0]**2+n[1]**2+n[2]**2)
    if norm < 1e-9: return 0.0
    n = [c/norm for c in n]
    devs = []
    for d in donors_xyz[3:]:
        v = [d[k]-d0[k] for k in range(3)]
        devs.append(abs(v[0]*n[0]+v[1]*n[1]+v[2]*n[2]))
    return math.sqrt(sum(x*x for x in devs) / len(devs))


def analyse_frame(atoms, fname, frame_idx, header):
    metals = [i for i,a in enumerate(atoms) if a[0] in METALS]
    out = []
    for mi in metals:
        donors = find_donors(atoms, mi)
        if not donors: continue
        nbrs = build_nonmetal_graph(atoms, donors)
        groups = cluster_donors(donors, nbrs)
        for grp in groups:
            if len(grp) < 3: continue
            m_xyz = (atoms[mi][1], atoms[mi][2], atoms[mi][3])
            d_xyz = [(atoms[d][1], atoms[d][2], atoms[d][3]) for d in grp]
            oop  = plane_oop(m_xyz, d_xyz)
            rms  = donor_plane_rms(d_xyz) if len(grp) >= 4 else 0.0
            if oop is None: continue
            elements = "".join(sorted(atoms[d][0] for d in grp))
            out.append({
                "file": fname,
                "frame": frame_idx,
                "label": header,
                "metal_idx": mi,
                "metal_el": atoms[mi][0],
                "donor_idxs": grp,
                "donor_elements": elements,
                "n_donors": len(grp),
                "oop_distance": round(oop, 4),
                "donor_plane_rms": round(rms, 4),
                "fail_mer_planarity": (len(grp) == 3 and oop > 0.30),
                "fail_planar_set": (len(grp) >= 4 and (oop > 0.30 or rms > 0.30)),
            })
    return out


def scan_path(path):
    p = Path(path)
    files = [p] if p.is_file() else sorted(p.glob("*.xyz"))
    rows = []
    for fp in files:
        try:
            for fi, (atoms, header) in enumerate(parse_xyz_frames(fp)):
                rows.extend(analyse_frame(atoms, fp.name, fi, header))
        except Exception as e:
            rows.append({"file": fp.name, "error": str(e)})
    return rows


def aggregate(rows):
    n_total   = sum(1 for r in rows if "n_donors" in r)
    n_trident = sum(1 for r in rows if r.get("n_donors") == 3)
    n_fail3   = sum(1 for r in rows if r.get("fail_mer_planarity"))
    n_high4   = sum(1 for r in rows if r.get("n_donors", 0) >= 4)
    n_failh   = sum(1 for r in rows if r.get("fail_planar_set"))
    avg_oop3  = (sum(r["oop_distance"] for r in rows if r.get("n_donors")==3) /
                 max(n_trident,1))
    return {
        "n_chelates_scanned": n_total,
        "n_tridentate": n_trident,
        "n_tridentate_fail_mer_planar": n_fail3,
        "frac_tridentate_fail": round(n_fail3 / max(n_trident,1), 4),
        "avg_tridentate_oop": round(avg_oop3, 4),
        "n_higher_denticity": n_high4,
        "n_higher_fail_planar": n_failh,
    }


if __name__ == "__main__":
    if len(sys.argv) < 2:
        print("usage: find_chelate_planarity.py <xyz-or-dir> [--top N]")
        sys.exit(1)
    target = sys.argv[1]
    rows = scan_path(target)
    summ = aggregate(rows)
    print(json.dumps(summ, indent=2))
    if "--top" in sys.argv:
        n = int(sys.argv[sys.argv.index("--top")+1])
        worst = sorted([r for r in rows if r.get("n_donors")==3 and "oop_distance" in r],
                       key=lambda r: -r["oop_distance"])[:n]
        print("\nTop tridentate non-planarity:")
        for w in worst:
            print(f"  {w['oop_distance']:.2f} Å  {w['file']}  frame={w['frame']}  donors={w['donor_elements']}")

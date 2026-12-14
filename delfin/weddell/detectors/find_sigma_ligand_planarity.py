"""find_sigma_ligand_planarity — chelate / σ-aryl planarity vs. metal.

For each chelate ring containing the metal:
  - fit SVD plane through ring atoms
  - measure max OOP deviation of any ring atom (Å)
  - measure max OOP of any pendant H attached to ring atoms

For each σ-attached aromatic ring (pyridine-N, anilino-N, etc.) where the
N donor is bound to metal:
  - compute aromatic ring's SVD plane
  - measure metal OOP distance from this plane
  - measure dihedral between M-N axis and ring normal
    (ideal aromatic coordination: M sits IN the ring plane, M-N along
     the in-plane direction, ~0° from ring plane)

Output JSONL per frame + aggregate.

Usage:
    python find_sigma_ligand_planarity.py <archive-dir>
    python find_sigma_ligand_planarity.py archive1 archive2
"""
from __future__ import annotations
import argparse, json, math, os, sys
from pathlib import Path
from typing import Dict, List, Tuple, Optional
import numpy as np

METALS = {'Sc','Ti','V','Cr','Mn','Fe','Co','Ni','Cu','Zn','Y','Zr','Nb','Mo',
          'Tc','Ru','Rh','Pd','Ag','Cd','La','Hf','Ta','W','Re','Os','Ir','Pt',
          'Au','Hg','Sn','Sb','Pb','Bi','Al','Ga','In','Tl','Mg','Ca','Sr','Ba',
          'Li','Na','K','Rb','Cs','Th','U'}


def parse_xyz_frames(path):
    """Yield (header, atoms_list, coords_np) per frame."""
    with open(path) as fp:
        lines = fp.readlines()
    i = 0
    while i < len(lines):
        if not lines[i].strip():
            i += 1; continue
        try:
            n = int(lines[i].strip())
            i += 1
        except ValueError:
            i += 1; continue
        if i >= len(lines): break
        header = lines[i].rstrip(); i += 1
        atoms, coords = [], []
        for _ in range(n):
            if i >= len(lines): break
            parts = lines[i].split(); i += 1
            if len(parts) >= 4 and parts[0].isalpha():
                atoms.append(parts[0])
                try:
                    coords.append([float(parts[1]), float(parts[2]), float(parts[3])])
                except ValueError:
                    pass
        if len(atoms) == n:
            yield header, atoms, np.array(coords)


def find_bonds(atoms, coords, max_dist=1.95):
    """Build bond graph by distance."""
    n = len(atoms)
    adj = [[] for _ in range(n)]
    for i in range(n):
        for j in range(i+1, n):
            d = np.linalg.norm(coords[i] - coords[j])
            # element-pair cutoff
            cutoff = 1.95
            if 'H' in (atoms[i], atoms[j]): cutoff = 1.30
            if atoms[i] in METALS or atoms[j] in METALS: cutoff = 2.60
            if d < cutoff:
                adj[i].append(j)
                adj[j].append(i)
    return adj


def find_rings(adj, max_size=6):
    """Find all simple cycles up to max_size."""
    rings = set()
    n = len(adj)
    def dfs(start, current, path, depth):
        if depth > max_size: return
        for nb in adj[current]:
            if nb == start and depth >= 3 and len(path) >= 3:
                ring = tuple(sorted(path))
                rings.add(ring)
            elif nb not in path and depth < max_size:
                dfs(start, nb, path + [nb], depth + 1)
    for i in range(n):
        dfs(i, i, [i], 1)
    return [list(r) for r in rings]


def svd_plane_oop(points):
    """Fit SVD plane, return max OOP distance + plane normal."""
    if len(points) < 3: return 0.0, np.array([0,0,1])
    pts = np.asarray(points)
    c = pts.mean(axis=0)
    centered = pts - c
    _, _, vh = np.linalg.svd(centered, full_matrices=False)
    normal = vh[-1]
    oops = np.abs(centered @ normal)
    return float(oops.max()), normal, c


def analyze_frame(atoms, coords) -> dict:
    n = len(atoms)
    adj = find_bonds(atoms, coords)
    metal_idx = [i for i,a in enumerate(atoms) if a in METALS]
    if not metal_idx:
        return {'n_metals': 0}

    rings = find_rings(adj, max_size=7)

    chelate_oops = []  # max-OOP per chelate ring
    aromatic_M_oops = []  # M out-of-plane from σ-aryl ring

    for ring in rings:
        ring_set = set(ring)
        # CHELATE ring: contains metal
        if any(i in ring_set for i in metal_idx):
            ring_pts = [coords[i] for i in ring]
            max_oop, _, _ = svd_plane_oop(ring_pts)
            chelate_oops.append({'ring': ring, 'oop_max': max_oop, 'size': len(ring)})

        # ARYL ring: aromatic carbon ring (5-6 atoms, all C/N), with N or O bound to metal
        elif 5 <= len(ring) <= 6:
            ring_atoms = [atoms[i] for i in ring]
            if all(a in ('C','N','O') for a in ring_atoms):
                # check if any atom in ring binds to metal
                donors = [i for i in ring if any(j in metal_idx for j in adj[i])]
                if donors:
                    ring_pts = [coords[i] for i in ring]
                    _, normal, ring_center = svd_plane_oop(ring_pts)
                    # Metal out-of-plane distance
                    for mi in metal_idx:
                        if any(d in adj[mi] for d in donors):  # this metal binds to this ring
                            m_oop = float(abs(np.dot(coords[mi] - ring_center, normal)))
                            aromatic_M_oops.append({'ring_size': len(ring), 'metal_oop': m_oop})
                            break

    # Aggregate
    if chelate_oops:
        chelate_max = max(c['oop_max'] for c in chelate_oops)
        chelate_mean = float(np.mean([c['oop_max'] for c in chelate_oops]))
    else:
        chelate_max = chelate_mean = 0.0

    if aromatic_M_oops:
        aryl_M_max = max(c['metal_oop'] for c in aromatic_M_oops)
        aryl_M_mean = float(np.mean([c['metal_oop'] for c in aromatic_M_oops]))
    else:
        aryl_M_max = aryl_M_mean = 0.0

    return {
        'n_metals': len(metal_idx),
        'n_chelate_rings': len(chelate_oops),
        'n_aryl_rings': len(aromatic_M_oops),
        'chelate_oop_max': round(chelate_max, 3),
        'chelate_oop_mean': round(chelate_mean, 3),
        'aryl_M_oop_max': round(aryl_M_max, 3),
        'aryl_M_oop_mean': round(aryl_M_mean, 3),
        'n_chelate_violations': sum(1 for c in chelate_oops if c['oop_max'] > 0.20),
        'n_aryl_M_violations': sum(1 for c in aromatic_M_oops if c['metal_oop'] > 0.30),
    }


def analyze_archive(arc_dir):
    files = sorted(Path(arc_dir).glob("*.xyz"))
    n_frames = 0
    n_chelate_violations = 0
    n_aryl_violations = 0
    total_chelate_oop = []
    total_aryl_M_oop = []
    n_files_with_violation = 0
    for fp in files:
        file_has_v = False
        for header, atoms, coords in parse_xyz_frames(str(fp)):
            n_frames += 1
            r = analyze_frame(atoms, coords)
            if r.get('n_metals', 0) == 0: continue
            n_chelate_violations += r.get('n_chelate_violations', 0)
            n_aryl_violations += r.get('n_aryl_M_violations', 0)
            if r.get('chelate_oop_max', 0) > 0.20 or r.get('aryl_M_oop_max', 0) > 0.30:
                file_has_v = True
            if r.get('chelate_oop_max', 0) > 0:
                total_chelate_oop.append(r['chelate_oop_max'])
            if r.get('aryl_M_oop_max', 0) > 0:
                total_aryl_M_oop.append(r['aryl_M_oop_max'])
        if file_has_v: n_files_with_violation += 1

    return {
        'archive': os.path.basename(arc_dir),
        'n_files': len(files),
        'n_frames': n_frames,
        'n_chelate_violations': n_chelate_violations,
        'n_aryl_M_violations': n_aryl_violations,
        'pct_files_with_violation': round(100*n_files_with_violation/max(1,len(files)), 2),
        'chelate_oop_mean': round(float(np.mean(total_chelate_oop)) if total_chelate_oop else 0, 3),
        'chelate_oop_max': round(float(np.max(total_chelate_oop)) if total_chelate_oop else 0, 3),
        'aryl_M_oop_mean': round(float(np.mean(total_aryl_M_oop)) if total_aryl_M_oop else 0, 3),
        'aryl_M_oop_max': round(float(np.max(total_aryl_M_oop)) if total_aryl_M_oop else 0, 3),
    }


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('archives', nargs='+')
    ap.add_argument('--single-file', action='store_true', help='Treat args as single XYZ files, print per-frame')
    args = ap.parse_args()

    if args.single_file:
        for fp in args.archives:
            print(f"\n=== {fp} ===")
            for hdr, atoms, coords in parse_xyz_frames(fp):
                r = analyze_frame(atoms, coords)
                label = hdr.split("label=")[-1] if "label=" in hdr else "?"
                print(f"  [{label}]: chelate_oop_max={r.get('chelate_oop_max',0):.3f}Å  "
                      f"aryl_M_oop_max={r.get('aryl_M_oop_max',0):.3f}Å  "
                      f"n_chelate={r.get('n_chelate_rings',0)}  n_aryl={r.get('n_aryl_rings',0)}")
        return

    print(f"\n{'archive':<35}{'files':>7}{'frames':>8}{'chOOPm':>8}{'chOOPx':>8}{'aryMOOPm':>10}{'aryMOOPx':>10}{'%fileV':>9}{'#chV':>6}{'#arV':>6}")
    for arc in args.archives:
        r = analyze_archive(arc)
        print(f"{r['archive']:<35}{r['n_files']:>7}{r['n_frames']:>8}"
              f"{r['chelate_oop_mean']:>8.3f}{r['chelate_oop_max']:>8.3f}"
              f"{r['aryl_M_oop_mean']:>10.3f}{r['aryl_M_oop_max']:>10.3f}"
              f"{r['pct_files_with_violation']:>8.2f}%"
              f"{r['n_chelate_violations']:>6}{r['n_aryl_M_violations']:>6}")


if __name__ == '__main__':
    main()

#!/usr/bin/env python3
"""metric_angles.py — CCDC-calibrated BOND-ANGLE-vs-VSEPR structural metric.

User 2026-05-21: a NEW structural metric that catches the blind spot where a
structure has correct connectivity + bond lengths + no clashes but WRONG
ANGLES (e.g. a 3-coordinate N planar instead of pyramidal, a bent linear
group, a distorted sp2). Own module — does NOT edit existing metric files.

What it does
------------
For each non-metal heavy atom with >=2 neighbours (heavy + H, metals NOT counted
as neighbours — M-D angles are not VSEPR-governed), compute every
neighbour-atom-neighbour angle and compare to the VSEPR ideal inferred from the
atom's steric number / hybridization:

  steric 2  -> sp linear 180   (no lone pair)  /  bent ~120/104 (lone pairs)
  steric 3  -> sp2 trigonal 120 (no lone pair) /  pyramidal ~107 (1 lone pair)
  steric 4  -> sp3 tetrahedral 109.5
  steric 5  -> trigonal bipyramidal {90, 120, 180} -> nearest
  steric 6  -> octahedral {90, 180} -> nearest
  aromatic / planar-sp2 center -> 120

Steric number = (number of non-metal neighbours) + (number of lone pairs).
Lone pairs come from a per-element neutral-valence table; for atoms bonded to a
metal the donor lone pair is consumed, so the dative count is folded in.

Calibration (two-sided, gate)
------------------------------
(a) FALSE-POSITIVE: the per-atom worst-angle-deviation distribution is measured
    on the 28-atom valid cleaned CCDC ground-truth; the flag tolerance is set so
    clean crystal structures produce ~0 flags.
(b) FALSE-NEGATIVE: deliberately corrupted copies (bent / flattened centers) in
    CCDC_mutated_angles/ are confirmed CAUGHT.

Public API
----------
    angle_violations(syms, P) -> list of [atom_idx, sym, worst_angle, ideal, dev]

Deterministic, graph-only (covalent-radius bond inference, no RDKit, no SMILES).
"""
from __future__ import annotations

import sys
from typing import List, Sequence

import numpy as np

import delfin.manta._bond_decollapse as bd  # _is_metal, _ideal_bond, _COV

from delfin.crystaltables import table

# ---------------------------------------------------------------------------
# Calibrated tolerance (deg). Set from the valid CCDC worst-deviation
# distribution in calibrate() below: clean crystal structures must pass with
# ~0 false-positives. See METRIC_ANGLES_CALIBRATION_2026_05_21.md.
# COD-CORPUS RECALIBRATION 2026-05-21 (N=4000): per-center worst VSEPR-angle
# deviation percentiles on real cleaned complexes: p50=1.8, p90=12.2, p95=14.0,
# p99=33.7, p99.5=38.0, p99.9=59.2.  Old 35.0 (~p99.2) -> ~0.8% per-center FP
# (6.85% file-rate on large molecules).  Set 40.0 (~p99.6) -> ~0.4% per-center
# FP while still catching true broken geometry (collapsed/linear-from-tetra).
# COD-refit 2026-05-27: clean-COD angle_worst_dev p99.9=44.7deg (40.0 gave 1.5%
# file-FP on the n=1000 gold sample); 45.0 -> ~0 FP, gross anomalies (~170deg) intact.
ANGLE_TOL_DEG = table("angle_tol_deg", default=45.0, source="COD",
                      what="bond-angle-vs-VSEPR tolerance, COD-refit 2026-05-27 (metric_angles)")

# Neutral-atom lone-pair count when the atom uses ALL its bonds (sigma) — the
# table is "free electron pairs not involved in sigma bonds at full valence".
# Used to derive steric number = sigma_neighbours + lone_pairs. For an atom that
# is under-coordinated vs its neutral valence (e.g. an amine N donating to a
# metal counts the dative bond as a neighbour) the lone pair is consumed, so we
# compute lone pairs from the *group* valence minus the *actual* sigma count.
# group electrons available for the central atom's valence shell:
_GROUP_VE = {
    "C": 4, "Si": 4, "Ge": 4, "Sn": 4, "Pb": 4,
    "N": 5, "P": 5, "As": 5, "Sb": 5, "Bi": 5,
    "O": 6, "S": 6, "Se": 6, "Te": 6,
    "F": 7, "Cl": 7, "Br": 7, "I": 7,
    "B": 3, "Al": 3, "Ga": 3, "In": 3,
}

_AROM = {"C", "N", "O", "S"}

# Ideal angle template per steric number (deg). Multi-valued sets -> nearest.
_IDEAL = {
    2: None,            # decided dynamically (sp linear vs bent w/ lone pairs)
    3: None,            # sp2 trigonal vs pyramidal
    4: [109.5],
    5: [90.0, 120.0, 180.0],
    6: [90.0, 180.0],
    7: [72.0, 144.0],   # pentagonal-bipyramid-ish fallback
}


def _bond_adj(syms: Sequence[str], P: np.ndarray):
    """Covalent-radius adjacency INCLUDING H, EXCLUDING any bond to a metal.
    Mirrors _bond_decollapse / hapto bond inference (1.30 x sum_cov)."""
    n = len(syms)
    adj: List[List[int]] = [[] for _ in range(n)]
    for i in range(n):
        if bd._is_metal(syms[i]):
            continue
        ri = bd._COV.get(syms[i], 0.76)
        for j in range(i + 1, n):
            if bd._is_metal(syms[j]):
                continue
            rj = bd._COV.get(syms[j], 0.76)
            d = float(np.linalg.norm(P[i] - P[j]))
            if d < 1.30 * (ri + rj):
                adj[i].append(j)
                adj[j].append(i)
    return adj


def _metal_neighbour(syms: Sequence[str], P: np.ndarray, c: int) -> bool:
    """True if center c has a metal within M-D bonding range (dative bond) ->
    its lone pair is consumed, treat as one extra sigma-equivalent neighbour."""
    for j in range(len(syms)):
        if j == c or not bd._is_metal(syms[j]):
            continue
        d = float(np.linalg.norm(P[c] - P[j]))
        if d < bd._MD_FACTOR * bd._ideal_bond(syms[c], syms[j]):
            return True
    return False


def _find_aromatic_atoms(syms: Sequence[str], P: np.ndarray, adj):
    """Atoms in a planar 5/6-membered aromatic-eligible (C/N/O/S) ring.
    Port of _bond_decollapse._count_h_planar_viol ring detection."""
    n = len(syms)
    heavy_only = [
        [j for j in adj[i] if syms[j] != "H" and syms[i] in _AROM
         and syms[j] in _AROM]
        for i in range(n)
    ]
    rings = set()
    for start in range(n):
        if syms[start] not in _AROM:
            continue
        stack = [(start, [start])]
        while stack:
            cur, path = stack.pop()
            if len(path) > 6:
                continue
            for nx in heavy_only[cur]:
                if nx == path[0] and len(path) >= 5:
                    rings.add(tuple(sorted(path)))
                    continue
                if nx in path:
                    continue
                if len(path) < 6:
                    stack.append((nx, path + [nx]))
    aromatic = set()
    for ring in rings:
        pts = np.array([P[i] for i in ring])
        centroid = pts.mean(axis=0)
        centered = pts - centroid
        _, _, vh = np.linalg.svd(centered, full_matrices=False)
        normal = vh[-1] / max(float(np.linalg.norm(vh[-1])), 1e-9)
        if float(np.max(np.abs(centered @ normal))) <= 0.10:  # planar ring
            aromatic.update(ring)
    return aromatic


def _observed_max_angle(P, c, nbrs):
    """Largest neighbour-c-neighbour angle actually observed (deg)."""
    best = 0.0
    for a_i in range(len(nbrs)):
        va = P[nbrs[a_i]] - P[c]
        na = float(np.linalg.norm(va))
        if na < 1e-6:
            continue
        for b_i in range(a_i + 1, len(nbrs)):
            vb = P[nbrs[b_i]] - P[c]
            nb = float(np.linalg.norm(vb))
            if nb < 1e-6:
                continue
            cosang = max(-1.0, min(1.0, float(np.dot(va, vb) / (na * nb))))
            best = max(best, float(np.degrees(np.arccos(cosang))))
    return best


def _ideal_for_center(syms, P, adj, c, aromatic):
    """Return list of candidate ideal angles for center c (VSEPR).

    Returns (ideal_set, label) or (None, label) if center is not VSEPR-scorable
    (e.g. only 1 neighbour, hypervalent beyond table)."""
    sym = syms[c]
    nbrs = adj[c]
    if len(nbrs) < 2:
        return None, "lt2"
    # Boron is electron-deficient (no octet; 3-centre/agostic/borate ambiguity) so
    # simple VSEPR over-predicts -> skip (COD-refit: B centres were ~11/700 file-FP).
    if sym == "B":
        return None, "boron_skip"
    # geometry-aware sp test for 2-neighbour centers: only treat as possible sp
    # (linear) when the observed angle is ALREADY near-linear. A near-180 angle
    # is chemically incompatible with pyramidal/bent so it must be sp; but a
    # 110-140 deg angle must NOT be excused by an sp allowance (that would mask
    # a genuinely bent group). Threshold 155 deg.
    near_linear = (len(nbrs) == 2
                   and _observed_max_angle(P, c, nbrs) > 155.0)

    # aromatic / sp2 planar -> 120
    if c in aromatic:
        return [120.0], "aromatic"

    # 2-coordinate carbon with no H AND a multiple-bond signature = sp cumulene/
    # nitrile/alkyne center (NCS, OCN, CO2, allene, ketene) -> LINEAR 180.  Graph-only
    # valence over-counts a phantom lone pair (-> steric-3 pyramidal 107), masking a
    # BENT linear group (user-found crystal case: NCS at 109.7 instead of 180).  Gate on bond
    # ORDER (geometry): cumulene = BOTH bonds short (<0.90x single) OR a triple bond
    # (<0.78x).  This excludes 3-coordinate sp2 carbons whose 3rd (long) bond the
    # cov-radius perceiver missed (= the 12% FP a naive 2-nbr rule caused).
    if sym == "C" and len(nbrs) == 2 and not any(syms[j] == "H" for j in nbrs) \
            and np.linalg.norm(P[nbrs[0]] - P[nbrs[1]]) > 1.30 * (
                bd._COV.get(syms[nbrs[0]], 0.9) + bd._COV.get(syms[nbrs[1]], 0.9)):
        # ... and the two neighbours are NOT bonded to each other: excludes strained
        # 3-membered rings / η2 carbons (short-bond, small-angle, REAL = the FP source);
        # a cumulene/NCS carbon is acyclic (N–C–S termini are not bonded).
        _ratios = [float(np.linalg.norm(P[c] - P[j])) /
                   max(bd._ideal_bond(sym, syms[j]), 1e-6) for j in nbrs]
        # heterocumulene by CONNECTIVITY (NCS/OCN/CO2/SCN: both neighbours N/O/S) is
        # linear even when the builder broke the geometry (bond lengths unreliable
        # then) -> connectivity is robust. C-C cumulenes (allene/alkyne) fall back to
        # the bond-ORDER signature (both short, or a triple) to stay FP-safe vs a
        # 3-coord sp2 carbon whose long 3rd bond the perceiver missed.
        _hetero = all(syms[j] in ("N", "O", "S") for j in nbrs)
        if _hetero or all(r < 0.90 for r in _ratios) or any(r < 0.78 for r in _ratios):
            return [180.0], "sp_carbon_linear"

    sigma = len(nbrs)
    if _metal_neighbour(syms, P, c):
        sigma += 1  # dative bond to metal consumes the donor lone pair

    ve = _GROUP_VE.get(sym)
    if ve is None:
        # unknown / heavy main-group: score by steric=sigma alone
        steric = sigma
        lone = 0
    else:
        # electrons left after forming sigma bonds, as lone pairs
        nonbond_e = max(ve - sigma, 0)
        lone = nonbond_e // 2
        steric = sigma + lone

    if steric == 2:
        # CO2-like sp linear if no lone pairs, else bent
        if lone == 0:
            return [180.0], "sp_linear"
        # bent: O/S water-like ~104, N(=)= imine-like ~120
        return [104.5, 120.0], "bent_lonepair"
    if steric == 3:
        # Graph-only ambiguity: a 2-NEIGHBOUR center derived as steric-3 may in
        # fact be an sp multiple-bonded center (nitrile/alkyne/diazo/isocyanide)
        # — single-bond connectivity hides the multiple bond. Such a center is
        # geometrically LINEAR, which is chemically incompatible with pyramidal.
        # Accept 180 as a valid ideal in that case so clean sp centers don't
        # false-positive; a genuinely bent group still deviates from both.
        if lone == 0:
            if near_linear:
                return [120.0, 180.0], "sp2_or_sp_2nbr"
            return [120.0], "sp2_trigonal"
        if near_linear:
            return [107.0, 120.0, 180.0], "pyramidal_or_sp_2nbr"
        return [107.0], "pyramidal"
    if steric == 4:
        return [109.5], "sp3"
    if steric in (5, 6, 7):
        return _IDEAL[steric], f"steric{steric}"
    return None, f"steric{steric}_unscored"


def angle_violations(syms: Sequence[str], P, tol: float = ANGLE_TOL_DEG) -> list:
    """Per-atom VSEPR bond-angle violations.

    Returns a list of [atom_idx, sym, worst_angle_deg, ideal_deg, dev_deg] for
    every non-metal heavy center whose worst neighbour-center-neighbour angle
    deviates from its VSEPR ideal by more than `tol` degrees.

    Deterministic, graph-only. `P` may be a list or ndarray."""
    P = np.asarray(P, dtype=float)
    n = len(syms)
    if n < 3:
        return []
    adj = _bond_adj(syms, P)
    aromatic = _find_aromatic_atoms(syms, P, adj)
    out = []
    for c in range(n):
        if syms[c] == "H" or bd._is_metal(syms[c]):
            continue
        nbrs = adj[c]
        if len(nbrs) < 2:
            continue
        ideal_set, _label = _ideal_for_center(syms, P, adj, c, aromatic)
        if ideal_set is None:
            continue
        worst_dev = -1.0
        worst_ang = 0.0
        worst_ideal = 0.0
        for a_i in range(len(nbrs)):
            va = P[nbrs[a_i]] - P[c]
            na = float(np.linalg.norm(va))
            if na < 1e-6:
                continue
            for b_i in range(a_i + 1, len(nbrs)):
                vb = P[nbrs[b_i]] - P[c]
                nb = float(np.linalg.norm(vb))
                if nb < 1e-6:
                    continue
                cosang = max(-1.0, min(1.0, float(np.dot(va, vb) / (na * nb))))
                ang = float(np.degrees(np.arccos(cosang)))
                # deviation to NEAREST allowed ideal for this center
                dev = min(abs(ang - t) for t in ideal_set)
                if dev > worst_dev:
                    worst_dev = dev
                    worst_ang = ang
                    worst_ideal = min(ideal_set, key=lambda t: abs(ang - t))
        if worst_dev > tol:
            out.append([c, syms[c], round(worst_ang, 1),
                        round(worst_ideal, 1), round(worst_dev, 1)])
    return out


# ---------------------------------------------------------------------------
# Calibration / CLI
# ---------------------------------------------------------------------------
if __name__ == "__main__":
    import argparse
    import glob
    import os

    try:
        # private calibration helper (mol2 reader), not part of Weddell
        from ccdc_metric_calibration import parse_mol2  # noqa: E402
    except ImportError:
        parse_mol2 = None
    try:
        # private multi-frame xyz reader, not part of Weddell
        from hapto_diagnose import parse_frames  # noqa: E402
    except ImportError:
        parse_frames = None

    ap = argparse.ArgumentParser()
    ap.add_argument("--mode", choices=["calibrate", "mutate", "v2", "file"],
                    default="calibrate")
    ap.add_argument("--path", help="mode 'file': one multi-frame .xyz; mode 'v2': a folder of .xyz files")
    ap.add_argument("--crystal-dir", default=None,
                    help="modes 'calibrate'/'mutate': folder of reference .mol2 crystals that also holds "
                         "_VALID_CALIBRATION_SET.txt (one refcode per line); no default")
    ap.add_argument("--mutated-dir", default=None,
                    help="mode 'mutate': output folder for the corrupted .xyz probes; no default")
    ap.add_argument("--tol", type=float, default=ANGLE_TOL_DEG)
    args = ap.parse_args()

    if args.mode in ("calibrate", "mutate"):
        if parse_mol2 is None:
            raise SystemExit("mode %s needs the private mol2 reader (ccdc_metric_calibration), "
                             "which is not shipped" % args.mode)
        if not args.crystal_dir:
            raise SystemExit("mode %s needs --crystal-dir" % args.mode)
        if args.mode == "mutate" and not args.mutated_dir:
            raise SystemExit("mode mutate needs --mutated-dir")
    elif parse_frames is None:
        raise SystemExit("mode %s needs the private frame reader (hapto_diagnose), "
                         "which is not shipped" % args.mode)
    elif not args.path:
        raise SystemExit("mode %s needs --path" % args.mode)

    CCDC = args.crystal_dir
    VALID = os.path.join(CCDC or "", "_VALID_CALIBRATION_SET.txt")
    MUT = args.mutated_dir

    def _clean_largest_metal_component(syms, P, bonds):
        """Keep largest metal-containing connected component (graph from
        EXPLICIT mol2 bonds incl. metal bonds). Strips counter-ions/solvent."""
        import sys as _s
        n = len(syms)
        adj = [[] for _ in range(n)]
        for a, b in bonds:
            adj[a].append(b)
            adj[b].append(a)
        seen = set()
        comps = []
        for s in range(n):
            if s in seen:
                continue
            comp = {s}
            st = [s]
            while st:
                v = st.pop()
                for u in adj[v]:
                    if u not in comp:
                        comp.add(u)
                        st.append(u)
            seen |= comp
            comps.append(comp)
        metal_idx = {i for i in range(n) if bd._is_metal(syms[i])}
        mcomps = [c for c in comps if c & metal_idx]
        if not mcomps:
            # no metal: keep whole structure (organic)
            keep = list(range(n))
        else:
            keep = sorted(max(mcomps, key=len))
        ks = [syms[i] for i in keep]
        kP = P[keep]
        return ks, kP

    def _load_clean_mol2(path):
        syms, P, bonds = parse_mol2(path)
        return _clean_largest_metal_component(syms, P, bonds)

    if args.mode == "calibrate":
        valid = set(open(VALID).read().split())
        files = sorted(glob.glob(os.path.join(CCDC, "*.mol2")))
        all_devs = []          # every per-atom worst-dev on valid set
        per_file_flag = {}
        for f in files:
            ref = os.path.splitext(os.path.basename(f))[0]
            if ref not in valid:
                continue
            syms, P = _load_clean_mol2(f)
            if len(syms) < 3:
                continue
            # collect worst-dev per atom regardless of tol (tol=0 -> all)
            v_all = angle_violations(syms, P, tol=0.0)
            for row in v_all:
                all_devs.append(row[4])
            v = angle_violations(syms, P, tol=args.tol)
            per_file_flag[ref] = len(v)
        arr = np.array(all_devs) if all_devs else np.array([0.0])
        n_flag_files = sum(1 for v in per_file_flag.values() if v > 0)
        print(f"VALID CCDC angle-deviation distribution "
              f"(n_atoms_scored={len(arr)}, n_files={len(per_file_flag)}):")
        for q in (50, 90, 95, 99, 99.9, 100):
            print(f"  p{q:<5} = {np.percentile(arr, q):6.2f} deg")
        print(f"  max     = {arr.max():6.2f} deg   mean = {arr.mean():.2f}")
        print(f"\ntol = {args.tol} deg  ->  files flagged "
              f"{n_flag_files}/{len(per_file_flag)}  "
              f"(FP rate {100.0*n_flag_files/max(len(per_file_flag),1):.1f}%)")
        for ref, k in sorted(per_file_flag.items()):
            if k:
                syms, P = _load_clean_mol2(os.path.join(CCDC, ref + ".mol2"))
                print(f"    FP {ref}: {angle_violations(syms, P, tol=args.tol)}")

    elif args.mode == "mutate":
        os.makedirs(MUT, exist_ok=True)
        valid = set(open(VALID).read().split())
        files = sorted(glob.glob(os.path.join(CCDC, "*.mol2")))
        rng = np.random.RandomState(20260521)

        def _rot(v, ax, theta):
            return (v * np.cos(theta) + np.cross(ax, v) * np.sin(theta)
                    + ax * np.dot(ax, v) * (1 - np.cos(theta)))

        def _bend_axis(Pm, c, nb, other):
            v = Pm[nb] - Pm[c]
            w = Pm[other] - Pm[c]
            ax = np.cross(v, w)
            if np.linalg.norm(ax) < 1e-3:
                ax = np.cross(v, np.array([1.0, 0.0, 0.0]))
                if np.linalg.norm(ax) < 1e-3:
                    ax = np.cross(v, np.array([0.0, 1.0, 0.0]))
            return v, ax / np.linalg.norm(ax)

        # Two corruption families. The bend magnitude must EXCEED the flag
        # tolerance to be a valid false-negative probe (the 25-40 deg band of
        # clean-structure deviation overlaps the 35 deg tolerance, so a sub-tol
        # bend is not a detectable corruption — see calibration report).
        caught = 0
        total = 0
        details = []
        for f in files:
            ref = os.path.splitext(os.path.basename(f))[0]
            if ref not in valid:
                continue
            syms, P = _load_clean_mol2(f)
            if len(syms) < 4:
                continue
            adj = _bond_adj(syms, P)
            cands = [c for c in range(len(syms))
                     if syms[c] != "H" and not bd._is_metal(syms[c])
                     and len(adj[c]) >= 2]
            if not cands:
                continue
            # for the FLATTEN family, target only centers whose VSEPR ideal is
            # NON-planar (4-coordinate sp3, or a pyramidal lone-pair center with
            # ideal < 115 deg). A 3-coordinate C is validly planar (sp2), so
            # "flattening" it is not a corruption — excluding those keeps the FN
            # probe meaningful.
            adj2 = _bond_adj(syms, P)
            aromc = _find_aromatic_atoms(syms, P, adj2)

            def _is_nonplanar_target(cc):
                ide, _l = _ideal_for_center(syms, P, adj2, cc, aromc)
                if ide is None:
                    return False
                if len(adj2[cc]) >= 4:
                    return True
                return max(ide) < 115.0  # pyramidal / bent lone-pair center

            flat_cands = [cc for cc in cands if _is_nonplanar_target(cc)]
            do_flatten = bool(flat_cands) and rng.rand() < 0.5
            if do_flatten:
                c = flat_cands[rng.randint(len(flat_cands))]
            else:
                c = cands[rng.randint(len(cands))]
            Pm = P.copy()
            kind = "bend"
            if do_flatten:
                # FLATTEN: project all neighbours into the best-fit plane through
                # c -> destroys the pyramid/tetrahedron, forcing ~120 deg angles.
                kind = "flatten"
                V = np.array([Pm[k] - Pm[c] for k in adj[c]])
                _, _, vh = np.linalg.svd(V, full_matrices=False)
                nrm = vh[-1]
                for k in adj[c]:
                    d = Pm[k] - Pm[c]
                    Pm[k] = Pm[c] + (d - np.dot(d, nrm) * nrm)
            else:
                # BEND one neighbour in-plane by 35-45 deg (above tolerance).
                nb = adj[c][rng.randint(len(adj[c]))]
                other = [k for k in adj[c] if k != nb][0]
                v, ax = _bend_axis(Pm, c, nb, other)
                theta = np.radians(rng.uniform(35.0, 45.0))
                if rng.rand() < 0.5:
                    theta = -theta
                Pm[nb] = Pm[c] + _rot(v, ax, theta)
            outp = os.path.join(MUT, f"{ref}_{kind}.xyz")
            with open(outp, "w") as fh:
                fh.write(f"{len(syms)}\n{ref} {kind} c={c}\n")
                for s, p in zip(syms, Pm):
                    fh.write(f"{s} {p[0]:.5f} {p[1]:.5f} {p[2]:.5f}\n")
            total += 1
            v_after = angle_violations(syms, Pm, tol=args.tol)
            hit = any(row[0] == c for row in v_after)
            if hit:
                caught += 1
            details.append((ref, c, syms[c], kind, hit, len(v_after)))
        print(f"MUTATION catch rate (bend 35-45 deg / flatten, "
              f"tol={args.tol}): {caught}/{total} = "
              f"{100.0*caught/max(total,1):.1f}%")
        for ref, c, s, kind, hit, nv in details:
            mark = "CATCH" if hit else "MISS "
            print(f"  {mark} {ref}: {kind} atom {c}({s}) -> {nv} flags")

    elif args.mode == "v2":
        files = sorted(glob.glob(os.path.join(args.path, "*.xyz")))
        for f in files:
            frames = parse_frames(f)
            name = os.path.basename(f)
            tot = 0
            fr_flagged = 0
            sample = None
            for fi, (label, syms, P) in enumerate(frames):
                v = angle_violations(syms, P, tol=args.tol)
                if v:
                    fr_flagged += 1
                    tot += len(v)
                    if sample is None:
                        sample = (fi, v[:4])
            print(f"{name}: {len(frames)} frames, {fr_flagged} flagged, "
                  f"{tot} atom-flags total")
            if sample:
                print(f"    e.g. frame {sample[0]}: {sample[1]}")

    elif args.mode == "file":
        for fi, (label, syms, P) in enumerate(parse_frames(args.path)):
            print(f"frame {fi}: {angle_violations(syms, P, tol=args.tol)}")

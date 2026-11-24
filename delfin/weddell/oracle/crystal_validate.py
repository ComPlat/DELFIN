#!/usr/bin/env python3
"""
crystal_validate.py  --  READ-ONLY ground-truth validation harness.

Compares fffree-built metal-complex structures against the local CCDC
crystal-structure gold standard (real XRD .mol2 files).  This is the
ground-truth judge for "is fffree's coordination geometry actually correct",
orthogonal to the internal detector metric basket.

It is fully read-only on delfin/ and on the CCDC archive; it only runs the
fffree builder (`_fffree_isomers`) in-process and compares geometry.

Per CCDC refcode it reports:
  built?        did fffree build (not None)?
  CN-match?     does fffree coordination number == crystal CN?
  mean M-D dev  mean |M-donor distance(fffree) - M-donor distance(crystal)| (A)
  shape match   RMSD (A) of the donor point-set after optimal (Kabsch)
                superposition, matched element-wise greedily.

USAGE
  DELFIN_FFFREE_BUILDER=1 PYTHONHASHSEED=0 \
    python crystal_validate.py \
    [--ccdc DIR] [--master FILE] [--csv OUT.csv] [--verbose]

  --ccdc DIR     folder of reference crystal .mol2 files, one per refcode
                 (default: the crystal folder of delfin.weddell._config, WEDDELL_CRYSTAL_DIR)
  --master FILE  SMILES pool with one <label>|<SMILES> line per system, where the
                 label contains the refcode (default: WEDDELL_SMILES_POOL)

Re-run after a fffree fix to see whether the CCDC match improved.
"""
from __future__ import annotations
import argparse
import math
import os
import re
import sys
from collections import Counter

from delfin.weddell import _config

# ---------------------------------------------------------------------------
# Defaults: the user's own data, configured through delfin.weddell._config (None when unset)
# ---------------------------------------------------------------------------
DEFAULT_CCDC = _config.crystal_dir()
DEFAULT_MASTER = _config.smiles_pool()

# Transition + main-group metals we treat as coordination centres.
METALS = {
    "Li", "Be", "Na", "Mg", "Al", "K", "Ca", "Sc", "Ti", "V", "Cr", "Mn",
    "Fe", "Co", "Ni", "Cu", "Zn", "Ga", "Rb", "Sr", "Y", "Zr", "Nb", "Mo",
    "Tc", "Ru", "Rh", "Pd", "Ag", "Cd", "In", "Sn", "Sb", "Cs", "Ba", "La",
    "Ce", "Pr", "Nd", "Sm", "Eu", "Gd", "Tb", "Dy", "Ho", "Er", "Tm", "Yb",
    "Lu", "Hf", "Ta", "W", "Re", "Os", "Ir", "Pt", "Au", "Hg", "Tl", "Pb",
    "Bi", "Th", "U", "Sg", "Hs",
}
# Donor elements (atoms that can bind a metal).  H is excluded.
DONOR_ELEMS = {"C", "N", "O", "P", "S", "Cl", "Br", "I", "F", "Se", "As", "B", "Si", "Te"}

# Covalent radii (A) for a generous M-donor bond cutoff.
COVRAD = {
    "H": 0.31, "B": 0.84, "C": 0.76, "N": 0.71, "O": 0.66, "F": 0.57,
    "Si": 1.11, "P": 1.07, "S": 1.05, "Cl": 1.02, "As": 1.19, "Se": 1.20,
    "Br": 1.20, "Te": 1.38, "I": 1.39,
    "Sc": 1.70, "Ti": 1.60, "V": 1.53, "Cr": 1.39, "Mn": 1.50, "Fe": 1.42,
    "Co": 1.38, "Ni": 1.24, "Cu": 1.32, "Zn": 1.22, "Y": 1.90, "Zr": 1.75,
    "Nb": 1.64, "Mo": 1.54, "Ru": 1.46, "Rh": 1.42, "Pd": 1.39, "Ag": 1.45,
    "Cd": 1.44, "Hf": 1.75, "Ta": 1.70, "W": 1.62, "Re": 1.51, "Os": 1.44,
    "Ir": 1.41, "Pt": 1.36, "Au": 1.36, "Hg": 1.32, "Pb": 1.46, "La": 2.07,
    "Ce": 2.04, "Sn": 1.39, "Al": 1.21, "Mg": 1.41, "Ca": 1.76, "Na": 1.66,
    "K": 2.03, "U": 1.96, "Th": 2.06, "Eu": 1.98, "Gd": 1.96, "Dy": 1.92,
    "In": 1.42, "Tl": 1.45, "Bi": 1.51, "Sb": 1.39,
}
DEFAULT_RAD = 1.5
# A pair is "bonded" if dist <= (r1 + r2) * BOND_TOL
BOND_TOL = 1.30
# Per-element absolute M-donor cutoffs (A).  Carbon backbone/aromatic atoms of a
# chelate ring routinely sit 2.5-2.7 A from the metal WITHOUT being bonded (the
# classic CN-counter overcount).  A real M-C sigma/pi bond is <= ~2.4 A, so we
# cap carbon tighter than the generic covalent-sum rule to avoid counting ring
# carbons as donors.  Applied as an upper bound ON TOP of the covalent rule.
ELEM_MAX_MD = {"C": 2.45}


# ---------------------------------------------------------------------------
# small linear-algebra helpers (no numpy dependency required, but use it if available)
# ---------------------------------------------------------------------------
try:
    import numpy as np
    _HAVE_NP = True
except Exception:                                    # pragma: no cover
    _HAVE_NP = False


def _dist(a, b):
    return math.sqrt((a[0] - b[0]) ** 2 + (a[1] - b[1]) ** 2 + (a[2] - b[2]) ** 2)


def _elem_from_label(label: str) -> str:
    """Strip digits/sybyl suffix from an atom label -> element symbol.
    e.g. 'Ti1'->'Ti', 'O.3'->'O', 'C16'->'C', 'H29A'->'H'."""
    s = label.split(".")[0]
    m = re.match(r"([A-Z][a-z]?)", s)
    return m.group(1) if m else s


# ---------------------------------------------------------------------------
# Parsers
# ---------------------------------------------------------------------------
def parse_mol2(path):
    """Return list of (elem, (x,y,z)).  Uses sybyl atom-type column for element."""
    atoms = []
    section = None
    with open(path) as fh:
        for line in fh:
            s = line.strip()
            if s.startswith("@<TRIPOS>"):
                section = s.split(">", 1)[1]
                continue
            if section != "ATOM" or not s or s.startswith("#"):
                continue
            parts = s.split()
            if len(parts) < 6:
                continue
            # cols: id name x y z sybyl_type ...
            try:
                x, y, z = float(parts[2]), float(parts[3]), float(parts[4])
            except ValueError:
                continue
            sybyl = parts[5]
            elem = _elem_from_label(sybyl)
            # sybyl sometimes lowercases (e.g. 'Du'); normalise via the atom name too
            if elem not in COVRAD and elem not in METALS:
                elem = _elem_from_label(parts[1])
            atoms.append((elem, (x, y, z)))
    return atoms


def parse_xyz(text):
    """Return list of (elem, (x,y,z)) from an xyz string.

    Handles BOTH standard XYZ (count line + comment line + atoms) AND the
    HEADER-LESS block emitted by fffree's converter _xyz() (atoms start on
    line 0, no count/comment).  A line is treated as an atom iff its 2nd-4th
    tokens parse as floats."""
    atoms = []
    for line in text.splitlines():
        p = line.split()
        if len(p) < 4:
            continue
        try:
            x, y, z = float(p[1]), float(p[2]), float(p[3])
        except ValueError:
            continue                 # count line, comment line, or junk
        # first token must look like an element symbol (letters)
        if not re.match(r"^[A-Za-z]{1,2}[0-9+\-]*$", p[0]):
            continue
        atoms.append((_elem_from_label(p[0]), (x, y, z)))
    return atoms


# ---------------------------------------------------------------------------
# Coordination-sphere extraction
# ---------------------------------------------------------------------------
def find_metal(atoms):
    """Return index of the (first / highest-Z) metal atom, or None."""
    metal_idx = [i for i, (e, _) in enumerate(atoms) if e in METALS]
    if not metal_idx:
        return None
    # if several metals, pick the one with the most donor neighbours (the main centre)
    if len(metal_idx) == 1:
        return metal_idx[0]
    best, best_cn = metal_idx[0], -1
    for mi in metal_idx:
        cn = len(coord_sphere(atoms, mi)[0])
        if cn > best_cn:
            best, best_cn = mi, cn
    return best


def coord_sphere(atoms, mi):
    """Donor atoms bonded to metal index mi.
    Returns (donors, metal_pos) where donors = list of (elem, pos, dist)."""
    me, mp = atoms[mi]
    mr = COVRAD.get(me, DEFAULT_RAD)
    donors = []
    for j, (e, p) in enumerate(atoms):
        if j == mi or e == "H" or e not in DONOR_ELEMS:
            continue
        d = _dist(mp, p)
        cutoff = (mr + COVRAD.get(e, DEFAULT_RAD)) * BOND_TOL
        cutoff = min(cutoff, ELEM_MAX_MD.get(e, cutoff))
        if d <= cutoff:
            donors.append((e, p, d))
    return donors, mp


# ---------------------------------------------------------------------------
# Shape comparison: greedy element-matched Kabsch RMSD of donor point sets
# ---------------------------------------------------------------------------
def _kabsch_rmsd(P, Q):
    """RMSD of two Nx3 point sets after optimal rotation (both pre-centred)."""
    if not _HAVE_NP:
        # crude fallback: no rotation, just centred RMSD
        c = lambda A: [
            [a[i] - sum(b[i] for b in A) / len(A) for i in range(3)] for a in A
        ]
        Pc, Qc = c(P), c(Q)
        return math.sqrt(sum(_dist(p, q) ** 2 for p, q in zip(Pc, Qc)) / len(P))
    Pa = np.array(P, float)
    Qa = np.array(Q, float)
    Pa = Pa - Pa.mean(0)
    Qa = Qa - Qa.mean(0)
    H = Pa.T @ Qa
    U, S, Vt = np.linalg.svd(H)
    d = np.sign(np.linalg.det(Vt.T @ U.T))
    D = np.diag([1, 1, d])
    R = Vt.T @ D @ U.T
    Pr = Pa @ R.T
    return float(np.sqrt(((Pr - Qa) ** 2).sum(1).mean()))


def _match_donors(don_a, don_b):
    """Greedy element-aware pairing of donor sets by nearest M-distance,
    so that the Kabsch RMSD compares chemically-comparable atoms.
    don_* are lists of (elem, pos, dist).  Returns (Pa, Pb) matched coord lists."""
    used_b = [False] * len(don_b)
    Pa, Pb = [], []
    # sort donors of A by distance for stable greedy matching
    for ea, pa, da in sorted(don_a, key=lambda t: t[2]):
        best_j, best_cost = -1, 1e9
        for j, (eb, pb, db) in enumerate(don_b):
            if used_b[j]:
                continue
            cost = abs(da - db) + (0.0 if eb == ea else 5.0)  # heavy element-mismatch penalty
            if cost < best_cost:
                best_cost, best_j = cost, j
        if best_j >= 0:
            used_b[best_j] = True
            Pa.append(pa)
            Pb.append(don_b[best_j][1])
    return Pa, Pb


# ---------------------------------------------------------------------------
# refcode -> SMILES map from master pool
# ---------------------------------------------------------------------------
def build_refcode_map(master_path, refcodes):
    """Map refcode -> (label, smiles). Match if refcode token appears in label."""
    out = {}
    with open(master_path) as fh:
        for line in fh:
            line = line.strip()
            if "|" not in line:
                continue
            lab, smi = line.split("|", 1)
            up = lab.upper()
            for rc in refcodes:
                if rc.upper() in up and rc not in out:
                    out[rc] = (lab, smi)
    return out


# ---------------------------------------------------------------------------
# fffree builder
# ---------------------------------------------------------------------------
def run_fffree(smiles):
    """Return list of (xyz, label) or None.  Imports lazily so the module can
    be inspected without the delfin env."""
    from delfin.manta.converter_backend import _fffree_isomers
    return _fffree_isomers(smiles)


# ---------------------------------------------------------------------------
# Per-refcode comparison
# ---------------------------------------------------------------------------
def compare_one(ccdc_atoms, xyz_text):
    """Compare the metal coordination of one fffree isomer to the crystal.
    Returns dict of metrics or None if no metal in one of them."""
    mi_c = find_metal(ccdc_atoms)
    f_atoms = parse_xyz(xyz_text)
    mi_f = find_metal(f_atoms)
    if mi_c is None or mi_f is None:
        return None
    don_c, _ = coord_sphere(ccdc_atoms, mi_c)
    don_f, _ = coord_sphere(f_atoms, mi_f)
    cn_c, cn_f = len(don_c), len(don_f)
    # M-D distance comparison via element-matched sorted distances
    Pa, Pb = _match_donors(don_f, don_c)
    n = min(len(Pa), len(Pb))
    # mean M-D deviation: pair fffree donor distances to crystal by greedy element match
    md_devs = []
    used = [False] * len(don_c)
    for ef, pf, df in sorted(don_f, key=lambda t: t[2]):
        best_j, best_cost = -1, 1e9
        for j, (ec, pc, dc) in enumerate(don_c):
            if used[j]:
                continue
            cost = abs(df - dc) + (0.0 if ec == ef else 5.0)
            if cost < best_cost:
                best_cost, best_j = cost, j
        if best_j >= 0:
            used[best_j] = True
            md_devs.append(abs(df - don_c[best_j][2]))
    mean_md = sum(md_devs) / len(md_devs) if md_devs else float("nan")
    rmsd = _kabsch_rmsd(Pa[:n], Pb[:n]) if n >= 3 else float("nan")
    return {
        "cn_crystal": cn_c,
        "cn_fffree": cn_f,
        "cn_match": cn_c == cn_f,
        "mean_md_dev": mean_md,
        "shape_rmsd": rmsd,
        "metal": ccdc_atoms[mi_c][0],
        "donor_elems_crystal": "".join(sorted(e for e, _, _ in don_c)),
        "donor_elems_fffree": "".join(sorted(e for e, _, _ in don_f)),
    }


# ---------------------------------------------------------------------------
# Main scorecard
# ---------------------------------------------------------------------------
def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--ccdc", default=DEFAULT_CCDC,
                    help="folder of reference crystal .mol2 files (default: WEDDELL_CRYSTAL_DIR)")
    ap.add_argument("--master", default=DEFAULT_MASTER,
                    help="SMILES pool, one <label>|<SMILES> line per system (default: WEDDELL_SMILES_POOL)")
    ap.add_argument("--csv", default=None, help="optional CSV output path")
    ap.add_argument("--verbose", action="store_true")
    args = ap.parse_args()
    if not args.ccdc or not os.path.isdir(args.ccdc):
        sys.exit("crystal_validate: no reference crystal folder (pass --ccdc DIR or set WEDDELL_CRYSTAL_DIR)")
    if not args.master or not os.path.isfile(args.master):
        sys.exit("crystal_validate: no SMILES pool (pass --master FILE or set WEDDELL_SMILES_POOL)")

    if os.environ.get("DELFIN_FFFREE_BUILDER") != "1":
        sys.stderr.write("WARN: DELFIN_FFFREE_BUILDER != 1; fffree builder may be disabled.\n")

    mol2s = sorted(
        f for f in os.listdir(args.ccdc)
        if f.endswith(".mol2")
    )
    refcodes = [f[:-5] for f in mol2s]
    rc_map = build_refcode_map(args.master, refcodes)

    rows = []
    n_total = len(refcodes)
    n_mapped = 0
    n_built = 0

    for f in mol2s:
        rc = f[:-5]
        if rc not in rc_map:
            rows.append({"refcode": rc, "status": "no-smiles"})
            continue
        n_mapped += 1
        lab, smi = rc_map[rc]
        ccdc_atoms = parse_mol2(os.path.join(args.ccdc, f))
        try:
            res = run_fffree(smi)
        except Exception as e:
            rows.append({"refcode": rc, "status": "build-error",
                         "label": lab, "err": f"{type(e).__name__}: {e}"})
            continue
        if not res:
            rows.append({"refcode": rc, "status": "not-built", "label": lab})
            continue
        n_built += 1
        # compare every isomer; keep the BEST (lowest mean M-D dev) -- fffree
        # enumerates isomers; the crystal is one specific isomer, so best-match
        # is the fair comparison of geometric fidelity.
        best = None
        for xyz, isolab in res:
            m = compare_one(ccdc_atoms, xyz)
            if m is None:
                continue
            key = (0 if m["cn_match"] else 1,
                   m["mean_md_dev"] if not math.isnan(m["mean_md_dev"]) else 1e9)
            if best is None or key < best[0]:
                best = (key, m, isolab)
        if best is None:
            rows.append({"refcode": rc, "status": "no-metal", "label": lab,
                         "n_isomers": len(res)})
            continue
        _, m, isolab = best
        rows.append({"refcode": rc, "status": "ok", "label": lab,
                     "n_isomers": len(res), "best_isomer": isolab, **m})

    # ---- scorecard -----------------------------------------------------
    ok = [r for r in rows if r.get("status") == "ok"]
    cn_match = [r for r in ok if r["cn_match"]]
    md_vals = [r["mean_md_dev"] for r in ok if not math.isnan(r["mean_md_dev"])]
    rmsd_vals = [r["shape_rmsd"] for r in ok if not math.isnan(r["shape_rmsd"])]

    def mean(v):
        return sum(v) / len(v) if v else float("nan")

    def med(v):
        if not v:
            return float("nan")
        s = sorted(v)
        n = len(s)
        return s[n // 2] if n % 2 else (s[n // 2 - 1] + s[n // 2]) / 2

    print("=" * 78)
    print("CCDC GROUND-TRUTH SCORECARD  (fffree vs real XRD coordination)")
    print("=" * 78)
    print(f"CCDC golds total                 : {n_total}")
    print(f"  mapped to a master SMILES      : {n_mapped}")
    print(f"  fffree BUILDS (not None)       : {n_built}"
          f"  ({100*n_built/max(n_mapped,1):.0f}% of mapped)")
    print(f"  comparable (metal found)       : {len(ok)}")
    print("-" * 78)
    print(f"CN-match rate (fffree CN == XRD) : {len(cn_match)}/{len(ok)}"
          f"  ({100*len(cn_match)/max(len(ok),1):.0f}%)")
    print(f"mean M-D deviation               : mean {mean(md_vals):.3f} A"
          f" | median {med(md_vals):.3f} A   (n={len(md_vals)})")
    print(f"donor-set shape RMSD (Kabsch)    : mean {mean(rmsd_vals):.3f} A"
          f" | median {med(rmsd_vals):.3f} A   (n={len(rmsd_vals)})")
    print("=" * 78)

    # rank by quality (CN-match first, then M-D dev)
    ok_sorted = sorted(
        ok, key=lambda r: (0 if r["cn_match"] else 1, r["mean_md_dev"])
    )
    print("\nBEST (closest to crystal):")
    print(f"{'refcode':10} {'M':3} {'CNx':3} {'CNf':3} {'MDdev':>7} {'RMSD':>6}  best-isomer")
    for r in ok_sorted[:8]:
        print(f"{r['refcode']:10} {r['metal']:3} {r['cn_crystal']:<3} "
              f"{r['cn_fffree']:<3} {r['mean_md_dev']:7.3f} {r['shape_rmsd']:6.3f}"
              f"  {r['best_isomer']}")
    print("\nWORST (furthest from crystal):")
    print(f"{'refcode':10} {'M':3} {'CNx':3} {'CNf':3} {'MDdev':>7} {'RMSD':>6}  best-isomer")
    for r in ok_sorted[-8:][::-1]:
        print(f"{r['refcode']:10} {r['metal']:3} {r['cn_crystal']:<3} "
              f"{r['cn_fffree']:<3} {r['mean_md_dev']:7.3f} {r['shape_rmsd']:6.3f}"
              f"  {r['best_isomer']}")

    # status breakdown for the non-ok ones
    from collections import Counter as _C
    sb = _C(r["status"] for r in rows)
    print("\nstatus breakdown:", dict(sb))

    if args.verbose:
        print("\n--- per-refcode (all) ---")
        for r in rows:
            if r.get("status") == "ok":
                print(f"{r['refcode']:10} ok    M={r['metal']:3} "
                      f"CNx={r['cn_crystal']} CNf={r['cn_fffree']} "
                      f"match={r['cn_match']} MDdev={r['mean_md_dev']:.3f} "
                      f"RMSD={r['shape_rmsd']:.3f} "
                      f"don_x={r['donor_elems_crystal']} don_f={r['donor_elems_fffree']}")
            else:
                print(f"{r['refcode']:10} {r['status']}")

    if args.csv:
        import csv
        cols = ["refcode", "status", "label", "metal", "n_isomers", "best_isomer",
                "cn_crystal", "cn_fffree", "cn_match", "mean_md_dev", "shape_rmsd",
                "donor_elems_crystal", "donor_elems_fffree", "err"]
        with open(args.csv, "w", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=cols, extrasaction="ignore")
            w.writeheader()
            for r in rows:
                w.writerow(r)
        print(f"\nCSV written: {args.csv}")


if __name__ == "__main__":
    main()

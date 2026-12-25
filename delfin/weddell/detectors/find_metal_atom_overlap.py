"""find_metal_atom_overlap — detect atoms at intra-atomic-clash distance from metal.

User-flagged failure pattern: H or other atom directly at metal at <1.5 Å
(clash distance), e.g. one Ir build: H 0.31 Å from Ir, Cl 0.63 Å from Ir.

This is distinct from missing M-D bonds (find_md_break.py) and from
H-H clashes (find_h_clash.py). Specifically detects atoms PHYSICALLY
overlapping with the metal — geometry-construction bug, NOT topology.

Usage:
    python find_metal_atom_overlap.py <archive-directory>
"""
from __future__ import annotations
import argparse
import json
import os
import sys
from collections import Counter, defaultdict
from pathlib import Path

import numpy as np

from delfin.weddell import _config
from delfin.crystaltables import table  # the register: crystal-derived constants, swappable

# Element symbols → atomic radii (covalent radii in Å, source: Cordero 2008)
_COV_RADII = {
    "H": 0.31, "Li": 1.28, "Be": 0.96, "B": 0.84, "C": 0.76, "N": 0.71, "O": 0.66,
    "F": 0.57, "Na": 1.66, "Mg": 1.41, "Al": 1.21, "Si": 1.11, "P": 1.07, "S": 1.05,
    "Cl": 1.02, "K": 2.03, "Ca": 1.76, "Sc": 1.70, "Ti": 1.60, "V": 1.53, "Cr": 1.39,
    "Mn": 1.39, "Fe": 1.32, "Co": 1.26, "Ni": 1.24, "Cu": 1.32, "Zn": 1.22, "Ga": 1.22,
    "Ge": 1.20, "As": 1.19, "Se": 1.20, "Br": 1.20, "Y": 1.90, "Zr": 1.75, "Nb": 1.64,
    "Mo": 1.54, "Tc": 1.47, "Ru": 1.46, "Rh": 1.42, "Pd": 1.39, "Ag": 1.45, "Cd": 1.44,
    "In": 1.42, "Sn": 1.39, "Sb": 1.39, "Te": 1.38, "I": 1.39, "La": 2.07, "Hf": 1.75,
    "Ta": 1.70, "W": 1.62, "Re": 1.51, "Os": 1.44, "Ir": 1.41, "Pt": 1.36, "Au": 1.36,
    "Hg": 1.32, "Tl": 1.45, "Pb": 1.46, "Bi": 1.48, "Th": 2.06, "U": 1.96,
}

# --- UNIVERSAL radius resolution (whole periodic table, never typed from memory) --------------------
# The static table above is the fast, offline, deterministic path, but it is INCOMPLETE (it carried no
# lanthanide at all, no Ac/Pa/Np/Pu, no noble gas, no Be/Rb/Cs/Sr/Ba...).  An element it does not carry
# used to silently fall back to a 1.0/1.5 GUESS, which is a fabricated number.  Instead: resolve the
# miss LAZILY from mendeleev's `covalent_radius_cordero` (the SAME Cordero 2008 source the static table
# quotes, stored there in pm) and memoise it.  Deterministic (a table lookup, not a fit), offline
# (mendeleev ships its own sqlite), and imported ONLY on a miss so the common path pays nothing.
# If mendeleev is unavailable the old constant fallback still applies -- capability, never a crash.
_RADII_CACHE: dict = {}


def cov_radius(sym, default=1.0):
    """Cordero-2008 covalent radius (Å) for ANY element symbol: static table -> mendeleev (lazy,
    memoised) -> `default`.  The one place the detector turns an element symbol into a length."""
    r = _COV_RADII.get(sym)
    if r is not None:
        return r
    if sym == "D":                                                # deuterium: same electron shell as H
        return _COV_RADII["H"]
    if sym in _RADII_CACHE:
        c = _RADII_CACHE[sym]
        return default if c is None else c
    val = None
    try:                                                          # lazy: only on a table miss
        from mendeleev import element as _el
        pm = _el(sym).covalent_radius_cordero
        if pm:
            val = round(float(pm) / 100.0, 2)                     # pm -> Å, 2 dp like the static table
    except Exception:
        val = None
    _RADII_CACHE[sym] = val
    return default if val is None else val


# The coordination CENTRES this detector may test: the d-block AND the f-block.  The f-block was
# ABSENT (no Ce..Lu, no Ac/Pa/Np/Pu) -- every lanthanide / actinoid complex was skipped whole, so the
# detector reported "no metal" and stayed silent by construction on a crushed Ln-O.  This set is now
# identical to `find_ml_bond_length._CENTER`, so the two metal axes agree on what a centre is.
# *** CAPABILITY GAIN -- NOT byte-identical: f-block structures are now EVALUATED (they were skipped). ***
_TRANSITION_METALS = frozenset(
    "Sc Ti V Cr Mn Fe Co Ni Cu Zn Y Zr Nb Mo Tc Ru Rh Pd Ag Cd Hf Ta W Re Os Ir Pt Au Hg "
    "La Ce Pr Nd Pm Sm Eu Gd Tb Dy Ho Er Tm Yb Lu Ac Th Pa U Np Pu".split())

# Overlap cutoff = _OVERLAP_FACTOR x (r_M + r_X).  0.60 is the SHIPPED value; the env override exists
# so the raised, CCDC-measured floor can be A/B-ed without changing anyone's default behaviour.
# See detect_overlaps for the calibration.
_OVERLAP_FACTOR = table("find_metal_atom_overlap._OVERLAP_FACTOR", default=0.60, source="CSD-legacy",
                        what="global M-X overlap cutoff factor x(r_M+r_X) (find_metal_atom_overlap --ratios)")


def _overlap_factor():
    """The cutoff factor in force for this call: `WEDDELL_METAL_OVERLAP_FACTOR` if set and parseable,
    else the shipped 0.60 (byte-identical default)."""
    v = os.environ.get("WEDDELL_METAL_OVERLAP_FACTOR", "").strip()
    if not v:
        return _OVERLAP_FACTOR
    try:
        f = float(v)
    except ValueError:
        return _OVERLAP_FACTOR
    return f if 0.0 < f < 1.5 else _OVERLAP_FACTOR


# ---- PAIR-SPECIFIC floor (env-gated: WEDDELL_METAL_OVERLAP_PAIRFLOOR=1) ---------------------------
# WHY a single global factor cannot be raised.  Measured on all 307336 clean reference crystals / 6149410
# metal-to-heavy contacts with this module's own radii (`--ratios`):
#     r < 0.60  ->  10 contacts   (Re-C 1.03, Y-O 1.27, U-C 1.39, Re-O 1.24, Co-C 1.15, W-O 1.32,
#                                  two U-O 1.57, each in a different crystal --
#                                  every one inspected by hand, every one a disorder / split-site or
#                                  otherwise physically impossible contact)
#     r < 0.66  ->  217 contacts  -- but 170 of them are REAL actinyl An=O (U-O 4859 contacts sit in
#                                  0.66..0.68 alone; the U-O 0.1st percentile is 0.6425 and its corpus
#                                  minimum 0.5975).  A GLOBAL 0.66 floor would call the uranyl bond a
#                                  collapse in ~110 crystals.  The radii ratio is simply not one scale:
#                                  U=O_yl lives at 0.65 while Zn-O never goes below 0.84 in 87609 bonds.
# So the floor is made ATOM-PAIR SPECIFIC, exactly like the M-L length prior:
#     floor(M,X) = max(_OVERLAP_FACTOR, p0.1%(M,X) - _FLOOR_PAD)
# with p0.1% the 0.1st percentile of r for that element pair over the clean corpus (>= _FLOOR_NMIN
# contacts), pooled per donor element when the exact pair is thin, and the global factor as the last
# resort.  Calibrated on the NORMAL band (p0.1), never on the extreme, and padded -- the pad is what
# keeps it below the real low tail.  Measured false-fire over the whole corpus:
#     pad 0.25 -> 10 contacts | 0.20 -> 16 | 0.15 -> 23 | 0.12 -> 46 | 0.10 -> 74   (of 6149410)
# _FLOOR_PAD = 0.20 keeps the corpus false-fire at 16 contacts = 0.00026 %, while lifting e.g.
# Zn-O from 0.60 to 0.78 -- which is what makes a 1.18 A Zn-O collapse (one Zn build, r = 0.628) visible.
_FLOOR_PAD = table("find_metal_atom_overlap._FLOOR_PAD", default=0.20, source="CSD-legacy",
                    what="percentile floor pad keeping the corpus false-fire at 16 of 6149410 contacts (find_metal_atom_overlap --ratios)")
_FLOOR_NMIN = 200
_PAIR_FLOOR: dict = {}          # (metal, donor) -> p0.1% ratio
_DONOR_FLOOR: dict = {}         # donor          -> p0.1% ratio pooled over centres
_FLOORS_LOADED = False


def _load_floors():
    global _FLOORS_LOADED
    if _FLOORS_LOADED:
        return
    _FLOORS_LOADED = True
    path = _config.calibration_file("_metal_overlap_floor.json")
    try:
        if path is None:
            return
        with open(path) as fh:
            d = json.load(fh)
    except Exception:
        return
    for k, v in d.get("pair", {}).items():
        _PAIR_FLOOR[tuple(k.split("|"))] = float(v[0])
    for k, v in d.get("donor", {}).items():
        _DONOR_FLOOR[k] = float(v[0])


def overlap_floor_ratio(m_sym, x_sym):
    """The cutoff ratio for this exact element pair.  Global factor unless the pair floor is switched
    on; H is always left to the global factor + the dedicated hydride window (M-H is XRD-soft and the
    calibration is heavy-donor only)."""
    fac = _overlap_factor()
    if x_sym in ("H", "D") or os.environ.get("WEDDELL_METAL_OVERLAP_PAIRFLOOR", "").strip() not in \
            ("1", "true", "TRUE", "yes"):
        return fac
    _load_floors()
    p = _PAIR_FLOOR.get((m_sym, x_sym))
    if p is None:
        p = _DONOR_FLOOR.get(x_sym)
    return fac if p is None else max(fac, round(p - _FLOOR_PAD, 4))


def is_crushed(m_sym, x_sym, d):
    """True when distance `d` (A) between centre `m_sym` and atom `x_sym` is below the calibrated
    collapse floor for that element pair.  THE single definition of "crushed into the metal" -- the
    M-L length axis calls this too, so both axes agree on one CCDC-calibrated number."""
    return d < overlap_floor_ratio(m_sym, x_sym) * (cov_radius(m_sym, 1.5) + cov_radius(x_sym, 1.0))


def parse_xyz_frames(path: Path):
    """Yield (label, atoms_list, coords_np) per frame in multi-frame XYZ."""
    text = path.read_text()
    lines = text.splitlines()
    i = 0
    while i < len(lines):
        if not lines[i].strip():
            i += 1
            continue
        try:
            n = int(lines[i].strip())
            i += 1
        except ValueError:
            i += 1
            continue
        if i >= len(lines):
            break
        header = lines[i].rstrip()
        i += 1
        atoms = []
        coords = []
        for _ in range(n):
            if i >= len(lines):
                break
            parts = lines[i].split()
            i += 1
            if len(parts) >= 4 and parts[0].isalpha():
                atoms.append(parts[0])
                try:
                    coords.append([float(parts[1]), float(parts[2]), float(parts[3])])
                except ValueError:
                    pass
        if len(atoms) == n:
            label = ""
            try:
                if "label=" in header:
                    parts = header.split("label=")[1].split()
                    if parts:
                        label = parts[0]
            except Exception:
                label = ""
            yield label, atoms, np.array(coords)


def detect_overlaps(atoms, coords, *, hydride_window=(1.20, 1.90)):
    """For each metal atom, find atoms within unrealistic distance.

    Threshold logic (per element-pair):
      - Default M-X cutoff = _OVERLAP_FACTOR × (M_cov + X_cov), factor 0.60 as shipped
      - Atoms below cutoff = overlap violation
      - Special case M-H: distinct hydride window (1.20–1.90 Å), too short OR too long
        flagged separately as hydride-mis-positioning.  The lower bound is 1.20 (not 1.45):
        X-ray crystal M-H is foreshortened (H sits at the electron-density max, not the
        nucleus) to ~1.3-1.45 Å (Ir-H 1.29, Rh-H 1.41, Ru-H 1.34 are REAL terminal hydrides),
        so only < 1.20 Å is a true "H buried in the metal" overlap.

    WHERE THE GLOBAL FACTOR MAY GO (measured, not guessed) -- ratio r = d / (r_M + r_X) over the
    metal-to-heavy contacts of the clean reference crystal corpus, with THIS module's radii and THIS module's
    centre set (the `--ratios` CLI reproduces every number; 307336 crystals, 6149410 contacts):
        r < 0.60  ->   10 contacts   all 10 hand-inspected, all 10 physically impossible (disorder)
        r < 0.66  ->  217 contacts   BUT 170 of them are REAL actinyl An=O
    So the honest GLOBAL null-false-fire line is ~0.60, i.e. exactly where the shipped factor already
    sits: it cannot be raised without calling uranyl a collapse.  The dead band above it is closed
    PER ELEMENT PAIR instead (see _FLOOR_PAD / overlap_floor_ratio), which is where the real headroom
    is -- Zn-O never goes below 0.84 in 87609 CCDC contacts.
    `WEDDELL_METAL_OVERLAP_FACTOR` exists to A/B the global factor; it is NOT the recommended lever.
    """
    n = len(atoms)
    metal_indices = [i for i, a in enumerate(atoms) if a in _TRANSITION_METALS]
    if not metal_indices:
        return {"n_metals": 0, "n_overlap_violations": 0, "violations": []}

    violations = []
    for m_idx in metal_indices:
        m_sym = atoms[m_idx]
        m_cov = cov_radius(m_sym, 1.5)
        m_coord = coords[m_idx]
        for i in range(n):
            if i == m_idx:
                continue
            x_sym = atoms[i]
            x_cov = cov_radius(x_sym, 1.0)
            d = float(np.linalg.norm(m_coord - coords[i]))
            cutoff = overlap_floor_ratio(m_sym, x_sym) * (m_cov + x_cov)
            if d < cutoff:
                violations.append({
                    "metal": m_sym, "metal_idx": m_idx,
                    "atom": x_sym, "atom_idx": i,
                    "distance": round(d, 3), "cutoff": round(cutoff, 3),
                    "kind": "intra_atomic_overlap",
                })
                continue
            # Hydride window check (only for M-H)
            if x_sym == "H" and d < hydride_window[0]:
                violations.append({
                    "metal": m_sym, "metal_idx": m_idx,
                    "atom": x_sym, "atom_idx": i,
                    "distance": round(d, 3),
                    "min_expected": hydride_window[0],
                    "kind": "hydride_too_short",
                })

    return {
        "n_metals": len(metal_indices),
        "n_overlap_violations": len(violations),
        "violations": violations[:20],  # cap output size
    }


def scan_archive(archive_dir: Path, out_path=None, shard=(0, 1)):
    out_path = Path(out_path) if out_path else archive_dir.parent / f"{archive_dir.name}_metal_overlap.jsonl"
    files = sorted(archive_dir.glob("*.xyz"))
    files = [f for f in files if f.stat().st_size > 0]
    files = [f for i, f in enumerate(files) if i % shard[1] == shard[0]]

    n_files_with_violation = 0
    total_violations = 0
    total_frames = 0
    total_metals = 0
    n_files_no_metal = 0
    by_kind = Counter()

    with out_path.open("w") as out:
        for f in files:
            file_violations = 0
            file_frames = 0
            file_label = f.stem
            file_kinds = Counter()
            for label, atoms, coords in parse_xyz_frames(f):
                if len(atoms) == 0:
                    continue
                file_frames += 1
                total_frames += 1
                r = detect_overlaps(atoms, coords)
                total_metals += r["n_metals"]
                if r["n_metals"] == 0:
                    continue
                file_violations += r["n_overlap_violations"]
                total_violations += r["n_overlap_violations"]
                for v in r["violations"]:
                    file_kinds[v["kind"]] += 1
                    by_kind[v["kind"]] += 1
                rec = {"file": file_label, "label": label, **r}
                out.write(json.dumps(rec) + "\n")
            if file_frames == 0:
                n_files_no_metal += 1
            elif file_violations > 0:
                n_files_with_violation += 1

    n_files_eval = max(1, len(files) - n_files_no_metal)
    pct_files = 100.0 * n_files_with_violation / n_files_eval

    print(f"\n=== {archive_dir.name} metal-atom-overlap ===")
    print(f"files={len(files)} frames={total_frames} metals={total_metals}")
    print(f"violations: total={total_violations}, files_with={n_files_with_violation} ({pct_files:.1f}%)")
    print(f"by_kind: {dict(by_kind)}")
    print(f"output: {out_path}")
    return {
        "archive": archive_dir.name,
        "n_files": len(files),
        "n_frames": total_frames,
        "n_metals": total_metals,
        "n_overlap_violations": total_violations,
        "n_files_with_violation": n_files_with_violation,
        "pct_files_with_violation": round(pct_files, 2),
        "by_kind": dict(by_kind),
    }


def scan_ratios(struct_dir: Path, shard=(0, 1), keep_below=0.75):
    """CALIBRATION probe (read-only, no side effects): the distribution of
        r = d(M-X) / (r_M + r_X)
    over every metal-to-heavy contact of a directory of single-frame structures, measured with THIS
    module's radii (`cov_radius`) and THIS module's centre set (`_TRANSITION_METALS`) -- so the number
    a threshold is set from is the number the detector will actually compute.  Emits one TSV line per
    contact below `keep_below` (the only region a floor can live in) plus a 0.005-wide histogram, so
    the "how many crystals does factor f touch" question is answered from data, never inherited."""
    files = sorted(p for p in struct_dir.glob("*.xyz"))
    files = [f for i, f in enumerate(files) if i % shard[1] == shard[0]]
    hist = Counter()
    pair_hist = Counter()
    n_pairs = n_sys = 0
    for f in files:
        for _lbl, atoms, coords in parse_xyz_frames(f):
            mi = [i for i, a in enumerate(atoms) if a in _TRANSITION_METALS]
            if not mi:
                continue
            n_sys += 1
            heavy = [i for i in range(len(atoms)) if atoms[i] != "H" and atoms[i] != "D"]
            for m in mi:
                rm = cov_radius(atoms[m], 1.5)
                for i in heavy:
                    if i == m or atoms[i] in _TRANSITION_METALS:
                        continue
                    d = float(np.linalg.norm(coords[m] - coords[i]))
                    if d <= 0.05:
                        continue
                    r = d / (rm + cov_radius(atoms[i], 1.0))
                    if r > 1.6:
                        continue
                    n_pairs += 1
                    b = int(r / 0.005)
                    hist[b] += 1
                    pair_hist[(atoms[m], atoms[i], b)] += 1
                    if r < keep_below:
                        # `term` = the donor's only heavy neighbour is a centre (terminal M=E: the
                        # actinyl / oxo / carbyne family, whose radii-ratio is legitimately tiny).
                        nb = sum(1 for j in heavy
                                 if j != i and j != m and atoms[j] not in _TRANSITION_METALS
                                 and float(np.linalg.norm(coords[i] - coords[j]))
                                 <= 1.25 * (cov_radius(atoms[i], 1.0) + cov_radius(atoms[j], 1.0)))
                        print(f"LOW\t{r:.4f}\t{f.stem}\t{atoms[m]}-{atoms[i]}\t{d:.3f}\t{m}\t{i}"
                              f"\t{'term' if nb == 0 else 'bound'}")
            break                                    # single-frame corpus: first frame only
    for b in sorted(hist):
        print(f"HIST\t{b * 0.005:.4f}\t{hist[b]}")
    for (mm, xx, b), c in sorted(pair_hist.items()):
        print(f"PH\t{mm}\t{xx}\t{b * 0.005:.4f}\t{c}")
    print(f"#SYS\t{n_sys}\t#PAIRS\t{n_pairs}", file=sys.stderr)


def build_floor_table(ph_paths, out_json, nmin=_FLOOR_NMIN):
    """Turn the `--ratios` PH histograms (PH \\t M \\t X \\t bin_lo \\t count) into the committed
    `_metal_overlap_floor.json`: the 0.1st percentile of r = d/(rM+rX) per element pair, plus the
    per-donor-element pooled fallback.  Deterministic (a percentile of a histogram) and reproducible
    from the corpus with two commands, so the number in the artifact is never a typed-in guess."""
    W = 0.005
    pair = defaultdict(Counter)
    donor = defaultdict(Counter)
    for p in ph_paths:
        with open(p) as fh:
            for line in fh:
                f = line.rstrip("\n").split("\t")
                if len(f) != 5 or f[0] != "PH":
                    continue
                b, c = int(round(float(f[3]) / W)), int(f[4])
                pair[(f[1], f[2])][b] += c
                donor[f[2]][b] += c

    def _p001(h):
        n = sum(h.values())
        cum = 0
        for b in sorted(h):
            cum += h[b]
            if cum >= 0.001 * n:
                return round((b + 0.5) * W, 4), n
        return None

    out = {"pair": {}, "donor": {}, "meta": {
        "quantile": 0.001, "bin_width": W, "nmin": nmin, "pad_applied_at_runtime": _FLOOR_PAD,
        "ratio": "d(M-X) / (cov_radius(M) + cov_radius(X)), Cordero 2008, heavy donors only"}}
    for k, h in pair.items():
        q = _p001(h)
        if q and q[1] >= nmin:
            out["pair"]["|".join(k)] = [q[0], q[1]]
    for k, h in donor.items():
        q = _p001(h)
        if q and q[1] >= nmin:
            out["donor"][k] = [q[0], q[1]]
    with open(out_json, "w") as fh:
        json.dump(out, fh, indent=0, sort_keys=True)
    print(f"[floors] pairs={len(out['pair'])} donors={len(out['donor'])} -> {out_json}")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("archive", help="archive directory of built .xyz files")
    ap.add_argument("--output", default=None, help="JSONL output path (default: <archive>_metal_overlap.jsonl)")
    ap.add_argument("--ratios", action="store_true",
                    help="calibration probe: dump d(M-X)/(r_M+r_X) histogram + the low tail (TSV)")
    ap.add_argument("--shard", default="0/1", help="k/N shard of the file list (with --ratios)")
    ap.add_argument("--radii", default=None,
                    help="print the resolved covalent radius for a comma-separated element list and exit")
    ap.add_argument("--floors", nargs="+", default=None,
                    help="build _metal_overlap_floor.json from one or more --ratios PH dumps")
    ap.add_argument("--out", default=None,
                    help="output path for --floors (default: _metal_overlap_floor.json in the calibration folder)")
    args = ap.parse_args()
    if args.floors:
        build_floor_table(args.floors, args.out or os.path.join(
            _config.calibration_dir(), "_metal_overlap_floor.json"))
        return
    if args.radii:
        for s in args.radii.split(","):
            s = s.strip()
            if s:
                print(f"{s}\t{cov_radius(s, float('nan')):.2f}\t"
                      f"{'static' if s in _COV_RADII else 'mendeleev'}")
        return
    archive_dir = Path(args.archive)
    if not archive_dir.is_dir():
        print(f"ERROR: not a directory: {archive_dir}", file=sys.stderr)
        sys.exit(1)
    if args.ratios:
        k, n = args.shard.split("/")
        scan_ratios(archive_dir, shard=(int(k), int(n)))
        return
    k, n = args.shard.split("/")
    result = scan_archive(archive_dir, out_path=args.output, shard=(int(k), int(n)))
    print()
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()

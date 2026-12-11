#!/usr/bin/env python3
"""F28 — Coordination-Number (CN) Match detector.

Universal — covalent-radius-based, no element/SMILES hardcodes.

For each metal in the output XYZ:
  - count actual donors = atoms within (r_M + r_X) * intact_factor
  - compare to expected CN derived from SMILES (RDKit perception, count of
    M-X bonds where X is heavy-atom non-H non-metal)
  - intactness_ratio = min(observed, expected) / expected

Per-frame metrics
-----------------
- expected_CN_total (sum over metals)
- observed_CN_total
- missing_donors (expected - observed when observed < expected)
- extra_donors  (observed - expected when observed > expected)
- intactness_ratio (per frame, 0..1)

Universal across:
  - mono-nuclear (1 metal)
  - multi-nuclear (k metals)
  - hapto-bonded (eta-carbons counted as separate donors here — gives a
    *geometric* CN, may exceed denticity for hapto ligands; that is the
    intended behavior and matches expected_CN derived from explicit
    SMILES brackets)
  - no-metal (gracefully returns expected_CN = 0, observed = 0,
    intactness = 1.0)

CLI
---
    python cn_match.py <archive_dir> [--sample N] [--max-frames-per-file 4]
"""
from __future__ import annotations

import argparse
import json
import math
import random
import re
import sys
from collections import Counter, defaultdict
from pathlib import Path
from typing import Dict, Iterator, List, Optional, Tuple

try:
    from rdkit import Chem
    from rdkit import RDLogger
    RDLogger.DisableLog("rdApp.*")
except ImportError:
    print("ERROR: RDKit required (pip install rdkit)", file=sys.stderr)
    sys.exit(2)

# Per-element-pair M-D cutoff table (Welle-5b-C).
from delfin.weddell.detectors._md_cutoff_table import md_cutoff as _md_cutoff_lookup, ideal_md as _md_ideal  # noqa: E402
from delfin.weddell import _config  # noqa: E402


_COV_RADII: Dict[str, float] = {
    "H": 0.31, "He": 0.28, "Li": 1.28, "Be": 0.96, "B": 0.84, "C": 0.76,
    "N": 0.71, "O": 0.66, "F": 0.57, "Ne": 0.58, "Na": 1.66, "Mg": 1.41,
    "Al": 1.21, "Si": 1.11, "P": 1.07, "S": 1.05, "Cl": 1.02, "Ar": 1.06,
    "K": 2.03, "Ca": 1.76, "Sc": 1.70, "Ti": 1.60, "V": 1.53, "Cr": 1.39,
    "Mn": 1.39, "Fe": 1.32, "Co": 1.26, "Ni": 1.24, "Cu": 1.32, "Zn": 1.22,
    "Ga": 1.22, "Ge": 1.20, "As": 1.19, "Se": 1.20, "Br": 1.20, "Kr": 1.16,
    "Rb": 2.20, "Sr": 1.95, "Y": 1.90, "Zr": 1.75, "Nb": 1.64, "Mo": 1.54,
    "Tc": 1.47, "Ru": 1.46, "Rh": 1.42, "Pd": 1.39, "Ag": 1.45, "Cd": 1.44,
    "In": 1.42, "Sn": 1.39, "Sb": 1.39, "Te": 1.38, "I": 1.39, "Xe": 1.40,
    "Cs": 2.44, "Ba": 2.15, "La": 2.07, "Hf": 1.75, "Ta": 1.70, "W": 1.62,
    "Re": 1.51, "Os": 1.44, "Ir": 1.41, "Pt": 1.36, "Au": 1.36, "Hg": 1.32,
    "Tl": 1.45, "Pb": 1.46, "Bi": 1.48, "Ce": 2.04, "Pr": 2.03, "Nd": 2.01,
    "Sm": 1.98, "Eu": 1.98, "Gd": 1.96, "Tb": 1.94, "Dy": 1.92, "Ho": 1.92,
    "Er": 1.89, "Tm": 1.90, "Yb": 1.87, "Lu": 1.87,
}

_METAL_Z = (set(range(21, 31)) | set(range(39, 49)) | set(range(57, 81))
            | set(range(89, 104)) |
            {3, 4, 11, 12, 13, 19, 20, 31, 37, 38, 49,
             50, 51, 55, 56, 81, 82, 83})


def _z_from_sym(s: str) -> int:
    try:
        return Chem.PeriodicTable.GetAtomicNumber(Chem.GetPeriodicTable(), s)
    except Exception:
        return 0


def _is_metal(s: str) -> bool:
    return _z_from_sym(s) in _METAL_Z


# ---------------------------------------------------------------------------
# XYZ parsing
# ---------------------------------------------------------------------------

def parse_multiframe_xyz(path: Path) -> Iterator[Tuple[str, List[Tuple[str, float, float, float]]]]:
    try:
        text = path.read_text()
    except (OSError, UnicodeDecodeError):
        return
    lines = text.splitlines()
    i = 0
    n = len(lines)
    while i < n:
        line = lines[i].strip()
        if not line:
            i += 1
            continue
        try:
            natoms = int(line)
        except ValueError:
            i += 1
            continue
        if i + 1 >= n:
            break
        header = lines[i + 1]
        atoms: List[Tuple[str, float, float, float]] = []
        for j in range(natoms):
            ai = i + 2 + j
            if ai >= n:
                break
            parts = lines[ai].split()
            if len(parts) < 4:
                continue
            try:
                atoms.append((parts[0], float(parts[1]), float(parts[2]), float(parts[3])))
            except ValueError:
                continue
        if len(atoms) == natoms:
            yield header, atoms
        i += 2 + natoms


# ---------------------------------------------------------------------------
# CN computation
# ---------------------------------------------------------------------------

def expected_cn_from_smiles(smi: str) -> Dict:
    """Sum of all M-X bonds in the SMILES, where X is heavy-atom non-H.

    Uses RDKit bond perception.  Returns:
        {"per_metal": [{sym, z, cn}, ...], "total_cn": int, "n_metals": int}
    """
    try:
        mol = Chem.MolFromSmiles(smi, sanitize=False)
        if mol is None:
            return {"per_metal": [], "total_cn": 0, "n_metals": 0,
                    "error": "smiles parse failed"}
    except Exception as exc:
        return {"per_metal": [], "total_cn": 0, "n_metals": 0,
                "error": f"smiles parse exc: {exc}"}

    per_metal = []
    total = 0
    for atom in mol.GetAtoms():
        z = atom.GetAtomicNum()
        if z not in _METAL_Z:
            continue
        cn = 0
        # donor element symbols (blindspot fix 2026-06-12): collect so the
        # observed donor-element multiset can be checked for IDENTITY, not just
        # count.  Uses the same {"sym": ...} key shape as the observed donors.
        donors = []
        for nb in atom.GetNeighbors():
            if nb.GetAtomicNum() <= 1:
                continue
            cn += 1
            donors.append({"sym": nb.GetSymbol()})
        per_metal.append({
            "sym": atom.GetSymbol(),
            "z": z,
            "cn": cn,
            "donors": donors,
        })
        total += cn
    return {
        "per_metal": per_metal,
        "total_cn": total,
        "n_metals": len(per_metal),
    }


def observed_cn_in_frame(atoms: List[Tuple[str, float, float, float]],
                         intact_factor: float = 1.30,
                         use_pair_table: bool = True,
                         min_factor: float = 0.85,
                         max_factor: float = 1.20) -> Dict:
    """Geometric CN for each metal.

    Two modes:
      * ``use_pair_table=True`` (default, Welle-5b-C): donor iff
        ``d_min(M,D) <= d <= d_max(M,D)`` using the per-element-pair table
        (CSD averages, 628 entries).  Both directions checked — too-short
        atoms register as spurious_neighbors, not donors.
      * ``use_pair_table=False`` (legacy): donor iff
        ``d <= intact_factor * (r_M + r_D)``.

    Per-metal output adds ``donors`` (with per-donor ideal/observed/deviation)
    and ``spurious_neighbors`` (atoms within 1.5x max-cutoff that fail the
    in-range check).
    """
    syms = [a[0] for a in atoms]
    pos = [(a[1], a[2], a[3]) for a in atoms]
    is_metal_arr = [_is_metal(s) for s in syms]

    per_metal = []
    total = 0
    for i, s_i in enumerate(syms):
        if not is_metal_arr[i]:
            continue
        ri = _COV_RADII.get(s_i, 1.5)
        cn = 0
        donor_idxs = []
        donors_detail: List[Dict] = []
        spurious_detail: List[Dict] = []
        xi, yi, zi = pos[i]
        for j, s_j in enumerate(syms):
            if j == i:
                continue
            if is_metal_arr[j]:
                continue
            if s_j == "H":
                continue
            rj = _COV_RADII.get(s_j, 1.5)
            xj, yj, zj = pos[j]
            dx = xi - xj; dy = yi - yj; dz = zi - zj
            d2 = dx * dx + dy * dy + dz * dz
            d = math.sqrt(d2)
            if use_pair_table:
                d_min, d_max, src_tag = _md_cutoff_lookup(
                    s_i, s_j, min_factor=min_factor, max_factor=max_factor,
                )
                if d_min <= d <= d_max:
                    cn += 1
                    donor_idxs.append(j)
                    ideal_val = _md_ideal(s_i, s_j)
                    donors_detail.append({
                        "idx": j, "sym": s_j, "d": round(d, 3),
                        "expected": round(ideal_val, 3) if ideal_val is not None else None,
                        "deviation": round(d - ideal_val, 3) if ideal_val is not None else None,
                        "in_range": True,
                        "src": src_tag,
                    })
                elif d < d_max * 1.50:
                    if d > d_max:
                        reason = f"exceeds_{s_i}_{s_j}_max"
                    else:
                        reason = f"below_{s_i}_{s_j}_min"
                    spurious_detail.append({
                        "idx": j, "sym": s_j, "d": round(d, 3),
                        "min_cutoff": round(d_min, 3),
                        "max_cutoff": round(d_max, 3),
                        "reason": reason, "src": src_tag,
                    })
            else:
                sigma = ri + rj
                d_max = intact_factor * sigma
                if d2 <= d_max * d_max:
                    cn += 1
                    donor_idxs.append(j)
        per_metal.append({
            "metal_idx": i,
            "sym": s_i,
            "cn": cn,
            "donor_idxs": donor_idxs,
            "donors": donors_detail,
            "spurious_neighbors": spurious_detail,
        })
        total += cn
    return {
        "per_metal": per_metal,
        "total_cn": total,
        "n_metals": len(per_metal),
    }


def compare_cn(expected: Dict, observed: Dict) -> Dict:
    """Compare totals (we cannot map metal-to-metal because XYZ is
    canonicalized separately from SMILES).  Use multiset of (sym, cn)
    by element symbol."""
    exp_metals = expected.get("per_metal", [])
    obs_metals = observed.get("per_metal", [])

    # Group by metal symbol
    exp_by_sym: Dict[str, List[int]] = defaultdict(list)
    for m in exp_metals:
        exp_by_sym[m["sym"]].append(m["cn"])
    obs_by_sym: Dict[str, List[int]] = defaultdict(list)
    for m in obs_metals:
        obs_by_sym[m["sym"]].append(m["cn"])

    # For each metal symbol, sum CN
    exp_total = sum(sum(v) for v in exp_by_sym.values())
    obs_total = sum(sum(v) for v in obs_by_sym.values())

    missing = max(0, exp_total - obs_total)
    extra = max(0, obs_total - exp_total)
    if exp_total > 0:
        intact = min(obs_total, exp_total) / exp_total
    else:
        intact = 1.0 if obs_total == 0 else 0.0

    # Per-symbol breakdown
    by_sym = {}
    all_syms = set(exp_by_sym) | set(obs_by_sym)
    for sym in all_syms:
        e_sum = sum(exp_by_sym.get(sym, []))
        o_sum = sum(obs_by_sym.get(sym, []))
        by_sym[sym] = {"expected": e_sum, "observed": o_sum,
                       "missing": max(0, e_sum - o_sum),
                       "extra": max(0, o_sum - e_sum)}

    # IDENTITY + OVER-COORD (blindspot fix 2026-06-12): the summed-count
    # intactness_ratio caps at 1.0, so OVER-coordination (extra donors) is
    # invisible.  Surface over_coordinated explicitly.  Also compare the DONOR
    # ELEMENT multiset (expected vs observed) so a CN that matches by count but
    # with the WRONG donor elements (C-N -> C-O rearrangement) is no longer
    # scored as intact.  (Full per-donor identity needs SMILES<->XYZ atom
    # mapping, which is canonicalized apart here; the element multiset is the
    # identity signal available without that mapping.)
    def _donor_elem_multiset(metals: List[dict]) -> Dict[str, int]:
        ms: Dict[str, int] = defaultdict(int)
        for m in metals:
            for d in (m.get("donors") or []):
                el = (d.get("sym") or d.get("element") or d.get("elem")
                      if isinstance(d, dict) else None)
                if el:
                    ms[el] += 1
        return dict(ms)

    exp_donor_ms = _donor_elem_multiset(exp_metals)
    obs_donor_ms = _donor_elem_multiset(obs_metals)
    donor_elem_match = (exp_donor_ms == obs_donor_ms) if (exp_donor_ms or obs_donor_ms) else None
    over_coordinated = extra > 0

    return {
        "expected_CN": exp_total,
        "observed_CN": obs_total,
        "missing_donors": missing,
        "extra_donors": extra,
        # over-coordination is a real fault the capped ratio hid:
        "over_coordinated": over_coordinated,
        # donor element multiset identity (None when no donor elements available):
        "donor_elem_multiset_expected": exp_donor_ms,
        "donor_elem_multiset_observed": obs_donor_ms,
        "donor_elem_match": donor_elem_match,
        "intactness_ratio": round(intact, 4),
        "n_metals_expected": len(exp_metals),
        "n_metals_observed": len(obs_metals),
        "by_symbol": by_sym,
    }


# ---------------------------------------------------------------------------
# Pool resolution + class
# ---------------------------------------------------------------------------

def _sanitize(s: str) -> str:
    return re.sub(r"[^A-Za-z0-9]", "_", s)


def load_pool(pool_files: List[Path]) -> Dict[str, str]:
    out: Dict[str, str] = {}
    for pf in pool_files:
        if not pf.exists():
            continue
        for line in pf.read_text().splitlines():
            if "|" not in line or line.startswith("#"):
                continue
            label, smi = line.split("|", 1)
            label = label.strip()
            smi = smi.strip()
            if not label or not smi:
                continue
            key = _sanitize(label)
            if key not in out:
                out[key] = smi
            if label not in out:
                out[label] = smi
    return out


def label_from_filename(fname: str) -> str:
    stem = fname[:-4] if fname.endswith(".xyz") else fname
    return _sanitize(stem)


def label_from_header(header: str) -> Optional[str]:
    m = re.search(r"smi=([^ \t]+)", header)
    if m:
        return _sanitize(m.group(1))
    return None


_CLASS_PREFIX_RE = re.compile(r"^(0?\d{1,3}|D\d+|X\d+)")


def class_of(filename: str, smi: str = "") -> str:
    """Coarse chemistry class — 5-class system.

    Mirrors ``find_topology_loss.class_of``.  Returns one of
    ``no_metal``/``sigma``/``hapto``/``multi-sigma``/``multi-hapto``.
    Pass ``smi`` for accurate (SMILES-based) classification — falls back to
    filename heuristic otherwise.
    """
    if smi:
        try:
            from delfin.weddell.detectors.find_topology_loss import class_of as _topo_class_of
            return _topo_class_of(filename, smi)
        except Exception:
            pass
    stem = filename[:-4] if filename.endswith(".xyz") else filename
    if stem.startswith("X10"):
        return "sigma"
    if stem.startswith("D"):
        return "hapto"
    m = _CLASS_PREFIX_RE.match(stem)
    if m:
        try:
            n = int(m.group(1))
            if 1 <= n <= 9:
                return "sigma"
            return "multi-sigma"
        except ValueError:
            return "sigma"
    return "sigma"


# ---------------------------------------------------------------------------
# Scan
# ---------------------------------------------------------------------------

def scan_archive(archive_dir: Path, lookup: Dict[str, str],
                 sample: int, seed: int,
                 max_frames_per_file: int,
                 intact_factor: float = 1.30,
                 use_pair_table: bool = True,
                 min_factor: float = 0.85,
                 max_factor: float = 1.20) -> Dict:
    files = sorted(f for f in archive_dir.glob("*.xyz") if f.stat().st_size > 0)
    n_total = len(files)
    if sample and sample < n_total:
        rng = random.Random(seed)
        files = rng.sample(files, sample)

    out_path = archive_dir.parent / f"{archive_dir.name}_cnmatch.jsonl"

    n_files_done = 0
    n_files_unmapped = 0
    n_no_metal = 0
    n_frames = 0
    n_frames_intact = 0
    n_frames_partial = 0  # any missing donor
    sum_intact = 0.0
    sum_missing = 0
    sum_extra = 0
    per_class: Dict[str, Dict[str, int]] = defaultdict(lambda: {
        "n_frames": 0, "sum_intact": 0.0, "sum_missing": 0,
        "sum_extra": 0, "n_intact_frames": 0,
    })

    with open(out_path, "w") as out:
        for f in files:
            key_fname = label_from_filename(f.name)
            smi: Optional[str] = lookup.get(key_fname)
            if smi is None:
                for hdr, _atoms in parse_multiframe_xyz(f):
                    lab_h = label_from_header(hdr)
                    if lab_h:
                        smi = lookup.get(lab_h)
                    break
            # 5-class chemistry classification (SMILES-aware when available)
            cls = class_of(f.name, smi or "")
            if smi is None:
                n_files_unmapped += 1
                out.write(json.dumps({"file": f.name, "error": "smiles not found"}) + "\n")
                continue

            exp = expected_cn_from_smiles(smi)
            if "error" in exp:
                n_files_unmapped += 1
                out.write(json.dumps({"file": f.name, "smiles": smi, **exp}) + "\n")
                continue
            if exp["n_metals"] == 0:
                n_no_metal += 1
                # still emit for accounting; observed should also be 0 metal
                out.write(json.dumps({"file": f.name, "smiles": smi,
                                     "no_metal": True}) + "\n")
                continue

            n_files_done += 1
            for fi, (hdr, atoms) in enumerate(parse_multiframe_xyz(f)):
                if max_frames_per_file and fi >= max_frames_per_file:
                    break
                obs = observed_cn_in_frame(
                    atoms, intact_factor=intact_factor,
                    use_pair_table=use_pair_table,
                    min_factor=min_factor, max_factor=max_factor,
                )
                metrics = compare_cn(exp, obs)
                rec = {
                    "file": f.name, "frame": fi, "class": cls, "smiles": smi,
                    **metrics,
                    "observed_per_metal": obs.get("per_metal", []),
                }
                out.write(json.dumps(rec) + "\n")

                n_frames += 1
                sum_intact += metrics["intactness_ratio"]
                sum_missing += metrics["missing_donors"]
                sum_extra += metrics["extra_donors"]
                if metrics["intactness_ratio"] >= 0.999:
                    n_frames_intact += 1
                else:
                    n_frames_partial += 1

                d = per_class[cls]
                d["n_frames"] += 1
                d["sum_intact"] += metrics["intactness_ratio"]
                d["sum_missing"] += metrics["missing_donors"]
                d["sum_extra"] += metrics["extra_donors"]
                if metrics["intactness_ratio"] >= 0.999:
                    d["n_intact_frames"] += 1

    cls_summary = {}
    for cls, d in per_class.items():
        nf = max(1, d["n_frames"])
        cls_summary[cls] = {
            "n_frames": d["n_frames"],
            "mean_intactness": round(d["sum_intact"] / nf, 4),
            "mean_missing": round(d["sum_missing"] / nf, 3),
            "mean_extra": round(d["sum_extra"] / nf, 3),
            "pct_fully_intact": round(100.0 * d["n_intact_frames"] / nf, 2),
        }

    return {
        "archive": str(archive_dir),
        "n_files_done": n_files_done,
        "n_files_unmapped": n_files_unmapped,
        "n_files_no_metal": n_no_metal,
        "n_files_total": n_total,
        "n_frames": n_frames,
        "mean_intactness": round(sum_intact / max(1, n_frames), 4),
        "mean_missing_donors": round(sum_missing / max(1, n_frames), 3),
        "mean_extra_donors": round(sum_extra / max(1, n_frames), 3),
        "pct_frames_fully_intact": round(100.0 * n_frames_intact / max(1, n_frames), 2),
        "pct_frames_partial": round(100.0 * n_frames_partial / max(1, n_frames), 2),
        "per_class": cls_summary,
        "jsonl_path": str(out_path),
    }


def main() -> int:
    ap = argparse.ArgumentParser(description="F28 CN-Match detector")
    ap.add_argument("archives", nargs="+")
    ap.add_argument("--sample", type=int, default=200)
    ap.add_argument("--seed", type=int, default=0)
    ap.add_argument("--max-frames-per-file", type=int, default=4)
    ap.add_argument("--intact-factor", type=float, default=1.30,
                    help="Legacy uniform 1.30 * Sigma_r_cov cutoff "
                         "(only used when --legacy-cutoff is set)")
    ap.add_argument("--min-factor", type=float, default=0.85,
                    help="Per-element-pair min cutoff = ideal * this "
                         "(default 0.85, Welle-5b-C)")
    ap.add_argument("--max-factor", type=float, default=1.20,
                    help="Per-element-pair max cutoff = ideal * this "
                         "(default 1.20, Welle-5b-C)")
    ap.add_argument("--legacy-cutoff", action="store_true",
                    help="Disable per-element-pair table; use legacy "
                         "intact_factor * Sigma_r_cov uniform cutoff")
    ap.add_argument("--pool-files", default="",
                    help="Comma-sep SMILES pool files (LABEL|SMILES); "
                         "default: WEDDELL_SMILES_POOL")
    args = ap.parse_args()

    if args.pool_files:
        pool_files = [Path(p) for p in args.pool_files.split(",")]
    else:
        pool = _config.smiles_pool()
        if not pool:
            print("ERROR: no SMILES pool: pass --pool-files or set "
                  "WEDDELL_SMILES_POOL", file=sys.stderr)
            return 2
        pool_files = [Path(pool)]
    lookup = load_pool(pool_files)
    print(f"loaded {len(lookup)} label->SMILES mappings", file=sys.stderr)

    rows: List[Dict] = []
    for arc in args.archives:
        path = Path(arc)
        if not path.is_dir():
            print(f"WARN: {arc} not a dir", file=sys.stderr)
            continue
        stats = scan_archive(path, lookup,
                             sample=args.sample, seed=args.seed,
                             max_frames_per_file=args.max_frames_per_file,
                             intact_factor=args.intact_factor,
                             use_pair_table=(not args.legacy_cutoff),
                             min_factor=args.min_factor,
                             max_factor=args.max_factor)
        rows.append(stats)

    print()
    print(f"{'archive':<35} {'files':>6} {'frames':>7} "
          f"{'%intact':>8} {'%partial':>9} "
          f"{'mean_intact':>12} {'mean_miss':>10} {'mean_xtra':>10}")
    for r in rows:
        print(f"{Path(r['archive']).name:<35} "
              f"{r['n_files_done']:>6} "
              f"{r['n_frames']:>7} "
              f"{r['pct_frames_fully_intact']:>7.2f}% "
              f"{r['pct_frames_partial']:>8.2f}% "
              f"{r['mean_intactness']:>12.4f} "
              f"{r['mean_missing_donors']:>10.3f} "
              f"{r['mean_extra_donors']:>10.3f}")

    return 0


if __name__ == "__main__":
    sys.exit(main())

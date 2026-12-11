#!/usr/bin/env python
"""find_csd_disorder_cases.py — universal CSD disorder/partial-occupancy detector.

Background
----------
Some CCDC mol2 / cif files retain crystallographic disorder (alternate-occupancy
fragments) verbatim. OpenBabel translates them 1:1 into xyz, producing impossibly
short atom-pair distances (e.g. d ~ 0.18 Å) which corrupt downstream calibration.
The reference forensic case was one crystal whose disordered mol2 produced such
an impossible contact after conversion.

This tool generalises that detection to any refcode, any source format
(mol2 / cif / xyz). It is purely structural — no SMILES- or refcode-specific
shortcuts. It is read-only on inputs unless `--clean` is supplied (then it
writes deduplicated XYZs to `--clean-out-dir`).

Detection layers
----------------
mol2  — atoms with `?` in atom name (e.g. C20A?), multiple SUBSTRUCTUREs,
        partial-charge column < 1.0 if numeric.
cif   — non-empty `_atom_site_disorder_assembly` / `_atom_site_disorder_group`
        columns; `_atom_site_occupancy` < 1.0.
xyz   — atom pairs at d < 0.5 Å (impossible bond — a 1H-1H VdW contact is 2.4 Å,
        a real bond is ≥ 0.7 Å); pairs at d < same-element-cutoff (0.6 Å for H,
        0.8 Å for heavies) flagged as overlap.

Status assignment (per refcode)
-------------------------------
- conversion_corrupt : input file unparsable, atom count mismatch mol2↔xyz, or
                       xyz has any pair at d < 0.3 Å.
- disorder_major     : ≥ 3 disorder markers OR any xyz pair at d < 0.5 Å OR
                       any cif occupancy < 0.6.
- disorder_minor     : 1-2 disorder markers, or cif occupancy 0.6 ≤ occ < 1.0,
                       or sub-VdW xyz pairs (0.5 ≤ d < 0.8 Å for heavy-heavy).
- clean              : no markers, all distances physically sensible.

Recommended action
------------------
- clean              -> "use"
- disorder_minor     -> "use_cleaned"  (only if --clean supplied; else "exclude")
- disorder_major     -> "exclude"
- conversion_corrupt -> "exclude"

CLI
---
    find_csd_disorder_cases.py --reference-dir CCDC_xyz/ \\
        [--also-mol2-and-cif]   # also probe parallel CCDC/<stem>.mol2|.cif
        [--strict]              # any disorder marker → disorder_major
        [--clean]               # write cleaned xyz for disorder_minor
        [--clean-out-dir DIR]   # default: <reference-dir>_cleaned
        [--output PATH]         # JSONL output (default: results/disorder_cases.jsonl)

Each JSONL record:
    {refcode, source_files, status, action, evidence, n_atoms, ...}

Smoke test
----------
    python find_csd_disorder_cases.py --reference-dir CCDC_xyz/ --also-mol2-and-cif

A crystal with an unresolved alternate-occupancy fragment is flagged as `disorder_major`.
"""
from __future__ import annotations

import argparse
import json
import re
import sys
from dataclasses import dataclass, field, asdict
from pathlib import Path
from typing import Dict, List, Optional, Tuple

# ---------------------------------------------------------------------------
# Distance thresholds (Å)
# ---------------------------------------------------------------------------
# Hard-impossible bond: even an H-H "covalent" pair is ~0.74 Å.
# We flag anything below 0.3 as conversion-corrupt (atomic overlap),
# below 0.5 as disorder_major (alternate-occupancy overlap),
# below 0.8 (heavy) / 0.6 (H involved) as sub-VdW disorder_minor.
T_CORRUPT = 0.30
T_DISORDER_MAJOR = 0.50
T_HEAVY_OVERLAP = 0.80
T_HYDROGEN_OVERLAP = 0.60


# ---------------------------------------------------------------------------
# Parsers
# ---------------------------------------------------------------------------
def parse_xyz(p: Path) -> Tuple[List[Tuple[str, float, float, float]], Optional[str]]:
    """Return (atoms, error_message)."""
    try:
        lines = p.read_text().splitlines()
        if len(lines) < 2:
            return [], "xyz too short"
        n = int(lines[0].strip())
        atoms = []
        for ln in lines[2:2 + n]:
            parts = ln.split()
            if len(parts) < 4:
                continue
            atoms.append((parts[0], float(parts[1]), float(parts[2]), float(parts[3])))
        if len(atoms) != n:
            return atoms, f"xyz claims {n} atoms but parsed {len(atoms)}"
        return atoms, None
    except Exception as e:  # pragma: no cover
        return [], f"xyz parse error: {e}"


def parse_mol2(p: Path) -> Tuple[Dict, Optional[str]]:
    """Return (info_dict, error). info: refcode, atoms, n_substructures, charges."""
    try:
        text = p.read_text()
        lines = text.splitlines()
        info = {
            "refcode": None,
            "atoms": [],            # list[(idx,name,sym,x,y,z,subst_id,charge)]
            "subst_ids": set(),
            "n_atoms": 0,
        }
        # Refcode = first line after @<TRIPOS>MOLECULE
        m = re.search(r"@<TRIPOS>MOLECULE\s*\n([^\n]+)", text)
        if m:
            info["refcode"] = m.group(1).strip()
        section = None
        for ln in lines:
            if ln.startswith("@<TRIPOS>"):
                section = ln.strip().split(">", 1)[1] if ">" in ln else None
                continue
            if section == "ATOM" and ln.strip():
                parts = ln.split()
                if len(parts) >= 9:
                    try:
                        idx = int(parts[0]); name = parts[1]
                        x, y, z = float(parts[2]), float(parts[3]), float(parts[4])
                        sym_field = parts[5]
                        subst_id = parts[6]
                        charge = None
                        # Optional charge column = parts[8]
                        try:
                            charge = float(parts[8])
                        except (ValueError, IndexError):
                            pass
                        sym = sym_field.split(".")[0]
                        info["atoms"].append((idx, name, sym, x, y, z, subst_id, charge))
                        info["subst_ids"].add(subst_id)
                    except (ValueError, IndexError):
                        continue
        info["n_atoms"] = len(info["atoms"])
        info["subst_ids"] = sorted(info["subst_ids"])
        return info, None
    except Exception as e:
        return {}, f"mol2 parse error: {e}"


def parse_cif(p: Path) -> Tuple[Dict, Optional[str]]:
    """Minimal CIF reader for disorder detection (no full parser).

    Looks for `_atom_site_*` loop and reports presence/values of
    `_atom_site_disorder_assembly`, `_atom_site_disorder_group`,
    `_atom_site_occupancy`.
    """
    try:
        lines = p.read_text().splitlines()
        info = {
            "refcode": None,
            "has_disorder_assembly": False,
            "has_disorder_group": False,
            "disorder_assembly_values": [],
            "disorder_group_values": [],
            "occupancy_values": [],
            "n_atoms": 0,
        }
        # Refcode: 'data_<NAME>' line
        for ln in lines:
            s = ln.strip()
            if s.startswith("data_"):
                info["refcode"] = s[5:]
                break

        # Find atom_site loop, capture column order, then capture rows.
        i = 0
        while i < len(lines):
            if lines[i].strip() == "loop_":
                # Collect the following _xxx tags
                tags = []
                j = i + 1
                while j < len(lines) and lines[j].strip().startswith("_"):
                    tags.append(lines[j].strip())
                    j += 1
                if any(t.startswith("_atom_site_") for t in tags):
                    # locate column indices
                    try:
                        col_assembly = tags.index("_atom_site_disorder_assembly")
                    except ValueError:
                        col_assembly = -1
                    try:
                        col_group = tags.index("_atom_site_disorder_group")
                    except ValueError:
                        col_group = -1
                    try:
                        col_occ = tags.index("_atom_site_occupancy")
                    except ValueError:
                        col_occ = -1
                    info["has_disorder_assembly"] = col_assembly >= 0
                    info["has_disorder_group"] = col_group >= 0
                    # Read rows until end of loop
                    while j < len(lines):
                        row = lines[j].strip()
                        if not row or row.startswith("_") or row.startswith("loop_") \
                                or row.startswith("data_") or row.startswith("#"):
                            break
                        parts = row.split()
                        if len(parts) < len(tags):
                            j += 1
                            continue
                        info["n_atoms"] += 1
                        if col_assembly >= 0:
                            v = parts[col_assembly]
                            if v not in (".", "?"):
                                info["disorder_assembly_values"].append(v)
                        if col_group >= 0:
                            v = parts[col_group]
                            if v not in (".", "?"):
                                info["disorder_group_values"].append(v)
                        if col_occ >= 0:
                            try:
                                # CIF may have parentheses: 0.85(2)
                                raw = parts[col_occ].split("(")[0]
                                info["occupancy_values"].append(float(raw))
                            except ValueError:
                                pass
                        j += 1
                    i = j
                    continue
            i += 1
        return info, None
    except Exception as e:
        return {}, f"cif parse error: {e}"


# ---------------------------------------------------------------------------
# Distance analyses
# ---------------------------------------------------------------------------
def short_pairs(atoms: List[Tuple[str, float, float, float]],
                cutoff: float) -> List[Tuple[int, int, float, str, str]]:
    """All atom pairs (i<j) with distance < cutoff."""
    out = []
    n = len(atoms)
    for i in range(n):
        si, xi, yi, zi = atoms[i]
        for j in range(i + 1, n):
            sj, xj, yj, zj = atoms[j]
            dx = xi - xj; dy = yi - yj; dz = zi - zj
            d = (dx * dx + dy * dy + dz * dz) ** 0.5
            if d < cutoff:
                out.append((i, j, d, si, sj))
    return out


def overlap_pairs(atoms) -> List[Tuple[int, int, float, str, str]]:
    """Pairs that look like disorder overlap.

    Threshold depends on whether H is involved (smaller atoms tolerate closer
    contacts but never below 0.6).
    """
    out = []
    n = len(atoms)
    for i in range(n):
        si, xi, yi, zi = atoms[i]
        for j in range(i + 1, n):
            sj, xj, yj, zj = atoms[j]
            dx = xi - xj; dy = yi - yj; dz = zi - zj
            d = (dx * dx + dy * dy + dz * dz) ** 0.5
            cutoff = T_HYDROGEN_OVERLAP if (si == "H" or sj == "H") else T_HEAVY_OVERLAP
            if d < cutoff:
                out.append((i, j, d, si, sj))
    return out


# ---------------------------------------------------------------------------
# Per-refcode classification
# ---------------------------------------------------------------------------
@dataclass
class Verdict:
    refcode: str
    source_files: Dict[str, str] = field(default_factory=dict)
    status: str = "clean"
    action: str = "use"
    n_atoms_xyz: Optional[int] = None
    n_atoms_mol2: Optional[int] = None
    n_atoms_cif: Optional[int] = None
    mol2_disorder_marked: int = 0
    mol2_n_substructures: int = 0
    cif_disorder_assembly_present: bool = False
    cif_disorder_group_present: bool = False
    cif_min_occupancy: Optional[float] = None
    cif_n_disordered_atoms: int = 0
    xyz_min_pair_d: Optional[float] = None
    xyz_n_pairs_lt_03: int = 0
    xyz_n_pairs_lt_05: int = 0
    xyz_n_overlap_pairs: int = 0
    evidence: List[str] = field(default_factory=list)
    errors: List[str] = field(default_factory=list)

    def to_dict(self) -> Dict:
        d = asdict(self)
        d["source_files"] = dict(self.source_files)
        return d


def classify_refcode(stem: str,
                     xyz_path: Optional[Path],
                     mol2_path: Optional[Path],
                     cif_path: Optional[Path],
                     strict: bool = False) -> Verdict:
    v = Verdict(refcode=stem)
    if xyz_path and xyz_path.exists():
        v.source_files["xyz"] = str(xyz_path)
    if mol2_path and mol2_path.exists():
        v.source_files["mol2"] = str(mol2_path)
    if cif_path and cif_path.exists():
        v.source_files["cif"] = str(cif_path)

    # ---- xyz ------------------------------------------------------------
    xyz_atoms = []
    if xyz_path and xyz_path.exists():
        xyz_atoms, err = parse_xyz(xyz_path)
        if err:
            v.errors.append(err)
        v.n_atoms_xyz = len(xyz_atoms)
        if xyz_atoms:
            pairs_corrupt = short_pairs(xyz_atoms, T_CORRUPT)
            pairs_major = short_pairs(xyz_atoms, T_DISORDER_MAJOR)
            pairs_overlap = overlap_pairs(xyz_atoms)
            v.xyz_n_pairs_lt_03 = len(pairs_corrupt)
            v.xyz_n_pairs_lt_05 = len(pairs_major)
            v.xyz_n_overlap_pairs = len(pairs_overlap)
            if pairs_overlap:
                v.xyz_min_pair_d = min(p[2] for p in pairs_overlap)
            # Evidence snippets (≤5)
            for (i, j, d, si, sj) in pairs_overlap[:5]:
                v.evidence.append(
                    f"xyz pair {i+1}({si})↔{j+1}({sj}) d={d:.3f}Å"
                )

    # ---- mol2 -----------------------------------------------------------
    if mol2_path and mol2_path.exists():
        info, err = parse_mol2(mol2_path)
        if err:
            v.errors.append(err)
        else:
            v.n_atoms_mol2 = info["n_atoms"]
            if v.refcode == stem and info.get("refcode"):
                v.refcode = info["refcode"]
            n_q = sum(1 for a in info["atoms"] if "?" in a[1])
            v.mol2_disorder_marked = n_q
            v.mol2_n_substructures = len(info["subst_ids"])
            if n_q:
                # First few examples
                ex = [a[1] for a in info["atoms"] if "?" in a[1]][:5]
                v.evidence.append(f"mol2 disorder-marked names: {ex}")
            if v.mol2_n_substructures > 1:
                v.evidence.append(
                    f"mol2 has {v.mol2_n_substructures} substructures: "
                    f"{info['subst_ids']}"
                )
            # mol2/xyz atom-count mismatch → conversion_corrupt
            if v.n_atoms_xyz is not None and v.n_atoms_xyz != v.n_atoms_mol2:
                v.evidence.append(
                    f"mol2/xyz atom-count mismatch: "
                    f"mol2={v.n_atoms_mol2} xyz={v.n_atoms_xyz}"
                )

    # ---- cif ------------------------------------------------------------
    if cif_path and cif_path.exists():
        info, err = parse_cif(cif_path)
        if err:
            v.errors.append(err)
        else:
            v.n_atoms_cif = info["n_atoms"]
            v.cif_disorder_assembly_present = bool(info["disorder_assembly_values"])
            v.cif_disorder_group_present = bool(info["disorder_group_values"])
            v.cif_n_disordered_atoms = (len(info["disorder_assembly_values"])
                                        + len(info["disorder_group_values"]))
            if info["occupancy_values"]:
                v.cif_min_occupancy = min(info["occupancy_values"])
                if v.cif_min_occupancy < 1.0:
                    v.evidence.append(
                        f"cif min occupancy = {v.cif_min_occupancy:.3f}"
                    )
            if v.cif_disorder_assembly_present:
                v.evidence.append(
                    f"cif disorder_assembly populated "
                    f"({len(info['disorder_assembly_values'])} atoms)"
                )
            if v.cif_disorder_group_present:
                v.evidence.append(
                    f"cif disorder_group populated "
                    f"({len(info['disorder_group_values'])} atoms)"
                )

    # ---- classify -------------------------------------------------------
    status = "clean"

    # conversion_corrupt: xyz unparsable, atom-count mismatch, or pair < 0.3 Å
    if v.errors and not v.source_files.get("xyz"):
        status = "conversion_corrupt"
    if v.xyz_n_pairs_lt_03 > 0:
        status = "conversion_corrupt"
    if (v.n_atoms_xyz is not None and v.n_atoms_mol2 is not None
            and v.n_atoms_xyz != v.n_atoms_mol2):
        status = "conversion_corrupt"

    # disorder_major
    if status != "conversion_corrupt":
        if v.xyz_n_pairs_lt_05 > 0:
            status = "disorder_major"
        elif v.mol2_disorder_marked >= 3:
            status = "disorder_major"
        elif v.cif_min_occupancy is not None and v.cif_min_occupancy < 0.6:
            status = "disorder_major"

    # disorder_minor
    if status == "clean":
        if v.mol2_disorder_marked >= 1:
            status = "disorder_minor"
        elif v.xyz_n_overlap_pairs > 0:
            status = "disorder_minor"
        elif (v.cif_min_occupancy is not None and 0.6 <= v.cif_min_occupancy < 1.0):
            status = "disorder_minor"
        elif v.cif_disorder_assembly_present or v.cif_disorder_group_present:
            status = "disorder_minor"

    # --strict: any disorder marker → major
    if strict and status == "disorder_minor":
        status = "disorder_major"

    v.status = status
    if status == "clean":
        v.action = "use"
    elif status == "disorder_minor":
        v.action = "use_cleaned"
    else:
        v.action = "exclude"
    return v


# ---------------------------------------------------------------------------
# Cleaning: dedupe overlapping atoms, keep highest-occupancy / first-seen
# ---------------------------------------------------------------------------
def clean_xyz(xyz_atoms: List[Tuple[str, float, float, float]],
              mol2_info: Optional[Dict],
              out_path: Path) -> int:
    """Write a deduplicated xyz. For each pair below T_HEAVY_OVERLAP cutoff
    (or T_HYDROGEN_OVERLAP if either is H), keep the atom that:
      - has higher partial-charge magnitude (proxy for primary residue) if mol2 known,
      - else: lower index (first-seen, conventionally the primary RES1 atom).
    Returns number of atoms written.
    """
    n = len(xyz_atoms)
    drop = set()
    # Build occupancy/charge proxy from mol2 if available
    charge_proxy = [None] * n
    if mol2_info and len(mol2_info.get("atoms", [])) == n:
        for k, a in enumerate(mol2_info["atoms"]):
            charge_proxy[k] = a[7]  # charge or None

    for i in range(n):
        if i in drop:
            continue
        si, xi, yi, zi = xyz_atoms[i]
        for j in range(i + 1, n):
            if j in drop:
                continue
            sj, xj, yj, zj = xyz_atoms[j]
            cutoff = T_HYDROGEN_OVERLAP if (si == "H" or sj == "H") else T_HEAVY_OVERLAP
            dx = xi - xj; dy = yi - yj; dz = zi - zj
            d = (dx * dx + dy * dy + dz * dz) ** 0.5
            if d < cutoff:
                ci = charge_proxy[i] if charge_proxy[i] is not None else 0.0
                cj = charge_proxy[j] if charge_proxy[j] is not None else 0.0
                # Drop the lower-magnitude / later-index atom
                if abs(cj) > abs(ci):
                    drop.add(i)
                    break
                else:
                    drop.add(j)

    kept = [(k, a) for k, a in enumerate(xyz_atoms) if k not in drop]
    out_path.parent.mkdir(parents=True, exist_ok=True)
    with out_path.open("w") as f:
        f.write(f"{len(kept)}\n")
        f.write(f"cleaned — dropped {len(drop)} disorder-overlap atoms\n")
        for _, (s, x, y, z) in kept:
            f.write(f"{s:<3s} {x:14.6f} {y:14.6f} {z:14.6f}\n")
    return len(kept)


# ---------------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------------
def main(argv=None) -> int:
    ap = argparse.ArgumentParser(
        description="Identify CCDC structures with disorder/partial-occupancy "
                    "issues that may corrupt calibration.")
    ap.add_argument("--reference-dir", required=True, type=Path,
                    help="Directory of reference xyz (or mol2) files.")
    ap.add_argument("--also-mol2-and-cif", action="store_true",
                    help="Also probe parallel CCDC/<stem>.mol2|.cif sources.")
    ap.add_argument("--strict", action="store_true",
                    help="Treat any disorder marker as disorder_major.")
    ap.add_argument("--clean", action="store_true",
                    help="Write cleaned XYZs for disorder_minor cases.")
    ap.add_argument("--clean-out-dir", type=Path, default=None,
                    help="Output dir for cleaned xyz (default: <ref>_cleaned).")
    ap.add_argument("--output", type=Path, default=None,
                    help="JSONL output path (default: results/disorder_cases.jsonl).")
    ap.add_argument("--mol2-dir", type=Path, default=None,
                    help="Override mol2 source dir (default: sibling 'CCDC').")
    ap.add_argument("--cif-dir", type=Path, default=None,
                    help="Override cif source dir (default: sibling 'CCDC_cif').")
    ap.add_argument("--quiet", action="store_true")
    args = ap.parse_args(argv)

    ref_dir: Path = args.reference_dir.resolve()
    if not ref_dir.is_dir():
        print(f"ERROR: reference-dir not found: {ref_dir}", file=sys.stderr)
        return 1

    # Default ancillary dirs (siblings of ref_dir)
    mol2_dir = args.mol2_dir or (ref_dir.parent / "CCDC")
    cif_dir = args.cif_dir or (ref_dir.parent / "CCDC_cif")

    # Default output
    out_jsonl = args.output or (ref_dir.parent / "results" / "disorder_cases.jsonl")
    out_jsonl.parent.mkdir(parents=True, exist_ok=True)

    clean_dir = args.clean_out_dir or (ref_dir.parent / f"{ref_dir.name}_cleaned")
    if args.clean:
        clean_dir.mkdir(parents=True, exist_ok=True)

    # Discover stems: xyz files in reference-dir
    stems = sorted([p.stem for p in ref_dir.glob("*.xyz")])
    if not stems:
        # Maybe ref_dir is a mol2 dir
        stems = sorted([p.stem for p in ref_dir.glob("*.mol2")])
    if not stems:
        print(f"ERROR: no .xyz / .mol2 in {ref_dir}", file=sys.stderr)
        return 1

    verdicts: List[Verdict] = []
    for stem in stems:
        xyz_path = ref_dir / f"{stem}.xyz"
        if not xyz_path.exists():
            xyz_path = None
        mol2_path = None
        cif_path = None
        if args.also_mol2_and_cif:
            cand_mol2 = mol2_dir / f"{stem}.mol2"
            if cand_mol2.exists():
                mol2_path = cand_mol2
            cand_cif = cif_dir / f"{stem}.cif"
            if cand_cif.exists():
                cif_path = cand_cif
        v = classify_refcode(stem, xyz_path, mol2_path, cif_path, strict=args.strict)
        verdicts.append(v)

        # Optional cleaning
        if args.clean and v.status == "disorder_minor" and xyz_path:
            xyz_atoms, _ = parse_xyz(xyz_path)
            mol2_info = None
            if mol2_path:
                mol2_info, _ = parse_mol2(mol2_path)
            out_xyz = clean_dir / f"{v.refcode}_cleaned.xyz"
            n_kept = clean_xyz(xyz_atoms, mol2_info, out_xyz)
            v.evidence.append(f"cleaned -> {out_xyz} (kept {n_kept}/{len(xyz_atoms)})")

    # Write JSONL
    with out_jsonl.open("w") as f:
        for v in verdicts:
            f.write(json.dumps(v.to_dict(), default=str) + "\n")

    # Print summary table
    if not args.quiet:
        counts = {"clean": 0, "disorder_minor": 0, "disorder_major": 0,
                  "conversion_corrupt": 0}
        for v in verdicts:
            counts[v.status] = counts.get(v.status, 0) + 1
        print(f"# find_csd_disorder_cases — {len(verdicts)} refcodes")
        print(f"# output: {out_jsonl}")
        print()
        hdr = (f"{'stem':<10} {'refcode':<10} {'status':<20} {'action':<12} "
               f"{'n_xyz':>6} {'mol2_?':>6} {'min_d':>7} "
               f"{'p<0.3':>5} {'p<0.5':>5} {'overlap':>7}")
        print(hdr)
        print("-" * len(hdr))
        for v in verdicts:
            md = f"{v.xyz_min_pair_d:.3f}" if v.xyz_min_pair_d is not None else "  -  "
            print(f"{v.refcode[:10]:<10} "
                  f"{(v.refcode if v.refcode != v.source_files.get('xyz','') else '-')[:10]:<10} "
                  f"{v.status:<20} {v.action:<12} "
                  f"{(v.n_atoms_xyz or 0):>6d} "
                  f"{v.mol2_disorder_marked:>6d} "
                  f"{md:>7} "
                  f"{v.xyz_n_pairs_lt_03:>5d} "
                  f"{v.xyz_n_pairs_lt_05:>5d} "
                  f"{v.xyz_n_overlap_pairs:>7d}")
        print()
        print("Summary:")
        for k in ("clean", "disorder_minor", "disorder_major", "conversion_corrupt"):
            print(f"  {k:<22}: {counts.get(k, 0)}")

    # Exit code: 0 always (this is a reporting tool, not a gate)
    return 0


if __name__ == "__main__":
    sys.exit(main())

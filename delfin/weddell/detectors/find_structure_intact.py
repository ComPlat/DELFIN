#!/usr/bin/env python
"""find_structure_intact.py — ANTI-MASKING per-structure intactness verdict
(pillar 2, GATE-0 2026-06-10).

Motivation
----------
A per-pool geometry MEAN (e.g. cshm averaged over the pool) can HIDE a
doubly/triply-broken structure: one Mo-arene build is decoordinated (the arene slips
off), has 63 X-H collisions, lost ALL 9 metal-donor bonds — yet a shape mean
over the whole pool stays "fine" because the rest of the pool is good. The
individual hard detectors DID flag it. This aggregator surfaces ANY hard
breakage per structure, a pool-level broken-rate, and an anti-masking
consistency note (count of files a hard detector calls broken — exactly the
ones a geometry mean would have masked).

What it does
------------
It does NOT re-scan XYZ. It READS the sibling JSONLs the detector battery
already wrote next to the archive:

    <archive_dir>.parent / f"{archive_dir.name}_<suffix>.jsonl"

For each XYZ file (union over all read detectors, joined STRICTLY by
filename) it computes:

    hard_breakage : sorted list of breakage types firing on that file
        'xh_collision'     xhintegrity  n_collision  > 0   (any frame)
        'xh_orphan'        xhintegrity  n_orphan     > 0   (any frame)
        'hapto_decoord'    haptoint     any ring flags has 'decoordinated'
        'hapto_ch_broken'  haptoint     any ring flags has 'ch_broken'
        'coord_decoord'    coordgeom    any metal record decoordinated=True
        'topology_broken'  topology     any frame lost a metal-donor bond
                                        (n_M_L_bonds_missing > 0, i.e. a donor
                                         that the SMILES bonds to the metal is
                                         no longer within bonding range)
        'md_break_severe'  md_break     any frame has a broken M-D bond
                                        (n_md_broken_total > 0)
    is_intact : (hard_breakage is empty)

Per-file JSONL record:  {"file": ..., "is_intact": bool, "hard_breakage": [...]}

Pool-level aggregate scalars (printed as a single JSON object on stdout, and
also written as a trailing {"_summary": {...}} record in the --output JSONL):

    struct_intact_n_files        total files seen (union over detectors)
    struct_intact_n_broken       files with >=1 hard breakage
    struct_intact_pct            % of files fully intact
    struct_broken_by_<type>      per-type broken-file counts (7 types)
    struct_intact_consistency_note
                                 count of files where a hard detector fired
                                 (== n_broken) — the anti-masking signal
    struct_intact_detectors_present  which detector JSONLs were found
    struct_intact_detectors_absent   which were missing (contribute nothing)

Robustness
----------
- A missing JSONL for a detector contributes NOTHING (no breakage, no crash);
  it is recorded in `struct_intact_detectors_absent`.
- topology_match alone is intentionally NOT used: it fires on benign organic
  bond-count mismatches across ensembles and would mask nothing while flooding
  the broken-rate. The precise structural-break signal is metal-donor bond
  LOSS (n_M_L_bonds_missing > 0).
- Deterministic: files and breakage types are emitted in sorted order.
- Universal: no refcode / element / SMILES hardcodes; pure field reads.

Usage
-----
    python find_structure_intact.py <archive_dir> --output <jsonl> [--quiet]
"""
from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path
from typing import Dict, List, Optional, Set


# -----------------------------------------------------------------------------
# Sibling-JSONL location (same convention as run_all_detectors._jsonl_path).
# -----------------------------------------------------------------------------
def _jsonl_path(archive_dir: Path, suffix: str) -> Path:
    return archive_dir.parent / f"{archive_dir.name}_{suffix}.jsonl"


def _read_jsonl(path: Path) -> List[Dict]:
    """Read every JSON record from a JSONL file (one per line)."""
    if not path.exists():
        return []
    out: List[Dict] = []
    with path.open() as fh:
        for ln in fh:
            ln = ln.strip()
            if not ln:
                continue
            try:
                obj = json.loads(ln)
            except json.JSONDecodeError:
                continue
            if isinstance(obj, dict):
                out.append(obj)
    return out


def _resolve(archive_dir: Path, suffixes: List[str]) -> Optional[Path]:
    """Return the first existing sibling JSONL among candidate suffixes."""
    for suf in suffixes:
        p = _jsonl_path(archive_dir, suf)
        if p.exists():
            return p
    return None


def _file_key(rec: Dict) -> Optional[str]:
    """Strict filename join key. Detectors write the XYZ basename in 'file'."""
    f = rec.get("file")
    if isinstance(f, str) and f:
        return f
    return None


def _ival(rec: Dict, key: str) -> int:
    """Robust non-negative int read (None/str -> 0)."""
    try:
        v = rec.get(key, 0)
        return int(v) if v is not None else 0
    except (TypeError, ValueError):
        return 0


# Every hard-breakage type this layer knows about (used to zero-init the
# per-type breakdown so absent detectors still produce stable 0 counts).
ALL_BREAKAGE_TYPES = (
    "xh_collision",
    "xh_orphan",
    "hapto_decoord",
    "hapto_ch_broken",
    "coord_decoord",
    "topology_broken",
    "md_break_severe",
    # GATE-0 2026-06-10: universal collisions + breaks (any element combo).
    "geom_collision",
    "geom_overstretched",
    "geom_isolated",
    "geom_fragmented",
)

# Detector suffix candidates (first existing wins). The battery's canonical
# names are listed first; tolerant aliases follow.
_SUFFIXES = {
    "xhintegrity": ["xhintegrity", "xh_integrity"],
    "haptoint": ["haptoint", "hapto_integrity", "haptointegrity"],
    "coordgeom": ["coordgeom", "coord_geom"],
    "topology": ["topology", "topology_loss", "topologyloss"],
    "md_break": ["md_break", "mdbreak"],
    "geomfault": ["geomfault", "geometry_faults", "geometryfaults"],
}


def build_per_file(archive_dir: Path) -> Dict:
    """Read every detector JSONL and fold into per-file breakage sets.

    Returns a dict with keys: per_file (filename -> sorted hard_breakage list),
    detectors_present, detectors_absent.
    """
    # filename -> set(breakage_type)
    breakage: Dict[str, Set[str]] = {}
    present: List[str] = []
    absent: List[str] = []

    def _ensure(fn: str) -> Set[str]:
        s = breakage.get(fn)
        if s is None:
            s = set()
            breakage[fn] = s
        return s

    # ---- xhintegrity: per-file, n_collision / n_orphan -----------------
    p = _resolve(archive_dir, _SUFFIXES["xhintegrity"])
    if p is None:
        absent.append("xhintegrity")
    else:
        present.append("xhintegrity")
        for rec in _read_jsonl(p):
            fn = _file_key(rec)
            if fn is None:
                continue
            s = _ensure(fn)
            if _ival(rec, "n_collision") > 0:
                s.add("xh_collision")
            if _ival(rec, "n_orphan") > 0:
                s.add("xh_orphan")

    # ---- haptoint: per eta-RING, flags[] (decoordinated / ch_broken) ---
    p = _resolve(archive_dir, _SUFFIXES["haptoint"])
    if p is None:
        absent.append("haptoint")
    else:
        present.append("haptoint")
        for rec in _read_jsonl(p):
            fn = _file_key(rec)
            if fn is None:
                continue
            flags = rec.get("flags") or []
            if not isinstance(flags, (list, tuple)):
                flags = []
            s = _ensure(fn)
            if "decoordinated" in flags:
                s.add("hapto_decoord")
            if "ch_broken" in flags:
                s.add("hapto_ch_broken")

    # ---- coordgeom: per metal record, decoordinated bool ----------------
    p = _resolve(archive_dir, _SUFFIXES["coordgeom"])
    if p is None:
        absent.append("coordgeom")
    else:
        present.append("coordgeom")
        for rec in _read_jsonl(p):
            fn = _file_key(rec)
            if fn is None:
                continue
            if rec.get("decoordinated") is True:
                _ensure(fn).add("coord_decoord")

    # ---- topology: per frame, metal-donor bond LOSS ---------------------
    #   n_M_L_bonds_missing > 0  (a SMILES metal-donor bond is no longer
    #   within bonding range in the XYZ). This is the precise structural-break
    #   signal; topology_match is intentionally NOT used (benign organic
    #   bond-count drift across ensembles fires it on most files and would
    #   destroy discrimination). Fallback: if the field is absent, fall back
    #   to (n_M_L_bonds_expected>0 AND n_M_L_bonds_observed==0). Records with
    #   an 'error' field (e.g. smiles not found) are skipped.
    p = _resolve(archive_dir, _SUFFIXES["topology"])
    if p is None:
        absent.append("topology")
    else:
        present.append("topology")
        for rec in _read_jsonl(p):
            fn = _file_key(rec)
            if fn is None or rec.get("error"):
                continue
            ml_missing = rec.get("n_M_L_bonds_missing")
            if ml_missing is not None:
                broken = _ival(rec, "n_M_L_bonds_missing") > 0
            else:
                broken = (_ival(rec, "n_M_L_bonds_expected") > 0
                          and _ival(rec, "n_M_L_bonds_observed") == 0)
            if broken:
                _ensure(fn).add("topology_broken")

    # ---- md_break: per file, n_md_broken_total > 0 ----------------------
    #   The detector's own severe threshold: a reference M-D bond stretched
    #   beyond the broken ratio in any frame. (Battery currently parses
    #   md_break stdout and does NOT write this JSONL; absence => no
    #   contribution, recorded in detectors_absent.)
    p = _resolve(archive_dir, _SUFFIXES["md_break"])
    if p is None:
        absent.append("md_break")
    else:
        present.append("md_break")
        for rec in _read_jsonl(p):
            fn = _file_key(rec)
            if fn is None:
                continue
            if _ival(rec, "n_md_broken_total") > 0:
                _ensure(fn).add("md_break_severe")

    # ---- geomfault: universal collisions + breaks (GATE-0 2026-06-10) ----
    #   Per file: any collision (atoms too close, any element combo incl
    #   H/metal), over-stretched bond, isolated atom, or fragmentation
    #   (>1 heavy component) is HARD breakage -> excludes the file from "best".
    p = _resolve(archive_dir, _SUFFIXES["geomfault"])
    if p is None:
        absent.append("geomfault")
    else:
        present.append("geomfault")
        for rec in _read_jsonl(p):
            fn = _file_key(rec)
            if fn is None:
                continue
            s = _ensure(fn)
            if _ival(rec, "n_collision") > 0:
                s.add("geom_collision")
            if _ival(rec, "n_overstretched") > 0:
                s.add("geom_overstretched")
            if _ival(rec, "n_isolated") > 0:
                s.add("geom_isolated")
            if _ival(rec, "n_heavy_fragments") > 1:
                s.add("geom_fragmented")

    per_file = {fn: sorted(types) for fn, types in breakage.items()}
    return {
        "per_file": per_file,
        "detectors_present": sorted(present),
        "detectors_absent": sorted(absent),
    }


def aggregate(per_file: Dict[str, List[str]]) -> Dict:
    """Pool-level discriminative scalars from the per-file breakage map."""
    n_files = len(per_file)
    n_broken = sum(1 for types in per_file.values() if types)
    by_type = {f"struct_broken_by_{t}": 0 for t in ALL_BREAKAGE_TYPES}
    for types in per_file.values():
        for t in types:
            key = f"struct_broken_by_{t}"
            by_type[key] = by_type.get(key, 0) + 1
    pct = round(100.0 * (n_files - n_broken) / max(1, n_files), 2)
    out = {
        "struct_intact_n_files": n_files,
        "struct_intact_n_broken": n_broken,
        "struct_intact_pct": pct,
    }
    out.update(by_type)
    # Anti-masking signal: every broken file is one a hard detector flagged
    # but a pool shape-mean would have averaged away.
    out["struct_intact_consistency_note"] = n_broken
    return out


def main() -> int:
    ap = argparse.ArgumentParser(
        description="Anti-masking per-structure intactness aggregator "
                    "(reads sibling detector JSONLs; does not re-scan XYZ).")
    ap.add_argument("archive_dir", help="Archive directory (XYZ pool root)")
    ap.add_argument("--output", type=str, default=None,
                    help="Per-file JSONL output path (+ trailing _summary "
                         "record). Default: stdout summary only.")
    ap.add_argument("--quiet", action="store_true",
                    help="Suppress the human-readable summary line.")
    args = ap.parse_args()

    archive_dir = Path(args.archive_dir)
    if not archive_dir.exists():
        print(f"ERROR: {archive_dir} not found", file=sys.stderr)
        return 2

    built = build_per_file(archive_dir)
    per_file: Dict[str, List[str]] = built["per_file"]
    summary = aggregate(per_file)
    summary["struct_intact_detectors_present"] = built["detectors_present"]
    summary["struct_intact_detectors_absent"] = built["detectors_absent"]
    # FAIL-LOUD GAP (blindspot fix 2026-06-12): an ABSENT detector JSONL means
    # its breakage class can NEVER fire — struct_intact_pct is then optimistic
    # (a missing md_break_severe JSONL silently can't report any M-D break).
    # The design records absent detectors but did not flag the metric as
    # incomplete.  Surface an explicit incompleteness flag so a pool measured
    # with a missing breakage class is not silently read as fully vetted.
    n_absent = len(built["detectors_absent"])
    summary["struct_intact_incomplete"] = (n_absent > 0)
    summary["struct_intact_n_detectors_absent"] = n_absent
    if n_absent > 0:
        # The pct only reflects the breakage classes that COULD fire.
        summary["struct_intact_pct_basis"] = "partial_some_breakage_classes_absent"
    else:
        summary["struct_intact_pct_basis"] = "complete_all_breakage_classes_present"

    if args.output:
        out_path = Path(args.output)
        out_path.parent.mkdir(parents=True, exist_ok=True)
        with out_path.open("w") as fh:
            for fn in sorted(per_file):
                types = per_file[fn]
                fh.write(json.dumps({
                    "file": fn,
                    "is_intact": (len(types) == 0),
                    "hard_breakage": types,
                }) + "\n")
            fh.write(json.dumps({"_summary": summary}) + "\n")

    # Machine-readable summary to stdout (single JSON line).
    print(json.dumps(summary))

    if not args.quiet:
        print(
            f"# struct_intact: {summary['struct_intact_n_files']} files, "
            f"{summary['struct_intact_n_broken']} broken "
            f"({summary['struct_intact_pct']}% intact); "
            f"anti-masking consistency_note="
            f"{summary['struct_intact_consistency_note']}; "
            f"detectors present={built['detectors_present']} "
            f"absent={built['detectors_absent']}",
            file=sys.stderr,
        )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

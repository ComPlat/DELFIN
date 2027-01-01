#!/usr/bin/env python3
"""Master Test Suite Runner — runs ALL archive-runnable detectors against
one build archive and emits one consolidated JSON of every metric.

Universal — no SMILES/refcode/element hardcodes (the underlying detectors
are universal).

Three execution modes are mixed inside this script:

A) **Archive-CLI detectors (basic)** — invoked via subprocess, each scans
   the whole archive and prints aggregate stats.  We capture stdout and
   parse the structured fields we need.  Detectors:
       find_h_clash.py
       find_triangle_h.py
       find_inter_ligand_clash.py
       find_md_break.py
       find_topology_loss.py
       compute_ligand_angles.py --coord-angle-only
       bond_order_preservation.py
       cn_match.py
       bond_length_distribution.py
       find_amine_h_orientation.py    (Tier-1, 2026-05-18)
       find_topology_preservation.py  (Tier-1, 2026-05-18)

A2) **Archive-CLI detectors (extended, JSONL-based)** — newer detectors
    that emit one JSONL record per (file, frame, ...) plus an aggregate
    summary.  We aggregate from the JSONL.  Detectors:
       find_coord_geometry_realism.py    -> _coordgeom.jsonl
       find_metal_specific.py            -> _metalspecific.jsonl
       find_stereo_correctness.py        -> _stereo.jsonl
       find_energy_realism.py            -> _energy.jsonl  (UFF + xTB + vdW + BVS + charge)
       find_h_realism_extended.py        -> _hrealism_ext.jsonl
       find_bridging_hapticity.py        -> _bridginghapto.jsonl
       find_ligand_specific.py           -> _ligspecific.jsonl

A3) **Archive-CLI detectors (NEW, 10 wrappers added)** — additional
    detectors bringing the suite to ~26 detectors:
       find_symmetry.py                  -> _symmetry.jsonl
       find_pyramidalization.py          -> _pyramid.jsonl
       find_macrocycle_integrity.py      -> _macrocycle.jsonl
       find_conformational_analysis.py   -> _confanalysis.jsonl   (--summary by default)
       find_isomer_coverage_gap.py       -> _isocoverage.jsonl
       find_substructure_integrity.py    -> _substructure.jsonl
       find_aromaticity.py               -> _aromaticity.jsonl
       find_failure_mode_classifier.py   -> _failuremode.jsonl
       find_determinism.py               -> _determinism.jsonl    (--analyze-existing)
       find_csd_vs_delfin_diff.py        -> per-commit csv/md     (skipped if CCDC dir missing)

A4) **Post-pipeline aggregators** — run AFTER all detector JSONLs exist:
       detector_severity_aggregator.py -> ensemble_top_atoms.md
       aggregate_all_results.py        -> aggregate.json
       agent_readable_report.py        -> agent_report.md

B) **Per-frame + SMILES detectors** — imported as Python modules and
   invoked once per (xyz_block, smiles).  They produce per-frame reports
   that we aggregate into archive-level metrics ourselves.  Detectors:
       nonbonded_vdw_check.vdw_clash_report
       nonbonded_vdw_check.pi_planarity_report
       compute_polyhedron_match.polyhedron_match_per_metal
       cshm_score.cshm_per_metal_report
       mm_distance_check.mm_distance_report
       charge_balance.charge_balance_report
       bvs_check.bvs_per_metal_report
       hapto_count_match.hapto_count_match_report
       hapto_realism.hapto_geometry_report
       dihedral_realism.eclipsed_dihedral_report
       stereo_consistency.stereo_consistency_report
       functional_group_realism.functional_group_report
       compute_ligand_angles.amide_imine_planarity_check
       compute_ligand_angles.sp3_n_pyramidality_check
       compute_ligand_angles.functional_group_geometry_check
       compute_ligand_angles.sp2_h_planarity_check
       compute_ligand_angles.h_td_check
       compute_ligand_angles.coord_angle_realism_check (already covered as CLI)

For Phase-1 we sample randomly to bound runtime to ≤ 5 min/archive.

KNOWN COSTLY DETECTORS — informational only (battery still runs all of
them; failures are reported per-detector and the rest continue):

    energy   — find_energy_realism.py runs xTB single-points per frame.
               Per-frame cost: 1-5 s.  Hard-capped to
               ``_ENERGY_VOLLPOOL_HARD_CAP`` files (default 600) so
               full-pool batteries do not block on hours of single-points.
               Full xTB full-pool validation is a Phase-3 (CCDC)
               concern, scoped alongside RMSD-vs-experimental scoring.

    lig_spec, conformational
             — both have ~1800 s subprocess timeouts and can hit them on
               full-pool archives with extreme outliers.  Timeout is
               reported as ``ERROR rc=-1`` and the battery moves on; the
               JSONL up to that point is preserved.

    bond_order, coord_angle, symmetry
             — historical segfault / crash patterns; battery captures
               the error and continues.  Use the dedicated find_*
               script with smaller --sample for forensics on these
               specifically.

Battery wall-time budget: ~30-60 min on full-pool (~10k files), ~5-15
min on smoke (~300-2000 files).
"""
from __future__ import annotations

import argparse
import json
import os
import random
import re
import shutil
import subprocess
import sys
import time
import traceback
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path
from typing import Dict, List, Optional, Tuple

from delfin.weddell import _config
from delfin.crystaltables import TableOverrideError, check_overrides

# DATA root of the battery (reports/, results/ and the optional pools/ live below it); it
# never holds code.  Set per run with ``--data-root``; ``main`` otherwise uses the parent
# folder of the archive (the folder the sibling JSONLs are written to).  Library callers
# that do not go through ``main`` get the current working directory.
QF_ROOT = Path(os.getcwd())
# CODE lives in ONE place: this file's own directory (delfin/weddell/detectors).  All detector
# scripts + shared support modules (calibration_framework, atom_type_classifier, …) are
# consolidated here so the whole verdict runs self-contained, reaching no external code
# folder (2026-07-02 consolidation: 'everything through this battery, all scripts one place').
SCRIPTS_DIR = Path(__file__).resolve().parent
# CCDC-API oracle tools (Mogul geometry-realism etc.) — INTERNAL-only, never ships.
CCDC_DIR = SCRIPTS_DIR.parent / "ccdc_tools"

# ============================================================================
#                    SECTION 1 — Archive-CLI subprocess detectors
# ============================================================================

PYBIN = sys.executable


def _run_subproc(cmd: List[str], timeout: int = 1800) -> Tuple[int, str, str]:
    try:
        p = subprocess.run(
            cmd, capture_output=True, text=True, timeout=timeout,
            cwd=str(QF_ROOT),
        )
        return p.returncode, p.stdout, p.stderr
    except subprocess.TimeoutExpired:
        return -1, "", f"timeout after {timeout}s"
    except Exception as exc:  # pragma: no cover
        return -1, "", f"exec error: {exc}"


def _parse_aggregate_table_row(stdout: str, header_match: str) -> Optional[Dict[str, str]]:
    """Find the line containing the metric header and return next non-empty
    line tokenized by whitespace as a dict keyed by header columns."""
    lines = [ln.rstrip() for ln in stdout.splitlines()]
    hdr_idx = None
    for i, ln in enumerate(lines):
        if header_match in ln:
            hdr_idx = i
            break
    if hdr_idx is None:
        return None
    # Take next 1+ non-empty lines (one row per archive scanned)
    for j in range(hdr_idx + 1, len(lines)):
        if lines[j].strip() and not lines[j].startswith("==="):
            return {"_header": lines[hdr_idx], "_row": lines[j]}
    return None


def detector_h_clash(archive_dir: Path, sample: int = 0) -> Dict:
    cmd = [PYBIN, str(SCRIPTS_DIR / "find_h_clash.py"), str(archive_dir)]
    if sample:
        cmd += ["--sample", str(sample)]
    rc, out, err = _run_subproc(cmd)
    if rc != 0:
        return {"error": f"rc={rc} {err[:200]}"}
    # Header: "archive             files  %clash  %frames  clash/1k_H"
    rec = _parse_aggregate_table_row(out, "%clash")
    if not rec:
        return {"error": "no aggregate row"}
    cols = rec["_row"].split()
    # archive  files  %clash  %frames  clash/1k_H  (5 cols)
    try:
        return {
            "h_clash_pct_files": float(cols[-3].replace("%", "")),
            "h_clash_pct_frames": float(cols[-2].replace("%", "")),
            "h_clash_per_1k_h": float(cols[-1]),
        }
    except (IndexError, ValueError):
        return {"error": "parse failed"}


def detector_frame_consistency(archive_dir: Path, sample: int = 0) -> Dict:
    """Frame-consistency / data-integrity check.

    Flags multi-frame XYZ files where atom-count, element-list or
    bond-graph drifts across frames (the trajectory-contract violation
    that downstream detectors silently misalign over).
    """
    cmd = [PYBIN, str(SCRIPTS_DIR / "find_frame_consistency.py"),
           str(archive_dir), "--no-bonds"]
    if sample:
        cmd += ["--sample", str(sample)]
    rc, out, err = _run_subproc(cmd)
    if rc != 0:
        return {"error": f"rc={rc} {err[:200]}"}
    # Header: "archive  files  %atom_mis  %elem_chg  %bond_drift"
    rec = _parse_aggregate_table_row(out, "%atom_mis")
    if not rec:
        return {"error": "no aggregate row"}
    cols = rec["_row"].split()
    try:
        return {
            "frame_pct_atom_count_mismatch": float(cols[-3].replace("%", "")),
            "frame_pct_element_list_change": float(cols[-2].replace("%", "")),
            "frame_pct_bond_graph_drift": float(cols[-1].replace("%", "")),
        }
    except (IndexError, ValueError):
        return {"error": "parse failed"}


def detector_triangle_h(archive_dir: Path, sample: int = 0) -> Dict:
    cmd = [PYBIN, str(SCRIPTS_DIR / "find_triangle_h.py"), str(archive_dir)]
    if sample:
        cmd += ["--sample", str(sample)]
    rc, out, err = _run_subproc(cmd)
    if rc != 0:
        return {"error": f"rc={rc} {err[:200]}"}
    rec = _parse_aggregate_table_row(out, "%files_tri")
    if not rec:
        return {"error": "no aggregate row"}
    cols = rec["_row"].split()
    try:
        return {
            "tri_pct_files": float(cols[-3].replace("%", "")),
            "tri_pct_frames": float(cols[-2].replace("%", "")),
            "tri_per_1k_h": float(cols[-1]),
        }
    except (IndexError, ValueError):
        return {"error": "parse failed"}


def detector_inter_clash(archive_dir: Path, sample: int = 0) -> Dict:
    """find_inter_ligand_clash has no --sample flag.  When `sample > 0` we
    create a temp directory of symlinks to a random subset of XYZ files."""
    target = archive_dir
    cleanup = None
    if sample:
        files = sorted(f for f in archive_dir.glob("*.xyz") if f.stat().st_size > 0)
        if sample < len(files):
            import random as _rnd, tempfile, shutil
            rng = _rnd.Random(42)
            sub = rng.sample(files, sample)
            tmp = Path(tempfile.mkdtemp(prefix=f"inter_clash_{archive_dir.name}_"))
            for f in sub:
                (tmp / f.name).symlink_to(f.resolve())
            target = tmp
            cleanup = tmp
    cmd = [
        PYBIN, str(SCRIPTS_DIR / "find_inter_ligand_clash.py"), str(target),
        # eye-calibrated 0.85 -> 0.70: real crystals have LEGITIMATE close inter-fragment
        # contacts (H-bond ~0.75, agostic ~0.8, pi-stacking) so 0.85 flagged 30% of clean
        # complexes; a true physically-impossible clash is < ~0.70 vdW.  (Construction's own
        # self-gate is separate; this is the eye's measurement threshold.)
        "--threshold", "0.70",
    ]
    rc, out, err = _run_subproc(cmd)
    if cleanup is not None:
        import shutil as _sh
        _sh.rmtree(cleanup, ignore_errors=True)
    if rc != 0:
        return {"error": f"rc={rc} {err[:200]}"}
    rec = _parse_aggregate_table_row(out, "clash/1k_frames")
    if not rec:
        return {"error": "no aggregate row"}
    cols = rec["_row"].split()
    # archive  files  %files  %frames  clash/1k_frames  worst_ratio  (6 cols)
    try:
        return {
            "inter_pct_files": float(cols[-4].replace("%", "")),
            "inter_pct_frames": float(cols[-3].replace("%", "")),
            "inter_per_1k_frames": float(cols[-2]),
            "inter_worst_ratio": float(cols[-1]) if cols[-1] != "n/a" else None,
        }
    except (IndexError, ValueError):
        return {"error": "parse failed"}


def detector_md_break(archive_dir: Path, sample: int = 0) -> Dict:
    # GATE-0 2026-06-10: also emit per-file JSONL so the structure_intact
    # (pillar 2) verdict can read per-file M-D break (field n_md_broken_total).
    cmd = [
        PYBIN, str(SCRIPTS_DIR / "find_md_break.py"), str(archive_dir),
        "--threshold", "1.50",
        "--output", str(_jsonl_path(archive_dir, "md_break")),
    ]
    if sample:
        cmd += ["--sample", str(sample)]
    rc, out, err = _run_subproc(cmd)
    if rc != 0:
        return {"error": f"rc={rc} {err[:200]}"}
    # Output is multi-line "key: value" form, parse manually.
    out_lines = out.splitlines()
    metrics: Dict[str, float] = {}
    for ln in out_lines:
        m = re.match(r"\s*files with M-D break:\s+(\d+)\s+\(([\d\.]+)%\)", ln)
        if m:
            metrics["md_break_n_files"] = int(m.group(1))
            metrics["md_break_pct_files"] = float(m.group(2))
            continue
        m = re.match(r"\s*total broken M-D bond-frames:\s+(\d+)", ln)
        if m:
            metrics["md_break_total_events"] = int(m.group(1))
            continue
        m = re.match(r"\s*total reference M-D bonds:\s+(\d+)", ln)
        if m:
            metrics["md_break_total_reference"] = int(m.group(1))
            continue
        m = re.match(r"\s*files scanned:\s+(\d+)", ln)
        if m:
            metrics["md_break_n_scanned"] = int(m.group(1))
    if not metrics:
        return {"error": "no metrics parsed"}
    return metrics


def detector_topology_loss(archive_dir: Path, sample: int = 0) -> Dict:
    cmd = [
        PYBIN, str(SCRIPTS_DIR / "find_topology_loss.py"), str(archive_dir),
    ]
    if _pool_files_arg():
        cmd += ["--pool-files", _pool_files_arg()]
    if sample:
        cmd += ["--sample", str(sample)]
    rc, out, err = _run_subproc(cmd)
    if rc != 0:
        return {"error": f"rc={rc} {err[:200]}"}
    rec = _parse_aggregate_table_row(out, "%match")
    if not rec:
        return {"error": "no aggregate row"}
    cols = rec["_row"].split()
    # New columns (Iter-15): iso, detach, %xfrag appended.  Old format:
    #   archive files unmap frames %match M_L miss extra
    # New format:
    #   archive files unmap frames %match M_L miss extra iso detach %xfrag
    try:
        if len(cols) >= 11:
            return {
                "topo_pct_match": float(cols[-7].replace("%", "")),
                "topo_M_L_intactness": float(cols[-6]),
                "topo_mean_missing": float(cols[-5]),
                "topo_mean_extra": float(cols[-4]),
                "topo_iso_score": float(cols[-3]),
                "topo_n_detached": float(cols[-2]),
                "topo_pct_extra_fragment": float(cols[-1].replace("%", "")),
            }
        return {
            "topo_pct_match": float(cols[-4].replace("%", "")),
            "topo_M_L_intactness": float(cols[-3]),
            "topo_mean_missing": float(cols[-2]),
            "topo_mean_extra": float(cols[-1]),
        }
    except (IndexError, ValueError):
        return {"error": "parse failed"}


def detector_bond_order(archive_dir: Path, sample: int = 0,
                        max_frames: int = 2,
                        workers: int = 0,
                        skip_tmc: bool = True) -> Dict:
    # 2026-05-16: default to v2 with TMC pre-filter — xyz2mol
    # cannot round-trip dative/charged organometallic SMILES, so ~98% of
    # TMC archives produce meaningless bond-order scores (avg 18.75% for a
    # perfectly built Ir complex).  v2 skips TMC files entirely, reducing
    # wall-time from ~30 min to <2 min on full-pool.  Set skip_tmc=False
    # to invoke v1 behaviour for forensics.
    script = ("bond_order_preservation_v2.py" if skip_tmc
              else "bond_order_preservation.py")
    cmd = [
        PYBIN, str(SCRIPTS_DIR / script),
        str(archive_dir),
        "--max-frames-per-file", str(max_frames),
        "--workers", str(workers),
    ]
    if sample:
        cmd += ["--sample", str(sample)]
    rc, out, err = _run_subproc(cmd)
    if rc != 0:
        return {"error": f"rc={rc} {err[:200]}"}
    rec = _parse_aggregate_table_row(out, "%bond_ok")
    if not rec:
        return {"error": "no aggregate row"}
    cols = rec["_row"].split()
    # archive files frames %bond_ok %wrong %arom %dbl %trp %sgl percep_fail
    # BLIND-METRIC FIX 2026-06-12 (class-ii broken-aggregation / coverage-hole):
    # the default v2 path skips every transition-metal-complex file (xyz2mol
    # cannot round-trip dative/charged organometallic SMILES). DELFIN benchmark
    # pools are ~98-100% TMC, so `files` scored == 0 and EVERY bondord_pct_*
    # collapses to 0.0 with n_perception_fail 0 -> all 7 keys were CONSTANT 0.0
    # across ~432 pools (a perfectly built Ir complex and a shattered one both
    # score 0.0 -> completely blind). We keep the 7 legacy keys but ADD honest
    # coverage keys so a reader can never mistake "0% correct" for "0% of the
    # archive's bonds are right" — it actually means "no organic file to score".
    # The real TMC bond-order signal lives in the geometry-based find_tmc_bond_
    # sanity detector (tmc_bond_* keys, which DO vary 0..16% implausible).
    n_organic_scored = None
    n_skipped_tmc = None
    n_total_files = None
    try:
        n_organic_scored = int(cols[1])  # `files` column = organic files scored
    except (IndexError, ValueError):
        pass
    for line in out.splitlines():
        # annotation: "# <archive>: skipped_tmc=N of M total files"
        if "skipped_tmc=" in line and " of " in line:
            try:
                seg = line.split("skipped_tmc=", 1)[1]
                n_skipped_tmc = int(seg.split(" of ", 1)[0].strip())
                n_total_files = int(seg.split(" of ", 1)[1].split()[0].strip())
            except (IndexError, ValueError):
                pass
            break
    cov = (round(n_organic_scored / n_total_files, 4)
           if (n_organic_scored is not None and n_total_files) else None)
    pct_skip = (round(100.0 * n_skipped_tmc / n_total_files, 2)
                if (n_skipped_tmc is not None and n_total_files) else None)
    try:
        return {
            "bondord_pct_correct": float(cols[-7].replace("%", "")),
            "bondord_pct_wrong_order": float(cols[-6].replace("%", "")),
            "bondord_pct_aromatic_correct": float(cols[-5].replace("%", "")),
            "bondord_pct_double_correct": float(cols[-4].replace("%", "")),
            "bondord_pct_triple_correct": float(cols[-3].replace("%", "")),
            "bondord_pct_single_correct": float(cols[-2].replace("%", "")),
            "bondord_n_perception_fail": float(cols[-1]),
            # honest coverage disclosure (so the 7 pct keys above are never read
            # as a whole-archive verdict on a TMC pool):
            "bondord_n_organic_scored": n_organic_scored,
            "bondord_n_skipped_tmc": n_skipped_tmc,
            "bondord_n_files_total": n_total_files,
            "bondord_coverage_fraction": cov,
            "bondord_pct_files_skipped_tmc": pct_skip,
        }
    except (IndexError, ValueError):
        return {"error": "parse failed"}


def _aggregate_md_deviation(cnmatch_jsonl_path) -> Dict:
    """GATE-0 FIX 2026-06-10: aggregate per-donor M-D bond-length deviation
    (vs CSD ideal) from the cn_match JSONL — was computed per-donor but NEVER
    aggregated, so a bond stretched to the 1.20x edge scored like an ideal one.
    Field path: record['observed_per_metal'][i]['donors'][k]['deviation']
    (Angstrom, signed; None when no CSD ideal). |dev| so over/under both count.
    """
    abs_devs = []
    n_gt_0p2 = 0
    try:
        with open(cnmatch_jsonl_path) as fh:
            for line in fh:
                line = line.strip()
                if not line:
                    continue
                try:
                    rec = json.loads(line)
                except ValueError:
                    continue
                for metal in rec.get("observed_per_metal", []) or []:
                    for donor in metal.get("donors", []) or []:
                        dev = donor.get("deviation")
                        if dev is None:
                            continue
                        ad = abs(float(dev))
                        abs_devs.append(ad)
                        if ad > 0.2:
                            n_gt_0p2 += 1
    except OSError:
        return {}
    n = len(abs_devs)
    if not n:
        return {}
    return {
        "md_dev_mean_A": round(sum(abs_devs) / n, 4),
        "md_dev_max_A": round(max(abs_devs), 4),
        "md_dev_pct_gt_0p2A": round(100.0 * n_gt_0p2 / n, 2),
    }


def _aggregate_donor_identity(cnmatch_jsonl_path) -> Dict:
    """BLINDSPOT-AUDIT FIX 2026-06-12 (Part-2 #7, mode f): cn_match's headline
    intactness checks only the NUMBER of donors (CN), not WHICH ELEMENTS
    coordinate — a C-N -> C-O donor swap that keeps CN constant scored as fully
    intact. cn_match.py already computes the donor-element-identity verdict per
    record (`donor_elem_match` = expected donor-element multiset == observed),
    but the wrapper never aggregated it. Surface it. `donor_elem_match` is
    True/False/None (None = no donor elements resolvable). The honest rate is
    over the DECIDABLE records only (exclude None), so an unresolvable file
    neither passes nor falsely fails.

    Robust fallback for older JSONL lacking the top-level key: compare the
    expected/observed donor-element multisets if present.
    """
    n_dec = 0
    n_match = 0
    try:
        with open(cnmatch_jsonl_path) as fh:
            for line in fh:
                line = line.strip()
                if not line:
                    continue
                try:
                    rec = json.loads(line)
                except ValueError:
                    continue
                dem = rec.get("donor_elem_match")
                if dem is None:
                    exp = rec.get("donor_elem_multiset_expected")
                    obs = rec.get("donor_elem_multiset_observed")
                    if isinstance(exp, dict) and isinstance(obs, dict) and (exp or obs):
                        dem = (exp == obs)
                    else:
                        continue  # undecidable -> excluded from the rate
                n_dec += 1
                if dem:
                    n_match += 1
    except OSError:
        return {}
    if not n_dec:
        return {}
    return {
        "cn_donor_id_n_decidable": n_dec,
        "cn_donor_id_n_match": n_match,
        "cn_donor_id_n_mismatch": n_dec - n_match,
        # % of records where the realized donor-element multiset matches expected
        # (CN can be perfect while this fails -> the donor-swap blindspot is closed)
        "cn_pct_donor_element_match": round(100.0 * n_match / n_dec, 2),
    }


def detector_cn_match(archive_dir: Path, sample: int = 0,
                      max_frames: int = 4) -> Dict:
    cmd = [
        PYBIN, str(SCRIPTS_DIR / "cn_match.py"),
        str(archive_dir),
        "--max-frames-per-file", str(max_frames),
    ]
    if _pool_files_arg():
        cmd += ["--pool-files", _pool_files_arg()]
    if sample:
        cmd += ["--sample", str(sample)]
    rc, out, err = _run_subproc(cmd)
    if rc != 0:
        return {"error": f"rc={rc} {err[:200]}"}
    rec = _parse_aggregate_table_row(out, "%intact")
    if not rec:
        return {"error": "no aggregate row"}
    cols = rec["_row"].split()
    # archive files frames %intact %partial mean_intact mean_miss mean_xtra
    try:
        result = {
            "cn_pct_fully_intact": float(cols[-5].replace("%", "")),
            "cn_pct_partial": float(cols[-4].replace("%", "")),
            "cn_mean_intactness": float(cols[-3]),
            "cn_mean_missing_donors": float(cols[-2]),
            "cn_mean_extra_donors": float(cols[-1]),
        }
    except (IndexError, ValueError):
        return {"error": "parse failed"}
    # Merge graded M-D deviation (cn_match.py writes <name>_cnmatch.jsonl)
    result.update(_aggregate_md_deviation(_jsonl_path(archive_dir, "cnmatch")))
    # Merge donor-ELEMENT-identity rate (Part-2 #7: CN count != donor identity)
    result.update(_aggregate_donor_identity(_jsonl_path(archive_dir, "cnmatch")))
    return result


def detector_bond_length(archive_dir: Path, sample: int = 0,
                         max_frames: int = 4) -> Dict:
    cmd = [
        PYBIN, str(SCRIPTS_DIR / "bond_length_distribution.py"),
        str(archive_dir),
        "--max-frames-per-file", str(max_frames),
    ]
    if sample:
        cmd += ["--sample", str(sample)]
    rc, out, err = _run_subproc(cmd)
    if rc != 0:
        return {"error": f"rc={rc} {err[:200]}"}
    rec = _parse_aggregate_table_row(out, "%outliers")
    if not rec:
        return {"error": "no aggregate row"}
    cols = rec["_row"].split()
    # archive frames n_bonds %outliers pairs pairs_out
    try:
        return {
            "bondlen_pct_outliers": float(cols[-3].replace("%", "")),
            "bondlen_n_pairs": float(cols[-2]),
            "bondlen_n_pairs_with_outliers": float(cols[-1]),
        }
    except (IndexError, ValueError):
        return {"error": "parse failed"}


def detector_coord_angle(archive_dir: Path, sample: int = 0) -> Dict:
    """compute_ligand_angles --coord-angle-only has no --sample.  Mirror via
    symlinks for speed."""
    target = archive_dir
    cleanup = None
    if sample:
        files = sorted(f for f in archive_dir.glob("*.xyz") if f.stat().st_size > 0)
        if sample < len(files):
            import random as _rnd, tempfile
            rng = _rnd.Random(42)
            sub = rng.sample(files, sample)
            tmp = Path(tempfile.mkdtemp(prefix=f"coord_{archive_dir.name}_"))
            for f in sub:
                (tmp / f.name).symlink_to(f.resolve())
            target = tmp
            cleanup = tmp
    cmd = [
        PYBIN, str(SCRIPTS_DIR / "compute_ligand_angles.py"),
        str(target), "--coord-angle-only",
        "--workers", "0",  # auto = min(cpu, 16)
    ]
    rc, out, err = _run_subproc(cmd)
    if cleanup is not None:
        import shutil as _sh
        _sh.rmtree(cleanup, ignore_errors=True)
    if rc != 0:
        return {"error": f"rc={rc} {err[:200]}"}
    rec = _parse_aggregate_table_row(out, "viol/1k_frames")
    if not rec:
        return {"error": "no aggregate row"}
    cols = rec["_row"].split()
    # archive  files  %files  %frames  viol/1k_frames  max_dev  mean_dev (7 cols)
    try:
        return {
            "coord_pct_files": float(cols[-5].replace("%", "")),
            "coord_pct_frames": float(cols[-4].replace("%", "")),
            "coord_per_1k_frames": float(cols[-3]),
            "coord_max_dev": float(cols[-2].replace("°", "")),
            "coord_mean_dev": float(cols[-1].replace("°", "")),
        }
    except (IndexError, ValueError):
        return {"error": "parse failed"}


def detector_macro_planarity(archive_dir: Path, sample: int = 0) -> Dict:
    """Macrocycle planarity + metal-in-plane (2026-07-02, user-eye blindspot -> battery).

    A conjugated macrocycle (porphyrin / phthalocyanine / salen) can PUCKER with every
    bond intact and the metal roughly seated, so clash/topology/RMSD-min detectors all
    pass while the emitted structure is unphysically non-planar (the user-eye caught
    one porphyrin build at macroRMS 0.88 that no battery metric flagged).  Per refcode's EMITTED
    frame-0: for a conjugated core (>=6 sp2 C/N within 4.6 A of the metal), report the
    out-of-plane RMS (macroRMS), the metal out-of-plane distance, and the count of
    puckered macrocycles (macroRMS > 0.30).  Standing battery metric so this blindspot
    can never be silently forgotten again."""
    import numpy as np, statistics as st
    _TM = set("Sc Ti V Cr Mn Fe Co Ni Cu Zn Y Zr Nb Mo Tc Ru Rh Pd Ag Cd "
              "Hf Ta W Re Os Ir Pt Au Hg La".split())
    files = sorted(f for f in archive_dir.glob("*.xyz") if f.stat().st_size > 0)
    if sample and sample < len(files):
        import random as _rnd
        files = _rnd.Random(42).sample(files, sample)

    def _frame0(p):
        try:
            L = p.read_text().splitlines()
            n = int(L[0].split()[0])
        except Exception:
            return None
        s = []; P = []
        for ln in L[2:2 + n]:
            t = ln.split()
            if len(t) >= 4:
                s.append(t[0]); P.append([float(x) for x in t[1:4]])
        return (s, np.array(P)) if len(s) == n else None

    mrs = []; moop = []; puck = 0; n_macro = 0
    for f in files:
        fr = _frame0(f)
        if fr is None:
            continue
        s, P = fr
        mi = next((i for i, x in enumerate(s) if x in _TM), None)
        if mi is None:
            continue
        cand = [i for i in range(len(s)) if s[i] in ("C", "N")
                and float(np.linalg.norm(P[i] - P[mi])) < 4.6]
        # ONLY score a genuine conjugated MACROCYCLE (porphyrin/phthalocyanine), NOT any
        # metal's neighbour cluster — else it false-positives on clean crystals.  Require:
        # (a) the C/N core atoms form ONE CONNECTED bonded ring system of >=14 atoms (a real
        # macrocyclic backbone, not a loose cluster of separate ligand arms), and (b) it
        # ENCIRCLES the metal (>=10 of 12 angular sectors in the core plane).
        if len(cand) < 14:
            continue
        cs = set(cand)
        adjc = {i: [] for i in cand}
        for a_i in range(len(cand)):
            ia = cand[a_i]
            for ib in cand[a_i + 1:]:
                if float(np.linalg.norm(P[ia] - P[ib])) < 1.30 * (0.76 + 0.76):
                    adjc[ia].append(ib); adjc[ib].append(ia)
        seen = set(); comp = []
        for st0 in cand:
            if st0 in seen:
                continue
            stack = [st0]; cur = []
            while stack:
                u = stack.pop()
                if u in seen:
                    continue
                seen.add(u); cur.append(u)
                stack.extend(w for w in adjc[u] if w not in seen)
            if len(cur) > len(comp):
                comp = cur
        if len(comp) < 14:                             # no large connected conjugated ring
            continue
        core = comp
        cc = P[core]; c = cc.mean(0)
        try:
            _, _, vv = np.linalg.svd(cc - c)
        except Exception:
            continue
        e1, e2 = vv[0], vv[1]
        secs = set()
        for i in core:
            d = P[i] - P[mi]
            ang = np.degrees(np.arctan2(float(np.dot(d, e2)), float(np.dot(d, e1))))
            secs.add(int((ang % 360) // 30))
        if len(secs) < 10:                             # not encircling the metal -> not a macrocycle
            continue
        n_macro += 1
        mr = float(np.sqrt(np.mean(np.dot(cc - c, vv[2]) ** 2)))
        mrs.append(mr)
        moop.append(float(abs(np.dot(P[mi] - c, vv[2]))))
        if mr > 0.30:
            puck += 1
    if n_macro == 0:
        return {"n_macrocyclic": 0}
    return {
        "n_macrocyclic": n_macro,
        "macroRMS_p50": round(st.median(mrs), 3),
        "macroRMS_mean": round(st.mean(mrs), 3),
        "macroRMS_max": round(max(mrs), 3),
        "metal_oop_p50": round(st.median(moop), 3),
        "puckered_gt0.30": puck,
        "puckered_pct": round(100.0 * puck / n_macro, 1),
    }


def detector_per_element_bond(archive_dir: Path, sample: int = 0) -> Dict:
    """Per-element-pair bond-length accuracy (2026-07-02 -> battery): decomposes the single
    `bond_length` aggregate into M-N / M-O / M-C / C-C ... deviation vs Mogul medians
    (fragment library) — catches a systematically short M-D or wrong M-X class the folded number
    hides (one porphyrin build: M-N mean_dev 0.156).  Subprocess -> --summary JSON."""
    import tempfile, json as _json
    summ = Path(tempfile.mkdtemp(prefix="weddell_")) / "pebond.json"
    # outlier cut calibrated from clean-complex ground truth: the real crystal M-N spread vs
    # Mogul median is ~0.14 A, so a 0.10 cut flags 67% of CLEAN complexes (false positive);
    # 0.25 A (~95th pct of ground truth) silences ground truth while keeping the diagnostic
    # mean-dev.  (For build-vs-truth short-M-D, gen_vs_ref.worst_MD_len_delta is the gate.)
    cmd = [PYBIN, str(SCRIPTS_DIR / "per_element_bond_accuracy.py"), str(archive_dir),
           "--summary", str(summ), "--outlier-cut", "0.25"]
    if sample:
        cmd += ["--sample", str(sample)]
    rc, out, err = _run_subproc(cmd)
    if rc != 0 or not summ.exists():
        shutil.rmtree(summ.parent, ignore_errors=True)
        return {"error": f"rc={rc} {err[:150]}"}
    try:
        d = _json.loads(summ.read_text())
    except Exception as e:
        return {"error": f"parse {e}"}
    finally:
        try:
            summ.unlink(missing_ok=True)
            summ.parent.rmdir()
        except Exception:
            pass
    pairs = d.get("bonds_by_pair", d.get("per_pair_stats", {})) or {}
    mn = pairs.get("M-N", {})
    w = d.get("worst_element_pair_overall", d.get("worst_element_pair", {})) or {}
    return {
        "perbond_worst_pair": w.get("pair"),
        "perbond_worst_mean_dev_A": w.get("mean_dev_A"),
        "perbond_MN_mean_dev_A": mn.get("mean_dev_A"),
        "perbond_MN_frac_outlier": mn.get("frac_outlier_0p1A", mn.get("frac_outlier")),
    }


def detector_cod_rmsd(archive_dir: Path, sample: int = 0) -> Dict:
    """RMSD vs experimental crystal (2026-07-02 -> battery): whole-structure Kabsch RMSD of
    the emitted build vs a same-formula COD (open Crystallography Open Database) reference —
    the only "how far from a real measured structure" axis (CShM/coord_angle compare to
    IDEAL polyhedra, not measured coords).  License-clean (COD is open).  Honest coverage:
    `cod_match_fraction` (many exotic TMC formulas have no COD twin).  Subprocess -> --summary."""
    import tempfile, json as _json
    summ = Path(tempfile.mkdtemp(prefix="weddell_")) / "cod.json"
    cmd = [PYBIN, str(SCRIPTS_DIR / "cod_rmsd.py"), str(archive_dir),
           "--summary", str(summ), "--max-candidates", "5"]
    if sample:
        cmd += ["--sample", str(sample)]
    rc, out, err = _run_subproc(cmd)
    if rc != 0 or not summ.exists():
        shutil.rmtree(summ.parent, ignore_errors=True)
        return {"error": f"rc={rc} {err[:150]}"}
    try:
        d = _json.loads(summ.read_text())
    except Exception as e:
        return {"error": f"parse {e}"}
    finally:
        try:
            summ.unlink(missing_ok=True)
            summ.parent.rmdir()
        except Exception:
            pass
    nf = d.get("n_frames") or d.get("n_files") or 0
    nm = d.get("cod_n_matched", 0) or 0
    return {
        "cod_rmsd_median": d.get("cod_rmsd_median"),
        "cod_rmsd_mean": d.get("cod_rmsd_mean"),
        "cod_n_matched": nm,
        "cod_n_below_1A": d.get("cod_n_below_1A"),
        "cod_match_fraction": round(nm / nf, 3) if nf else 0.0,
    }


def detector_mogul_realism(archive_dir: Path, sample: int = 0) -> Dict:
    """5th SIGNAL — CCDC Mogul geometry realism (INTERNAL ORACLE, never ships; lives only in
    the private eye workspace per the license boundary).  For each emitted build, the fraction
    of bonds/angles/torsions within CSD experimental +-2sigma via ccdc.conformer.
    GeometryAnalyser.  This is the axis that catches "right topology + right RMSD-vs-nothing
    but chemically unrealistic geometry" on NO-CRYSTAL systems, where gen_vs_ref/cod_rmsd are
    blind.  Slow (CCDC shell-out per structure) -> internally capped to a small sample."""
    import tempfile, json as _json
    cap = min(sample, 8) if sample else 8              # CCDC per-structure is ~5-10s; keep it cheap
    summ = Path(tempfile.mkdtemp(prefix="weddell_")) / "mogul.json"
    cmd = [PYBIN, str(CCDC_DIR / "score_geometry_realism.py"),
           "--summary", str(summ), str(archive_dir), "--sample", str(cap)]
    rc, out, err = _run_subproc(cmd, timeout=max(cap * 60, 300))
    if rc != 0 or not summ.exists():
        shutil.rmtree(summ.parent, ignore_errors=True)
        return {"error": f"rc={rc} {err[:150]}"}
    try:
        d = _json.loads(summ.read_text())
    except Exception as e:
        return {"error": f"parse {e}"}
    finally:
        try:
            summ.unlink(missing_ok=True)
            summ.parent.rmdir()
        except Exception:
            pass
    return d


def detector_aromatic_angle(archive_dir: Path, sample: int = 0) -> Dict:
    """Internal aromatic-ring ANGLE realism (2026-07-02, user: 'angles in aromatics, not
    only planarity').  find_aromaticity covers HOMA/BLA/planarity but NOT the internal ring
    angles — a distorted aromatic ring (squashed benzene) can be flat with aromatic bond
    lengths yet have wrong internal angles (ideal 120 deg for 6-rings, 108 deg for 5-rings).
    Geometry-only ring finder (networkx minimum cycle basis over the C/N/O bond graph)."""
    import numpy as np
    try:
        import networkx as _nx
    except Exception as e:
        return {"error": f"networkx {e}"}
    _c = {"C": 0.76, "N": 0.71, "O": 0.66, "S": 1.05}
    files = sorted(f for f in archive_dir.glob("*.xyz") if f.stat().st_size > 0)
    if sample and sample < len(files):
        import random as _r
        files = _r.Random(42).sample(files, sample)

    def _frame0(p):
        try:
            L = p.read_text().splitlines(); n = int(L[0].split()[0])
        except Exception:
            return None
        s = []; P = []
        for ln in L[2:2 + n]:
            t = ln.split()
            if len(t) >= 4:
                s.append(t[0]); P.append([float(x) for x in t[1:4]])
        return (s, np.array(P)) if len(s) == n else None

    devs = []; n_rings = 0
    for f in files:
        fr = _frame0(f)
        if fr is None:
            continue
        s, P = fr
        G = _nx.Graph()
        idx = [i for i in range(len(s)) if s[i] in ("C", "N", "O", "S")]
        for a_i in range(len(idx)):
            ia = idx[a_i]
            for ib in idx[a_i + 1:]:
                d = float(np.linalg.norm(P[ia] - P[ib]))
                if 1.20 < d < 1.25 * (_c.get(s[ia], .8) + _c.get(s[ib], .8)):
                    G.add_edge(ia, ib)
        try:
            rings = _nx.minimum_cycle_basis(G)
        except Exception:
            continue
        for ring in rings:
            if len(ring) not in (5, 6):
                continue
            # planar + aromatic bond lengths (~1.3-1.45)
            pts = P[ring]; c = pts.mean(0)
            try:
                _, sv, vv = np.linalg.svd(pts - c)
            except Exception:
                continue
            oop = float(np.sqrt(np.mean(np.dot(pts - c, vv[2]) ** 2)))
            if oop > 0.25:                             # not a flat aromatic ring
                continue
            # order the ring cyclically by angle in-plane
            e1, e2 = vv[0], vv[1]
            ang = [np.arctan2(float(np.dot(p - c, e2)), float(np.dot(p - c, e1))) for p in pts]
            order = list(np.argsort(ang))
            rr = [ring[o] for o in order]
            ideal = 120.0 if len(ring) == 6 else 108.0
            for k in range(len(rr)):
                a, b, d_ = rr[k - 1], rr[k], rr[(k + 1) % len(rr)]
                v1 = P[a] - P[b]; v2 = P[d_] - P[b]
                nn = np.linalg.norm(v1) * np.linalg.norm(v2)
                if nn > 1e-9:
                    th = float(np.degrees(np.arccos(np.clip(np.dot(v1, v2) / nn, -1, 1))))
                    devs.append(abs(th - ideal))
            n_rings += 1
    if not devs:
        return {"aromangle_n_rings": 0}
    import statistics as _st
    # threshold from clean-CCDC ground truth: real aromatic internal angles sit ~<8 deg;
    # >12 deg = a genuinely distorted ring.
    bad = sum(1 for d in devs if d > 12.0)
    return {
        "aromangle_n_rings": n_rings,
        "aromangle_worst_dev": round(max(devs), 1),
        "aromangle_p50_dev": round(_st.median(devs), 1),
        "aromangle_n_distorted": bad,
    }


def detector_manifold_size(archive_dir: Path, sample: int = 0) -> Dict:
    """Manifold completeness at a glance (2026-07-02, user: 'complete manifold — all
    isomers/conformers, not one structure').  Counts emitted frames per refcode and flags
    HARD COLLAPSE to a single structure — which isomer_dedup misses (a 1-frame file scores
    0% duplicate = 'perfect').  A manifold that should carry multiple coordination isomers
    but emits one frame is a completeness defect."""
    files = sorted(f for f in archive_dir.glob("*.xyz") if f.stat().st_size > 0)
    if sample and sample < len(files):
        import random as _r
        files = _r.Random(42).sample(files, sample)
    counts = []
    for f in files:
        n = 0
        try:
            L = f.read_text().splitlines(); i = 0
            while i < len(L):
                if not L[i].strip():
                    i += 1; continue
                k = int(L[i].split()[0]); n += 1; i += 2 + k
        except Exception:
            continue
        counts.append(n)
    if not counts:
        return {"manifold_n_files": 0}
    import statistics as _st
    single = sum(1 for c in counts if c <= 1)
    return {
        "manifold_n_files": len(counts),
        "manifold_frames_p50": int(_st.median(counts)),
        "manifold_frames_max": max(counts),
        "manifold_single_frame": single,
        "manifold_single_frame_pct": round(100.0 * single / len(counts), 1),
    }


def detector_molbar_match(archive_dir: Path, sample: int = 0) -> Dict:
    """MolBar (molecular barcode) INDEPENDENT topology+configuration cross-check of each
    build vs its CCDC crystal (2026-07-02, user-named tool).  MolBar is metal-native (Ir->
    octahedral, Pd->square-planar) and canonical: F2 heavy-atom-topology mismatch = a
    connectivity/decoordination change; F3 topography mismatch = a geometric/config
    distortion with intact bonds.  A second, method-independent opinion vs the covalent-
    graph localizer.  Runs molbar in the current interpreter as a subprocess."""
    import re as _re
    dp = sys.executable
    helper = SCRIPTS_DIR / "molbar_helper.py"
    if not os.path.exists(dp) or not helper.exists():
        return {"error": "molbar env/helper missing"}
    if not _config.crystal_dir():
        return {"skipped": "no crystal reference dir configured (WEDDELL_CRYSTAL_DIR)"}
    ccdc_dir = Path(_config.crystal_dir())
    files = sorted(f for f in archive_dir.glob("*.xyz") if f.stat().st_size > 0)
    if sample and sample < len(files):
        import random as _r
        files = _r.Random(42).sample(files, sample)

    def _refcode(stem):
        m = _re.search(r"([A-Z]{6}\d{0,2})", stem)
        return m.group(1) if m else stem

    n = 0; topo_mis = 0; conf_mis = 0
    for f in files:
        ref = ccdc_dir / f"{_refcode(f.stem)}.xyz"
        if not ref.exists():
            continue
        rc, out, err = _run_subproc([dp, str(helper), str(f), str(ref)], timeout=60)
        parts = out.strip().split()
        if rc != 0 or len(parts) != 2 or "NA" in parts:
            continue
        n += 1
        if parts[0] == "0":
            topo_mis += 1
        if parts[1] == "0":
            conf_mis += 1
    if n == 0:
        return {"molbar_n_matched": 0}
    return {
        "molbar_n_matched": n,
        "molbar_n_topology_mismatch": topo_mis,
        "molbar_n_config_mismatch": conf_mis,
        "molbar_topology_ok_pct": round(100.0 * (n - topo_mis) / n, 1),
    }


def detector_gen_vs_ref(archive_dir: Path, sample: int = 0) -> Dict:
    """HEADLINE eye metric (2026-07-02): localized GENERATED-vs-CCDC difference.  For each
    emitted frame-0, resolve its CCDC crystal by refcode and pinpoint the exact defect vs
    the measured structure — donors lost, bonds changed (element-pair topology signature),
    coordination-angle/planarity change, worst M-D length delta.  Calibration-FREE (a build
    == its crystal -> all zero), so it never false-positives on ground truth.  Validated:
    a Se-donor detach (4 Se), a porphyrin pucker (50.6 deg), a strained reference case, good
    build silent."""
    import re as _re
    try:
        from delfin.weddell.detectors import gen_vs_ref as _GVR
    except Exception as e:
        return {"error": f"import {e}"}
    if not _config.crystal_dir():
        return {"skipped": "no crystal reference dir configured (WEDDELL_CRYSTAL_DIR)"}
    ccdc_dir = Path(_config.crystal_dir())
    files = sorted(f for f in archive_dir.glob("*.xyz") if f.stat().st_size > 0)
    if sample and sample < len(files):
        import random as _r
        files = _r.Random(42).sample(files, sample)

    def _refcode(stem):
        m = _re.search(r"([A-Z]{6}\d{0,2})", stem)
        return m.group(1) if m else stem

    n_match = 0; n_topo = 0; dmiss = 0; angs = []; mds = []; rmsds = []
    for f in files:
        ref = ccdc_dir / f"{_refcode(f.stem)}.xyz"
        if not ref.exists():
            continue
        d = _GVR.localize(str(f), str(ref))
        if not d:
            continue
        n_match += 1
        if d["gvr_n_donor_missing"] > 0 or d["gvr_bond_delta_by_eltpair"]:
            n_topo += 1
        dmiss += d["gvr_n_donor_missing"]
        angs.append(d["gvr_max_donor_metal_donor_angle_delta"])
        mds.append(d["gvr_worst_MD_len_delta"])
        if d.get("gvr_symm_rmsd_vs_ccdc") is not None:
            rmsds.append(d["gvr_symm_rmsd_vs_ccdc"])
    if n_match == 0:
        return {"gvr_n_matched": 0}
    import statistics as _st
    out = {
        "gvr_n_matched": n_match,
        "gvr_match_fraction": round(n_match / len(files), 3),
        "gvr_n_topology_changed": n_topo,
        "gvr_total_donors_missing": dmiss,
        "gvr_max_angle_delta": round(max(angs), 1),
        "gvr_p50_angle_delta": round(_st.median(angs), 1),
        "gvr_max_MD_len_delta": round(max(mds), 3),
        "gvr_p50_MD_len_delta": round(_st.median(mds), 3),
    }
    if rmsds:                                          # symmetry-corrected RMSD vs the exact crystal
        out["gvr_symmRMSD_p50"] = round(_st.median(rmsds), 3)
        out["gvr_symmRMSD_max"] = round(max(rmsds), 3)
        out["gvr_symmRMSD_n"] = len(rmsds)
    return out


def detector_polyhedron_class(archive_dir: Path, sample: int = 0) -> Dict:
    """Coordination-polyhedron CLASS realism (2026-07-02 user-eye blindspot -> battery).

    Every wired angle/shape gate judges distortion against the BEST-FIT polyhedron, so a
    geometrically perfect TETRAHEDRON built where a d8 metal demands SQUARE-PLANAR PASSES
    (one Pd reference: built T-4, tau4=0.71, cshm-vs-SP-4=17.9 — all computed then discarded).
    This surfaces the CLASS error: tau4 (CN4) / tau5 (CN5) distortion index, and a d8
    metal (Ni/Pd/Pt/Au/Rh/Ir) built tetrahedral (tau4>0.5) instead of square planar.
    Uses metric_coord_shape (CShM + Houser tau) on the emitted frame-0."""
    import numpy as np
    try:
        from delfin.weddell.detectors import metric_coord_shape as _MCS
    except Exception as e:
        return {"error": f"import {e}"}
    _D8 = set("Ni Pd Pt Au Rh Ir".split())
    files = sorted(f for f in archive_dir.glob("*.xyz") if f.stat().st_size > 0)
    if sample and sample < len(files):
        import random as _r
        files = _r.Random(42).sample(files, sample)

    def _frame0(p):
        try:
            L = p.read_text().splitlines(); n = int(L[0].split()[0])
        except Exception:
            return None
        s = []; P = []
        for ln in L[2:2 + n]:
            t = ln.split()
            if len(t) >= 4:
                s.append(t[0]); P.append([float(x) for x in t[1:4]])
        return (s, np.array(P)) if len(s) == n else None

    taus = []; d8_viol = 0; distorted = 0; n_metals = 0
    for f in files:
        fr = _frame0(f)
        if fr is None:
            continue
        s, P = fr
        try:
            reps = _MCS.coord_shape(s, P)
        except Exception:
            continue
        for r in reps or []:
            tau = r.get("tau")
            if tau is None:
                continue
            n_metals += 1; taus.append(float(tau))
            if 0.30 < tau < 0.70:
                distorted += 1
            mel = s[r["metal"]] if 0 <= r.get("metal", -1) < len(s) else ""
            # d8 "built tetrahedral" only if the CShM-classified shape is ACTUALLY T-4 —
            # a distorted-but-square-planar d8 (one Pt reference: shape=SP-4 cshm 8.8, tau4=0.57)
            # must not flag on tau4>0.5 alone (tau4 is ambiguous under real crystal distortion).
            if (r.get("CN") == 4 and mel in _D8 and tau > 0.5
                    and str(r.get("shape", "")).startswith("T-4")):
                d8_viol += 1
    if n_metals == 0:
        return {"poly_n_metals": 0}
    return {
        "poly_n_metals": n_metals,
        "poly_worst_tau": round(max(taus), 3),
        "poly_mean_tau": round(float(np.mean(taus)), 3),
        "poly_d8_sp4_violation": d8_viol,
        "poly_distorted_mid": distorted,
    }


def detector_whole_system_realism(archive_dir: Path, sample: int = 0) -> Dict:
    """WHOLE-SYSTEM anomaly + realism (2026-07-02 user: 'anomalies in the whole system must
    be recognised ... with localisation ... you must see directly what is wrong in the complex';
    'the most realistic structures of the manifold emitted first ... realistically ordered
    even before that').  ONE reference-free score over the ENTIRE molecule — every heavy
    bond vs ideal (bond-order-aware: only stretched/collapsed flagged), every heavy angle vs
    its hybridisation ideal (boron/cluster-exempt), every non-metal clash, coordination CShM
    beyond the COD band.  0/60 clean CCDC complexes hard-fire (calibrated).  Emits the median
    score (the manifold-ordering key: ascending = emit most realistic first, pre-xTB) + the
    count of frames with a localized hard anomaly + a worst-case example (bond/angle/clash +
    atoms + what is wrong)."""
    try:
        from delfin.weddell.detectors import whole_system_anomaly as _WSA
    except Exception as e:
        return {"error": f"import {e}"}
    files = sorted(f for f in archive_dir.glob("*.xyz") if f.stat().st_size > 0)
    if sample and sample < len(files):
        import random as _r
        files = _r.Random(42).sample(files, sample)
    scores = []; n_hard = 0; worst = None
    for f in files:
        try:
            s, P = _WSA._read_frame0(f)
            r = _WSA.whole_system_realism(s, P)
        except Exception:
            continue
        scores.append(r["realism_score"])
        hard = [a for a in r["worst_anomalies"] if a["type"] in ("bond", "angle", "clash")]
        if hard:
            n_hard += 1
        if worst is None or r["realism_score"] > worst[0]:
            ex = (hard or r["worst_anomalies"] or [None])[0]
            worst = (r["realism_score"], f.stem, ex)
    if not scores:
        return {"wsr_n": 0}
    import statistics as _st
    out = {
        "wsr_n": len(scores),
        "wsr_realism_median": round(_st.median(scores), 3),
        "wsr_realism_p90": round(sorted(scores)[int(0.9 * (len(scores) - 1))], 3),
        "wsr_realism_max": round(max(scores), 3),
        "wsr_n_frames_with_hard_anomaly": n_hard,
    }
    if worst and worst[2]:
        out["wsr_worst_example"] = f"{worst[1]}: [{worst[2]['type']}] {worst[2]['where']} {worst[2]['detail']}"
    return out


def detector_conformer_coverage(archive_dir: Path, sample: int = 0) -> Dict:
    """Ring-pucker conformer coverage (2026-07-02 user-eye -> battery): for FLEXIBLE
    saturated rings (cyclohexyl / piperidinyl / sugar) are the chair/boat/twist families
    actually SAMPLED across frames, or frozen in one pucker (eye-caught all-chair reference case)?
    An orthogonal COMPLETENESS axis to isomer coverage — its own docstring notes nothing
    else measures this.  Standing battery metric so this blindspot stays visible."""
    import tempfile, json as _json
    summ = Path(tempfile.mkdtemp(prefix="weddell_")) / "ccov.json"
    cmd = [PYBIN, str(SCRIPTS_DIR / "find_conformer_coverage.py"), str(archive_dir),
           "--summary", str(summ)]
    if sample:
        cmd += ["--sample", str(sample)]
    rc, out, err = _run_subproc(cmd)
    if rc != 0 or not summ.exists():
        shutil.rmtree(summ.parent, ignore_errors=True)
        return {"error": f"rc={rc} {err[:150]}"}
    try:
        d = _json.loads(summ.read_text())
    except Exception as e:
        return {"error": f"parse {e}"}
    finally:
        try:
            summ.unlink(missing_ok=True)
            summ.parent.rmdir()
        except Exception:
            pass
    return {
        "ccov_n_flexible": d.get("n_with_flexible_ring"),
        "ccov_n_collapsed": d.get("n_conformer_collapsed"),
        "ccov_frac_collapsed": d.get("frac_flexible_collapsed"),
        "ccov_mean_families_per_ring": d.get("mean_families_per_ring"),
    }


# ============================================================================
#                  SECTION 1B — Extended JSONL-based archive detectors
# ============================================================================
#
# All seven new detectors share a common pattern:
#   1) Subprocess `python scripts/<name>.py <archive_dir> --output <jsonl>`
#   2) Optional --sample / --skip-xtb / --xtb-binary / --max-files arg
#   3) Aggregate metrics by reading the JSONL after the run completes.
#
# JSONL files are written to the *parent* of `archive_dir` so that they
# live next to the archive (e.g. <archives>/<archive>_coordgeom.jsonl)
# — same convention as the existing detectors.


def _jsonl_path(archive_dir: Path, suffix: str) -> Path:
    """Compute the canonical JSONL output path next to an archive."""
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
                out.append(json.loads(ln))
            except json.JSONDecodeError:
                continue
    return out


def _summary_record(records: List[Dict]) -> Optional[Dict]:
    """Return the `{_summary: ...}` record if present (find_energy_realism)."""
    for r in records:
        if isinstance(r, dict) and "_summary" in r:
            return r["_summary"]
    return None


def detector_coord_geom(archive_dir: Path, sample: int = 0) -> Dict:
    """find_coord_geometry_realism.py — per-metal geometry deviation."""
    out_path = _jsonl_path(archive_dir, "coordgeom")
    cmd = [
        PYBIN, str(SCRIPTS_DIR / "find_coord_geometry_realism.py"),
        str(archive_dir), "--output", str(out_path),
    ]
    rc, out, err = _run_subproc(cmd)
    if rc != 0:
        return {"error": f"rc={rc} {err[:200]}"}
    recs = _read_jsonl(out_path)
    if not recs:
        return {"error": "empty JSONL"}
    n_records = len(recs)
    devs = [r.get("max_dev_angle") for r in recs if r.get("max_dev_angle") is not None]
    devs_abs = [abs(d) for d in devs]
    n_viol = sum(1 for r in recs if r.get("n_violations", 0) > 0)
    # GATE-0 2026-06-10 (Tier D): surface decoordination (CN<2 with ligands
    # present) as a counted defect — was scored as a clean file, diluting %clean.
    n_decoord = sum(1 for r in recs if r.get("decoordinated"))
    # GATE-0 2026-06-12 (blindspot fix): the per-pair n_violations count was
    # silenced by a pathological 79° angle_tol auto-calibration, so the detector
    # emitted no usable verdict.  `realism_flag` is the independent CShM-like
    # pass/flag that catches unrealistic coordination geometry (bent linear,
    # non-clean square-planar) regardless of the angle_tol.
    n_realism = sum(1 for r in recs if r.get("realism_flag"))
    files_realism = {r["file"] for r in recs
                     if r.get("realism_flag") and "file" in r}
    return {
        "coord_geom_n_records": n_records,
        "coord_geom_n_violating": n_viol,
        "coord_geom_pct_violating": round(100.0 * n_viol / max(1, n_records), 2),
        "coord_geom_n_decoord": n_decoord,
        "coord_geom_n_realism_flag": n_realism,
        "coord_geom_n_files_realism_flag": len(files_realism),
        "coord_geom_pct_realism_flag": round(
            100.0 * n_realism / max(1, n_records), 2),
        "coord_geom_mean_max_dev": round(sum(devs_abs) / max(1, len(devs_abs)), 2),
        "coord_geom_max_max_dev": round(max(devs_abs), 2) if devs_abs else 0.0,
        "coord_geom_jsonl": str(out_path),
    }


def detector_metal_spec(archive_dir: Path, sample: int = 0) -> Dict:
    """find_metal_specific.py — metal-specific geometry checks."""
    out_path = _jsonl_path(archive_dir, "metalspecific")
    cmd = [
        PYBIN, str(SCRIPTS_DIR / "find_metal_specific.py"),
        str(archive_dir), "--output", str(out_path),
    ]
    if sample:
        cmd += ["--sample", str(sample)]
    rc, out, err = _run_subproc(cmd)
    if rc != 0:
        return {"error": f"rc={rc} {err[:200]}"}
    # Stdout is JSON of summary
    summary: Optional[Dict] = None
    try:
        summary = json.loads(out.strip())
    except json.JSONDecodeError:
        summary = None
    recs = _read_jsonl(out_path)
    n_recs = len(recs)
    # Each per-(metal,frame) record has several sub-dicts (jahn_teller,
    # trans_influence, electron_count, sigma_pi_tilt, coord_asymmetry) that
    # may contain a "flag" key.  A record is flagged if ANY sub-dict has
    # flag != "ok".
    SUB = ("jahn_teller", "trans_influence", "electron_count",
           "sigma_pi_tilt", "coord_asymmetry")
    n_flagged = 0
    for r in recs:
        flagged = False
        for k in SUB:
            sub = r.get(k)
            if isinstance(sub, dict):
                fl = sub.get("flag")
                if fl and fl != "ok":
                    flagged = True
                    break
        if flagged:
            n_flagged += 1
    res: Dict = {
        "metal_spec_n_records": n_recs,
        "metal_spec_n_flagged": n_flagged,
        "metal_spec_pct_flagged": round(100.0 * n_flagged / max(1, n_recs), 2),
        "metal_spec_jsonl": str(out_path),
    }
    if summary:
        res["metal_spec_n_files"] = summary.get("n_files")
        res["metal_spec_n_files_with_metal"] = summary.get("n_files_with_metal")
        res["metal_spec_n_multi_metal_files"] = summary.get("n_multi_metal_files")
        res["metal_spec_flag_counts"] = summary.get("flag_counts")
    return res


def detector_stereo(archive_dir: Path, sample: int = 0) -> Dict:
    """find_stereo_correctness.py — cis/trans / mer/fac / chirality / helical."""
    out_path = _jsonl_path(archive_dir, "stereo")
    cmd = [
        PYBIN, str(SCRIPTS_DIR / "find_stereo_correctness.py"),
        str(archive_dir), "--output", str(out_path),
    ]
    if sample:
        cmd += ["--sample", str(sample)]
    rc, out, err = _run_subproc(cmd)
    if rc != 0:
        return {"error": f"rc={rc} {err[:200]}"}
    # Parse stdout key:value lines
    n_total = n_with_label = n_match = n_mismatch = n_undecidable = None
    cip_ok = cip_mismatch = cip_undecidable = cip_pct = None
    by_axis: Dict[str, Dict[str, float]] = {}
    for ln in out.splitlines():
        m = re.match(r"\s*files scanned:\s+(\d+)", ln)
        if m:
            n_total = int(m.group(1))
            continue
        m = re.match(r"\s*files with label:\s+(\d+)", ln)
        if m:
            n_with_label = int(m.group(1))
            continue
        # HONEST CIP-from-3D axis (matched BEFORE the bare match/mismatch/undecid
        # lines so the more-specific `cip_from_3d ...` prefix wins).
        m = re.match(r"\s*cip_from_3d ok:\s+(\d+)", ln)
        if m:
            cip_ok = int(m.group(1))
            continue
        m = re.match(r"\s*cip_from_3d mismatch:\s+(\d+)", ln)
        if m:
            cip_mismatch = int(m.group(1))
            continue
        m = re.match(r"\s*cip_from_3d undecid:\s+(\d+)", ln)
        if m:
            cip_undecidable = int(m.group(1))
            continue
        m = re.match(r"\s*cip_from_3d pct_ok:\s+([\d\.]+)", ln)
        if m:
            cip_pct = float(m.group(1))
            continue
        m = re.match(r"\s*match:\s+(\d+)", ln)
        if m:
            n_match = int(m.group(1))
            continue
        m = re.match(r"\s*mismatch:\s+(\d+)", ln)
        if m:
            n_mismatch = int(m.group(1))
            continue
        m = re.match(r"\s*undecidable:\s+(\d+)", ln)
        if m:
            n_undecidable = int(m.group(1))
            continue
        m = re.match(
            r"\s*axis\s+(\S+)\s*:\s+compared\s+(\d+)\s+match\s+(\d+)\s+"
            r"mismatch\s+(\d+)\s*\(([\d\.]+)% match\)", ln,
        )
        if m:
            by_axis[m.group(1)] = {
                "compared": int(m.group(2)),
                "match": int(m.group(3)),
                "mismatch": int(m.group(4)),
                "pct_match": float(m.group(5)),
            }
    res: Dict = {
        "stereo_n_files": n_total,
        "stereo_n_with_label": n_with_label,
        "stereo_n_match": n_match,
        "stereo_n_mismatch": n_mismatch,
        "stereo_n_undecidable": n_undecidable,
        # HONEST CIP-from-3D axis: actual R/S from coordinates vs SMILES-declared
        # CIP (does NOT trust the label token).  cip_n_undecidable counts files
        # whose CIP could not be verified — never folded into the pass rate.
        "stereo_cip_n_ok": cip_ok,
        "stereo_cip_n_mismatch": cip_mismatch,
        "stereo_cip_n_undecidable": cip_undecidable,
        "stereo_cip_pct_ok": cip_pct,
        "stereo_jsonl": str(out_path),
    }
    decidable = (n_match or 0) + (n_mismatch or 0)
    if decidable:
        res["stereo_pct_match"] = round(100.0 * (n_match or 0) / decidable, 2)
    if by_axis:
        res["stereo_by_axis"] = by_axis
    return res


_ENERGY_VOLLPOOL_HARD_CAP = 600
"""xTB single-points are O(seconds) per frame; running unbounded over a
full-pool archive (~10k files × 2 frames each) projects to 10-25 hours
of wall-time and dominates total battery runtime.  Historical batteries
all sampled to ~600 frames — see existing energy.jsonl files (557-564
lines on archives with 1.8k-10.5k XYZ files).  Full xTB full-pool
validation is deferred to the CCDC ground-truth phase, where xTB
single-points run alongside RMSD-vs-experimental comparisons against
curated reference structures.  Until then this detector caps at the
historical sample size to keep the battery in the ~30-60 min range."""


def detector_energy(
    archive_dir: Path,
    sample: int = 0,
    skip_xtb: bool = False,
    xtb_binary: Optional[str] = None,
    xtb_timeout: int = 120,
    max_frames_per_file: int = 2,
    timeout: int = 3600,
) -> Dict:
    """find_energy_realism.py — UFF + xTB + vdW + BVS + Charge per frame.

    xTB is slow (1-5 s per single-point): an effective sample cap is
    enforced via ``_ENERGY_VOLLPOOL_HARD_CAP``.  When ``sample`` is 0 or
    larger than the cap, the cap is used so a full-pool battery does
    not block on hours of single-points.  ``max_frames_per_file`` (2)
    further limits per-file frame count.  Pass ``--energy-skip-xtb`` to
    bypass xTB entirely (UFF + vdW + BVS only)."""
    out_path = _jsonl_path(archive_dir, "energy")
    effective_sample = sample if sample else _ENERGY_VOLLPOOL_HARD_CAP
    if effective_sample > _ENERGY_VOLLPOOL_HARD_CAP:
        effective_sample = _ENERGY_VOLLPOOL_HARD_CAP
    cmd = [
        PYBIN, str(SCRIPTS_DIR / "find_energy_realism.py"),
        str(archive_dir), "--output", str(out_path),
        "--max-frames-per-file", str(max_frames_per_file),
        "--xtb-timeout", str(xtb_timeout),
        "--max-files", str(effective_sample),
        "--quiet",
    ]
    if skip_xtb:
        cmd += ["--skip-xtb"]
    if xtb_binary:
        cmd += ["--xtb-binary", xtb_binary]
    rc, out, err = _run_subproc(cmd, timeout=timeout)
    if rc != 0:
        return {"error": f"rc={rc} {err[:200]}"}
    recs = _read_jsonl(out_path)
    summary = _summary_record(recs)
    if not summary:
        return {"error": "no _summary record in energy JSONL"}
    res: Dict = {
        "energy_n_frames": summary.get("n_frames"),
        "energy_n_files": summary.get("n_files"),
        "energy_n_uff_fail": summary.get("n_uff_fail"),
        "energy_n_xtb_fail": summary.get("n_xtb_fail"),
        "energy_bvs_violations": summary.get("bvs_violations"),
        "energy_charge_violations": summary.get("charge_violations"),
        "energy_flags_count": summary.get("flags_count"),
        "energy_jsonl": str(out_path),
    }
    uff = summary.get("uff_e_per_atom") or {}
    xtb = summary.get("xtb_e_kcal_per_atom_abs") or {}
    vdw = summary.get("vdw_overlap_total_A3") or {}
    if uff.get("median") is not None:
        res["energy_uff_e_per_atom_median"] = uff["median"]
        res["energy_uff_e_per_atom_p95"] = uff["p95"]
        res["energy_uff_e_per_atom_max"] = uff["max"]
    if xtb.get("median") is not None:
        res["energy_xtb_kcal_per_atom_median"] = xtb["median"]
        res["energy_xtb_kcal_per_atom_p95"] = xtb["p95"]
    if vdw.get("median") is not None:
        res["energy_vdw_overlap_A3_median"] = vdw["median"]
        res["energy_vdw_overlap_A3_p95"] = vdw["p95"]
    return res


def detector_h_real_ext(archive_dir: Path, sample: int = 0) -> Dict:
    """find_h_realism_extended.py — H-realism extended (8 classes).

    No --sample arg; we mirror via symlinks if requested."""
    target = archive_dir
    cleanup = None
    if sample:
        files = sorted(f for f in archive_dir.glob("*.xyz") if f.stat().st_size > 0)
        if sample < len(files):
            import random as _rnd, tempfile
            rng = _rnd.Random(42)
            sub = rng.sample(files, sample)
            tmp = Path(tempfile.mkdtemp(prefix=f"hrealext_{archive_dir.name}_"))
            for f in sub:
                (tmp / f.name).symlink_to(f.resolve())
            target = tmp
            cleanup = tmp
    out_path = _jsonl_path(archive_dir, "hrealism_ext")
    cmd = [
        PYBIN, str(SCRIPTS_DIR / "find_h_realism_extended.py"),
        str(target), "--output", str(out_path),
    ]
    rc, out, err = _run_subproc(cmd)
    if cleanup is not None:
        import shutil as _sh
        _sh.rmtree(cleanup, ignore_errors=True)
    if rc != 0:
        return {"error": f"rc={rc} {err[:200]}"}
    recs = _read_jsonl(out_path)
    n_recs = len(recs)
    # h_realism_ext records store each class as a top-level list of dicts.
    H_CLASSES = ("h_h_clashes", "pi_heavy_oop", "ch3_umbrella", "ch2_symmetry",
                 "vinyl_h", "intra_h_bond", "h_bisector_off")
    by_class: Dict[str, int] = {k: 0 for k in H_CLASSES}
    n_flagged_frames = 0
    n_h_total = 0
    for r in recs:
        n_h_total += int(r.get("n_h") or 0)
        any_flag = False
        for k in H_CLASSES:
            v = r.get(k)
            if isinstance(v, list) and v:
                by_class[k] += len(v)
                any_flag = True
        if any_flag:
            n_flagged_frames += 1
    by_class = {k: v for k, v in by_class.items() if v > 0}
    return {
        "h_real_ext_n_records": n_recs,
        "h_real_ext_n_flagged_frames": n_flagged_frames,
        "h_real_ext_pct_flagged_frames": round(
            100.0 * n_flagged_frames / max(1, n_recs), 2),
        "h_real_ext_by_class": by_class,
        "h_real_ext_total_flags": sum(by_class.values()),
        "h_real_ext_flags_per_1k_h": (
            round(1000.0 * sum(by_class.values()) / n_h_total, 3)
            if n_h_total > 0 else 0.0
        ),
        "h_real_ext_jsonl": str(out_path),
    }


def detector_brid_hapto(archive_dir: Path, sample: int = 0) -> Dict:
    """find_bridging_hapticity.py — bridging-mode + hapticity-drift +
    cyclometallation + chelate ring sizes."""
    out_path = _jsonl_path(archive_dir, "bridginghapto")
    cmd = [
        PYBIN, str(SCRIPTS_DIR / "find_bridging_hapticity.py"),
        str(archive_dir), "--output", str(out_path),
    ]
    if sample:
        cmd += ["--sample", str(sample)]
    rc, out, err = _run_subproc(cmd)
    if rc != 0:
        return {"error": f"rc={rc} {err[:200]}"}
    summary: Optional[Dict] = None
    try:
        summary = json.loads(out.strip())
    except json.JSONDecodeError:
        summary = None
    recs = _read_jsonl(out_path)
    res: Dict = {
        "brid_hapto_n_records": len(recs),
        "brid_hapto_jsonl": str(out_path),
    }
    if summary:
        res["brid_hapto_n_files_or_frames_scanned"] = summary.get(
            "n_files_or_frames_scanned")
        res["brid_hapto_n_files_unmapped"] = summary.get("n_files_unmapped")
        res["brid_hapto_n_frames_with_bridging"] = summary.get(
            "n_frames_with_bridging")
        res["brid_hapto_n_frames_with_hapto_drift"] = summary.get(
            "n_frames_with_hapto_drift")
        res["brid_hapto_n_frames_with_cyclometallation"] = summary.get(
            "n_frames_with_cyclometallation")
        res["brid_hapto_n_frames_with_chelates"] = summary.get(
            "n_frames_with_chelates")
        res["brid_hapto_bridging_modes"] = summary.get("bridging_modes")
        res["brid_hapto_chelate_ring_sizes"] = summary.get("chelate_ring_sizes")
    return res


def detector_lig_spec(archive_dir: Path, sample: int = 0) -> Dict:
    """find_ligand_specific.py — NHC/CO/NO3/SO4/CO3/ClO4/ClO3/Tolman/rings."""
    out_path = _jsonl_path(archive_dir, "ligspecific")
    cmd = [
        PYBIN, str(SCRIPTS_DIR / "find_ligand_specific.py"),
        str(archive_dir), "--output", str(out_path),
    ]
    if sample:
        cmd += ["--limit-files", str(sample)]
    rc, out, err = _run_subproc(cmd)
    if rc != 0:
        return {"error": f"rc={rc} {err[:200]}"}
    # Parse stdout aggregate counts (lines: "  key: value")
    counts: Dict[str, int] = {}
    n_files = n_frames = None
    for ln in out.splitlines():
        m = re.match(r"#\s*Files scanned\s*:\s*(\d+)", ln)
        if m:
            n_files = int(m.group(1))
            continue
        m = re.match(r"#\s*Frames scanned\s*:\s*(\d+)", ln)
        if m:
            n_frames = int(m.group(1))
            continue
        m = re.match(r"\s+([A-Za-z0-9_]+)\s*:\s*(\d+)\s*$", ln)
        if m:
            counts[m.group(1)] = int(m.group(2))
    return {
        "lig_spec_n_files": n_files,
        "lig_spec_n_frames": n_frames,
        "lig_spec_counts": counts,
        "lig_spec_jsonl": str(out_path),
    }


# ============================================================================
#               SECTION 1C — NEW JSONL detectors (10 wrappers)
# ============================================================================
#
# Thin pass-through wrappers for the 10 newest detectors.  Same convention as
# Section 1B: subprocess-call the script, write JSONL next to the archive,
# parse a small summary out for the master result dict.  Universal — no
# refcode/SMILES/element logic in the wrappers themselves.


def detector_symmetry(archive_dir: Path, sample: int = 0,
                      timeout: int = 1800) -> Dict:
    """find_symmetry.py — point-group + symmetry score (geometry-only)."""
    out_path = _jsonl_path(archive_dir, "symmetry")
    cmd = [
        PYBIN, str(SCRIPTS_DIR / "find_symmetry.py"),
        str(archive_dir), "--output", str(out_path),
    ]
    if sample:
        cmd += ["--sample", str(sample)]
    rc, out, err = _run_subproc(cmd, timeout=timeout)
    if rc != 0:
        return {"error": f"rc={rc} {err[:200]}"}
    recs = _read_jsonl(out_path)
    if not recs:
        return {"error": "empty JSONL"}
    n = len(recs)
    pg_counts: Dict[str, int] = {}
    scores: List[float] = []
    for r in recs:
        pg = r.get("point_group") or r.get("pg") or r.get("pg_label")
        if pg:
            pg_counts[pg] = pg_counts.get(pg, 0) + 1
        sc = r.get("symmetry_score") or r.get("score")
        if isinstance(sc, (int, float)):
            scores.append(float(sc))
    return {
        "symmetry_n_records": n,
        "symmetry_pg_counts": pg_counts,
        "symmetry_score_mean": (round(sum(scores) / len(scores), 3)
                                if scores else None),
        "symmetry_jsonl": str(out_path),
    }


def detector_ligand_collapse(archive_dir: Path, sample: int = 0,
                             timeout: int = 1800) -> Dict:
    """find_ligand_collapse.py — XRD-validated per-structure ligand collapse.

    Calibration metric (2026-05-20): atom_overlap (<1.20 A heavy-heavy) +
    bond_collapse (bonded pair < element-pair min) — 0 false-positive on 7
    CCDC XRD structures.  Surfaces the ~79% hapto collapse that eta-island /
    topo_ok / %topo were blind to.
    """
    out_path = _jsonl_path(archive_dir, "ligcollapse")
    cmd = [
        PYBIN, str(SCRIPTS_DIR / "find_ligand_collapse.py"),
        str(archive_dir), "--output", str(out_path),
    ]
    if sample:
        cmd += ["--limit-files", str(sample)]
    rc, out, err = _run_subproc(cmd, timeout=timeout)
    if rc != 0:
        return {"error": f"rc={rc} {err[:200]}"}
    recs = _read_jsonl(out_path)
    if not recs:
        return {"error": "empty JSONL"}
    files: Dict[str, Dict[str, int]] = {}
    n_ovl = n_bc = 0
    for r in recs:
        f = r.get("file")
        fl = r.get("flags", {}) or {}
        d = files.setdefault(f, {"frames": 0, "broken": 0})
        d["frames"] += 1
        # XRD-validated criteria only (drop noisy nondonor_c_on_metal)
        strict = (fl.get("atom_overlap", 0) > 0) or (fl.get("bond_collapse", 0) > 0)
        if strict:
            d["broken"] += 1
        if fl.get("atom_overlap", 0) > 0:
            n_ovl += 1
        if fl.get("bond_collapse", 0) > 0:
            n_bc += 1
    nf = len(files)
    bf = sum(1 for v in files.values() if v["broken"] > 0)
    tot_fr = sum(v["frames"] for v in files.values())
    bfr = sum(v["broken"] for v in files.values())
    return {
        "ligcollapse_n_files": nf,
        "ligcollapse_pct_files_broken": round(100.0 * bf / max(1, nf), 2),
        "ligcollapse_pct_frames_broken": round(100.0 * bfr / max(1, tot_fr), 2),
        "ligcollapse_n_atom_overlap_frames": n_ovl,
        "ligcollapse_n_bond_collapse_frames": n_bc,
        "ligcollapse_jsonl": str(out_path),
    }


def detector_pyramid(archive_dir: Path, sample: int = 0,
                     timeout: int = 1800) -> Dict:
    """find_pyramidalization.py — Walsh / sp2 OOP / improper torsion."""
    out_path = _jsonl_path(archive_dir, "pyramid")
    cmd = [
        PYBIN, str(SCRIPTS_DIR / "find_pyramidalization.py"),
        str(archive_dir), "--output", str(out_path),
    ]
    if sample:
        cmd += ["--sample", str(sample)]
    rc, out, err = _run_subproc(cmd, timeout=timeout)
    if rc != 0:
        return {"error": f"rc={rc} {err[:200]}"}
    recs = _read_jsonl(out_path)
    n_recs = len(recs)
    # GATE-0 FIX 2026-06-10: dead-wire — find_pyramidalization.py emits per-frame
    # scalars `n_sp2_centers` / `n_pyramidalized` / `n_impropers` /
    # `n_non_planar_impropers` (+ lists `sp2_centers` / `improper_torsions`).
    # The old wrapper read `flags` / `violations` / `walsh_violations` /
    # `oop_violations` / `improper_violations` — none of which the script emits
    # -> every scalar pinned to 0 across ~430 pools while the script flags real
    # OOP sp2 centers (e.g. golden-UFF: 532 pyramidalized, 2228 non-planar
    # impropers in a 200-file sample). Read the real keys. A frame is "flagged"
    # if it has >=1 pyramidalized center OR >=1 non-planar improper (mirrors the
    # script's own n_frames_with_pyr definition).
    n_flagged = 0
    n_sp2 = n_pyr = n_improper = n_non_planar_imp = 0
    for r in recs:
        n_sp2 += int(r.get("n_sp2_centers", 0) or 0)
        n_pyr += int(r.get("n_pyramidalized", 0) or 0)
        n_improper += int(r.get("n_impropers", 0) or 0)
        n_non_planar_imp += int(r.get("n_non_planar_impropers", 0) or 0)
        if (int(r.get("n_pyramidalized", 0) or 0) > 0
                or int(r.get("n_non_planar_impropers", 0) or 0) > 0):
            n_flagged += 1
    return {
        "pyramid_n_records": n_recs,
        "pyramid_n_flagged_records": n_flagged,
        "pyramid_pct_flagged": round(100.0 * n_flagged / max(1, n_recs), 2),
        "pyramid_n_sp2_centers": n_sp2,
        "pyramid_n_pyramidalized": n_pyr,
        "pyramid_n_impropers": n_improper,
        "pyramid_n_non_planar_impropers": n_non_planar_imp,
        "pyramid_jsonl": str(out_path),
    }


def detector_funcgroup_geom(archive_dir: Path, sample: int = 0,
                             timeout: int = 1800) -> Dict:
    """find_functional_group_geometry.py — element-/group-specific angles.

    Checks per-functional-group geometry: phosphine-pyramidality,
    sulfide/ether-bend, carbonyl-planarity, nitrile-linearity,
    amine-pyramidality, silyl-tet, etc.  See script for full list.
    """
    cmd = [
        PYBIN, str(SCRIPTS_DIR / "find_functional_group_geometry.py"),
        str(archive_dir),
    ]
    if sample:
        cmd += ["--max-files", str(sample)]
    rc, out, err = _run_subproc(cmd, timeout=timeout)
    if rc != 0:
        return {"error": f"rc={rc} {err[:200]}"}
    rec = _parse_aggregate_table_row(out, "/1k_grp")
    if not rec:
        return {"error": "no aggregate row"}
    cols = rec["_row"].split()
    try:
        # archive  files  frames  groups  %file_v  %frm_v  /1k_grp
        return {
            "funcgroup_n_files": int(cols[-6]),
            "funcgroup_n_frames": int(cols[-5]),
            "funcgroup_n_groups": int(cols[-4]),
            "funcgroup_pct_files_violation": float(cols[-3].replace("%", "")),
            "funcgroup_pct_frames_violation": float(cols[-2].replace("%", "")),
            "funcgroup_violations_per_1k_groups": float(cols[-1]),
        }
    except (IndexError, ValueError):
        return {"error": "parse failed"}


def detector_macrocycle(archive_dir: Path, sample: int = 0,
                        timeout: int = 1800) -> Dict:
    """find_macrocycle_integrity.py — ring-collapse / asymmetry / cavity."""
    out_path = _jsonl_path(archive_dir, "macrocycle")
    cmd = [
        PYBIN, str(SCRIPTS_DIR / "find_macrocycle_integrity.py"),
        str(archive_dir), "--output", str(out_path),
    ]
    if sample:
        cmd += ["--sample", str(sample)]
    rc, out, err = _run_subproc(cmd, timeout=timeout)
    if rc != 0:
        return {"error": f"rc={rc} {err[:200]}"}
    recs = _read_jsonl(out_path)
    n_recs = len(recs)
    # GATE-0 FIX 2026-06-10: script emits top-level int counts n_collapsed/
    # n_asymmetric/n_no_cavity/n_macrocycles + nested macrocycles[].flag.
    # Old wrapper read r["collapsed"]/r["flag"] which never exist -> always 0.
    n_collapsed = sum(int(r.get("n_collapsed", 0) or 0) for r in recs)
    n_asym = sum(int(r.get("n_asymmetric", 0) or 0) for r in recs)
    n_no_cavity = sum(int(r.get("n_no_cavity", 0) or 0) for r in recs)
    n_macrocycles = sum(int(r.get("n_macrocycles", 0) or 0) for r in recs)
    n_frames_with_mc = sum(1 for r in recs
                           if (r.get("n_macrocycles", 0) or 0) > 0)
    return {
        "macrocycle_n_records": n_recs,
        "macrocycle_n_frames_with_macrocycle": n_frames_with_mc,
        "macrocycle_n_macrocycles": n_macrocycles,
        "macrocycle_n_collapsed": n_collapsed,
        "macrocycle_n_asymmetric": n_asym,
        "macrocycle_n_no_cavity": n_no_cavity,
        "macrocycle_pct_collapsed": round(
            100.0 * n_collapsed / max(1, n_macrocycles), 2),
        "macrocycle_jsonl": str(out_path),
    }


def detector_conformational(archive_dir: Path, sample: int = 0,
                             summary: bool = True,
                             timeout: int = 1800) -> Dict:
    """find_conformational_analysis.py — ring puckering / rotamer / diversity.

    --summary mode (default) produces ~100-1000× smaller JSONL while keeping
    per-atom localization for non-canonical rings."""
    out_path = _jsonl_path(archive_dir, "confanalysis")
    cmd = [
        PYBIN, str(SCRIPTS_DIR / "find_conformational_analysis.py"),
        str(archive_dir), "--output", str(out_path),
    ]
    if summary:
        cmd += ["--summary"]
    if sample:
        cmd += ["--sample", str(sample)]
    rc, out, err = _run_subproc(cmd, timeout=timeout)
    if rc != 0:
        return {"error": f"rc={rc} {err[:200]}"}
    recs = _read_jsonl(out_path)
    n = len(recs)
    # GATE-0 FIX 2026-06-10: surface the diversity/coverage scalars the script
    # already computes (were discarded -> conformer completeness invisible to
    # commit ranking). Real keys: mean_pairwise_rmsd, hash_uniqueness_fraction,
    # n_unique_over_total_frames, n_frames.
    def _vals(key):
        return [r[key] for r in recs if isinstance(r.get(key), (int, float))]
    rmsds = _vals("mean_pairwise_rmsd")
    uniq = _vals("hash_uniqueness_fraction")
    uniq_over = _vals("n_unique_over_total_frames")
    n_multiframe = sum(1 for r in recs if (r.get("n_frames", 0) or 0) > 1)
    # GEOMETRY-GROUNDED distinctness counterweight (blindspot fix 2026-06-14):
    # the label-hash uniqueness (conf_mean_hash_uniqueness) can over-split or
    # collide; conf_mean_geom_distinct_fraction is the same fraction computed from
    # real heavy-atom RMSD clustering, and conf_n_files_hash_overcounts /
    # _hash_undercounts surface where the label hash disagrees with geometry.
    geom_frac = _vals("geom_distinct_fraction")
    deltas = [r.get("hash_vs_geom_distinct_delta") for r in recs
              if isinstance(r.get("hash_vs_geom_distinct_delta"), int)]
    n_over = sum(1 for d in deltas if d > 0)   # hash over-split vs geometry
    n_under = sum(1 for d in deltas if d < 0)  # hash collided vs geometry
    return {
        "conf_n_records": n,
        "conf_n_multiframe": n_multiframe,
        "conf_mean_pairwise_rmsd": (round(sum(rmsds) / len(rmsds), 4)
                                    if rmsds else None),
        "conf_mean_hash_uniqueness": (round(sum(uniq) / len(uniq), 4)
                                      if uniq else None),
        "conf_mean_unique_over_total": (round(sum(uniq_over) / len(uniq_over), 4)
                                        if uniq_over else None),
        "conf_mean_geom_distinct_fraction": (round(sum(geom_frac) / len(geom_frac), 4)
                                             if geom_frac else None),
        "conf_n_files_hash_overcounts": n_over,
        "conf_n_files_hash_undercounts": n_under,
        "conf_summary_mode": summary,
        "conf_jsonl": str(out_path),
    }


def detector_isomer_coverage(archive_dir: Path, sample: int = 0,
                              timeout: int = 3600) -> Dict:
    """find_isomer_coverage_gap.py — Pólya theoretical vs DELFIN observed."""
    out_path = _jsonl_path(archive_dir, "isocoverage")
    cmd = [
        PYBIN, str(SCRIPTS_DIR / "find_isomer_coverage_gap.py"),
        str(archive_dir), "--output", str(out_path), "--quiet",
    ]
    if sample:
        cmd += ["--sample", str(sample)]
    rc, out, err = _run_subproc(cmd, timeout=timeout)
    if rc != 0:
        return {"error": f"rc={rc} {err[:200]}"}
    recs = _read_jsonl(out_path)
    n = len(recs)
    # GATE-0 FIX 2026-06-10: script emits missing_count/coverage_pct/flag,
    # NOT "coverage_gap" -> old wrapper pinned isocov_n_with_gap=0 forever
    # (the 0.467-vs-0 contradiction vs polya_frac_full_completeness). Read
    # the real key. (Label-based missing_count can over-report; see
    # polya_frac_full_completeness for the count-based cross-check.)
    n_gap = sum(1 for r in recs
                if isinstance(r.get("missing_count"), (int, float))
                and r["missing_count"] > 0)
    gaps = [r["missing_count"] for r in recs
            if isinstance(r.get("missing_count"), (int, float))]
    covs = [r["coverage_pct"] for r in recs
            if isinstance(r.get("coverage_pct"), (int, float))]
    return {
        "isocov_n_records": n,
        "isocov_n_with_gap": n_gap,
        "isocov_pct_with_gap": round(100.0 * n_gap / max(1, n), 2),
        "isocov_mean_gap": (round(sum(gaps) / len(gaps), 3)
                            if gaps else None),
        "isocov_mean_coverage_pct": (round(sum(covs) / len(covs), 2)
                                     if covs else None),
        "isocov_jsonl": str(out_path),
    }


def detector_isomer_dedup(archive_dir: Path, sample: int = 0,
                          timeout: int = 1800) -> Dict:
    """find_isomer_dedup.py — distinct-isomer / duplicate-frame detector.

    CONFIRMED BLINDSPOT (User-eye 2026-06-15): every existing completeness
    metric (isomer_coverage, polya_completeness, conformational, ...) counts
    FRAMES, not DISTINCT structures.  When the generator re-emits the same
    geometry (e.g. one reference file: frame 1==2, 3==4, 5==6 -> 6 raw but 3 distinct)
    nothing flags it, so the "isomer count" is padded by duplicates and masks
    incomplete distinct-isomer coverage.  This detector computes pairwise
    heavy-atom Kabsch RMSD per file, collapses duplicates (single-linkage,
    threshold 0.15 A) and reports the HONEST distinct count + %duplicate.
    """
    out_path = _jsonl_path(archive_dir, "isomerdedup")
    cmd = [
        PYBIN, str(SCRIPTS_DIR / "find_isomer_dedup.py"),
        str(archive_dir), "--output", str(out_path),
    ]
    if sample:
        cmd += ["--sample", str(sample)]
    rc, out, err = _run_subproc(cmd, timeout=timeout)
    if rc != 0:
        return {"error": f"rc={rc} {err[:200]}"}
    recs = _read_jsonl(out_path)
    n = len(recs)
    if not n:
        return {"error": "empty JSONL"}
    n_mf = sum(1 for r in recs if (r.get("n_frames") or 0) > 1)
    sum_frames = sum(int(r.get("n_frames") or 0) for r in recs)
    sum_distinct = sum(int(r.get("n_distinct") or 0) for r in recs)
    sum_dup = sum(int(r.get("n_duplicate_frames") or 0) for r in recs)
    n_with_dup = sum(1 for r in recs if r.get("has_duplicate"))
    # strict (Tier-1, exact re-emission @0.02A) — threshold-independent padding
    sum_distinct_strict = sum(int(r.get("n_distinct_strict") or 0) for r in recs)
    sum_dup_strict = sum(int(r.get("n_duplicate_frames_strict") or 0)
                         for r in recs)
    n_with_dup_strict = sum(1 for r in recs if r.get("has_duplicate_strict"))
    return {
        "dedup_n_records": n,
        "dedup_n_multiframe_files": n_mf,
        "dedup_total_frames": sum_frames,
        "dedup_total_distinct": sum_distinct,
        "dedup_total_duplicate_frames": sum_dup,
        "dedup_mean_frames": round(sum_frames / max(1, n), 4),
        "dedup_mean_distinct": round(sum_distinct / max(1, n), 4),
        # headline: % of the raw frame pool that is duplicate padding (@0.15A)
        "dedup_pct_duplicate": round(100.0 * sum_dup / max(1, sum_frames), 3),
        "dedup_n_files_with_dup": n_with_dup,
        "dedup_pct_files_with_dup": round(100.0 * n_with_dup / max(1, n), 3),
        # % of MULTI-FRAME files affected (denominator excludes singletons that
        # can never have a duplicate -> a sharper read of the padding problem)
        "dedup_pct_multiframe_files_with_dup": round(
            100.0 * n_with_dup / max(1, n_mf), 3),
        # strict exact-copy keys (the unambiguous "wrote the same geometry
        # twice" bug; ~threshold-independent, separates re-emission from the
        # soft near-conformer tail)
        "dedup_total_distinct_strict": sum_distinct_strict,
        "dedup_total_duplicate_frames_strict": sum_dup_strict,
        "dedup_pct_duplicate_strict": round(
            100.0 * sum_dup_strict / max(1, sum_frames), 3),
        "dedup_n_files_with_dup_strict": n_with_dup_strict,
        "dedup_jsonl": str(out_path),
    }


def detector_substructure(archive_dir: Path, sample: int = 0,
                           timeout: int = 1800) -> Dict:
    """find_substructure_integrity.py — preservation of SMILES sub-structure."""
    out_path = _jsonl_path(archive_dir, "substructure")
    cmd = [
        PYBIN, str(SCRIPTS_DIR / "find_substructure_integrity.py"),
        str(archive_dir), "--output", str(out_path),
    ]
    if _pool_files_arg():
        cmd += ["--pool-files", _pool_files_arg()]
    if sample:
        cmd += ["--sample", str(sample)]
    rc, out, err = _run_subproc(cmd, timeout=timeout)
    if rc != 0:
        return {"error": f"rc={rc} {err[:200]}"}
    recs = _read_jsonl(out_path)
    n = len(recs)
    # BLIND-METRIC FIX 2026-06-12 (class-i dead-wire): the old wrapper read
    # r["broken"] / r["flags"], but find_substructure_integrity.py emits NEITHER
    # — its real per-record keys are n_patterns_broken / n_patterns_intact /
    # n_patterns_total / integrity_score. So substructure_n_broken was pinned to
    # 0 and pct_broken to 0.0 across ALL ~432 pools (a wrong structure that
    # shatters a SMILES substructure scored identical to a perfect one). The raw
    # data was there the whole time (e.g. one full-pool: 9132 files with a broken
    # pattern, 15810 broken patterns, integrity_score mean 0.874). Read the real
    # keys. Keep the legacy key names (back-compat) but now actually populated;
    # ADD honest companions.
    n_files_broken = sum(
        1 for r in recs if int(r.get("n_patterns_broken", 0) or 0) > 0)
    tot_broken = sum(int(r.get("n_patterns_broken", 0) or 0) for r in recs)
    tot_patterns = sum(int(r.get("n_patterns_total", 0) or 0) for r in recs)
    scores = [r["integrity_score"] for r in recs
              if isinstance(r.get("integrity_score"), (int, float))]
    return {
        "substructure_n_records": n,
        "substructure_n_broken": n_files_broken,             # legacy key, now live
        "substructure_pct_broken": round(100.0 * n_files_broken / max(1, n), 2),
        # honest additions (geometry-grounded substructure preservation)
        "substructure_n_patterns_broken": tot_broken,
        "substructure_n_patterns_total": tot_patterns,
        "substructure_pct_patterns_broken": round(
            100.0 * tot_broken / max(1, tot_patterns), 2),
        "substructure_mean_integrity": (round(sum(scores) / len(scores), 4)
                                        if scores else None),
        "substructure_jsonl": str(out_path),
    }


def detector_aromaticity(archive_dir: Path, sample: int = 0,
                          timeout: int = 1800) -> Dict:
    """find_aromaticity.py — HOMA / BLA / max_OOP per ring (geometry-only)."""
    out_path = _jsonl_path(archive_dir, "aromaticity")
    cmd = [
        PYBIN, str(SCRIPTS_DIR / "find_aromaticity.py"),
        str(archive_dir), "--output", str(out_path),
    ]
    if sample:
        cmd += ["--sample", str(sample)]
    rc, out, err = _run_subproc(cmd, timeout=timeout)
    if rc != 0:
        return {"error": f"rc={rc} {err[:200]}"}
    recs = _read_jsonl(out_path)
    n = len(recs)
    # GATE-0 FIX 2026-06-10: HOMA/BLA/is_aromatic/flag live PER-RING in nested
    # rings[] (lowercase), not top-level. Old wrapper read top-level r["HOMA"]
    # -> always None/0. Iterate rings. (Note: metal-coordinated η-rings carry
    # homa=None + ring_type *_M and are excluded from HOMA stats by design;
    # η-ring integrity is covered by the new hapto-integrity detector.)
    homas, blas = [], []
    n_arom_correct = n_flag = n_rings_total = 0
    n_pass = n_fail = 0
    for r in recs:
        n_pass += int(r.get("n_aromatic_pass", 0) or 0)
        n_fail += int(r.get("n_aromatic_fail", 0) or 0)
        for ring in (r.get("rings") or []):
            n_rings_total += 1
            if isinstance(ring.get("homa"), (int, float)):
                homas.append(ring["homa"])
            if isinstance(ring.get("bla"), (int, float)):
                blas.append(ring["bla"])
            if ring.get("is_aromatic"):
                n_arom_correct += 1
            if ring.get("flag") and ring["flag"] != "ok":
                n_flag += 1
    return {
        "arom_n_records": n,
        "arom_n_rings_total": n_rings_total,
        "arom_n_aromatic_pass": n_pass,
        "arom_n_aromatic_fail": n_fail,
        "arom_n_is_aromatic": n_arom_correct,
        "arom_n_flagged": n_flag,
        "arom_HOMA_mean": (round(sum(homas) / len(homas), 3)
                           if homas else None),
        # GATE-0 Tier F 2026-06-10: robust HOMA aggregate — the mean is
        # outlier-driven (broken rings give HOMA down to ~ -17), so median +
        # fraction-in-valid-range [-1,1] are the discriminative, robust scalars.
        "arom_HOMA_median": (round(sorted(homas)[len(homas) // 2], 3)
                             if homas else None),
        "arom_pct_homa_valid": (round(100.0 * sum(
            1 for h in homas if -1.0 <= h <= 1.0) / len(homas), 2)
            if homas else None),
        "arom_BLA_mean": (round(sum(blas) / len(blas), 4)
                          if blas else None),
        "arom_jsonl": str(out_path),
    }


def detector_xh_integrity(archive_dir: Path, sample: int = 0,
                          timeout: int = 1800) -> Dict:
    """find_xh_integrity.py — H-inclusive X-H bond integrity (GATE-0 2026-06-10).

    Closes the heavy-only blindspot: collisions (C-H ~0.46 A), stretches
    (>1.25*ideal), orphan H (no parent <1.6 A), H-H clashes (<1.50 A), and
    gross metal-hydrides.  Pure geometry, multi-frame aware, universal."""
    out_path = _jsonl_path(archive_dir, "xhintegrity")
    cmd = [
        PYBIN, str(SCRIPTS_DIR / "find_xh_integrity.py"),
        str(archive_dir), "--output", str(out_path), "--quiet",
    ]
    if sample:
        cmd += ["--sample", str(sample)]
    rc, out, err = _run_subproc(cmd, timeout=timeout)
    if rc != 0:
        return {"error": f"rc={rc} {err[:200]}"}
    recs = _read_jsonl(out_path)
    if not recs:
        return {"error": "empty JSONL"}
    n_files = len(recs)
    n_h_total = sum(int(r.get("n_h", 0) or 0) for r in recs)
    n_collision = sum(int(r.get("n_collision", 0) or 0) for r in recs)
    n_stretch = sum(int(r.get("n_stretch", 0) or 0) for r in recs)
    n_orphan = sum(int(r.get("n_orphan", 0) or 0) for r in recs)
    n_hh_clash = sum(int(r.get("n_hh_clash", 0) or 0) for r in recs)
    # GATE-0 2026-06-12 blindspot fix: two-tier, geminal-excluded ligand-H<->
    # ligand-H clash (the H-H key was previously geminal-polluted; n_hh_clash is
    # now hard+steric over DIFFERENT-parent H only).
    n_hh_hard = sum(int(r.get("n_hh_hard", 0) or 0) for r in recs)
    n_hh_steric = sum(int(r.get("n_hh_steric", 0) or 0) for r in recs)
    n_files_hh = sum(1 for r in recs if int(r.get("n_hh_clash", 0) or 0) > 0)
    hh_mins = [r["worst_hh_min"] for r in recs
               if r.get("worst_hh_min") is not None]
    hh_worst_min = min(hh_mins) if hh_mins else None
    n_m_hydride_bad = sum(int(r.get("n_m_hydride_bad", 0) or 0) for r in recs)
    n_files_with_defect = sum(
        1 for r in recs
        if (int(r.get("n_collision", 0) or 0) + int(r.get("n_stretch", 0) or 0)
            + int(r.get("n_orphan", 0) or 0) + int(r.get("n_hh_clash", 0) or 0)
            + int(r.get("n_m_hydride_bad", 0) or 0)) > 0)
    mins = [r["worst_xh_min"] for r in recs if r.get("worst_xh_min") is not None]
    worst_min = min(mins) if mins else None
    n_xh_defects = n_collision + n_stretch + n_orphan
    return {
        "xh_n_h_total": n_h_total,
        "xh_n_collision": n_collision,
        "xh_n_stretch": n_stretch,
        "xh_n_orphan": n_orphan,
        "xh_pct_files_with_defect": round(
            100.0 * n_files_with_defect / max(1, n_files), 2),
        "xh_per_1k_h": round(1000.0 * n_xh_defects / max(1, n_h_total), 3),
        "hh_n_clash": n_hh_clash,
        "hh_n_hard": n_hh_hard,
        "hh_n_steric": n_hh_steric,
        "hh_n_files": n_files_hh,
        "hh_pct_files": round(100.0 * n_files_hh / max(1, n_files), 2),
        "hh_worst_min": hh_worst_min,
        "xh_n_m_hydride_bad": n_m_hydride_bad,
        "xh_worst_min": worst_min,
        "xh_jsonl": str(out_path),
    }


def detector_hapto_integrity(archive_dir: Path, sample: int = 0,
                             timeout: int = 1800) -> Dict:
    """find_hapto_integrity.py — eta^n-ring (Cp/arene) integrity (GATE-0
    2026-06-10): decoordination / slip / planarity / C-C / ring C-H /
    substituent clash.  Closes the blindspot where the 30 hapto keys only
    count/classify hapticity but never check ring integrity (cf. the eta-ring reference case)."""
    out_path = _jsonl_path(archive_dir, "haptoint")
    cmd = [
        PYBIN, str(SCRIPTS_DIR / "find_hapto_integrity.py"),
        str(archive_dir), "--output", str(out_path), "--quiet",
    ]
    if sample:
        cmd += ["--sample", str(sample)]
    rc, out, err = _run_subproc(cmd, timeout=timeout)
    if rc != 0:
        return {"error": f"rc={rc} {err[:200]}"}
    recs = _read_jsonl(out_path)
    n_rings = len(recs)
    n_clean = sum(1 for r in recs if r.get("is_clean"))
    n_decoord = sum(1 for r in recs if "decoordinated" in (r.get("flags") or []))
    n_slipped = sum(1 for r in recs if "slipped" in (r.get("flags") or []))
    n_nonplanar = sum(1 for r in recs if "nonplanar" in (r.get("flags") or []))
    n_cc_irreg = sum(1 for r in recs if "cc_irregular" in (r.get("flags") or []))
    n_ch_broken = sum(1 for r in recs if "ch_broken" in (r.get("flags") or []))
    n_sub_clash = sum(1 for r in recs
                      if "substituent_clash" in (r.get("flags") or []))
    return {
        "hapto_int_n_rings": n_rings,
        "hapto_int_n_clean": n_clean,
        "hapto_int_pct_clean": round(100.0 * n_clean / max(1, n_rings), 2),
        "hapto_int_n_decoord": n_decoord,
        "hapto_int_n_slipped": n_slipped,
        "hapto_int_n_nonplanar": n_nonplanar,
        "hapto_int_n_cc_irregular": n_cc_irreg,
        "hapto_int_n_ch_broken": n_ch_broken,
        "hapto_int_n_substituent_clash": n_sub_clash,
        "hapto_int_jsonl": str(out_path),
    }


def detector_tmc_bond_sanity(archive_dir: Path, sample: int = 0,
                             timeout: int = 1800) -> Dict:
    """find_tmc_bond_sanity.py — geometry-only TMC bond-order sanity (GATE-0
    Tier E 2026-06-10), closes part of the bond_order_v2 SKIPPED_TMC blindspot
    (M=O/M-O/M=N/M-N/M-C distance-band mis-assignment). Known uncovered gaps
    (logged, not silently assumed): no full dative perception, no
    oxidation-state-aware electron counting, no per-metal-identity accounting."""
    out_path = _jsonl_path(archive_dir, "tmc_bond")
    cmd = [
        PYBIN, str(SCRIPTS_DIR / "find_tmc_bond_sanity.py"),
        str(archive_dir), "--output", str(out_path),
    ]
    if sample:
        cmd += ["--sample", str(sample)]
    rc, out, err = _run_subproc(cmd, timeout=timeout)
    if rc != 0:
        return {"error": f"rc={rc} {err[:200]}"}
    recs = _read_jsonl(out_path)
    n_recs = len(recs)
    n_tmc_files = sum(1 for r in recs if r.get("is_tmc"))
    n_bonds = sum(int(r.get("n_metal_x_bonds", 0) or 0) for r in recs)
    n_implausible = sum(int(r.get("n_implausible", 0) or 0) for r in recs)
    n_oxo = sum(int(r.get("n_oxo", 0) or 0) for r in recs)
    n_mo_single = sum(int(r.get("n_mo_single", 0) or 0) for r in recs)
    n_nitrido = sum(int(r.get("n_nitrido", 0) or 0) for r in recs)
    n_imido = sum(int(r.get("n_imido", 0) or 0) for r in recs)
    n_mn_single = sum(int(r.get("n_mn_single", 0) or 0) for r in recs)
    n_mc = sum(int(r.get("n_mc_bonds", 0) or 0) for r in recs)
    n_files_implausible = sum(1 for r in recs
                              if (r.get("n_implausible", 0) or 0) > 0)
    return {
        "tmc_bond_n_records": n_recs,
        "tmc_bond_n_tmc_files": n_tmc_files,
        "tmc_bond_n_metal_x_bonds": n_bonds,
        "tmc_bond_n_implausible": n_implausible,
        "tmc_bond_pct_implausible": round(
            100.0 * n_implausible / max(1, n_bonds), 2),
        "tmc_bond_n_files_implausible": n_files_implausible,
        "tmc_bond_n_oxo": n_oxo,
        "tmc_bond_n_mo_single": n_mo_single,
        "tmc_bond_n_nitrido": n_nitrido,
        "tmc_bond_n_imido": n_imido,
        "tmc_bond_n_mn_single": n_mn_single,
        "tmc_bond_n_mc_bonds": n_mc,
        "tmc_bond_jsonl": str(out_path),
    }


def detector_structure_intact(archive_dir: Path, sample: int = 0,
                              timeout: int = 1800) -> Dict:
    """find_structure_intact.py — ANTI-MASKING per-structure intactness verdict
    (GATE-0 pillar 2, 2026-06-10). Reads the sibling JSONLs the OTHER detectors
    already wrote (xhintegrity/haptoint/coordgeom/topology) and surfaces ANY
    hard breakage per file + a pool broken-rate + an anti-masking consistency
    note (the cshm MEAN hid the eta-ring reference case; this does not). MUST be registered LAST."""
    out_path = _jsonl_path(archive_dir, "structintact")
    cmd = [
        PYBIN, str(SCRIPTS_DIR / "find_structure_intact.py"),
        str(archive_dir), "--output", str(out_path), "--quiet",
    ]
    rc, out, err = _run_subproc(cmd, timeout=timeout)
    if rc != 0:
        return {"error": f"rc={rc} {err[:200]}"}
    recs = _read_jsonl(out_path)
    summary = next((r["_summary"] for r in recs if "_summary" in r), None)
    if summary is None:
        return {"error": "no _summary record"}
    summary["structintact_jsonl"] = str(out_path)
    return summary


def detector_geometry_faults(archive_dir: Path, sample: int = 0,
                             timeout: int = 1800) -> Dict:
    """find_geometry_faults.py — universal collisions + breaks (GATE-0
    2026-06-10, geometry-only, all element combos incl H/metal). Collisions
    (atoms too close, incl 0.000 A), over-stretched bonds, isolated atoms,
    fragmentation. Closes the 'jegliche Kollisionen UND Brueche' blindspot."""
    out_path = _jsonl_path(archive_dir, "geomfault")
    cmd = [
        PYBIN, str(SCRIPTS_DIR / "find_geometry_faults.py"),
        str(archive_dir), "--output", str(out_path), "--quiet",
    ]
    if sample:
        cmd += ["--sample", str(sample)]
    rc, out, err = _run_subproc(cmd, timeout=timeout)
    if rc != 0:
        return {"error": f"rc={rc} {err[:200]}"}
    recs = _read_jsonl(out_path)
    n_files = len(recs)
    n_collisions = sum(int(r.get("n_collision", 0) or 0) for r in recs)
    n_files_with_collision = sum(1 for r in recs
                                 if (r.get("n_collision", 0) or 0) > 0)
    n_overstretched = sum(int(r.get("n_overstretched", 0) or 0) for r in recs)
    n_isolated = sum(int(r.get("n_isolated", 0) or 0) for r in recs)
    n_files_fragmented = sum(1 for r in recs
                             if (r.get("n_heavy_fragments", 0) or 0) > 1)
    n_files_clean = sum(
        1 for r in recs
        if (r.get("n_collision", 0) or 0) == 0
        and (r.get("n_overstretched", 0) or 0) == 0
        and (r.get("n_isolated", 0) or 0) == 0
        and (r.get("n_heavy_fragments", 0) or 0) <= 1)
    worst_coll = None
    for r in recs:
        wc = r.get("worst_collision_dist")
        if wc is not None and (worst_coll is None or wc < worst_coll):
            worst_coll = wc
    return {
        "geomfault_n_files": n_files,
        "geomfault_n_collisions": n_collisions,
        "geomfault_n_files_with_collision": n_files_with_collision,
        "geomfault_n_overstretched": n_overstretched,
        "geomfault_n_isolated": n_isolated,
        "geomfault_n_files_fragmented": n_files_fragmented,
        "geomfault_pct_files_clean": round(
            100.0 * n_files_clean / max(1, n_files), 2),
        "geomfault_worst_collision_dist": worst_coll,
        "geomfault_jsonl": str(out_path),
    }


def detector_methyl_angle_quality(archive_dir: Path, sample: int = 0,
                                   timeout: int = 1800) -> Dict:
    """find_methyl_angle_quality.py — CH3 umbrella + H-C-H angle check.

    Catches per-atom CH3 collapse (e.g. a broken CH3 on a hapto ring in one
    reference system, rigid-H drag).  Prints JSON-summary on stdout.
    """
    cmd = [PYBIN, str(SCRIPTS_DIR / "find_methyl_angle_quality.py"),
           str(archive_dir)]
    rc, out, err = _run_subproc(cmd, timeout=timeout)
    if rc != 0:
        return {"error": f"rc={rc} {err[:200]}"}
    # Parse last JSON object in stdout
    import re
    m = re.search(r"\{[\s\S]+?\}\s*$", out)
    if not m:
        return {"error": "no json summary on stdout"}
    try:
        s = json.loads(m.group(0))
    except Exception:
        return {"error": "json parse failed"}
    return {
        "methylq_n_files": s.get("n_files", 0),
        "methylq_n_frames": s.get("n_frames", 0),
        "methylq_total_methyls": s.get("total_methyls", 0),
        "methylq_total_broken": s.get("total_broken_methyls", 0),
        "methylq_pct_broken": s.get("pct_methyls_broken", 0.0),
        "methylq_pct_files_violation": s.get("pct_files_with_violation", 0.0),
    }


def detector_h_anomaly(archive_dir: Path, sample: int = 0,
                       timeout: int = 1800) -> Dict:
    """find_h_anomaly.py — 8-class H anomaly (BOND_LEN, AROM_OOP, SP3_COLL,
    SECOND_TOO_CLOSE, METHYL, ORPHAN_H, TRIANGLE, CLASH).

    Catches multi-class H per-atom anomalies (e.g. one reference system with 199
    anomalies in 95% frames).  Prints aggregate table on stdout.
    """
    cmd = [PYBIN, str(SCRIPTS_DIR / "find_h_anomaly.py"),
           str(archive_dir)]
    if sample:
        cmd += ["--sample", str(sample)]
    rc, out, err = _run_subproc(cmd, timeout=timeout)
    if rc != 0:
        return {"error": f"rc={rc} {err[:200]}"}
    # Parse "archive ... files %files %frames /1k_H" header row + "--- Anomalies ..." block
    aggregate_row = None
    class_counts: Dict[str, int] = {}
    in_classes = False
    for line in out.splitlines():
        if "files" in line and "%files" in line and "%frames" in line and "/1k_H" in line:
            continue
        if line.strip().startswith("---") and "broken down" in line:
            in_classes = True
            continue
        if in_classes:
            parts = line.split()
            if len(parts) >= 9 and parts[0].lower().startswith(archive_dir.name.lower()[:10]):
                names = ["BOND_LEN", "SECOND", "AROM_OOP", "SP3_COLL", "METHYL",
                         "ORPHAN_H", "TRIANGLE", "CLASH"]
                for i, n in enumerate(names):
                    try:
                        class_counts[n] = int(parts[1 + i])
                    except (IndexError, ValueError):
                        pass
                break
        elif line.strip() and not line.startswith("archive"):
            parts = line.split()
            if len(parts) >= 5 and parts[0].lower().startswith(archive_dir.name.lower()[:10]):
                aggregate_row = parts
    out_dict = {
        "hanom_total_per_1k_h": float(aggregate_row[-1]) if aggregate_row else 0.0,
        "hanom_pct_frames": float(aggregate_row[-2].replace("%", "")) if aggregate_row else 0.0,
        "hanom_pct_files": float(aggregate_row[-3].replace("%", "")) if aggregate_row else 0.0,
        "hanom_n_files": int(aggregate_row[-4]) if aggregate_row else 0,
    }
    for k, v in class_counts.items():
        out_dict[f"hanom_n_{k.lower()}"] = v
    return out_dict


def detector_sigma_ligand_planarity(archive_dir: Path, sample: int = 0,
                                     timeout: int = 1800) -> Dict:
    """find_sigma_ligand_planarity.py — planarity of σ-bonded ligand fragments
    (e.g. NHC, pyridyl, phenanthrolinyl).  Catches a non-planar NHC (reference case).
    """
    cmd = [PYBIN, str(SCRIPTS_DIR / "find_sigma_ligand_planarity.py"),
           str(archive_dir)]
    rc, out, err = _run_subproc(cmd, timeout=timeout)
    if rc != 0:
        return {"error": f"rc={rc} {err[:200]}"}
    # Parse stdout — try multiple formats; fall back to "no records"
    metrics: Dict = {"sigplanar_stdout_chars": len(out)}
    import re
    m = re.search(r"\{[\s\S]+?\}\s*$", out)
    if m:
        try:
            s = json.loads(m.group(0))
            for k, v in s.items():
                if isinstance(v, (int, float, str)):
                    metrics[f"sigplanar_{k}"] = v
        except Exception:
            pass
    return metrics


def detector_severe_atom_overlap(archive_dir: Path, sample: int = 0,
                                  timeout: int = 1800) -> Dict:
    """find_severe_atom_overlap.py — non-bonded atoms < 0.85·Σr_cov.

    Catches near-shell pollution as in the NHC reference case (atoms inside metal coord-sphere
    that shouldn't be there).  Writes JSONL.
    """
    out_path = _jsonl_path(archive_dir, "severe_overlap")
    cmd = [PYBIN, str(SCRIPTS_DIR / "find_severe_atom_overlap.py"),
           str(archive_dir)]
    rc, out, err = _run_subproc(cmd, timeout=timeout)
    if rc != 0:
        return {"error": f"rc={rc} {err[:200]}"}
    # Script may write its own jsonl OR print summary to stdout
    if not out_path.exists():
        # search for written jsonl in archive_dir
        for p in archive_dir.parent.glob(f"{archive_dir.name}_*overlap*.jsonl"):
            out_path = p
            break
    recs = _read_jsonl(out_path) if out_path.exists() else []
    n_recs = len(recs)
    # GATE-0 FIX 2026-06-10: dead-wire — find_severe_atom_overlap.py emits the
    # per-frame scalar `n_severe_overlaps` (int) + `examples` ONLY for frames
    # with >=1 overlap (it only writes a record when count>0). The old wrapper
    # read `n_overlap_pairs` / `has_overlap` / `n_catastrophe` — none of which
    # the script ever emits -> every scalar pinned to 0 across ~430 pools while
    # the script itself finds thousands of sub-1.0Å clashes (incl. the known
    # golden-UFF Sn-Sn @0.000, S-S/O-O @0.000-0.002, C-C @0.065, H-H @0.07).
    # Read the real key. Catastrophe == frames with >=10 overlaps (matches the
    # script's own catastrophe_threshold=10).
    n_overlap = sum(1 for r in recs
                    if int(r.get("n_severe_overlaps", 0) or 0) > 0)
    total_overlaps = sum(int(r.get("n_severe_overlaps", 0) or 0) for r in recs)
    n_catastrophe = sum(1 for r in recs
                        if int(r.get("n_severe_overlaps", 0) or 0) >= 10)
    # BLIND-METRIC FIX 2026-06-12 (class-ii broken-aggregation):
    # find_severe_atom_overlap.py writes a record ONLY for frames that HAVE >=1
    # overlap, so n_recs counts overlap-frames only and n_overlap == n_recs by
    # construction -> severe_overlap_pct_with_overlap was pinned to 100.0 across
    # ALL pools (the denominator was the positive set, not the scanned set). The
    # honest rate divides the overlap-frame count by the TOTAL number of scanned
    # files. Keep the legacy key (back-compat) but ADD the corrected rate; the
    # discriminating signals were always severe_overlap_total_overlaps and
    # _n_catastrophe (both vary 180..106738 / 0..2891).
    n_total = sum(1 for _ in archive_dir.glob("*.xyz"))
    return {
        "severe_overlap_n_records": n_recs,
        "severe_overlap_n_with_overlap": n_overlap,
        "severe_overlap_pct_with_overlap": round(100.0 * n_overlap / max(1, n_recs), 2),
        # honest rate over the full scanned archive (n_total files)
        "severe_overlap_n_files_total": n_total,
        "severe_overlap_pct_files_with_overlap": round(
            100.0 * n_overlap / max(1, n_total), 2),
        "severe_overlap_total_overlaps": total_overlaps,
        "severe_overlap_n_catastrophe": n_catastrophe,
    }


def detector_metal_atom_overlap(archive_dir: Path, sample: int = 0,
                                 timeout: int = 1800) -> Dict:
    """find_metal_atom_overlap.py — metals overlapping with each other / heavy
    non-donor atoms (HEAD-cb0ef52 worst per project_metal_overlap_metric).
    """
    out_path = _jsonl_path(archive_dir, "metal_overlap")
    cmd = [PYBIN, str(SCRIPTS_DIR / "find_metal_atom_overlap.py"),
           str(archive_dir), "--output", str(out_path)]
    rc, out, err = _run_subproc(cmd, timeout=timeout)
    if rc != 0:
        return {"error": f"rc={rc} {err[:200]}"}
    recs = _read_jsonl(out_path)
    n_recs = len(recs)
    # GATE-0 FIX 2026-06-10: dead-wire — find_metal_atom_overlap.py emits the
    # per-frame scalar `n_overlap_violations` (int) + `violations` ONLY for
    # frames that contain a metal (records with n_metals==0 are skipped, not
    # written). The old wrapper read `n_overlap` / `has_overlap` — neither key
    # is emitted -> every scalar pinned to 0 across ~430 pools while the script
    # finds real intra-atomic / hydride-too-short metal clashes (e.g. golden-UFF
    # Ir-H @1.291Å, Fe-P @0.012Å). Read the real key + surface the violation
    # total.
    n_frames_with_v = sum(1 for r in recs
                          if int(r.get("n_overlap_violations", 0) or 0) > 0)
    total_viol = sum(int(r.get("n_overlap_violations", 0) or 0) for r in recs)
    return {
        "metal_overlap_n_records": n_recs,
        "metal_overlap_n_violations": total_viol,
        "metal_overlap_n_frames_with_violation": n_frames_with_v,
        "metal_overlap_pct_files": round(100.0 * n_frames_with_v / max(1, n_recs), 2),
    }


def detector_isomer_coverage_named(archive_dir: Path, sample: int = 0,
                                    timeout: int = 3600) -> Dict:
    """find_isomer_coverage_named.py — geometric isomer-namer + Pólya-prereq.

    Universal: graph-only Pólya-theoretical-name matching against XYZ
    polyhedra.  Writes isocoverage.jsonl needed for find_polya_completeness.
    Wired so battery produces both isocov + polya in one run.
    """
    out_path = archive_dir.parent / f"{archive_dir.name}_isocoverage.jsonl"
    cmd = [PYBIN, str(SCRIPTS_DIR / "find_isomer_coverage_named.py"),
           str(archive_dir),
           "--output", str(out_path),
           "--smiles-pool", _smiles_pool_arg(),
           "--procs", "8", "--quiet"]
    if sample:
        cmd += ["--sample", str(sample)]
    rc, out, err = _run_subproc(cmd, timeout=timeout)
    if rc != 0:
        return {"error": f"rc={rc} {err[:200]}"}
    recs = _read_jsonl(out_path)
    n_recs = len(recs)
    # HONEST geometry-deduped coverage aggregate (blindspot fix 2026-06-12):
    # the legacy per-record coverage_pct credits every Morgan-class sibling of an
    # observed bare-element form; coverage_geom_pct counts only DISTINCT REALIZED
    # bare geometries, and n_morgan_overcredit exposes the inflation.
    cov_legacy = [r["coverage_pct"] for r in recs
                  if isinstance(r.get("coverage_pct"), (int, float))]
    cov_geom = [r["coverage_geom_pct"] for r in recs
                if isinstance(r.get("coverage_geom_pct"), (int, float))]
    overcredit = [r.get("n_morgan_overcredit", 0) for r in recs]
    n_overcredited = sum(1 for v in overcredit if isinstance(v, int) and v > 0)
    res = {
        "isocov_n_records": n_recs,
        "isocov_jsonl_path": str(out_path),
        "isocov_mean_coverage_pct_legacy": (
            round(sum(cov_legacy) / len(cov_legacy), 2) if cov_legacy else None),
        "isocov_mean_coverage_geom_pct": (
            round(sum(cov_geom) / len(cov_geom), 2) if cov_geom else None),
        "isocov_n_morgan_overcredit_total": sum(
            v for v in overcredit if isinstance(v, int)),
        "isocov_n_files_morgan_overcredited": n_overcredited,
    }
    return res


def detector_polya_completeness(archive_dir: Path, sample: int = 0,
                                 timeout: int = 1800) -> Dict:
    """find_polya_completeness.py — Tier-1 acceptance metric.

    Universal: Pólya/Cauchy-Frobenius orbit-counting.  Depends on
    isocoverage.jsonl from detector_isomer_coverage_named (run earlier
    in dispatch sequence).  Per user directive 2026-05-18 + Nature-mission.
    """
    isocov_path = archive_dir.parent / f"{archive_dir.name}_isocoverage.jsonl"
    if not isocov_path.exists():
        # iter-32d auto-prereq: build it inline if missing.  The previous behaviour was
        # to skip polya entirely (because the thread-parallel dispatch raced isocov and
        # polya, polya started before isocov.jsonl was written).  Robust fix: just run
        # isocov first when needed.
        try:
            detector_isomer_coverage_named(archive_dir, sample=sample, timeout=timeout)
        except Exception as _e:
            return {"skipped": f"isocoverage build failed inline: {_e!r}"}
        if not isocov_path.exists():
            return {"skipped": "isocoverage.jsonl still missing after auto-build"}
    out_path = QF_ROOT / "reports" / f"polya_completeness_{archive_dir.name}.json"
    summary_path = QF_ROOT / "reports" / f"polya_completeness_{archive_dir.name}_summary.json"
    cmd = [PYBIN, str(SCRIPTS_DIR / "find_polya_completeness.py"),
           str(isocov_path),
           "--output", str(out_path),
           "--summary", str(summary_path),
           "--procs", "8"]
    rc, out, err = _run_subproc(cmd, timeout=timeout)
    if rc != 0:
        return {"error": f"rc={rc} {err[:200]}"}
    if not summary_path.exists():
        return {"error": "polya summary missing"}
    try:
        s = json.loads(summary_path.read_text())
    except Exception:
        return {"error": "polya summary parse failed"}
    return {f"polya_{k}": v for k, v in s.items()
            if isinstance(v, (int, float, str, bool))}


def detector_topology_diag_v1(archive_dir: Path, sample: int = 0,
                                timeout: int = 1800) -> Dict:
    """find_topology_diagnostic.py — heavy-atom topology (v1, distinct from v2).

    Universal: graph-only SMILES-vs-XYZ bond-multiset comparison, no H
    perception.  v2 includes H, v1 is pure heavy-atom.
    """
    out_path = _jsonl_path(archive_dir, "topodiag")
    cmd = [PYBIN, str(SCRIPTS_DIR / "find_topology_diagnostic.py"),
           str(archive_dir),
           "--smiles-pool", _smiles_pool_arg(),
           "--output", str(out_path)]
    rc, out, err = _run_subproc(cmd, timeout=timeout)
    if rc != 0:
        return {"error": f"rc={rc} {err[:200]}"}
    recs = _read_jsonl(out_path)
    n_recs = len(recs)
    # BLIND-METRIC FIX 2026-06-12 (class-i dead-wire): the old wrapper summed
    # r["n_added_bonds"] / r["n_broken_bonds"], but find_topology_diagnostic.py
    # emits NEITHER key — its real per-record keys are n_extra_bonds (= added) /
    # n_missing_bonds (= broken) / topology_intact, plus an `error` field for
    # records it could not evaluate (mostly HEAVY_COUNT_MISMATCH). So
    # topodiag_n_added_heavy / _n_broken_heavy were pinned to 0 and pct_clean to
    # 100.0 across ALL ~432 pools while the script was genuinely finding e.g.
    # 6859 extra + 1138 missing heavy bonds in a single full-pool. Read the real
    # keys. IMPORTANT: only ~17% of records are evaluable here (the rest are
    # HEAVY_COUNT_MISMATCH errors), so the clean-% must be over the EVALUABLE
    # records only and we surface the error/coverage fraction so pct_clean is
    # never read as a whole-archive verdict.
    evaluable = [r for r in recs if "error" not in r]
    n_err = n_recs - len(evaluable)
    n_added = sum(int(r.get("n_extra_bonds", 0) or 0) for r in evaluable)
    n_broken = sum(int(r.get("n_missing_bonds", 0) or 0) for r in evaluable)
    n_files_clean = sum(1 for r in evaluable
                        if int(r.get("n_extra_bonds", 0) or 0) == 0
                        and int(r.get("n_missing_bonds", 0) or 0) == 0)
    n_eval = len(evaluable)
    return {
        "topodiag_n_records": n_recs,
        "topodiag_n_evaluable": n_eval,
        "topodiag_n_error": n_err,
        "topodiag_pct_evaluable": round(100.0 * n_eval / max(1, n_recs), 2),
        "topodiag_n_added_heavy": n_added,                 # legacy key, now live
        "topodiag_n_broken_heavy": n_broken,               # legacy key, now live
        # pct_clean over EVALUABLE records (honest denominator)
        "topodiag_pct_clean": round(100.0 * n_files_clean / max(1, n_eval), 2),
    }


def detector_chelate_planarity(archive_dir: Path, sample: int = 0,
                                 timeout: int = 1800) -> Dict:
    """find_chelate_planarity.py — tridentate-mer + higher-denticity planarity.

    Universal: graph-only ring/chelate detection.  Catches 67% tridentate
    mer-planarity failures per feedback_tridentate_mer_planarity (mer-terpyridine type).
    Script prints JSON-summary on stdout.
    """
    cmd = [PYBIN, str(SCRIPTS_DIR / "find_chelate_planarity.py"),
           str(archive_dir)]
    rc, out, err = _run_subproc(cmd, timeout=timeout)
    if rc != 0:
        return {"error": f"rc={rc} {err[:200]}"}
    import re
    m = re.search(r"\{[\s\S]+\}", out)
    if not m:
        return {"chelate_planar_stdout_chars": len(out)}
    try:
        s = json.loads(m.group(0))
    except Exception:
        return {"error": "json parse failed"}
    return {
        "chelate_planar_n_scanned": s.get("n_chelates_scanned", 0),
        "chelate_planar_n_tridentate": s.get("n_tridentate", 0),
        "chelate_planar_n_tri_fail_mer": s.get("n_tridentate_fail_mer_planar", 0),
        "chelate_planar_frac_tri_fail": s.get("frac_tridentate_fail", 0.0),
        "chelate_planar_avg_tri_oop": s.get("avg_tridentate_oop", 0.0),
        "chelate_planar_n_higher": s.get("n_higher_denticity", 0),
        "chelate_planar_n_higher_fail": s.get("n_higher_fail_planar", 0),
    }


def detector_ligand_dim_collapse(archive_dir: Path, sample: int = 0,
                                  timeout: int = 1800) -> Dict:
    """find_ligand_dimension_collapse.py — ligand-fragment bounding-box collapse.

    Universal: per-fragment radius/dimension check.  Catches user-flagged
    "P ligand kaputt" / "Cl + H bilden HCl" — when fragment squashes
    against itself or merges spuriously.
    """
    cmd = [PYBIN, str(SCRIPTS_DIR / "find_ligand_dimension_collapse.py"),
           str(archive_dir)]
    rc, out, err = _run_subproc(cmd, timeout=timeout)
    if rc != 0:
        return {"error": f"rc={rc} {err[:200]}"}
    import re
    m = re.search(r"\{[\s\S]+?\}\s*$", out)
    if not m:
        return {"ldc_stdout_chars": len(out)}
    try:
        s = json.loads(m.group(0))
    except Exception:
        return {"error": "json parse failed"}
    return {
        f"ldc_{k}": v for k, v in s.items()
        if isinstance(v, (int, float, str, bool))
    }


def detector_nitrate_geometry(archive_dir: Path, sample: int = 0,
                                timeout: int = 1800) -> Dict:
    """find_nitrate_geometry.py — NO3/NO2/SO4-anion geometry (D-O-Z trigonal).

    Universal: pattern is N(=O)(=O)O / similar tetrahedral oxoanion; graph-
    only.  Catches κ2-NO3 broken bonds (reference case).
    """
    cmd = [PYBIN, str(SCRIPTS_DIR / "find_nitrate_geometry.py"),
           str(archive_dir)]
    rc, out, err = _run_subproc(cmd, timeout=timeout)
    if rc != 0:
        return {"error": f"rc={rc} {err[:200]}"}
    import re
    m = re.search(r"\{[\s\S]+?\}\s*$", out)
    if not m:
        return {"nitrate_stdout_chars": len(out)}
    try:
        s = json.loads(m.group(0))
    except Exception:
        return {"error": "json parse failed"}
    return {
        f"nitrate_{k}": v for k, v in s.items()
        if isinstance(v, (int, float, str, bool))
    }


def detector_sp3_c_donor_geom(archive_dir: Path, sample: int = 0,
                                timeout: int = 1800) -> Dict:
    """find_sp3_carbon_donor_geometry.py — sp3-C-donor linearity (M-CH2-X).

    Universal: graph-only RDKit hybridization + bond-angle check.
    Catches the M-CH2-X linear-collapse (per feedback_sp3_c_donor_linear).
    """
    out_path = _jsonl_path(archive_dir, "sp3coorddonor")
    cmd = [PYBIN, str(SCRIPTS_DIR / "find_sp3_carbon_donor_geometry.py"),
           str(archive_dir), "--output", str(out_path), "--quiet"]
    rc, out, err = _run_subproc(cmd, timeout=timeout)
    if rc != 0:
        return {"error": f"rc={rc} {err[:200]}"}
    recs = _read_jsonl(out_path)
    n_recs = len(recs)
    n_viol = sum(1 for r in recs if r.get("has_violation"))
    sp3_count = sum(r.get("sp3_C_count", 0) for r in recs)
    return {
        "sp3coorddonor_n_records": n_recs,
        "sp3coorddonor_n_violations": n_viol,
        "sp3coorddonor_pct_violations": round(100.0 * n_viol / max(1, n_recs), 2),
        "sp3coorddonor_total_sp3_donors": sp3_count,
    }


def detector_sp3_geom(archive_dir: Path, sample: int = 0,
                       timeout: int = 1800) -> Dict:
    """find_sp3_geometry.py — universal sp3 local-VSEPR geometry check.

    GATE-0 blindspot fix (2026-06-12): catches an sp3 centre (CH3/CH2/CH, N+,
    B, Si — four sigma neighbours, no pi/aromatic, non-metal) built
    SQUARE-PLANAR/trigonal instead of tetrahedral (e.g. a planar CH3 in one reference build).
    Geometry-only (max bond angle + tetrahedral out-of-plane volume); the
    metal-donor linearisation case stays with detector_sp3_c_donor_geom.
    """
    out_path = _jsonl_path(archive_dir, "sp3geom")
    cmd = [PYBIN, str(SCRIPTS_DIR / "find_sp3_geometry.py"),
           str(archive_dir), "--output", str(out_path), "--quiet"]
    rc, out, err = _run_subproc(cmd, timeout=timeout)
    if rc != 0:
        return {"error": f"rc={rc} {err[:200]}"}
    recs = _read_jsonl(out_path)
    n_files = len(recs)
    n_centers = sum(r.get("n_sp3_centers", 0) for r in recs)
    n_bad = sum(r.get("n_sp3_bad", 0) for r in recs)
    n_files_bad = sum(1 for r in recs if r.get("n_sp3_bad", 0) > 0)
    worst_max_angle = max((r.get("sp3_worst_max_angle", 0.0) for r in recs),
                          default=0.0)
    return {
        "sp3geom_n_files": n_files,
        "sp3geom_n_centers": n_centers,
        "sp3geom_n_bad": n_bad,
        "sp3geom_n_files_bad": n_files_bad,
        "sp3geom_pct_files_bad": round(100.0 * n_files_bad / max(1, n_files), 2),
        "sp3geom_per_1k_centers": round(1000.0 * n_bad / max(1, n_centers), 3),
        "sp3geom_worst_max_angle": round(worst_max_angle, 2),
        "sp3geom_jsonl": str(out_path),
    }


def detector_coord_angle_rmsd(archive_dir: Path, sample: int = 0,
                               timeout: int = 1800) -> Dict:
    """find_coord_angle_rmsd.py — HONEST polyhedron angle-RMSD detector.

    Closes the cshm-blindness blindspot (2026-06-15): the aggregate cshm is
    hapto-INFLATED and BLIND to distorted polyhedra.  This measures, per metal,
    the donor-M-donor angle-RMSD vs the best-matching ideal polyhedron for the
    detected CN (hapto eta-n ligands COLLAPSED to a centroid donor so they do
    not inflate CN; only TRUE bonded donors at 1.15x covalent tol).

    PRIMARY honest signal = the AGGREGATE DISTRIBUTION (median/mean/p95 deg) vs
    the CCDC baseline (ALL median 8.36, p95 24.24) — a distribution shift above
    CCDC = distorted polyhedra.  The per-file `n_flag` uses PER-SHAPE CCDC-p95
    thresholds (CCDC false-flag rate ~5%) so genuine chelate-bite/packing strain
    does NOT false-fail.  Universal, geometry-only, deterministic.
    """
    out_path = _jsonl_path(archive_dir, "coordanglermsd")
    cmd = [PYBIN, str(SCRIPTS_DIR / "find_coord_angle_rmsd.py"),
           str(archive_dir), "--output", str(out_path), "--quiet"]
    rc, out, err = _run_subproc(cmd, timeout=timeout)
    if rc != 0:
        return {"error": f"rc={rc} {err[:200]}"}
    recs = _read_jsonl(out_path)
    if not recs:
        return {"error": "empty JSONL"}
    rmsds = [r["angle_rmsd"] for r in recs
             if isinstance(r.get("angle_rmsd"), (int, float))]
    import numpy as _np
    n_dec = len(rmsds)
    # per-shape CCDC-p95 flag (mirror of the script's PER_SHAPE_FLAG)
    from delfin.weddell.detectors import find_coord_angle_rmsd as _car  # noqa: E402  (sys.path has SCRIPTS_DIR)
    n_flag = 0
    n_watch = 0
    by_shape: Dict[str, int] = {}
    for r in recs:
        rm = r.get("angle_rmsd")
        if not isinstance(rm, (int, float)):
            continue
        sh = r.get("shape") or "unknown"
        by_shape[sh] = by_shape.get(sh, 0) + 1
        if rm > _car._flag_threshold(r.get("shape")):
            n_flag += 1
        elif rm > _car.WATCH_DEG:
            n_watch += 1
    n_no_metal = sum(1 for r in recs
                     if r.get("metal") is None and r.get("n_metal_frames", 0) == 0)
    return {
        "coordanglermsd_n_records": len(recs),
        "coordanglermsd_n_decidable": n_dec,
        "coordanglermsd_n_no_metal": n_no_metal,
        "coordanglermsd_median_deg": round(float(_np.median(rmsds)), 3) if n_dec else None,
        "coordanglermsd_mean_deg": round(sum(rmsds) / n_dec, 3) if n_dec else None,
        "coordanglermsd_p95_deg": round(float(_np.percentile(rmsds, 95)), 3) if n_dec else None,
        "coordanglermsd_max_deg": round(max(rmsds), 3) if n_dec else None,
        "coordanglermsd_n_flag": n_flag,
        "coordanglermsd_pct_flag": round(100.0 * n_flag / max(1, n_dec), 2),
        "coordanglermsd_n_watch": n_watch,
        "coordanglermsd_pct_watch": round(100.0 * n_watch / max(1, n_dec), 2),
        "coordanglermsd_ccdc_median_ref": _car.CCDC_MEDIAN_REF,
        "coordanglermsd_ccdc_p95_ref": _car.CCDC_P95_REF,
        "coordanglermsd_by_shape": by_shape,
        "coordanglermsd_jsonl": str(out_path),
    }


def detector_donor_h_metal(archive_dir: Path, sample: int = 0,
                            timeout: int = 1800) -> Dict:
    """find_donor_h_toward_metal.py — donor-H-folded-toward-metal detector.

    For every coordinating O/N donor that carries an H (aqua/hydroxo/amine/
    amide), the M-X-H angle.  Flags "H folded toward metal" when M-X-H < 85 deg
    (CCDC-calibrated: natural M-X-H median 109.5; only ~2% of real CCDC < 85,
    those genuine agostic/H-bond cases).  SEVERE band < 75 deg (CCDC p1).
    Catches the two reference cases (M-N-H 65-72 and M-O-H 66) exactly — defects the
    cshm/angle-RMSD metrics cannot see (the H is invisible to the M-X vector).
    Universal, geometry-only, deterministic.
    """
    out_path = _jsonl_path(archive_dir, "donorhmetal")
    cmd = [PYBIN, str(SCRIPTS_DIR / "find_donor_h_toward_metal.py"),
           str(archive_dir), "--output", str(out_path), "--quiet"]
    rc, out, err = _run_subproc(cmd, timeout=timeout)
    if rc != 0:
        return {"error": f"rc={rc} {err[:200]}"}
    recs = _read_jsonl(out_path)
    if not recs:
        return {"error": "empty JSONL"}
    n_files = len(recs)
    n_files_with = sum(1 for r in recs if (r.get("n_donor_h", 0) or 0) > 0)
    n_donor_h = sum(int(r.get("n_donor_h", 0) or 0) for r in recs)
    n_folded = sum(int(r.get("n_folded", 0) or 0) for r in recs)
    n_severe = sum(int(r.get("n_severe", 0) or 0) for r in recs)
    n_files_folded = sum(1 for r in recs if (r.get("n_folded", 0) or 0) > 0)
    mins = [r["min_mxh_deg"] for r in recs
            if isinstance(r.get("min_mxh_deg"), (int, float))]
    return {
        "donorh_n_files": n_files,
        "donorh_n_files_with_donor_h": n_files_with,
        "donorh_n_donor_h_total": n_donor_h,
        "donorh_n_folded": n_folded,
        "donorh_pct_folded": round(100.0 * n_folded / max(1, n_donor_h), 2),
        "donorh_n_severe": n_severe,
        "donorh_pct_severe": round(100.0 * n_severe / max(1, n_donor_h), 2),
        "donorh_n_files_folded": n_files_folded,
        "donorh_pct_files_folded": round(
            100.0 * n_files_folded / max(1, n_files_with), 2),
        "donorh_min_mxh_deg": (round(min(mins), 2) if mins else None),
        "donorh_jsonl": str(out_path),
    }


def detector_topology_diag_v2(archive_dir: Path, sample: int = 0,
                                timeout: int = 1800) -> Dict:
    """find_topology_diagnostic_v2.py — per-bond heavy-atom topology diagnostic.

    Universal: graph-only bond-multiset comparison (SMILES vs XYZ).
    Catches spurious bonds (e.g. user-flagged P-P bonds in two reference builds)
    + missing bonds.  Per-bond granular vs aggregate topology detector.
    """
    out_path = _jsonl_path(archive_dir, "topodiag_v2")
    cmd = [PYBIN, str(SCRIPTS_DIR / "find_topology_diagnostic_v2.py"),
           str(archive_dir),
           "--smiles-pool", _smiles_pool_arg(),
           "--output", str(out_path)]
    rc, out, err = _run_subproc(cmd, timeout=timeout)
    if rc != 0:
        return {"error": f"rc={rc} {err[:200]}"}
    recs = _read_jsonl(out_path)
    n_recs = len(recs)
    # BLIND-METRIC FIX 2026-06-12 (class-i dead-wire): the old wrapper summed
    # r["n_added_bonds"] / r["n_broken_bonds"], but find_topology_diagnostic_v2.py
    # emits n_extra (= added) / n_missing (= broken) / intact. So
    # topodiag_v2_n_added_bonds_total / _n_broken_bonds_total were pinned to 0 and
    # pct_clean to 100.0 across ALL ~432 pools while the script was genuinely
    # finding e.g. 43381 extra + 34514 missing heavy bonds in a single full-pool
    # (this is the very P-P spurious-bond signal the detector was built to catch).
    # Read the real keys; prefer the script's own per-record `intact` flag for the
    # clean count.
    n_added = sum(int(r.get("n_extra", 0) or 0) for r in recs)
    n_broken = sum(int(r.get("n_missing", 0) or 0) for r in recs)
    n_files_clean = sum(1 for r in recs if r.get("intact"))
    return {
        "topodiag_v2_n_records": n_recs,
        "topodiag_v2_n_added_bonds_total": n_added,        # legacy key, now live
        "topodiag_v2_n_broken_bonds_total": n_broken,      # legacy key, now live
        "topodiag_v2_pct_clean": round(100.0 * n_files_clean / max(1, n_recs), 2),
    }


def detector_failure_mode(archive_dir: Path, sample: int = 0,
                           pool_jsonl: Optional[Path] = None,
                           timeout: int = 1800) -> Dict:
    """find_failure_mode_classifier.py — 8-class DELFIN failure taxonomy.

    Requires a pool-jsonl (pool_evaluator log).  If no pool-jsonl is given
    we auto-pick the most recent iter*_smoke*.jsonl in results/old_pool_runs/.
    """
    out_path = _jsonl_path(archive_dir, "failuremode")
    if pool_jsonl is None:
        candidates = sorted(
            (QF_ROOT / "results" / "old_pool_runs").glob(
                "iter*_smoke*__DELFIN__*.jsonl"),
            key=lambda p: p.stat().st_mtime, reverse=True,
        )
        if candidates:
            pool_jsonl = candidates[0]
    if pool_jsonl is None or not Path(pool_jsonl).exists():
        return {"error": "no pool-jsonl available"}
    cmd = [
        PYBIN, str(SCRIPTS_DIR / "find_failure_mode_classifier.py"),
        "--pool-jsonl", str(pool_jsonl),
        "--archive-dir", str(archive_dir),
        "--output", str(out_path),
    ]
    rc, out, err = _run_subproc(cmd, timeout=timeout)
    if rc != 0:
        return {"error": f"rc={rc} {err[:200]}"}
    recs = _read_jsonl(out_path)
    n = len(recs)
    class_counts: Dict[str, int] = {}
    for r in recs:
        c = r.get("primary_class") or r.get("class") or "UNKNOWN"
        class_counts[c] = class_counts.get(c, 0) + 1
    return {
        "failmode_n_records": n,
        "failmode_class_counts": class_counts,
        "failmode_pool_jsonl": str(pool_jsonl),
        "failmode_jsonl": str(out_path),
    }


def detector_determinism(archive_dir: Path, sample: int = 0,
                          timeout: int = 1800,
                          peer_commits: Optional[List[str]] = None) -> Dict:
    """find_determinism.py --analyze-existing — re-run vs commit comparison.

    Requires >=2 commit labels.  If only one archive is supplied we try to
    auto-pick a peer commit from the same archive-root (any *other* sub-
    directory).  If none exists, return {"skipped": ...}."""
    archive_root = archive_dir.parent
    commit = archive_dir.name
    commits: List[str] = [commit]
    if peer_commits:
        commits += [c for c in peer_commits if c != commit]
    else:
        # Auto-pick up to 1 peer = any other archive subdir, prefer same-prefix
        peers: List[str] = []
        for sub in sorted(archive_root.iterdir()):
            if sub.is_dir() and sub.name != commit:
                peers.append(sub.name)
        if peers:
            # Prefer one whose name shares a prefix with the current commit
            same_prefix = [p for p in peers if p[:4] == commit[:4]]
            commits.append(same_prefix[0] if same_prefix else peers[0])
    if len(commits) < 2:
        return {"skipped": "no peer commit available for determinism comparison"}
    out_path = _jsonl_path(archive_dir, "determinism")
    cmd = [
        PYBIN, str(SCRIPTS_DIR / "find_determinism.py"),
        "--analyze-existing",
        "--commits", *commits,
        "--archive-root", str(archive_root),
        "--output", str(out_path),
    ]
    rc, out, err = _run_subproc(cmd, timeout=timeout)
    if rc != 0:
        return {"error": f"rc={rc} {err[:200]}"}
    recs = _read_jsonl(out_path)
    n = len(recs)
    # GATE-0 FIX 2026-06-10: surface the computed reproducibility scalars
    # (were discarded). CAVEAT: as wired this compares the current commit to a
    # PEER commit (auto-picked), so it measures cross-commit reproducibility,
    # NOT intra-commit determinism (which needs a 2x re-run of the SAME build;
    # that is the build-time provability test). Named *_vs_peer accordingly.
    def _bool_pct(key):
        vals = [bool(r.get(key)) for r in recs if r.get(key) is not None]
        return (round(100.0 * sum(vals) / len(vals), 2) if vals else None)
    rmsds = [r["max_rmsd"] for r in recs
             if isinstance(r.get("max_rmsd"), (int, float))]
    return {
        "determinism_n_records": n,
        "determinism_pct_byte_identical_vs_peer": _bool_pct("byte_identical"),
        "determinism_pct_geometric_vs_peer": _bool_pct("geometric_deterministic"),
        "determinism_pct_set_consistent_vs_peer": _bool_pct("set_deterministic"),
        "determinism_mean_max_rmsd_vs_peer": (round(sum(rmsds) / len(rmsds), 4)
                                              if rmsds else None),
        "determinism_commits": commits,
        "determinism_jsonl": str(out_path),
    }


def detector_csd_vs_delfin(archive_dir: Path, sample: int = 0,
                            csd_dir: Optional[Path] = None,
                            timeout: int = 3600) -> Dict:
    """find_csd_vs_delfin_diff.py — per-bond/-angle Δ vs CCDC reference.

    Skipped (returns {"skipped": ...}) if the CCDC reference dir does not
    exist or is empty."""
    if csd_dir is None:
        csd_dir = archive_dir.parent / "CRYSTAL_reference"
    csd_dir = Path(csd_dir)
    if not csd_dir.is_dir():
        return {"skipped": f"CCDC reference dir missing: {csd_dir}"}
    n_xyz = sum(1 for _ in csd_dir.glob("*.xyz"))
    if n_xyz == 0:
        return {"skipped": f"CCDC reference dir empty: {csd_dir}"}
    out_dir = QF_ROOT / "results" / "per_commit" / archive_dir.name
    out_dir.mkdir(parents=True, exist_ok=True)
    out_csv = out_dir / "csd_vs_delfin_diff.csv"
    cmd = [
        PYBIN, str(SCRIPTS_DIR / "find_csd_vs_delfin_diff.py"),
        "--csd-dir", str(csd_dir),
        "--delfin-archive", str(archive_dir),
        "--output", str(out_csv),
    ]
    rc, out, err = _run_subproc(cmd, timeout=timeout)
    if rc != 0:
        return {"error": f"rc={rc} {err[:200]}"}
    return {
        "csd_diff_csv": str(out_csv),
        "csd_diff_md": str(out_csv.with_suffix(".md")),
        "csd_diff_n_csd_files": n_xyz,
    }


# ============================================================================
#  SECTION 1C — Tier-1 detectors (amine-H + topology preservation)
# ============================================================================


def detector_amine_h_orient(archive_dir: Path, sample: int = 0,
                             timeout: int = 1800) -> Dict:
    """find_amine_h_orientation.py — sp3-N amine donor H orientation vs metal.

    Catches the amine-H inversion pattern (User 2026-05-18): N-H bonds pointing
    toward metal (umbrella inversion), atom-overlap H<1.4 Å, or both.
    Universal — pure geometry/graph features.
    """
    cmd = [PYBIN, str(SCRIPTS_DIR / "find_amine_h_orientation.py"),
           str(archive_dir)]
    if sample:
        cmd += ["--sample", str(sample)]
    rc, out, err = _run_subproc(cmd, timeout=timeout)
    if rc != 0:
        return {"error": f"rc={rc} {err[:200]}"}
    # Aggregate header: "archive  files  donors  %correct  %files_viol  n_toward"
    rec = _parse_aggregate_table_row(out, "%correct")
    if not rec:
        return {"error": "no aggregate row"}
    cols = rec["_row"].split()
    try:
        return {
            "amine_h_n_donors": int(cols[-4]),
            "amine_h_correct_orientation_pct": float(cols[-3].replace("%", "")),
            "amine_h_pct_files_viol":         float(cols[-2].replace("%", "")),
            "amine_h_n_toward":               int(cols[-1]),
        }
    except (IndexError, ValueError):
        return {"error": "parse failed"}


def detector_topology_preservation(archive_dir: Path, sample: int = 0,
                                    timeout: int = 1800) -> Dict:
    """find_topology_preservation.py — per-isomer topology consistency.

    Flags any file where two frames of the same isomer-base label (e.g.
    `all-cis-conf4` vs `all-cis-conf5`) yield different heavy-atom or
    metal-donor connectivity hashes.  Headline metric:
        topology_preservation_pct_files (target: 100%)
    """
    cmd = [PYBIN, str(SCRIPTS_DIR / "find_topology_preservation.py"),
           str(archive_dir)]
    if sample:
        cmd += ["--sample", str(sample)]
    rc, out, err = _run_subproc(cmd, timeout=timeout)
    if rc != 0:
        return {"error": f"rc={rc} {err[:200]}"}
    rec = _parse_aggregate_table_row(out, "topo_pres_%")
    if not rec:
        return {"error": "no aggregate row"}
    cols = rec["_row"].split()
    try:
        # archive files isomers drift_files topo_pres_% %amine_close
        return {
            "topo_pres_n_isomers":        int(cols[-4]),
            "topo_pres_n_drift_files":    int(cols[-3]),
            "topology_preservation_pct_files": float(cols[-2].replace("%", "")),
            "topo_pres_pct_amine_close":  float(cols[-1].replace("%", "")),
        }
    except (IndexError, ValueError):
        return {"error": "parse failed"}


# ============================================================================
#           SECTION 1D — Post-pipeline aggregators (after all JSONLs)
# ============================================================================


def post_severity_aggregator(archive_dir: Path,
                              timeout: int = 1800,
                              top_n: int = 50) -> Dict:
    """detector_severity_aggregator.py — ensemble Top-N atoms across all
    detector JSONLs of the commit."""
    commit = archive_dir.name
    out_dir = QF_ROOT / "results" / "per_commit" / commit
    out_dir.mkdir(parents=True, exist_ok=True)
    out_md = out_dir / "ensemble_top_atoms.md"
    cmd = [
        PYBIN, str(SCRIPTS_DIR / "detector_severity_aggregator.py"),
        "--commit", commit,
        "--aggregate-top-n", str(top_n),
        "--output", str(out_md),
    ]
    rc, out, err = _run_subproc(cmd, timeout=timeout)
    if rc != 0:
        return {"error": f"rc={rc} {err[:200]}"}
    return {"severity_md": str(out_md)}


def post_aggregate_results(archive_dir: Path,
                            timeout: int = 1800) -> Dict:
    """aggregate_all_results.py — single comprehensive aggregate.json."""
    commit = archive_dir.name
    out_dir = QF_ROOT / "results" / "per_commit" / commit
    out_dir.mkdir(parents=True, exist_ok=True)
    out_json = out_dir / "aggregate.json"
    cmd = [
        PYBIN, str(SCRIPTS_DIR / "aggregate_all_results.py"),
        "--commit", commit,
        "--output", str(out_json),
    ]
    rc, out, err = _run_subproc(cmd, timeout=timeout)
    if rc != 0:
        return {"error": f"rc={rc} {err[:200]}"}
    return {"aggregate_json": str(out_json)}


def post_agent_report(archive_dir: Path,
                       timeout: int = 1800) -> Dict:
    """agent_readable_report.py — Markdown summary for AI/agent consumption."""
    commit = archive_dir.name
    out_dir = QF_ROOT / "results" / "per_commit" / commit
    out_dir.mkdir(parents=True, exist_ok=True)
    out_md = out_dir / "agent_report.md"
    cmd = [
        PYBIN, str(SCRIPTS_DIR / "agent_readable_report.py"),
        "--commit", commit,
        "--output", str(out_md),
    ]
    rc, out, err = _run_subproc(cmd, timeout=timeout)
    if rc != 0:
        return {"error": f"rc={rc} {err[:200]}"}
    return {"agent_report_md": str(out_md)}


def post_regression_triage(archive_dir: Path,
                           reference_dir: Path,
                           timeout: int = 1800) -> Dict:
    """regression_triage.py — cross-commit regression detection.

    Compares this archive vs a reference (previous validated) archive:
      - LOST / NEW / PRESERVED / DROPPED-FRAMES set differences
      - Per-class composite severity Δ
      - Aggregate-trap warnings (Anti-Pattern #2)

    Default-OFF: invoked only when --regression-vs <ref-archive> is passed.
    """
    out_dir = QF_ROOT / "reports"
    out_dir.mkdir(parents=True, exist_ok=True)
    cmd = [
        PYBIN, str(SCRIPTS_DIR / "regression_triage.py"),
        str(Path(archive_dir).resolve()),
        str(Path(reference_dir).resolve()),
    ]
    rc, out, err = _run_subproc(cmd, timeout=timeout)
    if rc != 0:
        return {"error": f"rc={rc} {err[:200]}"}
    import datetime as _dt
    date_tag = _dt.date.today().strftime("%Y%m%d")
    curr_label = archive_dir.name
    ref_label = reference_dir.name
    return {
        "regression_triage_json": str(
            out_dir / f"regression_triage_{curr_label}_vs_{ref_label}_"
                      f"{date_tag}.json"),
        "regression_triage_md": str(
            out_dir / f"regression_triage_{curr_label}_vs_{ref_label}_"
                      f"{date_tag}.md"),
        "regression_triage_actionable": str(
            out_dir / f"regression_triage_actionable_{date_tag}.txt"),
    }


def post_anomaly_triage(archive_dir: Path,
                         timeout: int = 1800,
                         top_n: int = 20) -> Dict:
    """anomaly_triage.py — automated top-N worst-files triage
    + memory-pattern matching + auto-dispatch proposals.

    Default-OFF: invoked only when --run-triage is passed."""
    out_dir = QF_ROOT / "reports"
    out_dir.mkdir(parents=True, exist_ok=True)
    cmd = [
        PYBIN, str(SCRIPTS_DIR / "anomaly_triage.py"),
        str(archive_dir),
        "--top-n", str(top_n),
        "--output-dir", str(out_dir),
    ]
    rc, out, err = _run_subproc(cmd, timeout=timeout)
    if rc != 0:
        return {"error": f"rc={rc} {err[:200]}"}
    # auto_dispatch_proposal off the triage JSON
    import datetime as _dt
    date_tag = _dt.date.today().strftime("%Y%m%d")
    triage_json = out_dir / f"anomaly_triage_{archive_dir.name}_{date_tag}.json"
    triage_md = out_dir / f"anomaly_triage_{archive_dir.name}_{date_tag}.md"
    if triage_json.exists():
        cmd2 = [PYBIN, str(SCRIPTS_DIR / "auto_dispatch_proposal.py"),
                str(triage_json)]
        _run_subproc(cmd2, timeout=timeout)
    return {
        "triage_md":       str(triage_md),
        "triage_json":     str(triage_json),
        "dispatch_proposals_md": str(
            out_dir / f"auto_dispatch_proposals_{archive_dir.name}_{date_tag}.md"),
    }


# ============================================================================
#                  SECTION 2 — Per-frame + SMILES detectors (in-process)
# ============================================================================

# All the per-frame detectors take (xyz_str, smiles) and return a dict
# (or list of dicts).  We batch-iterate the archive's XYZ files, look up the
# SMILES from a pool, then compute per-archive aggregate stats.

# A worker function will be dispatched per *file* (not per frame) so we
# parallelise over files via ProcessPoolExecutor.

PER_FRAME_DETECTORS = [
    "vdw_clash",
    "pi_planar",
    "polyhedron",
    "cshm",
    "mm_dist",
    "charge",
    "bvs",
    "hapto_count",
    "hapto_geom",
    "dihedral",
    "stereo",
    "func_group",
    "lig_bond_angle",
    "amide_planar",
    "sp3_N_pyr",
    "func_group_geom",
    "sp2_H_planar",
    "h_td",
]


# Extra pools injected by the caller (the driver passes the run's OWN pool via --smiles-pool).  The
# historical default pools never contained the campaign's refcodes, so 7 SMILES-needing detectors --
# the whole TOPOLOGY half of the battery (topology, topodiag, cnmatch, substructure, isocoverage,
# bridginghapto) -- returned "smiles not found" for the entire campaign, and the pillar reported an
# aggregate as if the battery were whole.  A dead detector read as a clean one.
_EXTRA_POOLS: List[Path] = []


def _default_pools() -> List[Path]:
    """The configured SMILES pool (delfin.weddell._config.smiles_pool, i.e. WEDDELL_SMILES_POOL) as
    the historical default behind the caller-supplied pools; empty when none is configured."""
    p = _config.smiles_pool()
    return [Path(p)] if p else []


def _load_pool() -> Dict[str, str]:
    pools = list(_EXTRA_POOLS) + _default_pools()   # caller-supplied pools win (first-seen wins below)
    out: Dict[str, str] = {}
    for pf in pools:
        if not Path(pf).exists():
            continue
        for line in Path(pf).read_text().splitlines():
            line = line.rstrip()
            if line.startswith("#"):
                continue
            # Accept BOTH separators: the historical pools use 'label|smi', the loop's own
            # pool_full_N.txt uses 'refcode;smi'.  Split on whichever appears first.
            sep = None
            for c in (";", "|"):
                if c in line:
                    sep = c if sep is None or line.index(c) < line.index(sep) else sep
            if sep is None:
                continue
            label, smi = line.split(sep, 1)
            label = label.strip()
            smi = smi.strip()
            if not label or not smi:
                continue
            # Sanitised key: same rule as find_topology_loss._sanitize
            key = re.sub(r"[^A-Za-z0-9_\-]", "_", label)
            if key not in out:
                out[key] = smi
            if label not in out:
                out[label] = smi
    return out


def _pool_files_arg() -> str:
    """Comma-sep pool list for the `--pool-files` subprocess detectors (topology_loss, cn_match,
    substructure).  Caller pools FIRST (they hold this run's refcodes), then the historical default
    so pre-existing label->SMILES mappings are never lost.  Empty extra -> "" -> detector uses its
    own defaults, i.e. unchanged legacy behaviour."""
    if not _EXTRA_POOLS:
        return ""
    return ",".join([str(p) for p in _EXTRA_POOLS] + [str(p) for p in _default_pools()])


def _smiles_pool_arg() -> str:
    """Single pool file for the `--smiles-pool` subprocess detectors (isocoverage, topodiag,
    topodiag_v2).  These take ONE file; the caller's pool holds this run's refcodes so it wins.
    Falls back to the configured default pool when no caller pool was supplied ("" when none)."""
    if _EXTRA_POOLS:
        return str(_EXTRA_POOLS[0])
    dp = _default_pools()
    return str(dp[0]) if dp else ""


def _label_from_filename(fname: str) -> str:
    stem = fname[:-4] if fname.endswith(".xyz") else fname
    return re.sub(r"[^A-Za-z0-9_\-]", "_", stem)


def _label_from_header(header: str) -> Optional[str]:
    m = re.search(r"smi=([^ \t]+)", header)
    if m:
        return re.sub(r"[^A-Za-z0-9_\-]", "_", m.group(1))
    return None


def _parse_multiframe_xyz_str(text: str) -> List[Tuple[str, str]]:
    """Return [(header, frame_xyz_block), ...]."""
    out: List[Tuple[str, str]] = []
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
        if i + 1 + natoms >= n:
            break
        header = lines[i + 1]
        block = "\n".join([str(natoms), header] + lines[i + 2 : i + 2 + natoms])
        out.append((header, block))
        i += 2 + natoms
    return out


def _safe_call(fn, *args, **kwargs):
    """Call a detector function and return result or {'error': str(exc)}."""
    try:
        return fn(*args, **kwargs)
    except Exception as exc:  # pragma: no cover
        return {"error": f"{type(exc).__name__}: {exc}"}


def _per_frame_metrics(xyz_block: str, smiles: str) -> Dict:
    """Compute every per-frame detector's flag count for one frame.

    Returns a dict of metric_name → number_of_violations  (0 = ok).
    """
    # an installed embedded override is read before any detector runs: a
    # malformed one raises here (slot + file), never a detector quietly None
    check_overrides()
    metrics: Dict[str, float] = {}

    # --- nonbonded_vdw_check.py ---
    try:
        from delfin.weddell.detectors.nonbonded_vdw_check import vdw_clash_report, pi_planarity_report
        r = _safe_call(vdw_clash_report, xyz_block, smiles)
        metrics["vdw_n_clashes"] = r.get("n_clashes", 0) if "error" not in r else None
        r = _safe_call(pi_planarity_report, xyz_block, smiles)
        viols = r.get("violations", []) if isinstance(r, dict) else []
        metrics["pi_planar_n_viol"] = len(viols) if "error" not in r else None
    except Exception as exc:
        metrics["vdw_n_clashes"] = None
        metrics["pi_planar_n_viol"] = None

    # --- compute_polyhedron_match.py ---
    try:
        from delfin.weddell.detectors.compute_polyhedron_match import polyhedron_match_per_metal
        r = _safe_call(polyhedron_match_per_metal, xyz_block, smiles)
        if isinstance(r, list) and r:
            mean_devs = [d.get("mean_dev") for d in r if d.get("mean_dev") is not None]
            max_devs = [d.get("max_dev") for d in r if d.get("max_dev") is not None]
            metrics["poly_mean_dev"] = (
                sum(mean_devs) / len(mean_devs) if mean_devs else None
            )
            metrics["poly_max_dev"] = max(max_devs) if max_devs else None
        else:
            metrics["poly_mean_dev"] = None
            metrics["poly_max_dev"] = None
    except Exception:
        metrics["poly_mean_dev"] = None
        metrics["poly_max_dev"] = None

    # --- cshm_score.py ---
    try:
        from delfin.weddell.detectors.cshm_score import cshm_per_metal_report
        r = _safe_call(cshm_per_metal_report, xyz_block, smiles)
        if isinstance(r, list) and r:
            scores = [d.get("cshm") for d in r if d.get("cshm") is not None]
            metrics["cshm_mean"] = sum(scores) / len(scores) if scores else None
            metrics["cshm_max"] = max(scores) if scores else None
        else:
            metrics["cshm_mean"] = None
            metrics["cshm_max"] = None
    except Exception:
        metrics["cshm_mean"] = None
        metrics["cshm_max"] = None

    # --- structure_quality.py (THE COD-calibrated 0%-FP metric) ---
    try:
        from structure_quality import evaluate_xyz as _sq_eval
        r = _safe_call(_sq_eval, xyz_block, smiles)
        if isinstance(r, dict) and "error" not in r and "fail" in r:
            reasons = r.get("reasons", []) or []
            metrics["structqual_fail"] = 1 if r.get("fail") else 0
            # per-reason fail flags (each 0/1 per frame -> aggregates to pct firing)
            for _rsn in ("superposition", "heavy_collapse", "xh_collapse",
                         "extra_fragments", "decoord", "bond_delta",
                         "flat_sp3", "cn_drop"):
                metrics[f"structqual_{_rsn}"] = 1 if _rsn in reasons else 0
        else:
            metrics["structqual_fail"] = None
            for _rsn in ("superposition", "heavy_collapse", "xh_collapse",
                         "extra_fragments", "decoord", "bond_delta",
                         "flat_sp3", "cn_drop"):
                metrics[f"structqual_{_rsn}"] = None
    except Exception:
        metrics["structqual_fail"] = None
        for _rsn in ("superposition", "heavy_collapse", "xh_collapse",
                     "extra_fragments", "decoord", "bond_delta",
                     "flat_sp3", "cn_drop"):
            metrics[f"structqual_{_rsn}"] = None

    # --- mm_distance_check.py ---
    try:
        from delfin.weddell.detectors.mm_distance_check import mm_distance_report
        r = _safe_call(mm_distance_report, xyz_block, smiles)
        # mm_distance_report returns {"n_violations": int, "pairs": [...], ...}
        if isinstance(r, dict) and "error" not in r:
            metrics["mm_n_viol"] = r.get("n_violations", 0)
        else:
            metrics["mm_n_viol"] = None
    except Exception:
        metrics["mm_n_viol"] = None

    # --- charge_balance.py ---
    try:
        from delfin.weddell.detectors.charge_balance import charge_balance_report
        r = _safe_call(charge_balance_report, xyz_block, smiles)
        metrics["charge_balanced"] = 1 if r.get("balanced") else 0
    except Exception:
        metrics["charge_balanced"] = None

    # --- bvs_check.py ---
    try:
        from delfin.weddell.detectors.bvs_check import bvs_per_metal_report
        r = _safe_call(bvs_per_metal_report, xyz_block, smiles)
        # bvs_per_metal_report returns list of per-metal dicts with "delta_BVS"
        if isinstance(r, list):
            deltas = [abs(d.get("delta_BVS", 0)) for d in r
                      if isinstance(d, dict) and d.get("delta_BVS") is not None]
            metrics["bvs_n_viol"] = sum(1 for d in deltas if d > 0.5)
            metrics["bvs_max_delta"] = max(deltas) if deltas else 0.0
        elif isinstance(r, dict) and "error" not in r:
            viols = r.get("violations", []) or r.get("metals", [])
            metrics["bvs_n_viol"] = (
                r.get("n_violations") if r.get("n_violations") is not None
                else len(viols)
            )
            # DEAD-GATE DISCLOSURE (blindspot fix 2026-06-12): surface how many
            # metals were ACTUALLY evaluated (neutral-written metals can't be,
            # so n_viol==0 may just mean "nothing was checked", not "passed").
            if r.get("n_evaluated") is not None:
                metrics["bvs_n_evaluated"] = r.get("n_evaluated")
                metrics["bvs_n_unevaluated"] = r.get("n_unevaluated", 0)
        else:
            metrics["bvs_n_viol"] = None
    except Exception:
        metrics["bvs_n_viol"] = None

    # --- hapto_count_match.py ---
    # eta-ring-trap fix (blindspot 2026-06-12): None (not 0) when the report is
    # UNDECIDABLE — map failed (has "error") OR mol parsed but no hapto block
    # could actually be verified (ok is None / n_verified_blocks==0). A silent
    # 0-violations on an unverified η-system is the eta-ring blindspot.
    try:
        from delfin.weddell.detectors.hapto_count_match import hapto_count_match_report
        r = _safe_call(hapto_count_match_report, xyz_block, smiles)
        if (isinstance(r, dict) and "error" not in r
                and r.get("ok") is not None):
            metrics["hapto_count_n_viol"] = r.get("n_violations", 0)
        else:
            metrics["hapto_count_n_viol"] = None
    except Exception:
        metrics["hapto_count_n_viol"] = None

    # --- hapto_realism.py ---
    try:
        from delfin.weddell.detectors.hapto_realism import hapto_geometry_report
        r = _safe_call(hapto_geometry_report, xyz_block, smiles)
        if (isinstance(r, dict) and "error" not in r
                and r.get("ok") is not None):
            metrics["hapto_geom_n_viol"] = r.get("n_violations", 0)
        else:
            metrics["hapto_geom_n_viol"] = None
    except Exception:
        metrics["hapto_geom_n_viol"] = None

    # --- dihedral_realism.py ---
    try:
        from delfin.weddell.detectors.dihedral_realism import eclipsed_dihedral_report
        r = _safe_call(eclipsed_dihedral_report, xyz_block, smiles)
        if isinstance(r, dict) and "error" not in r:
            metrics["dihed_n_eclipsed"] = r.get("n_eclipsed", 0)
        else:
            metrics["dihed_n_eclipsed"] = None
    except Exception:
        metrics["dihed_n_eclipsed"] = None

    # --- stereo_consistency.py ---
    # blindspot fix 2026-06-12: ok=None means UNDECIDABLE (SMILES parse failed /
    # verification could not run) — record None (exclude from the rate), NOT 0,
    # so an unverifiable file neither passes nor falsely fails the consistency %.
    try:
        from delfin.weddell.detectors.stereo_consistency import stereo_consistency_report
        r = _safe_call(stereo_consistency_report, xyz_block, smiles)
        if isinstance(r, dict):
            verdict = r.get("consistent", r.get("ok"))
            metrics["stereo_ok"] = None if verdict is None else (1 if verdict else 0)
        else:
            metrics["stereo_ok"] = None
    except Exception:
        metrics["stereo_ok"] = None

    # --- functional_group_realism.py ---
    try:
        from delfin.weddell.detectors.functional_group_realism import functional_group_report
        r = _safe_call(functional_group_report, xyz_block, smiles)
        if isinstance(r, dict) and "error" not in r:
            metrics["funcgrp_n_bond_viol"] = r.get("n_bond_violations", 0)
            metrics["funcgrp_n_angle_viol"] = r.get("n_angle_violations", 0)
        else:
            metrics["funcgrp_n_bond_viol"] = None
            metrics["funcgrp_n_angle_viol"] = None
    except Exception:
        metrics["funcgrp_n_bond_viol"] = None
        metrics["funcgrp_n_angle_viol"] = None

    # --- compute_ligand_angles.ligand_bond_and_angle_report ---
    # This wraps F3 (bond/angle realism) + F19 (H-Td) + F20 (sp2 H planarity)
    # + F23 (functional-group geom) + F24 (amide planarity) + F25 (sp3 N pyr)
    # all as one call.  Use its specialised counters.
    try:
        from delfin.weddell.detectors.compute_ligand_angles import ligand_bond_and_angle_report
        r = _safe_call(ligand_bond_and_angle_report, xyz_block, smiles)
        if isinstance(r, dict) and "error" not in r:
            bond_v = r.get("bond_violations", []) or []
            angle_v = r.get("angle_violations", []) or []
            metrics["F3_bond_n_viol"] = len(bond_v)
            metrics["F3_angle_n_viol"] = len(angle_v)
            metrics["F19_h_td_n_viol"] = r.get("n_h_td_violations", 0)
            metrics["F20_h_planar_n_viol"] = r.get("n_h_planarity_violations", 0)
            metrics["F23_funcgrp_geom_n_viol"] = r.get("n_func_group_violations", 0)
            metrics["F24_amide_n_viol"] = r.get("n_amide_violations", 0)
            metrics["F25_sp3N_pyr_n_viol"] = r.get("n_pyramid_violations", 0)
            metrics["lig_realistic"] = 1 if r.get("realistic", False) else 0
        else:
            for k in ("F3_bond_n_viol", "F3_angle_n_viol", "F19_h_td_n_viol",
                      "F20_h_planar_n_viol", "F23_funcgrp_geom_n_viol",
                      "F24_amide_n_viol", "F25_sp3N_pyr_n_viol",
                      "lig_realistic"):
                metrics[k] = None
    except Exception:
        for k in ("F3_bond_n_viol", "F3_angle_n_viol", "F19_h_td_n_viol",
                  "F20_h_planar_n_viol", "F23_funcgrp_geom_n_viol",
                  "F24_amide_n_viol", "F25_sp3N_pyr_n_viol",
                  "lig_realistic"):
            metrics[k] = None

    # --- specialized CCDC-calibrated anomaly metrics (each FP=0% on clean CCDC) ---
    # metric_angles (VSEPR), metric_coord_geom, metric_stereo (chirality+E/Z),
    # metric_pucker (Cremer-Pople ring pucker), metric_md_direction (M-D face-on).
    # All take (syms, P); parse once and reuse.  These add the anomaly axes the
    # 8-criterion structure_quality gross-gate does not cover.
    _sk = ("angles_n_viol", "coordgeom_n_viol", "stereo_n_viol",
           "pucker_n_viol", "mddir_n_viol", "donorcollapse_n_viol",
           "haxis_n_viol", "haptounit_n_viol", "mdshort_n_viol",
           "interlig_n_viol", "codlookup_n_viol", "fragfit_n_viol")
    try:
        import delfin.manta._bond_decollapse as _bd
        _syms, _P, _ = _bd._parse(xyz_block)
        _calls = (
            ("angles_n_viol", "metric_angles", "angle_violations", False),
            ("coordgeom_n_viol", "metric_coord_geom", "coord_geom_violations", False),
            ("stereo_n_viol", "metric_stereo", "stereo_violations", True),
            ("pucker_n_viol", "metric_pucker", "pucker_violations", False),
            ("mddir_n_viol", "metric_md_direction", "md_direction_violations", False),
            ("donorcollapse_n_viol", "metric_donor_collapse", "donor_collapse_violations", False),
            ("haxis_n_viol", "metric_h_axis", "h_axis_violations", False),
            ("haptounit_n_viol", "metric_hapto_unit", "hapto_unit_violations", False),
            # iter-30 (User 2026-05-28 eye-validation): single M-D overlap/short-collapse
            # was missed by donor_collapse (which scopes to inter-fragment donor-donor).
            # Catches V-O=0.95 and Mo-P=0.00 (two reference builds).  FP→0 on clean COD.
            ("mdshort_n_viol", "metric_md_short_collapse", "md_short_collapse_violations", False),
            # iter-32a (User 2026-05-28, one reference build): per-frame inter-ligand heavy-heavy clash
            # (OH-into-other-ligand at 1.91 Å) — was only in subprocess detector before,
            # invisible in smoke fast-path.  COD FP→0.
            ("interlig_n_viol", "metric_inter_ligand_clash", "inter_ligand_clash_violations", False),
            # iter-33 Mogul-style 1:1 per-fragment COD lookup (User 2026-05-28: 'simply
            # as an additional source to find anomalies').  Loads ~188MB COD-fragment
            # index on first call (cached); ~95 ms/file thereafter.  3-4× signal vs COD
            # baseline on broken builds (autonomous anomaly source).
            ("codlookup_n_viol", "metric_cod_fragment_lookup", "cod_fragment_lookup_violations", False),
            ("fragfit_n_viol", "metric_fragment_fit", "fragment_fit_violations", False),
        )
        for _key, _mod, _fn, _needs_smi in _calls:
            try:
                _m = __import__(_mod)
                _f = getattr(_m, _fn)
                _r = _f(_syms, _P, smiles) if _needs_smi else _f(_syms, _P)
                metrics[_key] = len(_r) if isinstance(_r, (list, tuple)) else None
            except TableOverrideError:
                raise                 # a broken override stops the run, never a silent None
            except Exception:
                metrics[_key] = None
    except TableOverrideError:
        raise
    except Exception:
        for _key in _sk:
            metrics[_key] = None

    return metrics


def _scan_one_file_perframe(args_tuple):
    """Worker for ProcessPoolExecutor.

    args_tuple = (file_path_str, smiles, max_frames_per_file[, per_file_timeout])
    Returns a dict with "file", "metrics", "n_frames".
    NEVER raises — any error is captured in "error" key so the caller can
    still count this structure in n_files_done.

    Memory note: sets FRAGMENT_INDEX_MODE=dual_sqlite before importing any
    metrics module so the 430 MB JSON index is NOT loaded into each worker
    process (SQLite on-demand queries are used instead, saving ~2.5 GB/worker).
    """
    import os as _os
    # Must be set BEFORE any metric_cod_fragment_lookup import happens in this
    # process.  In a fresh fork this is always the first import in that module.
    _os.environ.setdefault("FRAGMENT_INDEX_MODE", "dual_sqlite")

    if len(args_tuple) == 4:
        file_path_str, smiles, max_frames, per_file_timeout = args_tuple
    else:
        file_path_str, smiles, max_frames = args_tuple
        per_file_timeout = 120  # seconds; generous but bounded


    import signal as _signal

    def _timeout_handler(signum, frame):
        raise TimeoutError(f"per-file timeout ({per_file_timeout}s)")

    # Install a per-worker SIGALRM so a single slow structure can't block the
    # whole pool forever.  SIGALRM is POSIX-only — skip on Windows.
    _old_handler = None
    _has_alarm = hasattr(_signal, "SIGALRM")
    if _has_alarm and per_file_timeout and per_file_timeout > 0:
        try:
            _old_handler = _signal.signal(_signal.SIGALRM, _timeout_handler)
            _signal.alarm(int(per_file_timeout))
        except Exception:
            _has_alarm = False

    try:
        text = Path(file_path_str).read_text()
        frames = _parse_multiframe_xyz_str(text)
        if max_frames and max_frames < len(frames):
            frames = frames[:max_frames]
        agg: Dict[str, List] = {}
        for hdr, blk in frames:
            m = _per_frame_metrics(blk, smiles)
            for k, v in m.items():
                agg.setdefault(k, []).append(v)
        if _has_alarm:
            _signal.alarm(0)  # cancel alarm on success
            if _old_handler is not None:
                _signal.signal(_signal.SIGALRM, _old_handler)
        return {"file": Path(file_path_str).name, "metrics": agg, "n_frames": len(frames)}
    except Exception as exc:
        if _has_alarm:
            try:
                _signal.alarm(0)
                if _old_handler is not None:
                    _signal.signal(_signal.SIGALRM, _old_handler)
            except Exception:
                pass
        return {"file": Path(file_path_str).name, "error": str(exc),
                "n_frames": 0, "metrics": {}}


def run_perframe_detectors(
    archive_dir: Path,
    pool: Dict[str, str],
    sample: int = 200,
    max_frames_per_file: int = 5,
    parallel: int = 8,
    seed: int = 0,
    per_file_timeout: int = 120,
) -> Dict:
    """Run all per-frame detectors over a sample of files in the archive.

    Crash-proof: every structure in the sample is accounted for in
    n_files_done regardless of whether its worker crashed or timed out.
    Structures whose worker died are re-run serially (bounded by
    per_file_timeout) so they always produce a record (possibly with
    error/None metrics but never silently dropped).

    Memory note: workers use FRAGMENT_INDEX_MODE=dual_sqlite to avoid
    loading the 430 MB JSON fragment index into each worker process
    (~2.5 GB/worker saving when using many parallel workers).
    """
    from concurrent.futures.process import BrokenProcessPool

    files = sorted(f for f in archive_dir.glob("*.xyz") if f.stat().st_size > 0)
    n_total = len(files)
    if sample and sample < n_total:
        rng = random.Random(seed)
        files = rng.sample(files, sample)

    # Resolve SMILES per file
    work: List[Tuple[str, str, int, int]] = []
    n_unmapped = 0
    for f in files:
        key = _label_from_filename(f.name)
        smi = pool.get(key)
        if smi is None:
            # Try first-frame header
            try:
                text = f.read_text()
                frames = _parse_multiframe_xyz_str(text)
                if frames:
                    h_label = _label_from_header(frames[0][0])
                    if h_label:
                        smi = pool.get(h_label)
            except Exception:
                pass
        if smi is None:
            n_unmapped += 1
            continue
        work.append((str(f), smi, max_frames_per_file, per_file_timeout))

    # Aggregate across all frames in all files
    agg_lists: Dict[str, List] = {}
    n_files_done = 0   # counts EVERY work item (error/crash/ok)
    n_files_ok = 0     # only items with valid metrics
    n_files_errored = 0
    n_frames_total = 0
    if not work:
        return {"error": "no SMILES-resolvable files",
                "n_files_unmapped": n_unmapped,
                "n_files_attempted": len(files)}

    def _ingest_rec(rec: dict) -> None:
        """Merge one worker result into the running aggregates."""
        nonlocal n_files_done, n_files_ok, n_files_errored, n_frames_total
        n_files_done += 1
        if "error" in rec and not rec.get("metrics"):
            n_files_errored += 1
            return  # structure counted but metrics are None — correct denominator
        n_files_ok += 1
        n_frames_total += rec.get("n_frames", 0)
        for k, vals in rec.get("metrics", {}).items():
            agg_lists.setdefault(k, []).extend([v for v in vals if v is not None])

    # ------------------------------------------------------------------
    # Parallel phase
    # ------------------------------------------------------------------
    # Track which work items completed (by file path) so we can detect
    # any that are dropped when a BrokenProcessPool occurs.
    completed_files: set = set()
    pending_retry: List = []  # work items not yet accounted for after pool crash

    try:
        with ProcessPoolExecutor(max_workers=parallel) as ex:
            futs = {ex.submit(_scan_one_file_perframe, w): w for w in work}
            for fut in as_completed(futs):
                w = futs[fut]
                try:
                    rec = fut.result(timeout=per_file_timeout + 30)
                    _ingest_rec(rec)
                    completed_files.add(w[0])
                except BrokenProcessPool:
                    # Entire pool crashed — collect all unfinished work for
                    # serial retry below, then break out of the loop.
                    pending_retry = [v for v in work if v[0] not in completed_files]
                    break
                except Exception:
                    # Per-future timeout or other exception — count as error.
                    _ingest_rec({
                        "file": Path(w[0]).name,
                        "error": "future-exception",
                        "metrics": {},
                        "n_frames": 0,
                    })
                    completed_files.add(w[0])
    except BrokenProcessPool:
        # Pool died before we could iterate futures — retry everything serial.
        pending_retry = [v for v in work if v[0] not in completed_files]

    # ------------------------------------------------------------------
    # Serial fallback for any work items not yet accounted for
    # ------------------------------------------------------------------
    # Only executes when BrokenProcessPool lost futures mid-flight.
    # _scan_one_file_perframe is crash-proof (catches all exceptions, uses
    # SIGALRM timeout internally) so this serial path cannot hang.
    for w in pending_retry:
        if w[0] not in completed_files:
            rec = _scan_one_file_perframe(w)  # serial, bounded by SIGALRM inside
            _ingest_rec(rec)
            completed_files.add(w[0])

    # Reduce per-metric
    out_metrics: Dict[str, float] = {}
    for k, vals in agg_lists.items():
        if not vals:
            continue
        # Decide reduction by metric semantics — use mean for continuous,
        # rate-per-frame for count-violations
        if k in {"poly_mean_dev", "poly_max_dev", "cshm_mean", "cshm_max"}:
            out_metrics[f"{k}_mean"] = sum(vals) / len(vals)
            out_metrics[f"{k}_max"] = max(vals)
        elif k == "charge_balanced":
            out_metrics["charge_pct_balanced"] = 100.0 * sum(vals) / len(vals)
        elif k == "stereo_ok":
            out_metrics["stereo_pct_consistent"] = 100.0 * sum(vals) / len(vals)
        elif k == "lig_realistic":
            out_metrics["lig_pct_realistic"] = 100.0 * sum(vals) / len(vals)
        elif k == "bvs_max_delta":
            out_metrics["bvs_max_delta_mean"] = sum(vals) / len(vals)
            out_metrics["bvs_max_delta_max"] = max(vals)
        else:  # *_n_viol -> mean per frame
            out_metrics[f"{k}_per_frame"] = sum(vals) / len(vals)
            out_metrics[f"{k}_pct_frames_viol"] = (
                100.0 * sum(1 for v in vals if v > 0) / len(vals)
            )

    return {
        "n_files_attempted": len(files),
        "n_files_done": n_files_done,       # ALL accounted (ok + errored); denominator-correct
        "n_files_ok": n_files_ok,           # subset with actual metrics
        "n_files_errored": n_files_errored, # subset with error/crash (metrics=None)
        "n_files_unmapped": n_unmapped,
        "n_frames_total": n_frames_total,
        "metrics": out_metrics,
    }


# ============================================================================
#                          SECTION 3 — Main entry
# ============================================================================


def run_all(
    archive_dir: Path,
    cli_sample: int = 0,
    perframe_sample: int = 200,
    perframe_max_frames: int = 5,
    perframe_timeout: int = 120,
    parallel: int = 8,
    seed: int = 0,
    output: Optional[Path] = None,
    skip_subprocess: bool = False,
    skip_perframe: bool = False,
    include_extended: bool = True,
    include_new: bool = True,
    skip_conformational_summary: bool = False,
    skip_csd_diff: bool = False,
    skip_aggregate: bool = False,
    csd_dir: Optional[Path] = None,
    failure_pool_jsonl: Optional[Path] = None,
    detector_timeout: int = 1800,
    skip_xtb: bool = False,
    xtb_binary: Optional[str] = None,
    energy_max_frames_per_file: int = 2,
    energy_xtb_timeout: int = 120,
    energy_subproc_timeout: int = 3600,
    run_triage: bool = False,
    triage_top_n: int = 20,
    regression_vs: Optional[Path] = None,
    skip_bondorder_tmc: bool = True,
) -> Dict:
    """Run the master test suite on one archive directory.

    `include_extended` toggles the seven new JSONL-based detectors
    (coord_geom, metal_spec, stereo, energy, h_real_ext, brid_hapto,
    lig_spec).  Set False (via `--basic`) for backward-compatible behaviour."""
    archive_dir = Path(archive_dir)
    arch_name = archive_dir.name
    t0 = time.time()
    result: Dict = {
        "archive": str(archive_dir),
        "archive_name": arch_name,
        "n_files_total": sum(1 for _ in archive_dir.glob("*.xyz")),
        "started_at": time.strftime("%Y-%m-%d %H:%M:%S"),
        "metrics": {},
        "detector_status": {},
    }

    # ----- subprocess detectors -----
    if not skip_subprocess:
        cli_specs: List[Tuple[str, callable, Dict]] = [
            ("frame_consistency", detector_frame_consistency, {"sample": cli_sample}),
            ("h_clash", detector_h_clash, {"sample": cli_sample}),
            ("triangle_h", detector_triangle_h, {"sample": cli_sample}),
            ("inter_clash", detector_inter_clash, {"sample": cli_sample}),
            ("md_break", detector_md_break, {"sample": cli_sample}),
            ("topology_loss", detector_topology_loss, {"sample": cli_sample}),
            ("coord_angle", detector_coord_angle, {"sample": cli_sample}),
            # 2026-07-02 user-eye blindspot -> standing metric: macrocycle planarity +
            # metal-in-plane (a porphyrin can pucker with every bond intact).
            ("macro_planarity", detector_macro_planarity, {"sample": cli_sample}),
            # 2026-07-02 conformer-completeness axis: are flexible ring puckers sampled
            # or frozen (the "complete with different conformations" gate)?
            ("conformer_coverage", detector_conformer_coverage, {"sample": cli_sample}),
            # 2026-07-02 manifold completeness: flag hard collapse to a single structure.
            ("manifold_size", detector_manifold_size, {"sample": cli_sample}),
            # 2026-07-02 WHOLE-SYSTEM anomaly + realism (reference-free, localized): the score
            # that both flags any defect anywhere in the molecule AND orders the manifold most-
            # realistic-first (pre-xTB). 0/60 clean-CCDC hard-fire. License-clean (ships).
            ("whole_system_realism", detector_whole_system_realism, {"sample": cli_sample}),
            # 2026-07-02 user-named: internal aromatic-ring ANGLE realism (120/108 deg),
            # which find_aromaticity (HOMA/BLA/planarity) doesn't cover.
            ("aromatic_angle", detector_aromatic_angle, {"sample": cli_sample}),
            # 2026-07-02 user-eye blindspot: WRONG coordination polyhedron class (Td built
            # where SP-4 required) — best-fit gates miss it; flag via tau4/tau5 + d8-SP4.
            ("polyhedron_class", detector_polyhedron_class, {"sample": cli_sample}),
            # 2026-07-02 CCDC/COD-realism: per-element-pair bond accuracy + RMSD-vs-COD
            # (the missing "how far from a real measured crystal" axes).
            ("per_element_bond", detector_per_element_bond, {"sample": cli_sample}),
            ("cod_rmsd", detector_cod_rmsd, {"sample": cli_sample}),
            # 2026-07-02 HEADLINE: localized generated-vs-CCDC diff (donors lost / bonds
            # changed / angle-pucker / M-D strain). Calibration-free; the definitive
            # "does the DELFIN build match the crystal" gate where a crystal exists.
            ("gen_vs_ref", detector_gen_vs_ref, {"sample": cli_sample}),
            # 2026-07-02 MolBar (user-named): independent metal-native topology+config
            # barcode cross-check of build vs CCDC crystal (delfin-env subprocess).
            ("molbar_match", detector_molbar_match, {"sample": cli_sample}),
            ("bond_order", detector_bond_order,
             {"sample": cli_sample, "skip_tmc": skip_bondorder_tmc}),
            ("cn_match", detector_cn_match, {"sample": cli_sample}),
            ("bond_length", detector_bond_length, {"sample": cli_sample}),
            # GATE-0 2026-06-10: H-inclusive X-H bond integrity (core, always-on)
            ("xh_integrity", detector_xh_integrity,
             {"sample": cli_sample, "timeout": detector_timeout}),
            # GATE-0 2026-06-10: universal collisions + breaks (core, always-on)
            ("geometry_faults", detector_geometry_faults,
             {"sample": cli_sample, "timeout": detector_timeout}),
            # Tier-1 amine-H + topology-preservation
            ("amine_h_orient", detector_amine_h_orient,
             {"sample": cli_sample, "timeout": detector_timeout}),
            ("topo_pres",      detector_topology_preservation,
             {"sample": cli_sample, "timeout": detector_timeout}),
        ]
        if include_extended:
            cli_specs += [
                ("coord_geom", detector_coord_geom, {"sample": cli_sample}),
                ("metal_spec", detector_metal_spec, {"sample": cli_sample}),
                ("stereo",     detector_stereo,     {"sample": cli_sample}),
                ("energy",     detector_energy,     {
                    "sample": cli_sample,
                    "skip_xtb": skip_xtb,
                    "xtb_binary": xtb_binary,
                    "xtb_timeout": energy_xtb_timeout,
                    "max_frames_per_file": energy_max_frames_per_file,
                    "timeout": energy_subproc_timeout,
                }),
                ("h_real_ext", detector_h_real_ext, {"sample": cli_sample}),
                ("brid_hapto", detector_brid_hapto, {"sample": cli_sample}),
                ("lig_spec",   detector_lig_spec,   {"sample": cli_sample}),
                # 5th SIGNAL (CCDC Mogul, INTERNAL ORACLE — never ships): per-bond/angle/
                # torsion realism vs CSD +-2sigma. The only axis that catches unrealistic
                # geometry on NO-CRYSTAL systems (gen_vs_ref/cod_rmsd are blind there).
                # Slow (CCDC shell-out) -> internally sample-capped; extended-only.
                ("mogul_realism", detector_mogul_realism, {"sample": cli_sample}),
            ]
        if include_new:
            new_specs: List[Tuple[str, callable, Dict]] = [
                ("symmetry",       detector_symmetry,       {"sample": cli_sample, "timeout": detector_timeout}),
                ("pyramid",        detector_pyramid,        {"sample": cli_sample, "timeout": detector_timeout}),
                ("funcgroup_geom", detector_funcgroup_geom, {"sample": cli_sample, "timeout": detector_timeout}),
                ("macrocycle",     detector_macrocycle,     {"sample": cli_sample, "timeout": detector_timeout}),
                ("conformational", detector_conformational, {
                    "sample": cli_sample,
                    "summary": not skip_conformational_summary,
                    "timeout": detector_timeout,
                }),
                ("isomer_coverage",detector_isomer_coverage,{"sample": cli_sample, "timeout": detector_timeout}),
                # 2026-06-15 (User blindspot): distinct-isomer / duplicate-frame
                # dedup — metrics count FRAMES not DISTINCT structures, so
                # duplicate frames (one reference file: 1==2/3==4/5==6) pad the isomer count
                # and mask incomplete coverage. Makes completeness honest.
                ("isomer_dedup",   detector_isomer_dedup,    {"sample": cli_sample, "timeout": detector_timeout}),
                ("substructure",   detector_substructure,   {"sample": cli_sample, "timeout": detector_timeout}),
                ("aromaticity",    detector_aromaticity,    {"sample": cli_sample, "timeout": detector_timeout}),
                # GATE-0 2026-06-10: eta^n-ring integrity (closes the eta-ring blindspot)
                ("hapto_integrity",detector_hapto_integrity,{"sample": cli_sample, "timeout": detector_timeout}),
                # GATE-0 Tier E 2026-06-10: TMC bond-order sanity (M=O/M-O/M=N/M-N/M-C)
                ("tmc_bond",       detector_tmc_bond_sanity, {"sample": cli_sample, "timeout": detector_timeout}),
                ("failure_mode",   detector_failure_mode,   {
                    "sample": cli_sample,
                    "pool_jsonl": failure_pool_jsonl,
                    "timeout": detector_timeout,
                }),
                ("determinism",    detector_determinism,    {"sample": cli_sample, "timeout": detector_timeout}),
                # Iter-19a 2026-05-19 (user directive: per-atom extension):
                # 5 additional per-atom + per-fragment detectors wired in.
                ("methyl_angle",   detector_methyl_angle_quality,
                 {"sample": cli_sample, "timeout": detector_timeout}),
                ("h_anomaly",      detector_h_anomaly,
                 {"sample": cli_sample, "timeout": detector_timeout}),
                ("sigma_planar",   detector_sigma_ligand_planarity,
                 {"sample": cli_sample, "timeout": detector_timeout}),
                ("severe_overlap", detector_severe_atom_overlap,
                 {"sample": cli_sample, "timeout": detector_timeout}),
                ("metal_overlap",  detector_metal_atom_overlap,
                 {"sample": cli_sample, "timeout": detector_timeout}),
                # Iter-19b 2026-05-19: 5 weitere graph-only universelle Detektoren
                # (user directive: universal-fundamental, NEVER SMILES-system-specific)
                ("chelate_planar", detector_chelate_planarity,
                 {"sample": cli_sample, "timeout": detector_timeout}),
                # 2026-05-20 CALIBRATION: XRD-validated per-structure ligand collapse
                ("ligand_collapse", detector_ligand_collapse,
                 {"sample": cli_sample, "timeout": detector_timeout}),
                ("ligand_dim",     detector_ligand_dim_collapse,
                 {"sample": cli_sample, "timeout": detector_timeout}),
                ("nitrate_geom",   detector_nitrate_geometry,
                 {"sample": cli_sample, "timeout": detector_timeout}),
                ("sp3_c_donor",    detector_sp3_c_donor_geom,
                 {"sample": cli_sample, "timeout": detector_timeout}),
                # GATE-0 2026-06-12 blindspot fix: universal sp3 local-VSEPR
                # (catches square-planar/trigonal sp3 centres like a planar CH3).
                ("sp3_geom",       detector_sp3_geom,
                 {"sample": cli_sample, "timeout": detector_timeout}),
                # 2026-06-15 (User: "bring everything into the metrics"):
                # HONEST coordination-geometry axes the hapto-inflated cshm hid.
                # coord_angle_rmsd = donor-M-donor angle-RMSD vs best ideal
                # polyhedron (hapto-collapsed); donor_h_metal = donor-O/N-H
                # folded toward the metal (M-X-H<85 deg). CCDC-calibrated.
                ("coord_angle_rmsd", detector_coord_angle_rmsd,
                 {"sample": cli_sample, "timeout": detector_timeout}),
                ("donor_h_metal",  detector_donor_h_metal,
                 {"sample": cli_sample, "timeout": detector_timeout}),
                ("topodiag_v2",    detector_topology_diag_v2,
                 {"sample": cli_sample, "timeout": detector_timeout}),
                # Iter-19c 2026-05-19: complete graph-only detector coverage
                # — isocoverage_named, polya_completeness, topodiag_v1
                # all existing but not previously wired into the battery.
                ("isocov_named",   detector_isomer_coverage_named,
                 {"sample": cli_sample, "timeout": 3600}),
                ("polya_complete", detector_polya_completeness,
                 {"sample": cli_sample, "timeout": detector_timeout}),
                ("topodiag",       detector_topology_diag_v1,
                 {"sample": cli_sample, "timeout": detector_timeout}),
            ]
            if not skip_csd_diff:
                new_specs.append(
                    ("csd_vs_delfin", detector_csd_vs_delfin,
                     {"sample": cli_sample, "csd_dir": csd_dir,
                      "timeout": detector_timeout}))
            cli_specs += new_specs
        # CLI detectors are independent + subprocess-bound (I/O-wait), each
        # writes its own <archive>_<name>.jsonl and returns a disjoint metric
        # dict.  Running them concurrently with THREADS overlaps the subprocess
        # waits (the slow ones — symmetry/h_real_ext/lig_spec — no longer run
        # back-to-back) for a big wall-time win WITHOUT changing any metric
        # value (deterministic, distinct output files, dict-update in the main
        # thread).  Threads (not processes) avoid pickling + nested-mp-daemon
        # issues since the heavy work is in child subprocesses.  Env-tunable;
        # DELFIN_DETECTOR_JOBS=1 restores the old strictly-sequential behaviour.
        _djobs = max(1, int(os.environ.get("DELFIN_DETECTOR_JOBS", "8")))

        def _run_one_cli(spec):
            name, fn, kwargs = spec
            t0 = time.time()
            try:
                rec = fn(archive_dir, **kwargs)
            except Exception as exc:
                rec = {"error": f"{type(exc).__name__}: {exc}"}
            return name, rec, time.time() - t0

        # Some detectors CONSUME another detector's JSONL and are therefore
        # order-sensitive (polya_complete reads <archive>_isocoverage.jsonl;
        # in the sequential baseline it runs BEFORE isocoverage -> sees an empty
        # file -> its historical value reflects that).  Run those FIRST on the
        # sequential fast-path so their values stay byte-identical to every
        # historical (sequentially-measured) archive; parallelise only the
        # order-INDEPENDENT remainder (validated: 213/218 metrics identical,
        # the 5 that moved were all polya_complete).
        _ORDER_SENSITIVE = {"polya_complete"}
        _seq_specs = [s for s in cli_specs if s[0] in _ORDER_SENSITIVE]
        _par_specs = [s for s in cli_specs if s[0] not in _ORDER_SENSITIVE]
        if _djobs == 1:
            _cli_results = [_run_one_cli(s) for s in cli_specs]
        else:
            _cli_results = [_run_one_cli(s) for s in _seq_specs]
            from concurrent.futures import ThreadPoolExecutor as _TPE
            with _TPE(max_workers=_djobs) as _ex:
                _cli_results += list(_ex.map(_run_one_cli, _par_specs))
        for name, rec, elapsed in _cli_results:
            if isinstance(rec, dict) and "error" in rec:
                result["detector_status"][name] = f"ERROR ({elapsed:.1f}s) — {rec['error']}"
            elif isinstance(rec, dict) and "skipped" in rec:
                result["detector_status"][name] = f"SKIPPED ({elapsed:.1f}s) — {rec['skipped']}"
            else:
                result["detector_status"][name] = f"OK ({elapsed:.1f}s)"
                result["metrics"].update(rec)
            print(f"[{arch_name}] {name}: {result['detector_status'][name]}",
                  file=sys.stderr, flush=True)

        # GATE-0 pillar 2 (2026-06-10): anti-masking per-structure intactness
        # verdict — MUST run AFTER all cli detectors (it joins their JSONLs:
        # xhintegrity/haptoint/coordgeom/topology). Sequential, last.
        _t0 = time.time()
        try:
            _si = detector_structure_intact(archive_dir)
        except Exception as exc:
            _si = {"error": f"{type(exc).__name__}: {exc}"}
        _el = time.time() - _t0
        if isinstance(_si, dict) and "error" in _si:
            result["detector_status"]["structure_intact"] = f"ERROR ({_el:.1f}s) — {_si['error']}"
        elif isinstance(_si, dict) and "skipped" in _si:
            result["detector_status"]["structure_intact"] = f"SKIPPED ({_el:.1f}s) — {_si['skipped']}"
        else:
            result["detector_status"]["structure_intact"] = f"OK ({_el:.1f}s)"
            result["metrics"].update(_si)
        print(f"[{arch_name}] structure_intact: "
              f"{result['detector_status']['structure_intact']}",
              file=sys.stderr, flush=True)

    # ----- per-frame detectors -----
    if not skip_perframe:
        t_start = time.time()
        try:
            pool = _load_pool()
            print(f"[{arch_name}] loaded {len(pool)} SMILES from pools",
                  file=sys.stderr, flush=True)
            pf = run_perframe_detectors(
                archive_dir, pool,
                sample=perframe_sample,
                max_frames_per_file=perframe_max_frames,
                parallel=parallel, seed=seed,
                per_file_timeout=perframe_timeout,
            )
            elapsed = time.time() - t_start
            if "error" in pf:
                result["detector_status"]["perframe"] = (
                    f"ERROR ({elapsed:.1f}s) — {pf['error']}"
                )
            else:
                n_errored = pf.get("n_files_errored", 0)
                err_suffix = f", {n_errored} errored" if n_errored else ""
                result["detector_status"]["perframe"] = (
                    f"OK ({elapsed:.1f}s, "
                    f"{pf['n_files_done']}/{pf['n_files_attempted']} files"
                    f"{err_suffix}, "
                    f"{pf['n_frames_total']} frames)"
                )
                result["metrics"].update(pf["metrics"])
                result["perframe_meta"] = {
                    "n_files_done": pf["n_files_done"],
                    "n_files_ok": pf.get("n_files_ok", pf["n_files_done"]),
                    "n_files_errored": n_errored,
                    "n_files_unmapped": pf["n_files_unmapped"],
                    "n_frames_total": pf["n_frames_total"],
                }
            print(f"[{arch_name}] perframe: {result['detector_status']['perframe']}",
                  file=sys.stderr, flush=True)
        except Exception as exc:
            elapsed = time.time() - t_start
            result["detector_status"]["perframe"] = (
                f"FATAL ({elapsed:.1f}s) — {type(exc).__name__}: {exc}"
            )
            traceback.print_exc()

    # ----- post-pipeline aggregators (run AFTER all detector JSONLs exist) ---
    if not skip_aggregate:
        post_specs: List[Tuple[str, callable]] = [
            ("severity_aggregator", post_severity_aggregator),
            ("aggregate_results",   post_aggregate_results),
            ("agent_report",        post_agent_report),
        ]
        if run_triage:
            post_specs.append(("anomaly_triage", post_anomaly_triage))
        if regression_vs is not None:
            ref_dir = Path(regression_vs)
            post_specs.append((
                "regression_triage",
                lambda archive_dir, timeout=1800, _ref=ref_dir:
                    post_regression_triage(archive_dir, _ref, timeout=timeout),
            ))
        for name, fn in post_specs:
            t_start = time.time()
            try:
                rec = fn(archive_dir, timeout=detector_timeout)
            except Exception as exc:
                rec = {"error": f"{type(exc).__name__}: {exc}"}
            elapsed = time.time() - t_start
            if isinstance(rec, dict) and "error" in rec:
                result["detector_status"][name] = (
                    f"ERROR ({elapsed:.1f}s) — {rec['error']}"
                )
            else:
                result["detector_status"][name] = f"OK ({elapsed:.1f}s)"
                result["metrics"].update(rec)
            print(f"[{arch_name}] {name}: {result['detector_status'][name]}",
                  file=sys.stderr, flush=True)

    result["elapsed_total"] = round(time.time() - t0, 1)

    if output:
        output.parent.mkdir(parents=True, exist_ok=True)
        output.write_text(json.dumps(result, indent=2, default=str))
        print(f"[{arch_name}] wrote {output}", file=sys.stderr, flush=True)

    return result


def main():
    ap = argparse.ArgumentParser(description="Master Test Suite Runner")
    ap.add_argument("archive", help="archive directory (e.g. builds/<commit>)")
    ap.add_argument("--data-root", default=None,
                    help="Folder that receives reports/ and results/ (default: the parent "
                         "folder of the archive).")
    ap.add_argument("--smiles-pool", action="append", default=[],
                    help="Extra label->SMILES pool(s), 'refcode;smi' or 'label|smi'. Searched BEFORE "
                         "the configured default pool (WEDDELL_SMILES_POOL). REQUIRED for the "
                         "topology detectors to see the run's own systems -- without it they "
                         "return 'smiles not found' and read as clean.")
    ap.add_argument("--output", default=None,
                    help="Output JSON path "
                         "(default: reports/all_metrics_<archive>.json)")
    ap.add_argument("--cli-sample", type=int, default=300,
                    help="Sample size for archive-CLI detectors (0 = full). "
                         "Alias of --max-files.")
    ap.add_argument("--max-files", type=int, default=None,
                    help="Alias of --cli-sample (overrides if both given).")
    ap.add_argument("--perframe-sample", type=int, default=1000,
                    help="Number of files for per-frame detectors "
                         "(0 = all files; was 120, raised to 1000 to reduce "
                         "sampling bias in cshm_mean_mean).")
    ap.add_argument("--perframe-max-frames", type=int, default=4,
                    help="Max frames per file for per-frame detectors.")
    ap.add_argument("--perframe-timeout", type=int, default=120,
                    help="Per-file timeout in seconds for per-frame workers "
                         "(SIGALRM-based; 0 = disabled).")
    ap.add_argument("--parallel", type=int, default=12)
    ap.add_argument("--seed", type=int, default=42)
    ap.add_argument("--skip-subprocess", action="store_true")
    ap.add_argument("--skip-perframe", action="store_true")
    # ---- new flags (mode + extended-detector controls) ----
    mode = ap.add_mutually_exclusive_group()
    mode.add_argument("--all", action="store_true",
                      help="Run ALL detectors (9 basic + 7 extended + 10 new "
                           "+ 3 post-pipeline aggregators). DEFAULT.")
    mode.add_argument("--basic", action="store_true",
                      help="Run only the 9 basic CLI detectors "
                           "(backward-compatible).")
    ap.add_argument("--skip-extended", action="store_true",
                    help="Skip the 7 extended JSONL-based detectors.")
    ap.add_argument("--skip-new", action="store_true",
                    help="Skip the 10 newest detectors (symmetry, pyramid, "
                         "macrocycle, conformational, isomer-coverage, "
                         "substructure, aromaticity, failure-mode, "
                         "determinism, csd-vs-delfin).")
    ap.add_argument("--skip-conformational-summary", action="store_true",
                    help="Run find_conformational_analysis in full per-frame "
                         "mode (default: --summary).")
    ap.add_argument("--full-conformational", action="store_true",
                    help="Alias of --skip-conformational-summary.")
    ap.add_argument("--skip-csd-diff", action="store_true",
                    help="Skip find_csd_vs_delfin_diff even if CCDC dir exists.")
    ap.add_argument("--skip-aggregate", action="store_true",
                    help="Skip the 3 post-pipeline aggregators "
                         "(severity / aggregate_all / agent_report).")
    ap.add_argument("--csd-dir", default=None,
                    help="Override CCDC reference dir "
                         "(default: <archive_parent>/CRYSTAL_reference).")
    ap.add_argument("--failure-pool-jsonl", default=None,
                    help="Pool-evaluator JSONL for failure-mode classifier "
                         "(default: most recent iter*_smoke*).")
    ap.add_argument("--detector-timeout", type=int, default=1800,
                    help="Per-detector subprocess timeout in seconds "
                         "(default: 1800 = 30 min).")
    ap.add_argument("--skip-xtb", action="store_true",
                    help="Skip xTB single-points in energy detector.")
    ap.add_argument("--xtb-binary", default=None,
                    help="Path to xtb binary (auto-detect if omitted).")
    ap.add_argument("--energy-max-frames-per-file", type=int, default=2,
                    help="Max frames per file for energy detector "
                         "(xTB is slow; default 2).")
    ap.add_argument("--energy-xtb-timeout", type=int, default=120,
                    help="Per-frame xTB timeout (seconds).")
    ap.add_argument("--energy-subproc-timeout", type=int, default=3600,
                    help="Total subprocess timeout for energy detector.")
    ap.add_argument("--auto-clean", action="store_true",
                    help="Pre-filter archive XYZs via clean_ccdc_xyz "
                         "(largest metal-anchored connected component) into a "
                         "tempdir before running detectors. Default OFF to "
                         "preserve backwards-compat for DELFIN-output archives "
                         "which are already single-complex.")
    ap.add_argument("--run-triage", action="store_true",
                    help="Run anomaly_triage post-battery — "
                         "ranks top-N worst files, matches memory patterns, "
                         "emits dispatch proposals. Default OFF (opt-in).")
    ap.add_argument("--triage-top-n", type=int, default=20,
                    help="Top-N for anomaly_triage (default 20)")
    ap.add_argument("--regression-vs", default=None,
                    help="Cross-commit regression triage. "
                         "Path to reference (previous validated) archive "
                         "directory. Runs post-battery; flags LOST / "
                         "REGRESSED / DROPPED-FRAMES per chemistry class. "
                         "Default OFF (opt-in).")
    ap.add_argument("--skip-bondorder-tmc", dest="skip_bondorder_tmc",
                    action="store_true", default=True,
                    help="Skip transition-metal complexes in "
                         "bond_order detector (xyz2mol cannot round-trip "
                         "dative/charged organometallic SMILES). "
                         "Default ON.")
    ap.add_argument("--no-skip-bondorder-tmc", dest="skip_bondorder_tmc",
                    action="store_false",
                    help="Disable the TMC-skip (fall back to v1 "
                         "behaviour — slow, biased aggregate).")
    args = ap.parse_args()

    # Inject caller-supplied pools so the SMILES-needing detectors can resolve THIS run's refcodes.
    for _p in (args.smiles_pool or []):
        _pp = Path(_p)
        if _pp.exists():
            _EXTRA_POOLS.append(_pp)
        else:
            print(f"WARNING: --smiles-pool not found: {_pp}", file=sys.stderr)

    arch = Path(args.archive)
    if not arch.is_dir():
        print(f"ERROR: {arch} not a directory", file=sys.stderr)
        return 2
    global QF_ROOT
    QF_ROOT = Path(args.data_root) if args.data_root else arch.resolve().parent

    if args.auto_clean:
        import shutil as _shutil
        import tempfile
        try:
            from clean_ccdc_xyz import extract_complex, write_xyz  # type: ignore
        except ImportError:
            # clean_ccdc_xyz is a private helper that is not part of Weddell.
            print("ERROR: --auto-clean needs the optional clean_ccdc_xyz helper, which is not "
                  "installed; run without --auto-clean on single-complex archives.",
                  file=sys.stderr)
            return 2
        files_input = sorted(arch.glob("*.xyz"))
        clean_dir = Path(tempfile.mkdtemp(prefix=f"run_all_clean_{arch.name}_"))
        n_reduced = n_skipped = 0
        for f in files_input:
            if f.stat().st_size == 0:
                n_skipped += 1
                continue
            try:
                header, kept, n_orig = extract_complex(f)
            except Exception:
                n_skipped += 1
                continue
            if not kept:
                n_skipped += 1
                continue
            new_header = header or f.stem
            if len(kept) < n_orig:
                new_header = f"{new_header} (cleaned: {n_orig}->{len(kept)})"
                n_reduced += 1
            write_xyz(clean_dir / f.name, kept, header=new_header)
        n_out = len(list(clean_dir.glob("*.xyz")))
        print(f"[{arch.name}] auto-clean: {len(files_input)} files -> "
              f"{n_out} cleaned ({n_reduced} reduced)", flush=True)
        # Preserve original archive name semantics by using a symlink-or-copy
        # tempdir whose .name matches the original (so JSONL paths and metric
        # keying remain unchanged downstream).
        named_dir = clean_dir.parent / arch.name
        if named_dir.exists():
            _shutil.rmtree(named_dir, ignore_errors=True)
        clean_dir.rename(named_dir)
        arch = named_dir

    cli_sample = args.max_files if args.max_files is not None else args.cli_sample

    # --basic disables both the 7 extended and the 10 new detectors.
    # --skip-extended / --skip-new are independent of --basic / --all.
    include_extended = (not args.basic) and (not args.skip_extended)
    include_new      = (not args.basic) and (not args.skip_new)

    skip_conf_summary = args.skip_conformational_summary or args.full_conformational

    out_path = (
        Path(args.output) if args.output
        else QF_ROOT / "reports" / f"all_metrics_{arch.name}.json"
    )

    res = run_all(
        arch,
        cli_sample=cli_sample,
        perframe_sample=args.perframe_sample,
        perframe_max_frames=args.perframe_max_frames,
        perframe_timeout=args.perframe_timeout,
        parallel=args.parallel,
        seed=args.seed,
        output=out_path,
        skip_subprocess=args.skip_subprocess,
        skip_perframe=args.skip_perframe,
        include_extended=include_extended,
        include_new=include_new,
        skip_conformational_summary=skip_conf_summary,
        skip_csd_diff=args.skip_csd_diff,
        skip_aggregate=args.skip_aggregate,
        csd_dir=Path(args.csd_dir) if args.csd_dir else None,
        failure_pool_jsonl=(Path(args.failure_pool_jsonl)
                            if args.failure_pool_jsonl else None),
        detector_timeout=args.detector_timeout,
        skip_xtb=args.skip_xtb,
        xtb_binary=args.xtb_binary,
        energy_max_frames_per_file=args.energy_max_frames_per_file,
        energy_xtb_timeout=args.energy_xtb_timeout,
        energy_subproc_timeout=args.energy_subproc_timeout,
        run_triage=args.run_triage,
        triage_top_n=args.triage_top_n,
        regression_vs=(Path(args.regression_vs)
                       if args.regression_vs else None),
        skip_bondorder_tmc=args.skip_bondorder_tmc,
    )
    n_metrics = len(res["metrics"])
    n_detectors = len(res["detector_status"])
    print(f"\n[{arch.name}] DONE — {n_detectors} detectors, "
          f"{n_metrics} metric keys in {res['elapsed_total']}s")
    return 0


if __name__ == "__main__":
    sys.exit(main())

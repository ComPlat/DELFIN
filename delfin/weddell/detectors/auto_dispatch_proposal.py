#!/usr/bin/env python3
"""auto_dispatch_proposal.py — Translate anomaly_triage unknown patterns
into ready-to-paste subagent dispatch prompts.

Welle-5b-F (User-Direktive 2026-05-16): triage identifies top-N worst
files and tags each as KNOWN_PATTERN (already in memory) or UNKNOWN_PATTERN
(needs human attention).  This tool reads the triage JSON and emits a
markdown file with one subagent dispatch skeleton per unknown pattern.

It does NOT auto-spawn agents.  Human reviews + decides which to dispatch.

Process
-------
1. Read anomaly_triage_<archive>_<date>.json
2. For each top-N file tagged UNKNOWN_PATTERN:
   a. Group by detector-fingerprint (same set of detectors fired = same
      proposal cohort)
   b. Per cohort: build a forensik-subagent prompt skeleton including:
      - Cohort signature (which detectors fired together)
      - Representative file list (up to 5 per cohort)
      - Standard pre-work pointers (KNOWLEDGE_INDEX, MECHANISMS, gold-
        test-cases)
      - Suggested deliverable (forensik report + scoped patch)
3. Emit `reports/auto_dispatch_proposals_<archive>_<date>.md`

Stdlib only.

CLI
---
    python scripts/auto_dispatch_proposal.py \\
        reports/anomaly_triage_a3edabe-welle4-vollpool_20260516.json
"""
from __future__ import annotations

import argparse
import datetime as dt
import json
import sys
from collections import defaultdict
from pathlib import Path
from typing import Any, Dict, List, Optional, Tuple


# Mapping detector_key → 1-line "what it measures" for the prompt body
_DETECTOR_BLURB: Dict[str, str] = {
    "topology":       "M-L bond intactness / iso_score vs expected SMILES graph",
    "mdbreak":        "M-D bond too short (overlap) or too long (dissociation)",
    "metal_overlap":  "M-X intra-atomic overlap (<0.4 Å)",
    "frameconsist":   "atom-count or element-list drift between frames",
    "intclash":       "inter-ligand vdW clash (< 0.7 Σr_cov)",
    "coordgeom":      "polyhedron angle deviation vs ideal (e.g. Oh, TBP)",
    "stereo":         "mer/fac/cis-trans isomer label mismatch",
    "bridginghapto":  "chelate ring integrity + cyclometal / hapticity drift",
    "ligand_collapse": "ligand dimension collapse (folded over metal)",
    "hanomaly":       "H-atom anomaly classes (orphan, bond_len, second_too_close…)",
    "hclash":         "H-X clash (H within bonding distance of non-parent)",
    "hrealism_ext":   "CH3 umbrella + CH2 asymmetry + π-out-of-plane + bisector",
    "methyl_angle":   "C-H tetrahedral angle deviation in methyl groups",
    "metalspecific":  "Jahn-Teller, trans-influence, electron-count, BVS",
    "ligspecific":    "NHC carbene, carbonyl, nitrate, sulfate, tolman geometry",
    "symmetry":       "broken-symmetry atom detection",
    "triangle":       "3-atom (H-C-X) triangle anomaly",
    "pyramid":        "pyramidalization at sp2 centres",
    "macrocycle":     "macrocyclic ring integrity",
    "substructure":   "substructure preservation vs SMILES expectation",
    "sp3coorddonor":  "sp3-C-donor linear-collapse (M-CH2-X 180°)",
    "severe_overlap": "severe non-bonded overlap",
    "nitrate":        "NO3 geometry (D3h)",
    "aromaticity":    "aromatic ring planarity",
    "bondlen":        "bond-length distribution outliers",
    "bondorder":      "bond-order preservation vs SMILES",
    "energy":         "vdW overlap volume + xTB single-point energy",
    "isocoverage":    "named-isomer coverage gap (multi-frame XYZ vs Pólya enum)",
    "cnmatch":        "coordination-number match vs declared CN",
}


def _format_cohort_signature(detectors: List[str]) -> str:
    return "+".join(sorted(detectors))


def _group_unknown_by_fingerprint(
    triage_data: Dict[str, Any],
) -> Dict[str, List[Dict[str, Any]]]:
    """Group unknown-pattern top-N files by their detector-fingerprint.
    Files with identical detector-sets cluster into one cohort."""
    cohorts: Dict[str, List[Dict[str, Any]]] = defaultdict(list)
    for entry in triage_data.get("top_files", []):
        pat = entry.get("pattern", {})
        if pat.get("tag") != "UNKNOWN_PATTERN":
            continue
        dets = sorted(d for d, slot in entry.get("detectors", {}).items()
                      if slot.get("weighted", 0) > 0)
        key = _format_cohort_signature(dets)
        cohorts[key].append(entry)
    return cohorts


_PROMPT_TEMPLATE = """\
## Subagent Dispatch Proposal: {cohort_id}

**Cohort signature**: {signature}
**Files in cohort** (rank-sorted, top 5):
{file_list}

**Detector blurb** (what fired):
{blurb_lines}

### Suggested prompt (paste into subagent runner)

```
Welle-5b-F-followup: Forensik on detector-fingerprint cohort `{signature}`.

## Mandatory Pre-Work (per SUBAGENT_PROMPT_TEMPLATE.md)
- Read KNOWLEDGE_INDEX.md §2 "By Component" matching the detector blurbs above
- Read MECHANISMS.md for any active env-flags in the affected domains
- Read memory_snapshot/feedback_*.md for prior debunked claims
- Verify no [STALE] or [✗✗ REVERTED] entries cover this signature

## Forensik scope
1. Pick 3-5 representative files from cohort (smallest n_atoms first).
2. Per file, manually inspect XYZ (rebuild via DELFIN if needed) and
   confirm the per-detector signal corresponds to a real chemistry defect
   (not detector noise).
3. Identify root-cause: which DELFIN pipeline step produces this defect?
   Cite delfin/smiles_converter.py:<line> and the call-graph.
4. Propose a fix:
   - Universal (no SMILES/refcode literals)
   - Default-OFF env-flag gating
   - ≤ 200 LOC unless complex helper module

## Deliverable
- iter-report at iters/welle5b_F_followup_{cohort_short}_<date>.md
- Worktree-only patch (do not commit)
- Acceptance: 3× determinism PASS on the 3-5 representative files

## Constraints
- No SMILES literals / refcodes / named-ligand patterns in code
- Universal element-symbols + bond-graph + ring-info ONLY
- Tag iter-report with status flag per KNOWLEDGE_INDEX legend
```

### File list (up to 20)
"""


def _write_proposals(
    cohorts: Dict[str, List[Dict[str, Any]]],
    archive_name: str,
    output_md: Path,
    n_top_overall: int,
) -> None:
    L: List[str] = []
    L.append(f"# Auto-Dispatch Proposals — {archive_name}")
    L.append("")
    L.append(f"**Date**: {dt.date.today()}")
    L.append(f"**Top-N analysed**: {n_top_overall}")
    L.append(f"**Unknown-pattern cohorts**: {len(cohorts)}")
    L.append("")
    L.append("Each cohort below groups files with an identical detector-")
    L.append("fingerprint.  Human reviews + decides which to dispatch.")
    L.append("This tool does NOT auto-spawn — only proposes.")
    L.append("")
    L.append("---")
    L.append("")

    # Sort cohorts by size descending
    sorted_cohorts = sorted(cohorts.items(),
                            key=lambda kv: -len(kv[1]))
    for cohort_idx, (sig, files) in enumerate(sorted_cohorts, start=1):
        cohort_id = f"cohort-{cohort_idx:02d}"
        cohort_short = sig[:40].replace("+", "_")
        # detectors fired
        dets = sig.split("+") if sig else []
        blurb_lines = "\n".join(
            f"- `{d}` — {_DETECTOR_BLURB.get(d, 'no blurb')}"
            for d in dets
        ) if dets else "- (none)"
        # File list — top 5 for the prompt, top 20 for the index
        rep_files = files[:5]
        file_list = "\n".join(
            f"  {i+1}. `{f.get('file')}`  "
            f"(score={f.get('score'):.1f}, "
            f"label={f.get('label') or '-'})"
            for i, f in enumerate(rep_files)
        )

        L.append(_PROMPT_TEMPLATE.format(
            cohort_id=cohort_id,
            signature=sig,
            file_list=file_list,
            blurb_lines=blurb_lines,
            cohort_short=cohort_short,
        ))
        L.append("")
        L.append("| Rank | File | Score | n_det |")
        L.append("|---|---|---:|---:|")
        for f in files[:20]:
            L.append(f"| {f.get('rank')} | `{f.get('file')}` | "
                     f"{f.get('score'):.1f} | "
                     f"{f.get('n_detectors_fired')} |")
        L.append("")
        L.append("---")
        L.append("")

    output_md.parent.mkdir(parents=True, exist_ok=True)
    output_md.write_text("\n".join(L))


def propose_main(
    triage_json: Path,
    output_md: Optional[Path] = None,
) -> Dict[str, Any]:
    triage_data = json.loads(Path(triage_json).read_text())
    cohorts = _group_unknown_by_fingerprint(triage_data)

    if output_md is None:
        date_tag = dt.date.today().strftime("%Y%m%d")
        archive = triage_data.get("archive", "unknown")
        output_md = (Path(__file__).resolve().parent.parent / "reports"
                     / f"auto_dispatch_proposals_{archive}_{date_tag}.md")
    output_md = Path(output_md)

    _write_proposals(cohorts, triage_data.get("archive", "unknown"),
                     output_md, len(triage_data.get("top_files", [])))

    return {
        "triage_input": str(triage_json),
        "output_md": str(output_md),
        "n_cohorts": len(cohorts),
        "n_files_total": sum(len(v) for v in cohorts.values()),
    }


def _cli(argv: Optional[List[str]] = None) -> int:
    p = argparse.ArgumentParser(prog="auto_dispatch_proposal",
                                description=__doc__.split("\n\n")[0])
    p.add_argument("triage_json", type=Path,
                   help="Path to anomaly_triage_<archive>_<date>.json")
    p.add_argument("-o", "--output", type=Path, default=None,
                   help="Output Markdown path")
    args = p.parse_args(argv)

    summary = propose_main(args.triage_json, args.output)
    print(json.dumps(summary, indent=2))
    return 0


if __name__ == "__main__":
    sys.exit(_cli())

#!/usr/bin/env python3
"""mogul2k_tail.py -- do Mogul and WEDDELL agree in the BAD tail? (question of the author, 30.11.2026; post hoc)

Reads the private per-frame results of the 2000-molecule Mogul sample (results_ccdc_.jsonl) and prints aggregates
only (no refcodes): per Mogul score band, the share of first frames WEDDELL reads as not clean (f0c false, with a
95 % Wilson interval) and the mean number of WEDDELL findings (sum over a_sev), per tool and pooled with and without
Molassembler.  With a second argument it also writes these aggregates as flat JSON keys
<group>_<band>_{n,notclean_pct,notclean_lo,notclean_hi,findings} for the draft's curated registry.

The Wilson interval is a local copy (MANTA2/harness/reach_band.py has one for the loop; this analysis script does not
import the loop harness).  All bands used in the paper have n >= 8 and are read only descriptively.

usage: mogul2k_tail.py RESULTS_JSONL [OUT_JSON]
"""
import json
import math
import sys
from collections import defaultdict

BANDS = [(0.0, 0.5, "lt05"), (0.5, 0.7, "05to07"), (0.7, 0.9, "07to09"), (0.9, 1.01, "ge09")]
GROUP_KEYS = {"ALL": "pooled", "ALL_without_molassembler": "pooled_nomas"}


def band(x):
    for lo, hi, name in BANDS:
        if lo <= x < hi:
            return name
    return None


def _mogul_tail_wilson_pct(k, n, z=1.959964):
    if n == 0:
        return (float("nan"), float("nan"))
    p = k / n
    d = 1 + z * z / n
    c = (p + z * z / (2 * n)) / d
    h = z * math.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / d
    return (100.0 * (c - h), 100.0 * (c + h))


def main(path, out=None):
    rows = []
    with open(path) as fh:
        for line in fh:
            r = json.loads(line)
            if r.get("status") != "ok" or r.get("realism") is None or r.get("f0c") is None:
                continue
            nfind = sum((r.get("a_sev") or {}).values())
            rows.append((r["tool"], float(r["realism"]), bool(r["f0c"]), nfind))
    groups = defaultdict(list)
    for tool, s, clean, nf in rows:
        groups[tool].append((s, clean, nf))
        groups["ALL"].append((s, clean, nf))
        if tool != "molassembler":
            groups["ALL_without_molassembler"].append((s, clean, nf))
    flat = {"n_frames": len(rows)}
    print("group                     band       n   not-clean%  [95% Wilson]   mean findings")
    for g in sorted(groups):
        per = defaultdict(list)
        for s, clean, nf in groups[g]:
            per[band(s)].append((clean, nf))
        gk = GROUP_KEYS.get(g, g)
        for _, _, name in BANDS:
            v = per.get(name, [])
            if not v:
                continue
            k = sum(1 for c, _ in v if not c)
            nc = 100.0 * k / len(v)
            lo, hi = _mogul_tail_wilson_pct(k, len(v))
            mf = sum(nf for _, nf in v) / len(v)
            print(f"{g:25s} {name:8s} {len(v):5d}   {nc:8.1f}  [{lo:5.1f}, {hi:5.1f}]   {mf:8.2f}")
            flat.update({f"{gk}_{name}_n": len(v), f"{gk}_{name}_notclean_pct": nc, f"{gk}_{name}_notclean_lo": lo,
                         f"{gk}_{name}_notclean_hi": hi, f"{gk}_{name}_findings": mf})
        print()
    if out:
        with open(out, "w") as fh:
            json.dump(flat, fh, indent=1, sort_keys=True)


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2] if len(sys.argv) > 2 else None)

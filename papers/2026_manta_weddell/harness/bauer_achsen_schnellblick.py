#!/usr/bin/env python3
"""bauer_achsen_schnellblick.py -- Semantik der Vergleichsachsen, bevor gerechnet wird.

NUR LESEN.  Kein Bau, kein Auge.
"""
from __future__ import annotations

import json
import sys
from collections import Counter

ACHSEN = ["ccdc_isomer_realized", "poly_ccdc", "poly_build", "poly_match",
          "poly_cshm_vs_ccdc", "poly_cshm_ccdc_self", "ccdc_backbone_frac",
          "ccdc_backbone_realized", "n_broken_frames", "n_hard_frames",
          "n_frames", "manifold_clean", "topo_correct_frame", "broken_frac",
          "broken_frac_raw", "isomer_coverage_pct", "n_isomers_built",
          "n_isomers_theory", "coord_cn_match", "best_frame_gate",
          "n_duplicate_frames", "n_decoord_frames"]


def main() -> int:
    p = sys.argv[1]
    rows = json.load(open(p))
    print(f"{p}  n={len(rows)}")
    for a in ACHSEN:
        vals = [r.get(a) for r in rows]
        nn = [v for v in vals if v is not None]
        typ = Counter(type(v).__name__ for v in nn)
        print(f"\n{a:<26} nicht-None {len(nn):>5}/{len(vals)}  {dict(typ)}")
        if nn and isinstance(nn[0], bool):
            print(f"    True={sum(1 for v in nn if v)}  False={sum(1 for v in nn if not v)}")
        elif nn and isinstance(nn[0], (int, float)):
            s = sorted(nn)
            print(f"    min={s[0]}  p25={s[len(s)//4]}  med={s[len(s)//2]}  "
                  f"p75={s[3*len(s)//4]}  max={s[-1]}  mean={sum(s)/len(s):.4f}")
        else:
            print("    ", Counter(map(str, nn)).most_common(5))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

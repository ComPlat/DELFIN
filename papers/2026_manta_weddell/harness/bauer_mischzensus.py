#!/usr/bin/env python3
"""bauer_mischzensus.py -- wie viele Systeme tragen Frames BEIDER Bauer?

Voraussetzung: `bauer_je_frame_klassifikation.py` lief auf dem Archiv.
NUR LESEN.

    /opt/delfin311/bin/python harness/bauer_mischzensus.py NAME [NAME..]
"""
from __future__ import annotations

# Paths of the paper's working tree: PAPER_WORKSPACE (default ~/agent_workspace) and PAPER_HOME
# (default ~) replace the absolute locations of the original runs (see papers/2026_manta_weddell/README.md).
def _paper_path(rel, workspace=False):
    import os as _os
    if workspace:
        base = _os.environ.get('PAPER_WORKSPACE') or _os.path.expanduser('~/agent_workspace')
    else:
        base = _os.environ.get('PAPER_HOME') or _os.path.expanduser('~')
    return _os.path.join(base, rel)


import json
import os
import sys
from collections import Counter

_WS = _paper_path("MANTA2", workspace=True)


def lade(name):
    return json.load(open(os.path.join(_WS, "results", f"bauer_frames_{name}.json")))


def main() -> int:
    for name in sys.argv[1:]:
        d = lade(name)
        k = Counter()
        fr = Counter()
        for rc, v in d.items():
            ff, n = v["ff_lab"], v["n"]
            klasse = "REIN_FF" if ff == n else ("REIN_LG" if ff == 0 else "GEMISCHT")
            k[klasse] += 1
            fr[klasse + "_frames"] += n
            if klasse == "GEMISCHT":
                fr["GEM_ff_frames"] += ff
                fr["GEM_lg_frames"] += n - ff
        N = sum(k.values())
        print(f"\n=== {name}   Systeme mit Frames: {N} ===")
        for kk in ("REIN_FF", "REIN_LG", "GEMISCHT"):
            print(f"  {kk:<10} {k[kk]:>6} Systeme ({100.0*k[kk]/max(1,N):5.2f} % von {N})"
                  f"   {fr[kk+'_frames']:>8} Frames"
                  f"   Median-Frames/System "
                  f"{sorted(v['n'] for rc, v in d.items() if (v['ff_lab']==v['n'] if kk=='REIN_FF' else (v['ff_lab']==0 if kk=='REIN_LG' else 0 < v['ff_lab'] < v['n'])))[max(0,k[kk]//2)] if k[kk] else 0}")
        if k["GEMISCHT"]:
            print(f"  in den GEMISCHTEN: {fr['GEM_ff_frames']} FF-Frames, "
                  f"{fr['GEM_lg_frames']} Legacy-Frames")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

#!/usr/bin/env python3
"""laeufe_je_pool.py -- alle Laeufe auf EINEM Pool, mit on/off-Flaggen, Archiv und Zeilen.

    /opt/delfin311/bin/python harness/laeufe_je_pool.py results/pool_full_1000.txt
NUR LESEN.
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


import glob
import json
import os
import sys

_R = _paper_path("MANTA2/results", workspace=True)


def main() -> int:
    ziel = sys.argv[1]
    out = []
    for p in sorted(glob.glob(os.path.join(_R, "axis_*.json"))):
        try:
            d = json.load(open(p))
        except Exception:
            continue
        if d.get("pool") != ziel:
            continue
        name = os.path.basename(p)[5:-5]
        arch = os.path.join(_R, "archive_" + name)
        na = len(os.listdir(arch)) if os.path.isdir(arch) else 0
        rp = os.path.join(_R, "rows_" + name + ".json")
        nr = len(json.load(open(rp))) if os.path.exists(rp) else 0
        env = {k: v for k, v in (d.get("env") or {}).items()
               if k.startswith("DELFIN")}
        out.append((nr, na, name, d.get("on"), d.get("off"), env,
                    os.path.getmtime(p)))
    out.sort(reverse=True)
    import time
    print(f"POOL {ziel}   {len(out)} Laeufe")
    print(f"{'rows':>6}{'archiv':>8}  {'lauf':<32}{'datum':<12} on / off / env")
    for nr, na, name, on, off, env, mt in out:
        print(f"{nr:>6}{na:>8}  {name:<32}"
              f"{time.strftime('%Y-%m-%d', time.localtime(mt)):<12}"
              f"on={on} off={off} env={env}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

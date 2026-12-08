#!/usr/bin/env python3
"""fullset_times_check.py -- 24.11.2026: are the build times of the full-set run usable for a runtime panel?

Per part (server manta_freeze2_srv, cluster manta_freeze2): entries with a time, status mix, ok entries without a
peak-memory record (would be build-cache hits in a loop run), quantiles of the wall time per status.
"""
import json
from pathlib import Path

import numpy as np

R = Path.home() / "agent_workspace/MANTA2/results"


def main():
    for run in ("manta_freeze2_srv", "manta_freeze2", "manta_frzdet_a_srv"):
        St = json.loads((R / f"build_{run}.json").read_text())
        T = json.loads((R / f"buildtime_{run}.json").read_text())
        Mm = json.loads((R / f"buildmem_{run}.json").read_text())
        print(f"== {run}: entries {len(St)}, times {len(T)}, mem {len(Mm)}; "
              f"ok without mem {sum(1 for rc, s in St.items() if s == 'ok' and rc not in Mm)}")
        for s in ("ok", "timeout", "empty", "oom"):
            v = np.array([float(T[rc]) for rc, x in St.items() if x == s and rc in T and T[rc] is not None])
            if len(v):
                q = np.percentile(v, [0, 5, 25, 50, 75, 95, 99, 100])
                print(f"  {s:8s} n={len(v):7d} " + " ".join(f"{x:.1f}" for x in q))
        mv = np.array([float(x) for x in Mm.values() if isinstance(x, (int, float))])
        print(f"  peak mem GB median {np.median(mv):.2f} max {mv.max():.2f}")


if __name__ == "__main__":
    main()

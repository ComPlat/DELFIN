#!/usr/bin/env python3
"""kappenlaeufe_suchen.py -- welche ARCHIVE wurden je mit gehobener Kappe gebaut?

Sucht alle results/axis_*.json, deren `on`/`config_flags` einen der drei Kappenschalter
traegt, und meldet Poolgroesse, Archivgroesse und Zeilenzahl der Augen-Auswertung.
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

_R = _paper_path("MANTA2/results", workspace=True)
SCHALTER = ("CHELATE_BACKBONE", "CHELATE_HEAVY_CAP", "MONO_REACH_18",
            "MONO_HEAVY_CAP", "CONFORMER_SEATING", "SEATING_HEAVY_CAP",
            "JOINT_DECLASH")


def main() -> int:
    treffer = []
    for p in sorted(glob.glob(os.path.join(_R, "axis_*.json"))):
        try:
            d = json.load(open(p))
        except Exception:
            continue
        name = os.path.basename(p)[5:-5]
        on = list(d.get("on") or [])
        env = d.get("env") or {}
        cfg = list(d.get("config_flags") or [])
        wo = []
        for s in SCHALTER:
            if any(s in x for x in on):
                wo.append("on:" + s)
            if any(s in k for k in env):
                wo.append("env:" + s)
        if not wo:
            continue
        arch = os.path.join(_R, "archive_" + name)
        na = len(os.listdir(arch)) if os.path.isdir(arch) else 0
        rp = os.path.join(_R, "rows_" + name + ".json")
        nr = 0
        if os.path.exists(rp):
            try:
                nr = len(json.load(open(rp)))
            except Exception:
                nr = -1
        treffer.append((nr, na, name, d.get("pool"), sorted(set(wo)),
                        {k: v for k, v in env.items() if any(s in k for s in SCHALTER)},
                        any("CONFORMER_SEATING" in x for x in cfg)))
    treffer.sort(reverse=True)
    print(f"{'rows':>6}{'archiv':>8}  {'lauf':<34}{'pool':<28} schalter")
    for nr, na, name, pool, wo, envs, in_champ in treffer:
        print(f"{nr:>6}{na:>8}  {name:<34}{str(pool):<28}{wo} {envs}"
              f"{'  [SEATING im Champion]' if in_champ else ''}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

#!/usr/bin/env python
"""Nightly-Klasse #353 Nr. 3: Cd MA2B2C2 -- je gebautem Frame: Etikett, Zahl der trans-Paare (>= 135 deg),
groesster D-M-D-Winkel.  Frage: ist das Frame mit 1 trans-Paar ein Prisma-Geschwister (TPR6) oder ein
verzerrtes Oktaeder?  Gebrauch: DELFIN_SRC=<baum> python harness/cd_oc6_probe.py [champion]"""

# Paths of the paper's working tree: PAPER_WORKSPACE (default ~/agent_workspace) and PAPER_HOME
# (default ~) replace the absolute locations of the original runs (see papers/2026_manta_weddell/README.md).
def _paper_path(rel, workspace=False):
    import os as _os
    if workspace:
        base = _os.environ.get('PAPER_WORKSPACE') or _os.path.expanduser('~/agent_workspace')
    else:
        base = _os.environ.get('PAPER_HOME') or _os.path.expanduser('~')
    return _os.path.join(base, rel)

import os, sys
sys.path.insert(0, os.environ.get("DELFIN_SRC", _paper_path("DELFIN_slowfix")))
sys.path.insert(0, os.path.join(os.environ.get("DELFIN_SRC", _paper_path("DELFIN_slowfix")), "tests"))
if len(sys.argv) > 1 and sys.argv[1] == "champion":
    from delfin.cli_manta import _apply_construction_env
    _apply_construction_env("champion")
import test_metal_isomer_determinism as T  # noqa: E402
res = T._isomers(T.CD_MA2B2C2)
print(f"{len(res)} Frames")
for xyz, lbl in res:
    m, donors = T._metal_and_donors(xyz, metal_symbols=("Cd",), top_k=6)
    angles = T._angles(m, donors)
    trans = [a for _s1, _s2, a in angles if a >= 135]
    print(f"  {lbl!s:40s} CN={len(donors)} trans={len(trans)} max_angle={max(a for _,_,a in angles):.1f}")

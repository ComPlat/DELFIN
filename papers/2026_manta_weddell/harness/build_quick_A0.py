#!/usr/bin/env python
"""Build + score the A0 QUICK half (OB/UFF 'CONVERT SMILES + UFF' baseline = the
construction-to-beat) cleanly, skipping the slow round-trip stage. Champion half
(rmsd_A0.csv) already exists; this produces rmsd_A0_quick.csv for per-class compare."""

# Paths of the paper's working tree: PAPER_WORKSPACE (default ~/agent_workspace) and PAPER_HOME
# (default ~) replace the absolute locations of the original runs (see papers/2026_manta_weddell/README.md).
def _paper_path(rel, workspace=False):
    import os as _os
    if workspace:
        base = _os.environ.get('PAPER_WORKSPACE') or _os.path.expanduser('~/agent_workspace')
    else:
        base = _os.environ.get('PAPER_HOME') or _os.path.expanduser('~')
    return _os.path.join(base, rel)

import sys
sys.path.insert(0, _paper_path("MANTA2/harness", workspace=True))
import loop
POOL=_paper_path("MANTA2/results/A0_classbalanced.txt", workspace=True)
ARC =_paper_path("MANTA2/results/archive_A0_quick", workspace=True)
b=loop.build(POOL, ARC, config="default", nmax=0, parallel=14, per_timeout=180)
print("quick build:", b, flush=True)
s=loop.score_ccdc(ARC, "A0_quick")
print("quick score:", {k:s[k] for k in ("n","p50","recall_2.0","recall_1.5")}, flush=True)
print("DONE_QUICK_A0", flush=True)

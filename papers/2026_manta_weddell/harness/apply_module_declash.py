"""Apply the SHIPPED module declash_frame (the integrated +/-60deg ring-spin) as a
post-pass to an emitted pool -> faithfully represents what _hapto_declash_filter
does on the final manifold. argv: <in_pool> <out_pool>"""

# Paths of the paper's working tree: PAPER_WORKSPACE (default ~/agent_workspace) and PAPER_HOME
# (default ~) replace the absolute locations of the original runs (see papers/2026_manta_weddell/README.md).
def _paper_path(rel, workspace=False):
    import os as _os
    if workspace:
        base = _os.environ.get('PAPER_WORKSPACE') or _os.path.expanduser('~/agent_workspace')
    else:
        base = _os.environ.get('PAPER_HOME') or _os.path.expanduser('~')
    return _os.path.join(base, rel)

import os, sys, glob
from pathlib import Path
import numpy as np
sys.path.insert(0, _paper_path("ComPlat/DELFIN"))
sys.path.insert(0, _paper_path("quality_framework/scripts", workspace=True))
from delfin.manta import hapto_declash as HD
import find_inter_ligand_clash as F
INP, OUT = sys.argv[1], sys.argv[2]
os.makedirs(OUT, exist_ok=True)
nmoved = 0; nframe = 0
for fp in sorted(glob.glob(f"{INP}/*.xyz")):
    rid = Path(fp).name[:-4]
    blocks = []
    for hdr, atoms in F.parse_multiframe_xyz(Path(fp)):
        nframe += 1
        syms = [a[0] for a in atoms]
        P = np.array([[a[1], a[2], a[3]] for a in atoms], float)
        Pn = np.asarray(HD.declash_frame(syms, P), float)
        if not np.allclose(Pn, P, atol=1e-7):
            nmoved += 1
        blocks.append((hdr, syms, Pn))
    with open(f"{OUT}/{rid}.xyz", "w") as fh:
        for hdr, syms, Pn in blocks:
            fh.write(f"{len(syms)}\n{hdr}\n")
            for i in range(len(syms)):
                fh.write(f"{syms[i]} {Pn[i][0]:.6f} {Pn[i][1]:.6f} {Pn[i][2]:.6f}\n")
print(f"module declash: {nmoved}/{nframe} frames moved; wrote {len(glob.glob(OUT+'/*.xyz'))} files")

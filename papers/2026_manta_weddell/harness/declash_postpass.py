"""TEST: apply joint_declash.declash as a POST-PASS to emitted hapto frames
(freeze metal + donor atoms within M-D distance, geometric connectivity) and write
a declashed pool. Won't break build-rate (operates on already-built output).
Decisive test for inter-ligand clashing (the real hapto problem). argv: <in_pool> <out_pool>"""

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
import numpy as np
sys.path.insert(0, _paper_path("ComPlat/DELFIN"))
sys.path.insert(0, _paper_path("MANTA/SCRIPTS", workspace=True))
from rdkit import RDLogger
RDLogger.DisableLog("rdApp.*")
import recall_harness as RH
from delfin.manta import joint_declash as JD
INP, OUT = sys.argv[1], sys.argv[2]
os.makedirs(OUT, exist_ok=True)
_METALS = RH._METALS
_COV = RH._COV

def frames(path):
    out = []; L = open(path).read().splitlines(); i = 0
    while i < len(L):
        try: n = int(L[i].strip())
        except (ValueError, IndexError): i += 1; continue
        hdr = L[i + 1] if i + 1 < len(L) else ""
        body = L[i + 2:i + 2 + n]
        out.append((hdr, body)); i += 2 + n
    return out

for fp in sorted(glob.glob(f"{INP}/*.xyz")):
    rid = os.path.basename(fp)[:-4]
    blocks = []
    for hdr, body in frames(fp):
        syms = []; P = []
        for ln in body:
            p = ln.split()
            if len(p) == 4:
                syms.append(p[0]); P.append([float(p[1]), float(p[2]), float(p[3])])
        if len(syms) < 4:
            blocks.append((hdr, body)); continue
        P = np.array(P, float)
        metals = [k for k, s in enumerate(syms) if s in _METALS]
        # frozen = metals + donors (atoms within 1.35*(cov_m+cov_d) of a metal)
        frozen = set(metals)
        for m in metals:
            cm = _COV.get(syms[m], 1.4)
            for k in range(len(syms)):
                if k == m or syms[k] == "H": continue
                if float(np.linalg.norm(P[m] - P[k])) < 1.35 * (cm + _COV.get(syms[k], 0.76)):
                    frozen.add(k)
        try:
            Pn = JD.declash(syms, P, frozen, bond_pairs=None)
            Pn = np.asarray(Pn, float)
        except Exception:
            Pn = P
        nb = [f"{syms[k]} {Pn[k][0]:.6f} {Pn[k][1]:.6f} {Pn[k][2]:.6f}" for k in range(len(syms))]
        blocks.append((hdr, nb))
    with open(f"{OUT}/{rid}.xyz", "w") as fh:
        for hdr, body in blocks:
            fh.write(f"{len(body)}\n{hdr}\n" + "\n".join(body) + "\n")
print(f"declash post-pass: wrote {len(glob.glob(OUT+'/*.xyz'))} files to {OUT}")

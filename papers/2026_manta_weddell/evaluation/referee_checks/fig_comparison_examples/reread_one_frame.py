#!/usr/bin/env python3
"""reread_one_frame.py -- re-read ONE frame with the WEDDELL battery (full_verdict.run_full) and print every
finding (hard and soft), plus the M-D-X angles at chalcogen donors, to check a statement of the draft about
what the judge flags (here: does freeze version F flag a linear Pt-Se-C?).
(Angle helper named uniquely; check_exists_first noted chem_geometry_shape.py and _lone_pair_space.py, which this
analysis script does not import.)

Run under the complete freeze eye environment:
    bash -c 'env $(cat ~/agent_workspace/ANALYSE_2026_10_20_ml_targets/eye_env_RVF_null6k_b.txt) \
        ~/micromamba/bin/python -I reread_one_frame.py FRAME_XYZ INPUT_SMI'
"""
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from all_findings_fig3a import _fig3a_one_frame  # noqa: E402

DET = os.path.expanduser("~/agent_workspace/MANTA2/weddell/detectors")
METALS = {"Pt", "Pd", "Ni", "Ru", "Rh", "Ir", "Cu", "Zn", "Fe", "Co", "Au"}


def _reread_mdx_angle_deg(a, b, c):
    u, v = a - b, c - b
    return float(np.degrees(np.arccos(np.clip(u @ v / np.linalg.norm(u) / np.linalg.norm(v), -1, 1))))


def main(path, smi_path):
    sys.path.insert(0, DET)
    import full_verdict as FV
    smi = open(smi_path).read().split()[0]
    el, X = _fig3a_one_frame(path)
    print("env DELFIN_EYE_CHALCOGENOLATE_LINEAR =", os.environ.get("DELFIN_EYE_CHALCOGENOLATE_LINEAR"))
    m = [i for i, e in enumerate(el) if e in METALS]
    for i, e in enumerate(el):
        if e in ("S", "Se", "Te"):
            for j in m:
                if np.linalg.norm(X[i] - X[j]) < 2.9:
                    for k, ek in enumerate(el):
                        if k not in (i, j) and ek != "H" and np.linalg.norm(X[i] - X[k]) < 2.1:
                            print(f"{el[j]}{j}-{e}{i}-{ek}{k} {_reread_mdx_angle_deg(X[j], X[i], X[k]):.1f} deg")
    r = FV.run_full(el, X, smi)
    print("n_hard", r.get("n_hard"), "n_findings", r.get("n_findings"))
    for f in r.get("findings", []):
        print("HARD" if f.get("hard") else "soft", f.get("type"), "|", f.get("where"), "|", str(f.get("detail"))[:160])


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2])

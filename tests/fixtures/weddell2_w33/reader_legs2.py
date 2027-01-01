"""Reader legs through judge_xyz: OFF shows today's flip, ON must be invariant.

PYTHONPATH=. python tests/fixtures/weddell2_w33/reader_legs2.py            # OFF
WEDDELL2_INVARIANT=1 PYTHONPATH=. python tests/fixtures/weddell2_w33/reader_legs2.py  # ON
"""
import os

import numpy as np

from delfin.common.weddell_judge import judge_xyz
from delfin.weddell.bench.invariance import _frame_records, hard_verdict, finding_types

SYMS = ["C", "C", "O", "H", "H", "H", "H", "H", "H"]
XYZ = [
    [0.0, 0.0, 0.0],
    [1.9, 0.0, 0.0],
    [2.4, 1.1, 0.0],
    [0.0, 1.1, 0.0],
    [-1.1, 0.0, 0.0],
    [2.4, -1.1, 0.0],
    [1.9, 0.0, 1.1],
    [2.4, 1.1, 1.1],
    [2.9, 1.1, -1.1],
]
SMILES = "CCO"


def frame_text(syms, xyz):
    lines = [str(len(syms)), "constructed ethanol"]
    for s, (x, y, z) in zip(syms, xyz):
                                lines.append(f"{s} {x:.6f} {y:.6f} {z:.6f}")
    return "\n".join(lines) + "\n"


base = judge_xyz(frame_text(SYMS, XYZ), smiles=SMILES, mode="full")
base_hard, base_types = hard_verdict(base), finding_types(base)
rng = np.random.RandomState(0)
results = []
for seed in range(8):
    perm = rng.permutation(len(SYMS))
    s2 = [SYMS[i] for i in perm]
    xyz2 = [XYZ[i] for i in perm]
    rec = judge_xyz(frame_text(s2, xyz2), smiles=SMILES, mode="full")
    results.append((hard_verdict(rec), tuple(finding_types(rec))))
print("WEDDELL2_INVARIANT =", os.environ.get("WEDDELL2_INVARIANT", "0"))
print("base  n_hard =", base_hard, "types =", base_types)
for seed, (nh, types) in enumerate(results):
    print(f"perm {seed}: n_hard={nh} types={list(types)}")
verdicts = {(nh, types) for nh, types in results}
print("permuted verdicts identical to one another:", len(verdicts) == 1)

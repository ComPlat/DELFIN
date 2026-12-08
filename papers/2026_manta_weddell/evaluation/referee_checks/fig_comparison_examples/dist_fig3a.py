#!/usr/bin/env python3
"""dist_fig3a.py -- pairwise distances among given atoms of one frame file (and to the metal), to check by hand
what a finding of Fig. 3a means geometrically.

usage: dist_fig3a.py FRAME_XYZ ATOM [ATOM ...]
"""
import itertools
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from all_findings_fig3a import _fig3a_one_frame  # noqa: E402

METALS = {"Ru", "Rh", "Ir", "Os", "Pt", "Pd", "Fe", "Co", "Ni", "Cu", "Zn", "Re", "Mn"}


def main(path, atoms):
    el, X = _fig3a_one_frame(path)
    m = [i for i, e in enumerate(el) if e in METALS]
    for a, b in itertools.combinations(atoms, 2):
        print(f"{el[a]}{a}-{el[b]}{b} {np.linalg.norm(X[a] - X[b]):.2f} A")
    for a in atoms:
        for j in m:
            print(f"{el[a]}{a}-{el[j]}{j} {np.linalg.norm(X[a] - X[j]):.2f} A")


if __name__ == "__main__":
    main(sys.argv[1], [int(x) for x in sys.argv[2:]])

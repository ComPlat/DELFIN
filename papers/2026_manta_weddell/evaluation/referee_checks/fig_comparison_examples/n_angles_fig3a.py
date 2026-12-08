#!/usr/bin/env python3
"""n_angles_fig3a.py -- bond angles at every nitrogen of the four frames of a Fig. 3a candidate folder
(neighbours by covalent radii x 1.25, metal included), to check by hand what the judge reports for N centres.

usage: n_angles_fig3a.py CAND_DIR
"""
import itertools
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from all_findings_fig3a import TOOLS, _fig3a_one_frame  # noqa: E402

COVR = {"H": 0.31, "C": 0.76, "N": 0.71, "O": 0.66, "Cl": 1.02, "S": 1.05, "P": 1.07, "Ru": 1.46, "Rh": 1.42,
        "Pt": 1.36, "Pd": 1.39, "Ir": 1.41, "Br": 1.20}


def main(cdir):
    for t in TOOLS:
        el, X = _fig3a_one_frame(os.path.join(cdir, f"{t}.xyz"))
        print(t)
        for i, e in enumerate(el):
            if e != "N":
                continue
            nb = [j for j in range(len(el)) if j != i and
                  np.linalg.norm(X[j] - X[i]) < 1.25 * (COVR.get(e, 0.8) + COVR.get(el[j], 0.8))]
            angs = []
            for a, b in itertools.combinations(nb, 2):
                u, v = X[a] - X[i], X[b] - X[i]
                ang = np.degrees(np.arccos(np.clip(u @ v / np.linalg.norm(u) / np.linalg.norm(v), -1, 1)))
                angs.append(f"{el[a]}{a}-N{i}-{el[b]}{b} {ang:.0f}")
            print(f"   N{i}: neighbours {[el[j] + str(j) for j in nb]}; " + "; ".join(angs))


if __name__ == "__main__":
    main(sys.argv[1])

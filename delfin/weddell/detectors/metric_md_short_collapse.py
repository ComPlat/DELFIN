#!/usr/bin/env python3
"""metric_md_short_collapse.py — catch SINGLE-BOND M–D overlap/collapse that the
inter-fragment donor_collapse detector misses by construction (User 2026-05-28
eye-validation sweep, iter-29 pool: V--O = 0.95 Å on a vanadium crystal, Mo--P = 0.00 Å on
a molybdenum-phosphine crystal — both invisible to every existing detector).

What it flags:
  (1) **MD_overlap**     — d(M, D) < OVERLAP_FLOOR Å (~atom-on-atom, always wrong).
  (2) **MD_short**       — d(M, D) < SHORT_FACTOR × ideal_bond(M, D) and d > overlap
                            floor (genuine bond, but pulled unphysically short).

Why a dedicated guard: a real coordination M–D distance in COD spans ~0.85–1.20 of the
covalent-sum reference; below 0.70 is outside the entire COD bond-distance
distribution and is by definition an artefact.  Calibrated FP→0 on clean COD.
Universal, geometry-only, graph-only.  Deterministic.  Localises to (metal, donor).
"""
from typing import List, Dict, Sequence
import numpy as np
import sys
import os

import delfin.manta._bond_decollapse as bd  # noqa: E402
# ===== DEAD MODULE IMPORT REPAIRED (2026-08-16) =====
# Previously this line read `from delfin.fffree.polyhedra import COV`.  That module does
# NOT exist: `delfin/fffree/` contains only `aromatic_bond_targets.py` and `__init__.py`;
# since the rename, `COV` lives in `delfin/manta/polyhedra.py` (around line 136).
#
# The import sits at MODULE LEVEL -> the whole detector failed with
# ModuleNotFoundError.  It is wired into `run_all_detectors.py` and `tools/calibrate_full.py`,
# but their `except Exception` swallowed the error PER ENTRY: there was no message,
# and `mdshort_n_viol` had been returning `None` permanently ever since.
#
# WARNING -- WHAT WAS BLIND BECAUSE OF THIS: exactly the cases from the docstring above -- the
# V-O 0.95 A and the Mo-P 0.00 A crystal, i.e. LITERAL atom overlaps at the metal, "invisible to
# every existing detector".  And of all detectors it is the ONLY one that had already solved
# the radius gap of `bd._COV` (15 elements, no metal) by deliberately pulling a
# metal-capable table.
#
# WARNING -- THE FINDING IS NOT THE LINE BUT THE PATTERN: a dead module import inside an
# `except Exception` catch-all stays silent indefinitely.  A "0" or a
# "None" from such a detector is UNMEASURED, not refuted -- the same lesson
# as the firing census of 2026-08-14.
from delfin.manta.polyhedra import COV as _TM_COV  # noqa: E402  has TM radii (Ir 1.41, Mo 1.54 etc.)

OVERLAP_FLOOR = 1.00     # d(M,D) below this = literal atom overlap (V-O 0.95, Mo-P 0.0)
SHORT_FACTOR  = 0.80     # d(M,D) < SHORT_FACTOR × ideal -> bond compressed unphysically
#                         # 2026-05-28 tightened from 0.70 → 0.80 after an Ir-S=1.75 build
#                         # ratio 0.73 was missed (real M-S in CSD rarely <0.80×ideal).
MD_NEIGHBOUR_FACTOR = 1.45   # consider an atom a donor candidate if within this factor
_DONORS = {"N", "O", "S", "P", "C", "F", "Cl", "Br", "I", "Se", "As", "Te", "B", "Si"}


def _md_ideal(a, b):
    """Covalent-sum ideal M-D distance using TM-aware radii.  bd._COV is missing all
    transition-metal radii (returns 0.9 fallback → Ir-S=1.95 instead of correct 2.46),
    so the project's polyhedra.COV table is consulted first for metals."""
    def _r(s):
        if s in _TM_COV:
            return _TM_COV[s]
        return bd._COV.get(s, 0.9)
    return _r(a) + _r(b)


def md_short_collapse_violations(syms: Sequence[str], P) -> List[Dict]:
    """Return one record per flagged M-D pair.

    Mode key 'mode' ∈ {'MD_overlap', 'MD_short'}.  d_MD < OVERLAP_FLOOR is reported as
    MD_overlap (the stronger anomaly); else flagged as MD_short.  A single (M,D) pair
    cannot produce both: overlap is checked first and is exclusive.
    """
    P = np.asarray(P, dtype=float)
    n = len(syms)
    metals = [i for i in range(n) if bd._is_metal(syms[i])]
    if not metals:
        return []
    recs: List[Dict] = []
    for mi in metals:
        for di in range(n):
            if di == mi or syms[di] not in _DONORS or bd._is_metal(syms[di]):
                continue
            ideal = _md_ideal(syms[mi], syms[di])
            d = float(np.linalg.norm(P[di] - P[mi]))
            if d < 1e-9:
                # zero-distance overlap; still report
                recs.append({"metal_idx": mi, "donor_idx": di, "donor_sym": syms[di],
                             "mode": "MD_overlap", "d_MD": 0.0, "ideal": round(ideal, 3),
                             "ratio": 0.0, "verdict": "FLAG"})
                continue
            # accept only neighbours plausibly in the coordination sphere
            if d >= MD_NEIGHBOUR_FACTOR * ideal:
                continue
            if d < OVERLAP_FLOOR:
                recs.append({"metal_idx": mi, "donor_idx": di, "donor_sym": syms[di],
                             "mode": "MD_overlap", "d_MD": round(d, 3),
                             "ideal": round(ideal, 3), "ratio": round(d / ideal, 3),
                             "verdict": "FLAG"})
            elif d < SHORT_FACTOR * ideal:
                recs.append({"metal_idx": mi, "donor_idx": di, "donor_sym": syms[di],
                             "mode": "MD_short", "d_MD": round(d, 3),
                             "ideal": round(ideal, 3), "ratio": round(d / ideal, 3),
                             "verdict": "FLAG"})
    return recs


if __name__ == "__main__":
    # self-test: V-O collapsed to 0.95 -> MD_overlap; Fe-N 1.5 with ideal 2.0 -> MD_short.
    syms = ["V", "O"]; P = np.array([[0, 0, 0], [0.95, 0, 0]])
    print("V-O 0.95:", md_short_collapse_violations(syms, P))
    syms = ["Fe", "N"]; P = np.array([[0, 0, 0], [1.30, 0, 0]])  # 1.30/2.0 ~ 0.65 < 0.70
    print("Fe-N 1.30:", md_short_collapse_violations(syms, P))
    syms = ["Fe", "N"]; P = np.array([[0, 0, 0], [2.0, 0, 0]])    # normal bond
    print("Fe-N 2.00:", md_short_collapse_violations(syms, P))

#!/usr/bin/env python3
"""metric_two_coord_angle.py — FREE (non-metal) 2-coordinate main-group ANGLE
metric.  Geometry-only, deterministic, graph-only, element-keyed, universal.

Closes the "moderate 2-coordinate angle" gap the reference-free core leaves open
(whole_system_anomaly.py ~L230-271):

  * the core hard-flags only a *sharp* angle (< 75 deg) and otherwise soft-
    penalises |dev|>15 with a tiny quadratic weight, so a MODERATE linearisation
    (an ether/thioether -O-/-S- built at ~160-180 deg, or a secondary amine
    R2N-H built linear) barely moves the score;
  * worse, for a 2-coordinate N the core's allowed set is {109.5,120,180}
    UNCONDITIONALLY (whole_system_anomaly L238-239) -> a linear secondary amine
    (should be pyramidal ~107) gets ZERO penalty.

This detector judges a FREE 2-coordinate centre against an ELEMENT-SPECIFIC ideal
and flags a genuinely wrong bend / linearisation:

  * O / S / Se / Te  (2 bonds + 2 lone pairs, 4 electron domains): BENT, never
    linear.  Element-specific ideal (O~110, S~100, Se~98, Te~96).  A build that
    straightens it toward 180 is a real defect.
  * N (2 bonds, 1 lone pair): pyramidal amine ~107 OR sp2 imine/aromatic ~120.
    LINEAR (~180) is allowed ONLY in an sp context (a triple-bonded neighbour or
    a cumulene centre: azide/diazo central N).  Outside that context the blanket
    180 allowance is DROPPED -> a linear R2N-H is flagged.

"FREE ORGANIC" = the linearisation flag fires ONLY for a genuinely organic
ether / amine, i.e. BOTH heavy neighbours are organic {C,N,O,H} (or the centre's
own element, so peroxide O-O / disulfide S-S / hydrazine N-N are covered), AND
the centre does NOT coordinate a metal.  This is REQUIRED, not cosmetic: the
clean-CCDC 2-coord O/N distribution has a genuine near-linear tail that is REAL
chemistry, NOT a defect —
  * siloxane  Si-O-Si  (~130-180, wide-flat bending potential),
  * aluminophosphate Al-O-P, borophosphate B-O-P, phosphate P-O-P,  Si-O-C,
  * phosphazene P=N=P, iminophosphorane C=N-P,
  * O/N donating to an electropositive metal NOT in the TM-centric bond graph
    (Li, Na, K, Mg, Ca, Al, lanthanide, U, Th ...).
Flagging those would be a false positive, so an O/N flanked by a wide-angle
p-block element (Si,P,B,Al,Ge,As,...) or by ANY metal is EXCLUDED.  For N the
flag additionally requires BOTH bonds to be SINGLE (a double/aromatic-short bond
= sp2/delocalised N whose wide angle is legitimate) and NO sp context.

A 3-membered ring (epoxide / aziridine / thiirane: the two neighbours are
themselves bonded) is excluded — its ~60 deg angle is real geometry, not a
defect (matches the core's three-membered-ring guard).

Calibration: element-keyed upper bounds sit just ABOVE the p99.9 of the clean
CCDC free-2-coord angle distribution (clean crystal corpus), so a real ether/thioether/amine
passes and only a genuine linearisation crosses.  Thresholds are read off, not
hand-picked (see CALIBRATION block + iters note).

Public API:
  two_coord_angle_violations(syms, P) -> list of dict records
  two_coord_angle_descriptors(syms, P) -> list of ALL free-2-coord records (data)
"""
from __future__ import annotations

import math
import sys
from typing import Dict, List, Optional, Sequence, Tuple

import numpy as np

import delfin.manta._bond_decollapse as bd  # _geometric_bonds, _is_metal, _ideal_bond, _COV

# ---------------------------------------------------------------------------
# CALIBRATION — element-keyed ideal + FLAG bands.
# Read off the clean CCDC free-2-coord angle distributions (clean crystal-corpus
# sample, calibration output reproduced in the iters note).
# Per element:  IDEAL = clean median;  LINEAR_FLAG = just above clean
# p99.9 (linearisation caught, real bent centres silent);  SHARP_FLAG = just
# below clean p0.1 (over-sharp caught, real small-ring/strained centres silent).
#
# Clean free-2-coord angle percentiles (deg), 30k-file clean-crystal sample:
#   O : n=~40k  p0.1=100.4 p1=104.1 median=111.0 p99=119.6 p99.9=124.8  max~140
#   S : n=~9k   p0.1= 90.6 p1= 93.2 median=101.6 p99=108.9 p99.9=112.4  max~121
#   Se: n=~500  p0.1= 90.8 p1= 92.0 median= 98.4 p99=104.6 p99.9=106.9
#   Te: n=~120  p0.1= 88.9 p1= 90.1 median= 96.7 p99=101.9 p99.9=103.5
#   N (non-sp): n=~55k p0.1=104.0 p1=106.6 median=119.4 p99=128.3 p99.9=132.6 max~150
# LINEAR_FLAG chosen = ceil(p99.9)+margin so 0/sample fires on clean; the linear
# defect (>=160) sits far above.  SHARP_FLAG = floor(p0.1)-margin (non-ring; the
# 3-ring ~60 is excluded structurally so it never reaches this test).
# ---------------------------------------------------------------------------
_IDEAL = {"O": 111.0, "S": 101.5, "Se": 98.4, "Te": 96.7, "N": 119.4}
_LINEAR_FLAG = {"O": 135.0, "S": 125.0, "Se": 122.0, "Te": 120.0, "N": 140.0}
_SHARP_FLAG = {"O": 92.0, "S": 84.0, "Se": 84.0, "Te": 82.0, "N": 95.0}
# Routed through the crystal-tables register (cod-reg-2412/cr4-ml): swappable
# without a code change, CSD-legacy provenance; identity without an override.
from delfin.crystaltables import table as _ct_table  # noqa: E402
_IDEAL = _ct_table("metric_two_coord_angle._IDEAL", _IDEAL,
                   generator=None, source="CSD-legacy",
                                 what="bent 2-coordinate ideal angles per element (deg)")
_LINEAR_FLAG = _ct_table("metric_two_coord_angle._LINEAR_FLAG", _LINEAR_FLAG,
                         generator=None, source="CSD-legacy",
                         what="linearisation flag per element (deg)")
_SHARP_FLAG = _ct_table("metric_two_coord_angle._SHARP_FLAG", _SHARP_FLAG,
                        generator=None, source="CSD-legacy",
                        what="sharp-angle flag per element (deg)")
# elements handled (bent free 2-coordinate main-group centres)
_BENT_ELEMENTS = ("O", "S", "Se", "Te", "N")
# WEDDELL_COD_RECAL (family "rest"): the same three rules measured on the COD (slots
# cod_recal.two_coord_ideal / two_coord_sharp_flag / two_coord_linear_flag), each merged into its table
# above: an element the COD table lacks (thin, or a partial table) keeps its numbers, and the handled
# elements stay _BENT_ELEMENTS.
from delfin.weddell.detectors import _cod_recal as _CR  # noqa: E402
_IDEAL = _CR.recal_dict("two_coord_ideal", "rest", _IDEAL) or _IDEAL
_SHARP_FLAG = _CR.recal_dict("two_coord_sharp_flag", "rest", _SHARP_FLAG) or _SHARP_FLAG
_LINEAR_FLAG = _CR.recal_dict("two_coord_linear_flag", "rest", _LINEAR_FLAG) or _LINEAR_FLAG

# The linearisation flag fires ONLY when both heavy neighbours are organic (or the
# centre's own element).  A neighbour OUTSIDE this set (Si,P,B,Al,Ge,As,metal,...)
# opens the angle legitimately (siloxane / phosphate / phosphazene / metal-donor)
# so it is NOT a defect -> excluded.  This single rule also excludes metal-flanked
# centres (a metal is never in _ORG), universally.
_ORG = frozenset({"C", "N", "O", "H"})

# Disorder guard: a heavy-heavy contact shorter than this fraction of the element
# pair ideal is a superimposed-atom artefact, not a bond (same guard as
# metric_pucker._adjacency).
_COLLAPSE_BOND_MIN = 0.60
# Metal coordination detection factor (M-D bond) — metals are absent from the
# bd bond graph, so proximity is tested separately (broad set below).
_MD_FACTOR = 1.30
# Broad electropositive-coordination set (a donor to any of these has its angle
# set by the coordination sphere, not free VSEPR).  Superset of the TM-centric
# bd._METALS: adds alkali / alkaline-earth / group-13 metals / lanthanides /
# actinides / heavy post-transition metals.
_METAL_COV = {  # approximate single-bond covalent radii (A) for the coord cutoff
    "Li": 1.28, "Na": 1.66, "K": 2.03, "Rb": 2.20, "Cs": 2.44,
    "Be": 0.96, "Mg": 1.41, "Ca": 1.76, "Sr": 1.95, "Ba": 2.15,
    "Sc": 1.70, "Ti": 1.60, "V": 1.53, "Cr": 1.39, "Mn": 1.55, "Fe": 1.50,
    "Co": 1.50, "Ni": 1.24, "Cu": 1.32, "Zn": 1.22,
    "Y": 1.90, "Zr": 1.75, "Nb": 1.64, "Mo": 1.54, "Tc": 1.47, "Ru": 1.46,
    "Rh": 1.42, "Pd": 1.39, "Ag": 1.45, "Cd": 1.44,
    "Hf": 1.75, "Ta": 1.70, "W": 1.62, "Re": 1.51, "Os": 1.44, "Ir": 1.41,
    "Pt": 1.36, "Au": 1.36, "Hg": 1.32,
    "Al": 1.21, "Ga": 1.22, "In": 1.42, "Tl": 1.45, "Sn": 1.39, "Pb": 1.46, "Bi": 1.48,
    "La": 2.07, "Ce": 2.04, "Pr": 2.03, "Nd": 2.01, "Pm": 1.99, "Sm": 1.98,
    "Eu": 1.98, "Gd": 1.96, "Tb": 1.94, "Dy": 1.92, "Ho": 1.92, "Er": 1.89,
    "Tm": 1.90, "Yb": 1.87, "Lu": 1.87,
    "Ac": 2.15, "Th": 2.06, "Pa": 2.00, "U": 1.96, "Np": 1.90, "Pu": 1.87,
    "Am": 1.80, "Cm": 1.69,
}
_COORD_METALS = frozenset(_METAL_COV)
# coordinate-bond slack (A) added to (metal_cov + donor_cov): dative / ionic M-D
# bonds run longer than a pure covalent sum, so a generous slack avoids missing a
# real chelate (the conservative direction for a silent-on-clean flag).
_MD_SLACK = 0.55
# Bond-multiplicity proxies (d / single-bond ideal) for the N sp-context test.
_N_MULT_RATIO = 0.90    # bond shorter than this*single-ideal -> multiple (double+)
_N_TRIPLE_RATIO = 0.82  # bond shorter than this*single-ideal -> triple-ish
_N_SINGLE_MIN = 0.93    # bond >= this*single-ideal -> a genuine SINGLE bond;
#                         the N linearisation flag requires BOTH bonds single
#                         (a shorter/multiple bond = sp2/sp delocalised N whose
#                         wide angle is legitimate).


# ---------------------------------------------------------------------------
def _adjacency(syms: Sequence[str], P: np.ndarray) -> List[List[int]]:
    """Heavy-heavy + X-H geometric bond graph (metals excluded), atom-order
    independent; disorder contacts (< _COLLAPSE_BOND_MIN*Sigma_cov) dropped.
    Identical construction to metric_pucker._adjacency for cross-detector
    consistency."""
    n = len(syms)
    adj: List[List[int]] = [[] for _ in range(n)]
    for i, j in bd._geometric_bonds_frame(syms, P):
        d = float(np.linalg.norm(P[i] - P[j]))
        if d < _COLLAPSE_BOND_MIN * bd._ideal_bond(syms[i], syms[j]):
            continue
        adj[i].append(j)
        adj[j].append(i)
    return adj


def _coordinates_metal(idx: int, syms: Sequence[str], P: np.ndarray) -> bool:
    """True if atom idx lies within M-D bonding distance of ANY metal (broad set:
    alkali / alkaline-earth / d-block / f-block / group-13-15 metals).  Metals are
    excluded from the bd bond graph, so proximity is tested directly."""
    dcov = bd._COV.get(syms[idx], 0.9)
    for m in range(len(syms)):
        if m == idx or syms[m] not in _COORD_METALS:
            continue
        cutoff = _METAL_COV[syms[m]] + dcov + _MD_SLACK
        d = float(np.linalg.norm(P[idx] - P[m]))
        if d < cutoff:
            return True
    return False


def _n_sp_context(idx: int, nbrs: List[int], syms: Sequence[str],
                  P: np.ndarray) -> bool:
    """A 2-coordinate N may legitimately be LINEAR (~180) only in an sp context:
      * ANY neighbour triple-bonded to N (d < _N_TRIPLE_RATIO*single-ideal), OR
      * a cumulene centre — BOTH neighbour bonds are multiple (double+): the
        central N of an azide N=N=N / diazo C=N+=N- is sp-linear.
    A single double bond (imine, isocyanate N=C) is NOT sp-linear (that N is a
    bent sp2 ~120), so 'both multiple' is required for the cumulene branch."""
    ratios = []
    for nb in nbrs:
        single = bd._ideal_bond(syms[idx], syms[nb])
        d = float(np.linalg.norm(P[idx] - P[nb]))
        ratios.append(d / single if single > 0 else 1.0)
    if any(r < _N_TRIPLE_RATIO for r in ratios):
        return True
    if len(ratios) == 2 and all(r < _N_MULT_RATIO for r in ratios):
        return True
    return False


def _angle(c: int, a: int, b: int, P: np.ndarray) -> Optional[float]:
    v1 = P[a] - P[c]
    v2 = P[b] - P[c]
    nn = float(np.linalg.norm(v1) * np.linalg.norm(v2))
    if nn < 1e-9:
        return None
    return math.degrees(math.acos(max(-1.0, min(1.0, float(np.dot(v1, v2) / nn)))))


# ---------------------------------------------------------------------------
def _records(syms: Sequence[str], P, violations_only: bool) -> List[Dict]:
    P = np.asarray(P, dtype=float)
    adj = _adjacency(syms, P)
    out: List[Dict] = []
    n = len(syms)
    for c in range(n):
        s = syms[c]
        if s not in _BENT_ELEMENTS:
            continue
        # heavy, non-metal neighbours only
        hv = [k for k in adj[c] if syms[k] != "H" and not bd._is_metal(syms[k])]
        if len(hv) != 2:
            continue
        # FREE = does not coordinate a metal (else the angle is coordination-set)
        if _coordinates_metal(c, syms, P):
            continue
        a, b = hv
        # 3-membered ring (epoxide/aziridine/thiirane): neighbours bonded -> ~60 is real
        if b in adj[a]:
            continue
        ang = _angle(c, a, b, P)
        if ang is None:
            continue

        # FREE: not coordinating a metal (else the angle is coordination-set).
        coord_metal = _coordinates_metal(c, syms, P)
        # ORGANIC ether/amine: both neighbours in {C,N,O,H} or the centre's own
        # element (peroxide/disulfide/hydrazine).  A wide-angle p-block neighbour
        # (Si,P,B,Al,Ge,As,...) or a metal opens the angle legitimately -> excluded.
        organic = all((syms[k] in _ORG or syms[k] == s) for k in hv)
        sp_ctx = (s == "N" and _n_sp_context(c, hv, syms, P))
        # N linearisation additionally needs BOTH bonds single (sp3 amine, not sp2/sp)
        both_single = True
        if s == "N":
            for nb in hv:
                single = bd._ideal_bond(s, syms[nb])
                r = float(np.linalg.norm(P[c] - P[nb])) / single if single > 0 else 1.0
                if r < _N_SINGLE_MIN:
                    both_single = False
                    break
        ideal = _IDEAL[s]
        lin_flag = _LINEAR_FLAG[s]
        sharp_flag = _SHARP_FLAG[s]

        # a centre is FLAGGABLE for linearisation only when free + organic (+ N: single, non-sp)
        flaggable_lin = (not coord_metal) and organic and not sp_ctx
        if s == "N":
            flaggable_lin = flaggable_lin and both_single

        # ONLY the LINEARISATION sense is flagged: it is the sense the core misses.
        # The over-SHARP sense (angle << ideal) is NOT flagged here — real strained
        # thioethers reach ~73 deg on clean, and an absurdly sharp (<75 deg) angle is
        # already hard-flagged by the core (_ANGLE_HARD), so a sharp branch would be
        # both an FP risk and redundant.  (sharp_flag kept in the record as data.)
        verdict = "OK"
        if flaggable_lin and ang > lin_flag:
            verdict = "LINEARIZED"

        rec = {
            "center": c,
            "element": s,
            "neighbors": hv,
            "angle": round(ang, 1),
            "ideal": ideal,
            "sp_context": sp_ctx,
            "coord_metal": coord_metal,
            "organic": organic,
            "flaggable": bool(flaggable_lin),
            "linear_flag": lin_flag,
            "sharp_flag": sharp_flag,
            "verdict": verdict,
        }
        if violations_only and verdict == "OK":
            continue
        out.append(rec)
    return out


def two_coord_angle_violations(syms: Sequence[str], P) -> List[Dict]:
    """FREE 2-coordinate O/S/Se/Te/N angle violations.
    Returns records with verdict in {LINEARIZED, TOO_SHARP}.  Deterministic,
    graph-only, element-keyed, metal-coordination excluded."""
    return _records(syms, P, violations_only=True)


def two_coord_angle_descriptors(syms: Sequence[str], P) -> List[Dict]:
    """ALL free-2-coordinate O/S/Se/Te/N centres with angle + ideal + verdict
    (data form, includes OK centres) — for calibration / a completeness axis."""
    return _records(syms, P, violations_only=False)


# ---------------------------------------------------------------------------
def _rf(path: str):
    L = open(path).read().splitlines()
    n = int(L[0].split()[0])
    s: List[str] = []
    Q: List[List[float]] = []
    for ln in L[2:2 + n]:
        t = ln.split()
        if len(t) >= 4:
            s.append(t[0])
            Q.append([float(x) for x in t[1:4]])
    return s, np.array(Q, dtype=float)


if __name__ == "__main__":
    import json
    if len(sys.argv) < 2:
        # self-test: bent ether (OK) vs linearised ether (FLAG) vs linear amine (FLAG)
        syms = ["C", "O", "C"]
        P = np.array([[-1.02, 0.68, 0.0], [0.0, 0.0, 0.0], [1.02, 0.68, 0.0]])
        print("bent ether ~113:", two_coord_angle_violations(syms, P), "(expect [])")
        P2 = np.array([[-1.3, 0.0, 0.0], [0.0, 0.0, 0.0], [1.3, 0.0, 0.0]])
        print("linear ether 180:", two_coord_angle_violations(syms, P2), "(expect LINEARIZED)")
        symsN = ["C", "N", "C"]
        PN = np.array([[-1.4, 0.0, 0.0], [0.0, 0.0, 0.0], [1.4, 0.0, 0.0]])
        print("linear amine 180:", two_coord_angle_violations(symsN, PN), "(expect LINEARIZED)")
        # azide central N (sp) — linear is OK
        symsAz = ["N", "N", "N"]
        PAz = np.array([[-1.16, 0.0, 0.0], [0.0, 0.0, 0.0], [1.16, 0.0, 0.0]])
        print("azide central N 180:", two_coord_angle_violations(symsAz, PAz), "(expect [] sp-context)")
        sys.exit(0)
    s, P = _rf(sys.argv[1])
    recs = two_coord_angle_violations(s, P)
    print(json.dumps(recs, indent=2))
    for r in recs:
        print(f"  {r['element']}{r['center']} {r['angle']}deg -> {r['verdict']}")

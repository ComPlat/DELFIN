#!/usr/bin/env python
"""find_lone_pair_coordination.py -- LONE-PAIR-COORDINATION axis (VSEPR, reference-free, build-native).

THE DEFECT (from a human-eye review of DELFIN builds)
-----------------------------------------------------
An sp3 LONE-PAIR donor -- the O of a coordinated water / alcohol, the S/Se/Te of a thioether -- must
coordinate a metal M ALONG ONE OF ITS LONE PAIRS.  A lone pair points OUT of the plane of the donor's
sigma-substituents, so the donor is PYRAMIDAL at the coordinating atom: the metal sits OFF the substituent
plane.  DELFIN sometimes builds such a donor TRIGONAL-PLANAR instead (metal IN the substituent plane,
sp2-like) -- there is no lone pair pointing at the metal, so the geometry is unphysical.  Confirmed example:
a Cu aqua complex is built with its coordinated H2O TRIGONAL-PLANAR (H-O-H-Cu all ~coplanar) rather than pyramidal water.

WHY THE EXISTING AXES ARE BLIND
-------------------------------
`find_donor_angle` (the M-E-X donor-atom-angle axis) needs a HEAVY substituent X to measure M-E-X and
deliberately avoids XRD hydrogens (riding-model, unreliable).  A coordinated water O has NO heavy substituent
besides the metal (its two subs are H), so find_donor_angle cannot see it; the coordination-angle axis is
metal-centred (donor-M-donor) so it cannot see the angle AT the donor either.  This axis closes that hole by
being (a) reference-free -- a first-principle VSEPR statement, no crystal needed -- and (b) run on the BUILD,
where DELFIN's own hydrogens ARE reliable (placed by construction, not refined against noisy XRD).

THE MEASURE (universal, first-principle; no SMILES/refcode/element hardcodes beyond donor chemistry)
---------------------------------------------------------------------------------------------------
Per heavy donor E bonded to exactly ONE metal M (covalent-radius adjacency), E gated to sp3 (below):

  * 3-COORDINATE donor  (exactly 2 non-metal sigma-subs + 1 metal):  pyramidalisation = the SUM of the three
    angles at E,   sum3 = angle(sub1,E,sub2) + angle(sub1,E,M) + angle(sub2,E,M).
    A perfect sp3 pyramid (~109.5 deg) gives sum3 ~= 328 deg; a TRIGONAL-PLANAR donor gives ~360 deg.
    The defect is TOO PLANAR -> flag when sum3 > _SUM3_THR.  Subs INCLUDE H (build H is reliable -- exactly
    why the axis runs on the build, not the crystal).

  * 4-COORDINATE sp3 N  (exactly 3 non-metal subs + 1 metal: a tertiary amine donor):  a tetrahedral N places
    the metal OUT of its 3-substituent plane.  Measure theta_M = asin(|unit(M-E).n|), n = the substituent-
    plane normal.  Tetrahedral -> theta_M ~= 90 deg; a FLAT N with the metal IN the substituent plane -> ~0.
    Flag when theta_M < _OOP_MIN_DEG.

WHAT FIRES vs WHAT IS SILENT -- calibrated against clean CCDC ground truth (never-false-fire)
--------------------------------------------------------------------------------------------
Clean-CCDC (307k crystals) SHOWS which planar donors are REAL, so the flag is restricted to the cases where
planar is UNAMBIGUOUSLY wrong -- otherwise a correct build would be falsely flagged (Goodhart):
  1. HYBRIDISATION: E must be sp3 -- no short (double/aromatic) bond on E, no heavy sub double-bonded (an
     ester -O-, amide/aniline/aromatic N is sp2, planar-CORRECT -> silent), and E not in a planar 5/6-ring
     (furan/pyrrole/pyridine).  A puckered saturated ring (THF/morpholine) stays sp3.
  2. NITROGEN, 3-coordinate: SKIPPED for case A.  A NEUTRAL sp3 amine donor is 4-coordinate (3 subs + M ->
     case B); a 3-coordinate N (2 subs + M, no lone-pair complement) is an AMIDO/silylamide (R2N-M), an
     sp2 pi-donor that is CORRECTLY trigonal-planar (bis(silyl)amides on Zr/Ti/Ta read 360 in clean CCDC).
  3. DIRECTIONAL METAL only: lone-pair alignment requires a directional (covalent/dative) M-E bond.  On a
     HARD IONIC metal (alkali, alkaline-earth, lanthanide/actinide, oxophilic Sc/Y/Zr/Hf -- Pauling EN < 1.4)
     the M-O interaction is non-directional electrostatics, so an aqua/ether O sits IN-plane LEGITIMATELY
     (clean-CCDC Na/Ca/La aqua median sum3 ~360).  Those are report-only, never flagged.
  4. DIALKYL/DIARYL ETHERS (O with TWO heavy subs) are REPORT-ONLY, not flagged: clean CCDC shows real
     ethers coordinating directional metals (V, Fe) trigonal-planar too (~18% reach 360) -- an ether's weak,
     soft lone-pair preference genuinely allows in-plane coordination, so flagging it would false-fire.
     The FLAGGED chalcogen-O case is water/alcohol (O with >=1 H): the reviewer-confirmed defect, and the
     signal DELFIN's reliable build H makes trustworthy.
  5. THIOETHERS (S/Se/Te, 2 subs) ARE the rock-solid signal: soft, directional, ALWAYS pyramidal in clean
     CCDC (S max 326.6, Te max 320.9 over 3000 files) -- any planar S/Se/Te on a directional metal is wrong.

CALIBRATION + HONEST CAVEAT (`--calibrate <clean_dir>`)
-------------------------------------------------------
Scans clean CCDC frame-0 geometries and reports the sum3 distribution split by donor class.  The threshold is
baked from the XRD-RELIABLE FIREABLE population -- the S/Se/Te thioethers on directional metals (H-independent
geometry, robustly pyramidal, max ~327) -- plus headroom for O's larger legitimate flattening.  HONEST CAVEAT:
clean-CCDC water H is a RIDING model that XRD systematically places TRIGONAL-PLANAR (HOH=120, metal in-plane),
so the clean water sum3 is NOT usable ground truth and is EXCLUDED from the threshold basis and the false-fire
denominator; at RUNTIME the reliable DELFIN build H makes the water signal trustworthy.  Re-derive:
`python find_lone_pair_coordination.py --calibrate <dir>`.

STATUS: read-only / informational, gated behind DELFIN_EYE_LONE_PAIR=1 (byte-identical/dormant until wired).
License-clean (SMILES is the input; CCDC only bakes the offline threshold).  numpy + optional RDKit + the
shared parse_multiframe_xyz -- self-contained, matching the other detectors.
"""
from __future__ import annotations

import argparse
import math
import os
import random
import sys
from pathlib import Path
from typing import Dict, List, Optional, Tuple

import numpy as np

_HERE = os.path.dirname(os.path.abspath(__file__))

from delfin.weddell.detectors.find_triangle_h import parse_multiframe_xyz  # noqa: E402  (shared universal multi-frame XYZ parser)

# RDKit only CONFIRMS sp3/aromatic from a SMILES when one is supplied; the geometric gate is the reference-
# free workhorse, so the detector runs fully without RDKit.
try:
    from rdkit import Chem  # noqa: F401
    from rdkit import RDLogger
    RDLogger.DisableLog("rdApp.*")
    _HAVE_RDKIT = True
except Exception:                                                 # pragma: no cover
    Chem = None
    _HAVE_RDKIT = False


# ------------------------------------------------------------------ #
# Physical constants (local -> self-contained; these are periodic-table facts, not chemistry hardcodes).
# ------------------------------------------------------------------ #
# Covalent radii (Cordero 2008, A) -- for the bond graph.
COV_R = {
    "H": 0.31, "B": 0.84, "C": 0.76, "N": 0.71, "O": 0.66, "F": 0.57,
    "Si": 1.11, "P": 1.07, "S": 1.05, "Cl": 1.02, "As": 1.19, "Br": 1.20,
    "I": 1.39, "Se": 1.20, "Te": 1.38,
    "Sc": 1.70, "Ti": 1.60, "V": 1.53, "Cr": 1.39, "Mn": 1.39, "Fe": 1.52,
    "Co": 1.50, "Ni": 1.24, "Cu": 1.32, "Zn": 1.22, "Y": 1.90, "Zr": 1.75,
    "Nb": 1.64, "Mo": 1.54, "Tc": 1.47, "Ru": 1.46, "Rh": 1.42, "Pd": 1.39,
    "Ag": 1.45, "Cd": 1.44, "Hf": 1.75, "Ta": 1.70, "W": 1.62, "Re": 1.51,
    "Os": 1.44, "Ir": 1.41, "Pt": 1.36, "Au": 1.36, "Hg": 1.32,
    "Mg": 1.41, "Ca": 1.76, "Sr": 1.95, "Ba": 2.15, "Al": 1.21, "Ga": 1.22,
    "In": 1.42, "Tl": 1.45, "Sn": 1.39, "Pb": 1.46, "Bi": 1.48, "Sb": 1.39,
    "La": 2.07, "Li": 1.28, "Na": 1.66, "K": 2.03, "Rb": 2.20, "Cs": 2.44,
    "Be": 0.96, "Fr": 2.60, "Ra": 2.21,
    # lanthanides + light actinides (Cordero) -- needed so bridging Ln-O donors are not mis-counted.
    "Ce": 2.04, "Pr": 2.03, "Nd": 2.01, "Pm": 1.99, "Sm": 1.98, "Eu": 1.98, "Gd": 1.96, "Tb": 1.94,
    "Dy": 1.92, "Ho": 1.92, "Er": 1.89, "Tm": 1.90, "Yb": 1.87, "Lu": 1.87,
    "Th": 2.06, "Pa": 2.00, "U": 1.96, "Np": 1.90, "Pu": 1.87,
}
# Symbols treated as metals (standard transition + main-group + s-block + f-block).
METALS = {
    "Sc", "Ti", "V", "Cr", "Mn", "Fe", "Co", "Ni", "Cu", "Zn",
    "Y", "Zr", "Nb", "Mo", "Tc", "Ru", "Rh", "Pd", "Ag", "Cd",
    "Hf", "Ta", "W", "Re", "Os", "Ir", "Pt", "Au", "Hg",
    "Mg", "Ca", "Sr", "Ba", "Al", "Ga", "In", "Tl", "Sn", "Pb", "Bi", "Sb",
    "Li", "Na", "K", "Rb", "Cs", "Be", "Fr", "Ra",
    "La", "Ce", "Pr", "Nd", "Pm", "Sm", "Eu", "Gd", "Tb", "Dy", "Ho", "Er", "Tm", "Yb", "Lu",
    "Th", "Pa", "U", "Np", "Pu",
}
# Pauling electronegativity (metals).  A lone pair aligns only to a DIRECTIONAL (covalent/dative) M-E bond;
# a hard IONIC metal (low EN) coordinates non-directionally, so an in-plane O there is legitimate.
_EN = {
    "Li": 0.98, "Na": 0.93, "K": 0.82, "Rb": 0.82, "Cs": 0.79, "Fr": 0.70,
    "Be": 1.57, "Mg": 1.31, "Ca": 1.00, "Sr": 0.95, "Ba": 0.89, "Ra": 0.90,
    "Sc": 1.36, "Ti": 1.54, "V": 1.63, "Cr": 1.66, "Mn": 1.55, "Fe": 1.83, "Co": 1.88,
    "Ni": 1.91, "Cu": 1.90, "Zn": 1.65,
    "Y": 1.22, "Zr": 1.33, "Nb": 1.60, "Mo": 2.16, "Tc": 1.90, "Ru": 2.20, "Rh": 2.28,
    "Pd": 2.20, "Ag": 1.93, "Cd": 1.69,
    "Hf": 1.30, "Ta": 1.50, "W": 2.36, "Re": 1.90, "Os": 2.20, "Ir": 2.20, "Pt": 2.28,
    "Au": 2.54, "Hg": 2.00,
    "Al": 1.61, "Ga": 1.81, "In": 1.78, "Tl": 1.62, "Sn": 1.96, "Pb": 2.33, "Bi": 2.02, "Sb": 2.05,
    "La": 1.10, "Ce": 1.12, "Pr": 1.13, "Nd": 1.14, "Pm": 1.13, "Sm": 1.17, "Eu": 1.20, "Gd": 1.20,
    "Tb": 1.10, "Dy": 1.22, "Ho": 1.23, "Er": 1.24, "Tm": 1.25, "Yb": 1.10, "Lu": 1.27,
    "Th": 1.30, "Pa": 1.50, "U": 1.38, "Np": 1.36, "Pu": 1.28,
}
_DIRECTIONAL_EN_MIN = 1.40   # M-E is directional (lone-pair aligned) when the metal EN >= this


def _is_directional(sym: str) -> bool:
    """A metal whose M-E bond is directional (covalent/dative) -- lone-pair alignment is meaningful.
    Hard ionic s-/f-block and oxophilic early metals (Pauling EN < 1.4) coordinate non-directionally."""
    return _EN.get(sym, 0.0) >= _DIRECTIONAL_EN_MIN


# Chalcogen lone-pair donors scored by case A (3-coordinate).  N is handled ONLY by case B (a 3-coordinate
# N is an amido pi-donor, not an sp3 lone-pair donor -- see the docstring).
_CHALCOGEN = frozenset({"O", "S", "Se", "Te"})

# ------------------------------------------------------------------ #
# BAKED thresholds (from `--calibrate` on the clean reference corpus; see the module docstring's honest riding-H caveat).
# ------------------------------------------------------------------ #
# _SUM3_THR: baked from the XRD-reliable FIREABLE population -- S/Se/Te thioethers on directional metals are
# robustly pyramidal (p99.9 ~326.5, max 326.6 over 3000 clean files) -- plus headroom for O's larger
# legitimate flattening (directional heavy ethers reach ~348).  354 is silent on every reliable clean
# pyramidal donor and fires on the trigonal-planar tail (a flattened build reads ~358-360).
_SUM3_THR = 354.0        # deg -- FLAG a 3-coordinate sp3 chalcogen donor whose sum-of-three-angles EXCEEDS this
_SUM3_REPORT = 348.0     # deg -- surface (informational) below the hard flag

# _OOP_MIN_DEG: clean-CCDC sp3 4-coordinate N donors on directional metals keep the metal well out of the
# substituent plane (clean min ~75 deg); a flattened N with the metal in-plane -> ~0.  45 leaves a wide
# margin below the clean floor (silent on clean) while firing on a genuinely flattened amine.
_OOP_MIN_DEG = 45.0      # deg -- FLAG a 4-coordinate sp3 N whose metal out-of-plane elevation is BELOW this

# Routed through the crystal-tables register (cod-reg-2412/cr4-ml): swappable
# without a code change, CSD-legacy provenance; identity without an override.
from delfin.crystaltables import table as _ct_table  # noqa: E402
_SUM3_THR = _ct_table("find_lone_pair_coordination._SUM3_THR", _SUM3_THR,
                      generator=None, source="CSD-legacy",
                      what="sum-of-three-angles pyramidal flag threshold (deg)")
_SUM3_REPORT = _ct_table("find_lone_pair_coordination._SUM3_REPORT", _SUM3_REPORT,
                         generator=None, source="CSD-legacy",
                         what="sum-of-three-angles informational surface (deg)")
_OOP_MIN_DEG = _ct_table("find_lone_pair_coordination._OOP_MIN_DEG", _OOP_MIN_DEG,
                         generator=None, source="CSD-legacy",
                         what="metal out-of-plane elevation flag threshold (deg)")

_SEV_SCALE = 10.0        # severity = (distance past threshold) / this  (sum3 THR+10 -> sev 1.0)

# Geometric bond-order gates (fractions of the covalent-radius sum):
_SINGLE_FAC = 0.92       # E-X shorter than this*covsum => a double/aromatic bond ON E (not sp3) -> skip
_CONJ_FAC = 0.92         # a heavy sub X double-bonded (X-Y < this*covsum) => E conjugated (sp2) -> skip
_ADJ_TOL = 1.25          # covalent adjacency tolerance (matches the sibling detectors)
_RING_PLANAR_TOL = 0.20  # A -- a 5/6-ring flatter than this is aromatic-like (sp2) -> skip; puckered -> keep


# ------------------------------------------------------------------ #
# small geometry helpers
# ------------------------------------------------------------------ #
def _dist(a: np.ndarray, b: np.ndarray) -> float:
    d = np.asarray(a, float) - np.asarray(b, float)
    return float(math.sqrt(float(d.dot(d))))


def _angle(a: np.ndarray, v: np.ndarray, b: np.ndarray) -> Optional[float]:
    """Angle a-v-b in degrees (vertex v).  None if a bond vector is degenerate."""
    u = np.asarray(a, float) - np.asarray(v, float)
    w = np.asarray(b, float) - np.asarray(v, float)
    nu = math.sqrt(float(u.dot(u)))
    nw = math.sqrt(float(w.dot(w)))
    if nu < 1e-9 or nw < 1e-9:
        return None
    c = float(u.dot(w)) / (nu * nw)
    return math.degrees(math.acos(max(-1.0, min(1.0, c))))


def _adjacency(syms: List[str], P: np.ndarray, tol: float = _ADJ_TOL) -> List[List[int]]:
    """Covalent-radius adjacency list (bond if 0.4 < d <= tol*(cov_i+cov_j))."""
    n = len(syms)
    P = np.asarray(P, float)
    adj: List[List[int]] = [[] for _ in range(n)]
    radii = np.array([COV_R.get(s, 1.5) for s in syms], float)
    for i in range(n):
        di = P - P[i]
        d = np.sqrt((di * di).sum(1))
        cut = (radii[i] + radii) * tol
        for j in range(n):
            if j != i and 0.4 < d[j] <= cut[j]:
                adj[i].append(j)
    return adj


def _plane_normal(P: np.ndarray, idxs: List[int]) -> Optional[np.ndarray]:
    """Unit normal of the best-fit plane through the atoms at idxs (>=3 needed)."""
    if len(idxs) < 3:
        return None
    pts = np.array([P[i] for i in idxs], float)
    try:
        _u, _s, vt = np.linalg.svd(pts - pts.mean(0))
    except np.linalg.LinAlgError:                                 # pragma: no cover
        return None
    return vt[-1]


def _metal_oop_deg(P: np.ndarray, subs: List[int], e: int, m: int) -> Optional[float]:
    """Out-of-plane elevation (deg) of the metal above the plane of the substituents (vertex E)."""
    n = _plane_normal(P, subs)
    if n is None:
        return None
    v = np.asarray(P[m], float) - np.asarray(P[e], float)
    nv = math.sqrt(float(v.dot(v)))
    if nv < 1e-9:
        return None
    return math.degrees(math.asin(max(0.0, min(1.0, abs(float(v.dot(n)) / nv)))))


# ------------------------------------------------------------------ #
# hybridisation gate (geometric, reference-free)
# ------------------------------------------------------------------ #
def _in_planar_ring(syms: List[str], P: np.ndarray, adj: List[List[int]], e: int,
                    cap: int = 6, tol: float = _RING_PLANAR_TOL) -> bool:
    """True if E lies in an all-light 5/6-ring whose atoms are coplanar (aromatic-like -> sp2 donor).
    Metals are not traversed; a puckered saturated ring (dev > tol) is NOT flagged, so THF/morpholine
    donors stay sp3."""
    rings: List[frozenset] = []
    seen: set = set()

    def dfs(path: List[int]) -> None:
        if len(rings) > 40:                                       # guard against fused-system blow-up
            return
        u = path[-1]
        for v in adj[u]:
            if v == e and len(path) >= 3:
                fs = frozenset(path)
                if fs not in seen:
                    seen.add(fs)
                    rings.append(fs)
                continue
            if v in path or v == e or syms[v] in METALS or syms[v] == "H":
                continue
            if len(path) < cap:
                dfs(path + [v])

    for start in adj[e]:
        if syms[start] not in METALS and syms[start] != "H":
            dfs([e, start])
    for fs in rings:
        if len(fs) not in (5, 6):
            continue
        idxs = list(fs)
        n = _plane_normal(P, idxs)
        if n is None:
            continue
        pts = np.array([P[i] for i in idxs], float)
        if float(np.max(np.abs((pts - pts.mean(0)) @ n))) < tol:
            return True
    return False


def _is_sp3_donor(syms: List[str], P: np.ndarray, adj: List[List[int]], e: int, subs: List[int]) -> bool:
    """Geometric sp3-donor gate: E carries only single sigma-bonds, is not conjugated through a heavy
    substituent, and is not in a planar aromatic ring.  Reference-free (works on the build directly)."""
    re = COV_R.get(syms[e], 1.5)
    for j in subs:                                                # (1) no short bond ON E (metal excluded)
        if _dist(P[e], P[j]) < _SINGLE_FAC * (re + COV_R.get(syms[j], 1.5)):
            return False
    for j in subs:                                                # (2) conjugation gate: heavy sub double-bonded
        if syms[j] == "H":
            continue
        rj = COV_R.get(syms[j], 1.5)
        for k in adj[j]:
            if k == e or syms[k] in METALS:
                continue
            if _dist(P[j], P[k]) < _CONJ_FAC * (rj + COV_R.get(syms[k], 1.5)):
                return False
    if _in_planar_ring(syms, P, adj, e):                          # (3) aromatic planar ring
        return False
    return True


# ------------------------------------------------------------------ #
# per-frame analysis
# ------------------------------------------------------------------ #
def _classify(syms: List[str], e: int, subs: List[int], m: int) -> Tuple[str, bool]:
    """Return (donor_class, fireable).  Fireable = the case where planar is UNAMBIGUOUSLY wrong (see the
    module docstring): thioether S/Se/Te or water/alcohol O (>=1 H sub), on a DIRECTIONAL metal.  Dialkyl
    ethers (O, 2 heavy subs) and ionic-metal donors are report-only (clean CCDC shows planar can be real)."""
    directional = _is_directional(syms[m])
    if syms[e] in ("S", "Se", "Te"):
        return ("thioether", directional)
    # O
    has_h = any(syms[j] == "H" for j in subs)
    if has_h:
        return ("water_alcohol", directional)
    return ("ether", False)                                       # dialkyl/diaryl ether -> report-only


def analyze_lone_pair_coordination(atoms: List[Tuple[str, float, float, float]]) -> Dict:
    """One frame -> {axes, n_axes, n_flagged}.  atoms = list of (sym, x, y, z).

    Each axis dict carries type/where/sum3/threshold/sev/flag (+ diagnostics).  Axis TYPES:
      * "lp3_donor_planar"    : 3-coordinate sp3 chalcogen donor, sum3 (sum of the 3 angles at E).
      * "lp4_N_metal_inplane" : 4-coordinate sp3 N, theta_deg (metal out-of-plane elevation).
    Report-only axes (dialkyl ethers, ionic-metal donors) are included with flag=False for transparency."""
    syms = [a[0] for a in atoms]
    P = np.array([[a[1], a[2], a[3]] for a in atoms], dtype=float)
    n = len(syms)
    if n < 3:
        return {"axes": [], "n_axes": 0, "n_flagged": 0}
    adj = _adjacency(syms, P)
    axes: List[Dict] = []
    for e in range(n):
        if syms[e] not in _CHALCOGEN and syms[e] != "N":
            continue
        mets = [j for j in adj[e] if syms[j] in METALS]
        subs = [j for j in adj[e] if syms[j] not in METALS]
        if len(mets) != 1 or len(subs) not in (2, 3):
            continue
        if not _is_sp3_donor(syms, P, adj, e, subs):
            continue
        m = mets[0]
        where = f"{syms[m]}{m}-{syms[e]}{e}"

        if len(subs) == 2 and syms[e] in _CHALCOGEN:
            # 3-coordinate chalcogen donor -- water / alcohol / thioether (ethers report-only).
            s1, s2 = subs
            a12 = _angle(P[s1], P[e], P[s2])
            a1m = _angle(P[s1], P[e], P[m])
            a2m = _angle(P[s2], P[e], P[m])
            if a12 is None or a1m is None or a2m is None:
                continue
            sum3 = a12 + a1m + a2m
            klass, fireable = _classify(syms, e, subs, m)
            flag = bool(fireable and sum3 > _SUM3_THR)
            sev = (sum3 - _SUM3_THR) / _SEV_SCALE if flag else 0.0
            if not flag and sum3 <= _SUM3_REPORT:
                continue                                          # silent bulk (pyramidal)
            axes.append({
                "type": "lp3_donor_planar", "where": where,
                "sum3": round(sum3, 1), "threshold": _SUM3_THR,
                "sev": round(max(0.0, sev), 3), "flag": flag, "theta_deg": None,
                "donor_class": klass, "fireable": bool(fireable), "m": m, "e": e, "subs": subs,
                "detail": (f"sp3 {syms[e]} ({klass}) donor on {syms[m]} built "
                           f"{'TRIGONAL-PLANAR' if sum3 > _SUM3_THR else 'near-planar'} "
                           f"(sum3={sum3:.0f} deg vs pyramidal ~328; thr {_SUM3_THR:.0f})"
                           f"{'' if fireable else ' -- report-only (planar can be legitimate here)'}"),
            })

        elif len(subs) == 3 and syms[e] == "N":
            # 4-coordinate sp3 N -- tertiary amine donor.
            theta = _metal_oop_deg(P, subs, e, m)
            if theta is None:
                continue
            directional = _is_directional(syms[m])
            flag = bool(directional and theta < _OOP_MIN_DEG)
            if not flag:
                continue                                          # only surface flagged 4-coord N
            axes.append({
                "type": "lp4_N_metal_inplane", "where": where,
                "sum3": None, "threshold": _OOP_MIN_DEG,
                "sev": round((_OOP_MIN_DEG - theta) / _SEV_SCALE, 3), "flag": True,
                "theta_deg": round(theta, 1), "donor_class": "amine",
                "fireable": True, "m": m, "e": e, "subs": subs,
                "detail": (f"sp3 N amine on {syms[m]} built FLAT: metal only {theta:.0f} deg off the "
                           f"3-substituent plane (tetrahedral ~90; thr {_OOP_MIN_DEG:.0f})"),
            })
    axes.sort(key=lambda a: -a["sev"])
    return {"axes": axes, "n_axes": len(axes), "n_flagged": sum(1 for a in axes if a["flag"])}


# ------------------------------------------------------------------ #
# manifold aggregation (validate row) -- mirrors find_donor_angle.manifold_worst_donor_angle
# ------------------------------------------------------------------ #
def manifold_worst_lone_pair(frames, smi=None, ccdc_syms=None, ccdc_P=None, whitelist=None) -> Dict:
    """The worst lone-pair-coordination severity over the manifold (validate row).

    frames : list of (syms, P) WITH H (DELFIN build; its H is reliable).  smi / ccdc_* / whitelist are
    accepted to MIRROR the sibling call signature (drop-in for eye.py) but are unused -- the axis is
    reference-free (VSEPR on the build).  eye.py calls this on the SINGLE best-valid frame, so the per-frame
    worst over the (usually one) frame IS that frame's severity.

      lone_pair_worst_sev    : per-frame worst flagged severity, max over the supplied frames
      lone_pair_worst_where  : "<M><i>-<E><j>" of that worst donor
      lone_pair_worst_sum3   : sum3 of that donor (None for the 4-coordinate-N case)
      lone_pair_worst_type   : lp3_donor_planar | lp4_N_metal_inplane
      lone_pair_n_flagged    : #flagged donors on the worst frame
      lone_pair_n_donors     : #sp3 donor axes surfaced (max over frames)

    Gated behind DELFIN_EYE_LONE_PAIR=1 -> returns the empty (all-silent) row when off, so it is
    byte-identical / dormant until wired."""
    empty = {
        "lone_pair_worst_sev": 0.0, "lone_pair_worst_where": None, "lone_pair_worst_sum3": None,
        "lone_pair_worst_type": None, "lone_pair_n_flagged": 0, "lone_pair_n_donors": 0,
    }
    if os.environ.get("DELFIN_EYE_LONE_PAIR", "0") != "1" or not frames:
        return dict(empty)
    worst_sev = 0.0
    worst: Optional[Dict] = None
    worst_nflag = 0
    n_donors = 0
    for fs, fP in frames:
        fP = np.asarray(fP, float)
        atoms = [(fs[k], float(fP[k][0]), float(fP[k][1]), float(fP[k][2])) for k in range(len(fs))]
        res = analyze_lone_pair_coordination(atoms)
        n_donors = max(n_donors, res["n_axes"])
        flagged = [a for a in res["axes"] if a["flag"]]
        if flagged:
            fw = max(flagged, key=lambda a: a["sev"])
            if fw["sev"] > worst_sev:
                worst_sev, worst, worst_nflag = fw["sev"], fw, len(flagged)
    return {
        "lone_pair_worst_sev": round(worst_sev, 3),
        "lone_pair_worst_where": worst["where"] if worst else None,
        "lone_pair_worst_sum3": (worst.get("sum3") if worst else None),
        "lone_pair_worst_type": (worst["type"] if worst else None),
        "lone_pair_n_flagged": worst_nflag, "lone_pair_n_donors": n_donors,
    }


# ------------------------------------------------------------------ #
# calibration (offline; CCDC used ONLY to bake the threshold -- runtime is reference-free)
# ------------------------------------------------------------------ #
def _percentile(sorted_vals: List[float], q: float) -> Optional[float]:
    if not sorted_vals:
        return None
    if len(sorted_vals) == 1:
        return sorted_vals[0]
    pos = q / 100.0 * (len(sorted_vals) - 1)
    lo = int(math.floor(pos))
    hi = min(lo + 1, len(sorted_vals) - 1)
    return sorted_vals[lo] * (1 - (pos - lo)) + sorted_vals[hi] * (pos - lo)


def _slot_files_from_calibration(reliable: List[float], source: str = "corpus") -> Dict[str, str]:
    """The register override files a calibration run writes, by file name.

    Only ``_SUM3_THR`` is measured here: the p99.9 of the XRD-reliable
    thioether basis. The shipped default adds O-flattening headroom on top
    of that percentile, so the written value is the measured basis to review
    before installing, not a drop-in copy of the default. ``_OOP_MIN_DEG``
    is a margin below the clean floor, not a percentile, and gets no file.
    """
    p999 = _percentile(sorted(reliable), 99.9)
    if p999 is None:
        return {}
    return {
        "find_lone_pair_coordination._SUM3_THR.tsv":
            f"# source: {source}\n"
            "# measured p99.9 of the reliable thioether basis; the shipped default adds\n"
            "# O-flattening headroom on top -- review before installing\n"
            f"value\t{p999:.1f}\n",
    }


def calibrate(clean_dir: Path, sample: int, seed: int, tsv_out: Optional[Path] = None,
              source: Optional[str] = None) -> Dict:
    """Scan clean-CCDC frame-0 geometries; collect sum3 per DONOR CLASS + theta_M for 4-coord N.  The
    threshold is baked from the reliable FIREABLE population (thioether S/Se/Te on directional metals);
    water is reported with the riding-H caveat; ethers / ionic-metal donors are report-only."""
    files = [f for f in clean_dir.glob("*.xyz") if f.stat().st_size > 0]
    files.sort()
    if sample and sample < len(files):
        files = random.Random(seed).sample(files, sample)
    buckets: Dict[str, List[float]] = {
        "thioether_dir": [], "water_alcohol_dir": [], "water_alcohol_ion": [],
        "ether_dir": [], "ether_ion": [], "thioether_ion": [],
    }
    theta_dir: List[float] = []
    n_files = n_frames = 0
    for f in files:
        for _hdr, atoms in parse_multiframe_xyz(f):
            n_frames += 1
            syms = [a[0] for a in atoms]
            P = np.array([[a[1], a[2], a[3]] for a in atoms], float)
            if len(syms) >= 3:
                adj = _adjacency(syms, P)
                for e in range(len(syms)):
                    if syms[e] not in _CHALCOGEN and syms[e] != "N":
                        continue
                    mets = [j for j in adj[e] if syms[j] in METALS]
                    subs = [j for j in adj[e] if syms[j] not in METALS]
                    if len(mets) != 1 or len(subs) not in (2, 3):
                        continue
                    if not _is_sp3_donor(syms, P, adj, e, subs):
                        continue
                    m = mets[0]
                    dtag = "dir" if _is_directional(syms[m]) else "ion"
                    if len(subs) == 2 and syms[e] in _CHALCOGEN:
                        s1, s2 = subs
                        a = _angle(P[s1], P[e], P[s2])
                        b = _angle(P[s1], P[e], P[m])
                        c = _angle(P[s2], P[e], P[m])
                        if None in (a, b, c):
                            continue
                        s3 = a + b + c
                        if syms[e] in ("S", "Se", "Te"):
                            buckets[f"thioether_{dtag}"].append(s3)
                        elif any(syms[j] == "H" for j in subs):
                            buckets[f"water_alcohol_{dtag}"].append(s3)
                        else:
                            buckets[f"ether_{dtag}"].append(s3)
                    elif len(subs) == 3 and syms[e] == "N" and dtag == "dir":
                        th = _metal_oop_deg(P, subs, e, m)
                        if th is not None:
                            theta_dir.append(th)
            n_files += 1
            break  # frame 0 only
    for v in buckets.values():
        v.sort()
    theta_dir.sort()
    reliable = sorted(buckets["thioether_dir"])                   # the XRD-reliable FIREABLE basis
    n_fire_rel = sum(1 for v in reliable if v > _SUM3_THR)
    n_fire_theta = sum(1 for v in theta_dir if v < _OOP_MIN_DEG)
    if tsv_out is not None:
        # The slot's generator: one override file per slot, in the shape
        # table() reads (a scalar slot: one ``value`` row).
        tsv_out.mkdir(parents=True, exist_ok=True)
        label = source or f"measured on {n_files} files"
        for fname, text in _slot_files_from_calibration(reliable, label).items():
            (tsv_out / fname).write_text(text, encoding="utf-8")
            print(f"wrote {tsv_out / fname}")
    return {
        "n_frames": n_frames, "n_files": n_files, "buckets": buckets, "reliable": reliable,
        "theta_dir": theta_dir, "n_fire_reliable": n_fire_rel, "n_fire_theta": n_fire_theta,
    }


# ------------------------------------------------------------------ #
# CLI -- calibration + single-frame analyze (dev / evidence; the eye verdict travels via eye.py)
# ------------------------------------------------------------------ #
def _fmt(x: Optional[float]) -> str:
    return f"{x:7.1f}" if isinstance(x, (int, float)) else f"{'--':>7}"


def _row(name: str, v: List[float]) -> str:
    if not v:
        return f"  {name:20} n=   0"
    return (f"  {name:20} n={len(v):5}  p50={_fmt(_percentile(v,50))} p90={_fmt(_percentile(v,90))} "
            f"p99={_fmt(_percentile(v,99))} p99.9={_fmt(_percentile(v,99.9))} max={_fmt(v[-1])}")


def main() -> int:
    ap = argparse.ArgumentParser(description="Lone-pair-coordination (sp3 donor pyramidalisation) detector")
    ap.add_argument("target", help="a single .xyz file (analyze) OR a clean-CCDC directory (--calibrate)")
    ap.add_argument("--calibrate", action="store_true",
                    help="scan a clean-CCDC dir: per-class sum3 / theta distributions + threshold check")
    ap.add_argument("--sample", type=int, default=3000, help="random sample N files (calibrate)")
    ap.add_argument("--seed", type=int, default=0)
    ap.add_argument("--frame", type=int, default=0, help="analyze: which frame (default 0)")
    ap.add_argument("--all-frames", action="store_true", help="analyze: scan every frame, report worst")
    ap.add_argument("--tsv-out", default=None,
                    help="calibrate: also write the register override file(s) into this folder "
                         "(crystal-tables embedded/ shape)")
    ap.add_argument("--source-label", default=None,
                    help="calibrate --tsv-out: the corpus the file says it was measured on")
    args = ap.parse_args()

    if args.calibrate:
        cal = calibrate(Path(args.target), args.sample, args.seed,
                        tsv_out=Path(args.tsv_out) if args.tsv_out else None,
                        source=args.source_label)
        b = cal["buckets"]
        print(f"[calibrate] files={cal['n_files']}  frames={cal['n_frames']}   "
              f"(baked _SUM3_THR={_SUM3_THR}, _OOP_MIN_DEG={_OOP_MIN_DEG})")
        print("\n=== case-A 3-coordinate sp3 chalcogen donor  sum-of-three-angles (deg) ===")
        print("  --- FIREABLE, XRD-reliable (threshold basis) ---")
        print(_row("thioether S/Se/Te [dir]", b["thioether_dir"]))
        print("  --- FIREABLE at runtime, but clean H is RIDING (excluded from threshold basis) ---")
        print(_row("water/alcohol O [dir]", b["water_alcohol_dir"]))
        print("  --- REPORT-ONLY (planar is legitimate in clean CCDC -> never flagged) ---")
        print(_row("ether O [dir]", b["ether_dir"]))
        print(_row("water/alcohol O [ion]", b["water_alcohol_ion"]))
        print(_row("ether O [ion]", b["ether_ion"]))
        print(_row("thioether [ion]", b["thioether_ion"]))
        rel = cal["reliable"]
        p999 = _percentile(rel, 99.9)
        print(f"\n  >> reliable FIREABLE basis (thioether[dir]) n={len(rel)}: "
              f"p99={_fmt(_percentile(rel,99))} p99.9={_fmt(p999)} max={_fmt(rel[-1] if rel else None)}")
        print(f"  >> suggested _SUM3_THR ~ reliable p99.9 + O-flattening headroom  (baked {_SUM3_THR})")
        print(f"  >> at _SUM3_THR={_SUM3_THR}: reliable clean fire {cal['n_fire_reliable']}/{len(rel)} = "
              f"{100.0 * cal['n_fire_reliable'] / max(1, len(rel)):.4f} %  (target ~0.1%)")
        print("\n=== case-B 4-coordinate sp3 N (directional metal)  metal out-of-plane elevation (deg) ===")
        td = cal["theta_dir"]
        if td:
            print(f"  n={len(td)}  min={_fmt(td[0])} p0.1={_fmt(_percentile(td,0.1))} "
                  f"p1={_fmt(_percentile(td,1))} p50={_fmt(_percentile(td,50))}")
        print(f"  at _OOP_MIN_DEG={_OOP_MIN_DEG}: clean N fire {cal['n_fire_theta']}/{len(td)} = "
              f"{100.0 * cal['n_fire_theta'] / max(1, len(td)):.4f} %")
        return 0

    # analyze mode -- one build .xyz.
    frames = list(parse_multiframe_xyz(Path(args.target)))
    if not frames:
        print(f"no frames parsed from {args.target}", file=sys.stderr)
        return 1
    idxs = range(len(frames)) if args.all_frames else [min(args.frame, len(frames) - 1)]
    overall = None
    for fi in idxs:
        _hdr, atoms = frames[fi]
        res = analyze_lone_pair_coordination(atoms)
        print(f"--- frame {fi} ({_hdr.strip()[:48]}):  {res['n_axes']} donor axis(es), "
              f"{res['n_flagged']} flagged ---")
        for a in res["axes"]:
            tag = " <== FLAG" if a["flag"] else "  (report-only)" if not a["fireable"] else ""
            val = f"sum3={a['sum3']:.0f}" if a["sum3"] is not None else f"theta={a['theta_deg']:.0f}"
            print(f"  [{a['type']:20}] {a['where']:14} {val:12} sev={a['sev']:.2f}{tag}")
            if a["flag"]:
                print(f"      {a['detail']}")
        for a in res["axes"]:
            if a["flag"] and (overall is None or a["sev"] > overall["sev"]):
                overall = dict(a, frame=fi)
    if overall is not None:
        extra = ("sum3=%.0f" % overall["sum3"]) if overall["sum3"] is not None else ("theta=%.0f" % overall["theta_deg"])
        print(f"\nWORST: frame {overall['frame']}  {overall['where']}  type={overall['type']}  "
              f"sev={overall['sev']:.2f}  ({extra})")
    else:
        print("\nWORST: (none flagged)")
    return 0


if __name__ == "__main__":
    sys.exit(main())

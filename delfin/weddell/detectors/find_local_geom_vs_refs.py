"""find_local_geom_vs_refs.py -- UNIVERSAL per-atom local-geometry anomaly (WIP, standalone).

User 2026-07-16: "a per-atom comparison between the theoretical SMILES-topology ideal geometry AND
with CCDC ... and the gate must see it too ... every motif, not only the ones I point at."

The eye's existing `measure` already localises MANY anomalies (bond collapse/stretch, H-H clash,
decoordination, d8 tetrahedral, torn rings, sp-not-linear).  This detector closes the two SPECIFIC
gaps that survived the visual audit, hybridisation-driven so it is UNIVERSAL (never a motif list):

  GAP 1  DONOR-ORIENTATION  (a Zn ether complex: Zn-O-C ~165deg, measure n_hard=0).  A p-block lone-pair donor
         (O/N/P/As/S/Se...) coordinates a metal THROUGH a lone pair, so the metal must sit at the
         VSEPR angle to the donor's other substituents (sp3 ether O -> M-O-C ~109-120; NOT ~180).
  GAP 2  HYBRIDISATION vs CCDC (a sulfonate complex: a C-SO3 built sp2-planar; the crystal C is sp3-pyramidal).
         The SMILES-ideal alone would ENFORCE the perceived hybridisation; when a crystal exists it
         is the GROUND TRUTH and WINS -- compare the built out-of-plane/improper to the crystal atom.

Per heavy atom, against TWO references:
  (1) SMILES-topology ideal geometry from bond orders (sp->180 linear, sp2->120 planar, sp3->109
      pyramidal, lone-pair donor orientation).  The only reference when constructing new space.
  (2) The SAME atom in the CCDC crystal (matched by graph/nearest-same-element).  Authoritative on
      conflict.  Calibrate each on its own p99.9 normal band, bidirectional.

STATUS: standalone (does NOT touch the gate).  TODO before landing -- (a) finish the CCDC per-atom
match + hybridisation-vs-crystal, (b) manifold-wide aggregation (not just best_valid), (c) wire into
full_verdict + a never-worse GATE floor, (d) two-sided calibration (fires on the four audited
builds, silent on clean CCDC p99.9).  Reuses: find_pyramidalization, metric_coord_shape, the
SMILES-linear check, _geom_dev_vs_ccdc.
"""
from __future__ import annotations
import numpy as np

# VSEPR ideal inter-substituent angle for a centre by steric number (sigma bonds + lone pairs).
_VSEPR_IDEAL_ANGLE = {2: 180.0, 3: 120.0, 4: 109.5, 5: 90.0, 6: 90.0}
# p-block lone-pair donors whose M-coordination must respect the lone-pair (NOT sit anti to the R group)
_LP_DONORS = frozenset({"O", "N", "S", "P", "As", "Se", "Sb", "Te", "Si", "Ge", "Sn", "B"})
_METALS = frozenset({  # d/f block + heavy s -- the coordinating centres
    "Sc","Ti","V","Cr","Mn","Fe","Co","Ni","Cu","Zn","Y","Zr","Nb","Mo","Tc","Ru","Rh","Pd","Ag",
    "Cd","Hf","Ta","W","Re","Os","Ir","Pt","Au","Hg","La","Ce","Pr","Nd","Sm","Eu","Gd","Tb","Dy",
    "Ho","Er","Tm","Yb","Lu","Th","U","Na","K","Mg","Ca","Sr","Ba","Li","Al","Ga","In","Tl"})
_COV = {"H":0.31,"B":0.84,"C":0.76,"N":0.71,"O":0.66,"F":0.57,"Si":1.11,"P":1.07,"S":1.05,"Cl":1.02,
        "As":1.19,"Se":1.20,"Br":1.20,"Sn":1.39,"Sb":1.39,"Te":1.38,"I":1.39}


def _neighbors(i, syms, P, scale=1.30):
    """Heavy + H neighbours of atom i by covalent-radius sum (geometry-only, deterministic)."""
    out = []
    ri = _COV.get(syms[i], 1.5)
    for j in range(len(syms)):
        if j == i:
            continue
        d = float(np.linalg.norm(P[i] - P[j]))
        if d < scale * (ri + _COV.get(syms[j], 1.5)):
            out.append((j, d))
    return out


def _angle(a, b, c):
    """Angle a-b-c in degrees."""
    u, v = a - b, c - b
    cang = float(np.dot(u, v) / (np.linalg.norm(u) * np.linalg.norm(v) + 1e-9))
    return float(np.degrees(np.arccos(max(-1.0, min(1.0, cang)))))


def donor_orientation_anomalies(syms, P, tol_deg=35.0):
    """GAP 1 -- for every p-block lone-pair donor bonded to a metal, the M-donor-R angle must be near
    the VSEPR ideal for the donor's steric number, NOT linear.  Returns list of dict anomalies.
    (The Zn ether case: Zn-O-C 165deg vs ideal ~109 -> flagged.)  Metal excluded from the steric-number count
    but the M-donor vector is checked against every donor-R bond."""
    syms = list(syms); P = np.asarray(P, float)
    anomalies = []
    for i, s in enumerate(syms):
        if s not in _LP_DONORS:
            continue
        nb = _neighbors(i, syms, P)
        metals = [(j, d) for j, d in nb if syms[j] in _METALS]
        subs = [(j, d) for j, d in nb if syms[j] not in _METALS]           # bonded R groups (incl H)
        if not metals or not subs:
            continue
        heavy_subs = [(j, d) for j, d in subs if syms[j] != "H"]
        steric = len(subs) + 1                                             # sigma bonds (+M) + ~1 LP
        ideal = _VSEPR_IDEAL_ANGLE.get(min(6, max(2, steric)), 109.5)
        for mj, _ in metals:
            worst = None
            for sj, _ in (heavy_subs or subs):
                ang = _angle(P[mj], P[i], P[sj])
                dev = abs(ang - ideal)
                if worst is None or dev > worst[0]:
                    worst = (dev, ang, sj)
            if worst and worst[0] > tol_deg:
                anomalies.append({
                    "kind": "donor-orientation",
                    "atom": f"{s}{i}", "metal": f"{syms[mj]}{mj}", "toward": f"{syms[worst[2]]}{worst[2]}",
                    "built_angle": round(worst[1], 1), "ideal_angle": ideal, "dev": round(worst[0], 1),
                    "msg": f"{s}{i} lone-pair donor: M-{s}-{syms[worst[2]]} {worst[1]:.0f}deg "
                           f"(sp{steric-1 if steric<=4 else 3} ideal ~{ideal:.0f}); metal not on a lone pair"})
    return anomalies


# TODO GAP 2 (hybridisation vs CCDC): improper/out-of-plane per sp2/sp3 centre, compared to the SAME
# atom in the crystal (CCDC authoritative).  Reuse find_pyramidalization for the built side; add the
# crystal side + the built-vs-crystal delta.  Then aggregate manifold-wide and wire into the gate.
def run(syms, P, ccdc_syms=None, ccdc_P=None):
    """Entry point (standalone).  Returns all per-atom local-geom anomalies found so far."""
    res = list(donor_orientation_anomalies(syms, P))
    # res += hybridisation_vs_ccdc(syms, P, ccdc_syms, ccdc_P)   # GAP 2, WIP
    return {"n_anomalies": len(res), "anomalies": res}

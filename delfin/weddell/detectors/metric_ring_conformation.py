#!/usr/bin/env python3
"""metric_ring_conformation.py — per-ring PUCKER-TYPE classifier (chair / boat /
twist-boat / envelope), Cremer-Pople theta AND phi.  Geometry-only, deterministic,
graph-only, universal.

metric_pucker.py computes the Cremer-Pople amplitude Q and the polar angle theta
but its verdict is BINARY planar-vs-puckered, so a chair (Q~0.55, theta~0/180)
and a boat (Q~0.7, theta~90) are BOTH just "puckered=OK".  A construction can
build the WRONG pucker (a boat where a chair is the minimum), invisible to the
amplitude-only test.  This module adds the pucker TYPE from (theta, phi):

  6-ring:  chair          |cos theta| ~ 1   (theta ~ 0 or 180)
           boat/twist-boat theta ~ 90;  boat when phi mod 60 ~ 0,
                                          twist-boat when phi mod 60 ~ 30
           half-chair/env  intermediate theta (~45-70) — transition region
  5-ring:  envelope        phase phi mod 36 ~ 0
           twist           phase phi mod 36 ~ 18

INVARIANCE: the numbering of a ring (start atom + direction) is arbitrary, so the
ABSOLUTE phi/theta are not — but the pucker-TYPE descriptors used here ARE
invariant: renumbering shifts the m=2 phase by a multiple of 120 deg (6-ring) or
144 deg (5-ring), i.e. 0 mod 60 / 0 mod 36, so (phi mod 60) / (phi mod 36) are
fixed; direction-reversal maps phi->-phi, preserving the residue classes; and
chair-ness min(theta,180-theta) is fixed (renumber sends theta->180-theta).

DELIVERY (per project guidance — many rings legitimately adopt either chair, so a
per-frame "wrong pucker" flag would false-positive on flexible / constrained
rings):

  (1) PRIMARY = DESCRIPTOR-AS-DATA.  `ring_conformations(syms,P)` returns one
      record per 5/6-ring: {ring, N, Q, theta, phi, pucker_type, saturated,
      constrained, ...}.  A manifold-completeness axis consumes these ACROSS the
      isomer/conformer set to check "are the relevant pucker families realised"
      (chelate-ring en/dach/cyclam, sugar/inositol ligands, cyclohexane
      ax/eq).  This is a CONFORMER-completeness signal, not a per-frame verdict.

  (2) CONSERVATIVE PER-FRAME FLAG = high-energy pucker ONLY.  A boat/twist-boat
      is flagged ONLY for a fully-saturated (all-sp3), UNCONSTRAINED 6-ring
      (isolated: not fused/spiro/bridged, not chelating a metal) — the one case
      where a chair is unambiguously the minimum and a boat is a genuine build
      defect.  Threshold calibrated so clean unconstrained all-sp3 6-rings are
      0/sample-silent at p99.9 (see CALIBRATION).

Reuses metric_pucker for adjacency / ring enumeration / hybridisation so the two
metrics are bit-consistent (no re-implementation).
"""
from __future__ import annotations

import math
import sys
from typing import Dict, List, Optional, Sequence, Tuple

import numpy as np

import delfin.manta._bond_decollapse as bd

_DET = __file__.rsplit("/", 1)[0]
from delfin.weddell.detectors import metric_pucker as mp  # _adjacency, _find_rings, _order_ring, _sp3_ring_atom, _is_phantom_ring

# ---------------------------------------------------------------------------
# CALIBRATION — read off the clean CCDC (clean crystal corpus) pucker-descriptor distributions
# (calibration output reproduced in the iters note).
#
# Q (Cremer-Pople amplitude, A) — inherited from metric_pucker's calibration:
#   sp3 6-ring median ~0.55; a real pucker has Q >~ 0.30; below Q_PUCKERED it is
#   not a well-formed ring pucker (flat/half-flat) and no TYPE is asserted.
Q_PUCKERED_MIN = 0.30
Q_PLANAR_MAX = 0.18          # below -> "planar"; between -> "half/near-planar"

# Broad electropositive-coordination set (a ring chelating ANY of these is
# geometry-constrained, not free-to-pucker) — superset of the TM-centric
# bd._METALS (adds alkali / alkaline-earth / group-13 metals / lanthanides /
# actinides / heavy post-transition metals).  Same set as metric_two_coord_angle.
_METAL_COV = {  # approximate single-bond covalent radii (A) for the chelate cutoff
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
# dative/ionic M-D bonds run longer than a covalent sum -> generous slack so a real
# chelate ring is never mistaken for a free ring (conservative for a silent flag).
_MD_SLACK = 0.55
# Max external-bridge length (intermediate heavy atoms) that still RIGIDLY
# constrains a ring pucker: a bicyclo[2.2.2] bridge=2, [3.3.1]=3, the far side of
# an ortho-fused 6-ring=4.  Longer tethers are floppy -> ring left free.
_BRIDGE_MAX_DEPTH = 4

# 6-ring chair-ness = min(theta, 180-theta) in deg.  A perfect chair -> 0; a
# perfect boat/twist -> 90.  Clean UNCONSTRAINED all-sp3 6-ring distribution
# (30k clean crystals, n=2068 rings, after fused/bridged/cage/chelate exclusion):
#   min(theta,180-theta):  median 2.7  p99 13.6  p99.9 29.0  MAX 49.6
# i.e. clean free saturated 6-rings are essentially ALL chairs (real crystals do
# not populate a free cyclohexane boat); the sparse 29..50 tail is distorted
# chairs / half-chairs, NOT boats.  So:
CHAIR_MAX_DEV = 33.0         # <= this from a pole (0/180) -> "chair" (> clean p99.9=29)
BOAT_MIN_DEV = 55.0          # >= this from a pole (theta in ~55..125) AND
# Routed through the crystal-tables register (cod-reg-2412/cr4-ml): swappable
# without a code change, CSD-legacy provenance; identity without an override.
from delfin.crystaltables import table as _ct_table  # noqa: E402
CHAIR_MAX_DEV = _ct_table("metric_ring_conformation.CHAIR_MAX_DEV", CHAIR_MAX_DEV,
                          generator=None, source="CSD-legacy",
                          what="chair cut, deviation from a pole (deg)")
BOAT_MIN_DEV = _ct_table("metric_ring_conformation.BOAT_MIN_DEV", BOAT_MIN_DEV,
                         generator=None, source="CSD-legacy",
                         what="boat entry cut from a pole (deg)")
#                              saturated+unconstrained -> HIGH-ENERGY flag.
#                              55 sits ABOVE the clean unconstrained MAX (49.6) so
#                              the flag is 0/30k clean-silent, while a genuine
#                              boat/twist-boat sits at theta~90 (dev~90), far above;
#                              the 33..55 band = half-chair/sofa (legitimate) is
#                              NOT flagged.
# boat vs twist-boat split (phi residue, deg) and envelope vs twist (5-ring):
_PHI6_HALF = 15.0            # |phi mod 60| < 15 -> boat, else twist-boat
_PHI5_HALF = 9.0             # |phi mod 36| < 9  -> envelope, else twist


# ---------------------------------------------------------------------------
def cremer_pople_full(coords: np.ndarray
                      ) -> Tuple[float, Optional[float], Optional[float]]:
    """Cremer-Pople analysis returning (Q, theta_deg|None, phi_deg|None).
    coords: (N,3) ring atoms IN RING ORDER (consecutive bonded).  N in {5,6}.
      6-ring: theta = polar (chair<->boat) angle; phi = m=2 phase (boat<->twist).
      5-ring: theta = None; phi = pseudorotation phase (envelope<->twist)."""
    R = np.asarray(coords, dtype=float)
    N = R.shape[0]
    R = R - R.mean(axis=0)
    j = np.arange(N)
    Rp = (R * np.sin(2 * math.pi * j / N)[:, None]).sum(axis=0)
    Rpp = (R * np.cos(2 * math.pi * j / N)[:, None]).sum(axis=0)
    nvec = np.cross(Rp, Rpp)
    ln = float(np.linalg.norm(nvec))
    if ln < 1e-12:
        return 0.0, None, None
    nvec /= ln
    z = R @ nvec
    # m=2 amplitude + phase (present for N=5 and N=6)
    c2 = math.sqrt(2.0 / N) * float(np.sum(z * np.cos(2 * math.pi * 2 * j / N)))
    s2 = -math.sqrt(2.0 / N) * float(np.sum(z * np.sin(2 * math.pi * 2 * j / N)))
    q2 = math.hypot(c2, s2)
    phi2 = math.degrees(math.atan2(s2, c2)) % 360.0
    if N == 6:
        q3 = math.sqrt(1.0 / N) * float(np.sum(z * np.cos(math.pi * j)))
        Q = math.hypot(q2, q3)
        theta = math.degrees(math.acos(max(-1.0, min(1.0, q3 / Q)))) if Q > 1e-9 else 0.0
        return float(Q), float(theta), float(phi2)
    # N == 5
    Q = q2
    return float(Q), None, float(phi2)


def classify_pucker(N: int, Q: float, theta: Optional[float],
                    phi: Optional[float]) -> str:
    """Pucker-type label from (Q, theta, phi).  Invariant to ring numbering."""
    if Q < Q_PLANAR_MAX:
        return "planar"
    if Q < Q_PUCKERED_MIN:
        return "near-planar"           # half-flat, no well-formed type asserted
    if N == 6 and theta is not None:
        dev = min(theta, 180.0 - theta)      # chair-ness (invariant)
        if dev <= CHAIR_MAX_DEV:
            return "chair"
        if dev >= BOAT_MIN_DEV:
            res = phi % 60.0 if phi is not None else 30.0
            res = min(res, 60.0 - res)
            return "boat" if res < _PHI6_HALF else "twist-boat"
        return "half-chair/envelope"          # transition region (~33..45)
    if N == 5 and phi is not None:
        res = phi % 36.0
        res = min(res, 36.0 - res)
        return "envelope" if res < _PHI5_HALF else "twist"
    return "puckered"


# ---------------------------------------------------------------------------
def _ring_is_bridged_or_fused(ring: List[int], adj: List[List[int]],
                              syms: Sequence[str]) -> bool:
    """UNIVERSAL fusion/bridge test (any ring size, cage, bicyclic): with the
    ring's OWN bonds removed, is there an external path (through non-ring, non-H,
    non-metal atoms, length <= _BRIDGE_MAX_DEPTH) connecting two ring atoms?  Such
    a bridge (bicyclo[2.2.2]/DABCO/bispidine/norbornane/decalin fusion) rigidly
    fixes the pucker.  Catches fusion with rings of ANY size — not just the
    enumerated 5/6-rings — so a 6-ring fused into a macrocycle/cage is caught."""
    rset = set(ring)
    N = len(ring)
    ring_bonds = set()
    for k in range(N):
        a, b = ring[k], ring[(k + 1) % N]
        ring_bonds.add((a, b))
        ring_bonds.add((b, a))
    for a in ring:
        # BFS from ring atom a through NON-ring heavy atoms; reaching another ring
        # atom = an external bridge/fusion.
        seen = {a}
        frontier = [(a, 0)]
        while frontier:
            cur, dep = frontier.pop()
            if dep >= _BRIDGE_MAX_DEPTH:
                continue
            for nb in adj[cur]:
                if (cur, nb) in ring_bonds:
                    continue                          # never traverse the ring itself
                if syms[nb] == "H" or syms[nb] in _COORD_METALS:
                    continue
                if nb in rset and nb != a:
                    return True                       # external path -> bridged/fused
                if nb in seen or nb in rset:
                    continue
                seen.add(nb)
                frontier.append((nb, dep + 1))
    return False


def _ring_is_constrained(ring: List[int], all_rings: List[List[int]],
                         adj: List[List[int]], syms: Sequence[str],
                         P: np.ndarray) -> bool:
    """A ring is CONSTRAINED (its pucker is not free -> never high-energy-flagged):
      * fused / spiro: shares >=1 atom with ANOTHER enumerated 5/6-ring;
      * bridged / cage / fused-into-any-size-ring: an external bridge connects two
        ring atoms (_ring_is_bridged_or_fused);
      * chelating: any ring atom lies within M-D distance of a metal (BROAD set:
        a chelate/metallacycle ring adopts en/dach/twist/boat forms by design)."""
    rset = set(ring)
    for other in all_rings:
        if other is ring:
            continue
        if rset & set(other):
            return True                       # spiro / small-ring fusion
    if _ring_is_bridged_or_fused(ring, adj, syms):
        return True
    # metal coordination — BROAD set + covalent-radius cutoff (metals absent from
    # bd graph -> test directly; bd's 0.9-A default metal radius under-estimates the
    # M-D bond, so use per-metal radii + slack: a chelate ring is never "free").
    for i in ring:
        icov = bd._COV.get(syms[i], 0.9)
        for m in range(len(syms)):
            if syms[m] in _COORD_METALS:
                cutoff = _METAL_COV[syms[m]] + icov + _MD_SLACK
                d = float(np.linalg.norm(P[i] - P[m]))
                if d < cutoff:
                    return True
    return False


def _ring_all_sp3(ring: List[int], adj: List[List[int]], P: np.ndarray,
                  syms: Sequence[str]) -> bool:
    """True iff EVERY ring atom is an unambiguous sp3 ring member (a true chair
    minimum exists only for a fully-saturated ring; one sp2 vertex changes the
    preferred conformer to half-chair/sofa, so those are NOT high-energy-flagged)."""
    return all(mp._sp3_ring_atom(i, adj, P, syms) for i in ring)


# ---------------------------------------------------------------------------
def ring_conformations(syms: Sequence[str], P) -> List[Dict]:
    """Per-ring pucker DESCRIPTOR records (PRIMARY product — data for a
    completeness axis).  One record per 5/6-membered ring:
      {
        'ring'        : [ring atom indices, ring order],
        'N'           : 5 | 6,
        'Q'           : Cremer-Pople amplitude (A),
        'theta'       : polar angle (deg, 6-ring) | None,
        'phi'         : m=2 phase (deg) | None,
        'pucker_type' : 'chair'|'boat'|'twist-boat'|'half-chair/envelope'|
                        'envelope'|'twist'|'planar'|'near-planar',
        'saturated'   : all ring atoms sp3 (bool),
        'constrained' : fused/spiro/bridged or metal-chelating (bool),
        'high_energy' : saturated & unconstrained 6-ring in boat/twist (bool),
      }
    Deterministic, graph-only.  'high_energy' is the conservative per-frame flag."""
    P = np.asarray(P, dtype=float)
    adj = mp._adjacency(syms, P)
    rings = mp._find_rings(adj, syms, sizes=(5, 6))
    ordered_rings: List[List[int]] = []
    for ring in rings:
        o = mp._order_ring(ring, adj)
        if o is not None and len(o) in (5, 6) and not mp._is_phantom_ring(o, adj, P, syms):
            ordered_rings.append(o)
    out: List[Dict] = []
    for ring in ordered_rings:
        N = len(ring)
        Q, theta, phi = cremer_pople_full(P[ring])
        ptype = classify_pucker(N, Q, theta, phi)
        saturated = _ring_all_sp3(ring, adj, P, syms)
        constrained = _ring_is_constrained(ring, ordered_rings, adj, syms, P)
        high_energy = bool(
            N == 6 and saturated and not constrained
            and Q >= Q_PUCKERED_MIN and theta is not None
            and min(theta, 180.0 - theta) >= BOAT_MIN_DEV
        )
        out.append({
            "ring": ring,
            "N": N,
            "Q": round(Q, 4),
            "theta": (round(theta, 1) if theta is not None else None),
            "phi": (round(phi, 1) if phi is not None else None),
            "pucker_type": ptype,
            "saturated": bool(saturated),
            "constrained": bool(constrained),
            "high_energy": high_energy,
        })
    return out


def high_energy_pucker_violations(syms: Sequence[str], P) -> List[Dict]:
    """Conservative per-frame flag: saturated, unconstrained 6-ring built as a
    boat / twist-boat (high-energy form where a chair is the minimum)."""
    return [r for r in ring_conformations(syms, P) if r["high_energy"]]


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
        # self-test: ideal chair vs ideal boat cyclohexane (C6H12 heavy skeleton)
        # chair coords (D3d), r=1.54 C-C
        import numpy as _np
        chair = _np.array([
            [1.261, 0.728, 0.229], [1.261, -0.728, -0.229], [0.0, -1.456, 0.229],
            [-1.261, -0.728, -0.229], [-1.261, 0.728, 0.229], [0.0, 1.456, -0.229]])
        symsC = ["C"] * 6
        # decorate each C with 2 H to force sp3 (all-sp3 gate) — crude but sufficient
        Hs = []
        symsH = list(symsC)
        for p in chair:
            d = p / _np.linalg.norm(p)
            Hs.append(p + 0.9 * d + _np.array([0, 0, 0.6]))
            Hs.append(p + 0.9 * d - _np.array([0, 0, 0.6]))
            symsH += ["H", "H"]
        allP = _np.vstack([chair, _np.array(Hs)])
        recs = ring_conformations(symsH, allP)
        print("chair test:", json.dumps(recs, indent=2))
        sys.exit(0)
    s, P = _rf(sys.argv[1])
    recs = ring_conformations(s, P)
    print(json.dumps(recs, indent=2))
    hi = [r for r in recs if r["high_energy"]]
    print(f"HIGH-ENERGY pucker rings: {len(hi)}")

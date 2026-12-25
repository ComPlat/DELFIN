#!/usr/bin/env python3
"""metric_pucker.py — CCDC-calibrated RING PUCKERING metric (Cremer & Pople 1975).

Geometry-only, deterministic, graph-only.  Catches the blind spot central to the
DELFIN hapto failures:

  * a SATURATED / sp3 ring (cyclohexane chair, η4-COD ene-saturated CH2-CH2,
    cyclophosphazene P3N3) MUST be PUCKERED.  The builder FLATTENS it into a
    plane (the flattened-COD-ring crystal defect) -> Q collapses to ~0 -> FLAG.
  * an AROMATIC ring (all-sp2 in an aromatic system: benzene, η6-arene,
    pyridine) MUST be ~PLANAR -> Q ≈ 0.  If the builder PUCKERS it -> Q grows
    -> FLAG.

The expected planar/puckered state is inferred PER RING from the geometric
hybridisation of its atoms (local-neighbour planarity), so the metric needs only
(syms, P) — no SMILES, no SYBYL labels, no element/refcode shortcuts.

Cremer–Pople puckering amplitude (Å):
  N=6: q2,phi2 (m=2) and q3 (m=3);  Q = sqrt(q2^2 + q3^2);  cos(theta)=q3/Q
  N=5: q2,phi2;                     Q = |q2|;               theta undefined

Calibration (see iters/METRIC_PUCKER_CALIBRATION_2026_05_21.md): thresholds are
read off the CCDC ground-truth Q-distributions (aromatic rings vs sp3 rings).

Public API:  pucker_violations(syms, P) -> list of dict records
  each record: {ring (atom indices), N, Q, theta, expected, observed, verdict, ...}
"""
from __future__ import annotations

import math
import os
import sys
from typing import Dict, List, Optional, Sequence, Tuple

import numpy as np

import delfin.manta._bond_decollapse as bd  # _geometric_bonds, _is_metal, _ideal_bond, _COV

from delfin.crystaltables import table

# ---------------------------------------------------------------------------
# Calibrated thresholds (Å).  Derived from the CCDC Q-distributions:
#   aromatic 6-rings: Q  median ~0.03, p95 ~0.10   -> planar band Q < 0.18
#   sp3      6-rings: Q  median ~0.55, p5  ~0.30   -> puckered band Q > 0.18
#   sp3      5-rings: Q  median ~0.40, p5  ~0.20
# A flat-but-should-pucker error drives a saturated ring to Q ~ 0; an aromatic
# ring forced to pucker drives Q well above the aromatic p95.  We use a single
# decision threshold with a hysteresis dead-band so near-boundary rings (e.g.
# half-chair, envelope-flat conformers) are not spuriously flagged.
# Calibrated on the 62-structure CCDC ground truth (see report):
#   aromatic-expected rings: Q  p99 = 0.085, single strained outlier 0.288
#   sp3-expected      rings: Q  min = 0.075 (half-sat 5-ring), bulk >= 0.37
Q_PLANAR_MAX = table("pucker_q_planar_max", default=0.30, source="COD",
                     what="aromatic ring pucker threshold Q, COD-refit 2026-05-27 (metric_pucker)")      # aromatic ring ABOVE this Q -> PUCKERED defect (flag);
#                          set above the strained-benzene outlier (0.288) so real
#                          crystal distortion of a true aromatic is not a FP.
Q_SP3_MIN = table("pucker_q_sp3_min", default=0.05, source="COD",
                  what="sp3 ring flatten threshold Q, COD-refit 2026-05-27 (metric_pucker)")         # sp3 ring BELOW this Q -> FLATTENED defect (flag).
#                          COD-refit 2026-05-27: clean-COD sp3 Q p5=0.040, p10=0.092
#                          -> old 0.15 lay ABOVE p10 (flagged real near-flat envelope/
#                          half-sat rings = the pucker FP driver, 3.4% file-FP). 0.05
#                          (~p6) -> clean-FP ~0; a genuinely flattened ring collapses
#                          to Q ~ 0, still far under this floor (catch preserved).
# (dead-band 0.15..0.30 absorbs envelope/half-chair sp3 rings and mildly
#  distorted aromatics, holding the CCDC false-positive rate at 0.)

# Hybridisation inference: an atom is treated as PLANAR (sp2 / aromatic) when its
# heavy+H neighbours are coplanar with it within this perpendicular tolerance (Å).
SP2_PLANARITY_TOL = 0.30
# A ring is AROMATIC-expected when this fraction of ring atoms are planar AND the
# ring itself is (nearly) flat in the ground truth sense is NOT required — the
# expectation comes purely from hybridisation so a puckered aromatic ring is
# still EXPECTED planar (and therefore flagged).
AROMATIC_RING_PLANAR_FRAC = 0.80

# Crystallographic disorder guard: CCDC ground-truth structures with partial-
# occupancy / disorder carry SUPERIMPOSED heavy atoms (heavy-heavy pairs at
# 0.2-1.0 Å).  These create spurious high-degree "atoms" that wreck both ring
# enumeration and hybridisation inference.  We drop any heavy-heavy contact
# shorter than this fraction of the element-pair ideal length — such a contact
# is never a real bond, it is two alternative positions of the same atom.
COLLAPSE_BOND_MIN = 0.60   # heavy-heavy bond shorter than 0.60·Σcov -> disorder


# ---------------------------------------------------------------------------
def _adjacency(syms: Sequence[str], P: np.ndarray) -> List[List[int]]:
    """Heavy-heavy + X-H geometric bond graph (metals excluded), atom-order
    independent.  Reuses the production bond definition (1.30·Σcov) so the graph
    is bit-identical to the builder/corrector pipeline, then drops disorder
    contacts (< COLLAPSE_BOND_MIN·Σcov) that are superimposed-atom artefacts."""
    n = len(syms)
    adj: List[List[int]] = [[] for _ in range(n)]
    for i, j in bd._geometric_bonds_frame(syms, P):
        d = float(np.linalg.norm(P[i] - P[j]))
        if d < COLLAPSE_BOND_MIN * bd._ideal_bond(syms[i], syms[j]):
            continue  # disorder / superimposed-atom contact, not a bond
        adj[i].append(j)
        adj[j].append(i)
    return adj


def _find_rings(adj: List[List[int]], syms: Sequence[str],
                sizes=(5, 6)) -> List[List[int]]:
    """Enumerate all simple cycles of the requested sizes via bounded DFS over the
    heavy-atom subgraph.  H atoms and metals are excluded from ring membership.
    Deterministic: rings returned as canonical (rotation/reflection-min) tuples,
    de-duplicated, in sorted order."""
    n = len(syms)
    heavy = [i for i in range(n)
             if syms[i] != "H" and not bd._is_metal(syms[i])]
    heavy_set = set(heavy)
    maxlen = max(sizes)
    found: set = set()

    def canon(cycle: List[int]) -> Tuple[int, ...]:
        # rotate so smallest index first, then pick lexicographically smaller
        # of forward/backward orientation -> unique key per undirected cycle
        m = cycle.index(min(cycle))
        fwd = tuple(cycle[m:] + cycle[:m])
        rev = tuple([fwd[0]] + list(reversed(fwd[1:])))
        return min(fwd, rev)

    def dfs(start: int, cur: int, path: List[int]):
        for nb in adj[cur]:
            if nb not in heavy_set:
                continue
            if nb == start and len(path) in sizes:
                found.add(canon(path[:]))
                continue
            if nb in path:
                continue
            if len(path) >= maxlen:
                continue
            path.append(nb)
            dfs(start, nb, path)
            path.pop()

    for s in heavy:
        dfs(s, s, [s])

    return [list(t) for t in sorted(found)]


def _is_planar_atom(idx: int, adj: List[List[int]], P: np.ndarray,
                    syms: Sequence[str]) -> Optional[bool]:
    """Geometric sp2/sp3 classification: True=planar(sp2/aromatic),
    False=pyramidal(sp3).  Returns None when undecidable (degree<3).

    For a 3-coordinate centre we check the perpendicular distance of the centre
    from the plane of its three neighbours; for 4-coordinate we use the SVD
    flatness of the neighbour cloud (smallest singular value)."""
    nbrs = adj[idx]
    if len(nbrs) < 3:
        return None
    if len(nbrs) == 3:
        a, b, c = (P[k] for k in nbrs)
        nrm = np.cross(b - a, c - a)
        ln = np.linalg.norm(nrm)
        if ln < 1e-9:
            return True
        nrm /= ln
        oop = abs(float(np.dot(P[idx] - a, nrm)))
        return oop < SP2_PLANARITY_TOL
    # degree >= 4 -> sp3 by definition (cannot be a planar 3-connected sp2)
    return False


def _sp3_ring_atom(idx: int, adj: List[List[int]], P: np.ndarray,
                   syms: Sequence[str]) -> bool:
    """UNAMBIGUOUS sp3 ring-member test (conservative: only True when certain).

    A ring atom is sp3 (tetrahedral, forces the ring to pucker) when it is BOTH
    H-saturated/over-3-coordinate AND geometrically pyramidal:
      * C : 4 substituents (degree 4)  — a ring CH2 / CHR / CR2 sp3 carbon.
      * N : degree 3 AND pyramidal (out-of-plane > SP2_PLANARITY_TOL) — sp3 amine
            (an sp2/aromatic/amide N is planar, degree 3 but flat -> NOT sp3).
      * O,S: degree 2 in-ring is always sp3-like (ether/thioether bridge).
      * P : degree 3 pyramidal, or degree>=4 — phosphine / phosphorane.
    The H-count / coordination requirement removes aromatic carbons (deg 3, 0-1 H)
    even when crystallographic disorder perturbs their planarity, so flat aromatic
    rings are never mis-read as "should pucker"."""
    s = syms[idx]
    deg = len(adj[idx])
    if s == "C":
        return deg >= 4
    if s in ("O", "S"):
        return True  # 2-coordinate ring ether/thioether is inherently sp3
    if s in ("N", "P", "As", "Sb"):
        if deg >= 4:
            return True
        if deg == 3:
            pl = _is_planar_atom(idx, adj, P, syms)
            return pl is False  # pyramidal pnictogen -> sp3
    return False


def _is_phantom_ring(ring: List[int], adj: List[List[int]], P: np.ndarray,
                     syms: Sequence[str]) -> bool:
    """Reject rings that are crystallographic-disorder artefacts rather than real
    chemical cycles.  Two tell-tales (both deterministic, geometry-only):
      (1) any ring atom is over-coordinated beyond its chemical maximum valence
          (e.g. a P or C with 5-7 neighbours = superimposed disorder copies);
      (2) any ring bond is unphysically long (> 1.30·Σcov) — the cycle hops
          between two alternative conformations.
    """
    _MAX_DEGREE = {"C": 4, "N": 4, "O": 3, "S": 4, "P": 5, "B": 4,
              "Si": 4, "As": 4, "Se": 3, "Sb": 5, "Te": 3,
              "F": 1, "Cl": 1, "Br": 1, "I": 1}
    for i in ring:
        if len(adj[i]) > _MAX_DEGREE.get(syms[i], 6):
            return True
    N = len(ring)
    for k in range(N):
        a, b = ring[k], ring[(k + 1) % N]
        d = float(np.linalg.norm(P[a] - P[b]))
        if d > 1.30 * bd._ideal_bond(syms[a], syms[b]):
            return True
    return False


def _ring_hybrid_expectation(ring: List[int], adj: List[List[int]],
                             P: np.ndarray, syms: Sequence[str]) -> str:
    """Decide expected pucker state from ring-atom hybridisation alone.
      'planar'   -> aromatic / all-sp2 ring (benzene, pyridine, arene)
      'puckered' -> saturated ring with >=2 sp3 members (cyclohexane, THF,
                    piperidine, η4-COD ene-saturated CH2-CH2, cyclophosphazene)
      'either'   -> mixed / undecidable / disorder phantom (no flag)"""
    if _is_phantom_ring(ring, adj, P, syms):
        return "either"
    # 1) UNAMBIGUOUS sp3-CARBON test (a degree-4 carbon is tetrahedral even when
    #    distorted) — composition-based, so it survives a flatten mutation.
    n_sp3_C = sum(1 for i in ring if syms[i] == "C" and len(adj[i]) >= 4)

    # 2) AROMATIC test by COMPOSITION, NOT by current planarity — so a ring the
    #    builder has wrongly PUCKERED is still recognised as aromatic (re-inferring
    #    sp2 from the corrupted geometry would defeat the false-negative test).
    #    Criterion: NO sp3 carbon AND every vertex is a conjugatable C/N/O/S with
    #    <=1 H and <=3 heavy neighbours (a π-system vertex, never tetrahedral).
    arom_ok = (n_sp3_C == 0)
    if arom_ok:
        for i in ring:
            if syms[i] not in ("C", "N", "O", "S"):
                arom_ok = False
                break
            h = sum(1 for k in adj[i] if syms[k] == "H")
            heavy_deg = sum(1 for k in adj[i] if syms[k] != "H")
            if h > 1 or heavy_deg > 3:
                arom_ok = False
                break
    if arom_ok:
        return "planar"

    # 3) SATURATED test: ring MUST pucker when sp3 atoms dominate (>=3 of 5/6).
    #    A small ring with only 1-2 sp3 vertices next to a conjugated/amidine
    #    fragment (e.g. 2-imidazoline) is legitimately near-planar -> 'either'.
    n_sp3 = sum(1 for i in ring if _sp3_ring_atom(i, adj, P, syms))
    if n_sp3 >= 3:
        return "puckered"
    return "either"


# ---------------------------------------------------------------------------
def cremer_pople(coords: np.ndarray) -> Tuple[float, Optional[float], List[float]]:
    """Cremer–Pople puckering analysis for an N-membered ring (N>=4).

    coords: (N,3) ring-atom positions IN RING ORDER (consecutive bonded atoms).
    Returns (Q, theta_deg | None, z_displacements).
      Q     : total puckering amplitude (Å)  = sqrt(sum z_j^2)  (== sqrt(sum over
              amplitudes) ; for N=5 equals |q2|, for N=6 equals sqrt(q2^2+q3^2))
      theta : polar pucker angle for N=6 (deg), else None
    """
    R = np.asarray(coords, dtype=float)
    N = R.shape[0]
    # 1) geometric centre at origin
    R = R - R.mean(axis=0)
    j = np.arange(N)
    # 2) mean plane reference vectors (Cremer-Pople eq. 2/3)
    Rp = (R * np.sin(2 * math.pi * j / N)[:, None]).sum(axis=0)
    Rpp = (R * np.cos(2 * math.pi * j / N)[:, None]).sum(axis=0)
    nvec = np.cross(Rp, Rpp)
    ln = np.linalg.norm(nvec)
    if ln < 1e-12:
        return 0.0, None, [0.0] * N
    nvec /= ln
    # 3) perpendicular displacements
    z = R @ nvec
    Q = float(math.sqrt(float(np.sum(z * z))))
    theta = None
    if N == 6:
        # q3 (chair/boat axis) and (q2, phi2)
        q3 = math.sqrt(1.0 / N) * float(np.sum(z * np.cos(math.pi * j)))
        c2 = math.sqrt(2.0 / N) * float(np.sum(z * np.cos(2 * math.pi * 2 * j / N)))
        s2 = -math.sqrt(2.0 / N) * float(np.sum(z * np.sin(2 * math.pi * 2 * j / N)))
        q2 = math.sqrt(c2 * c2 + s2 * s2)
        Qtot = math.sqrt(q2 * q2 + q3 * q3)
        if Qtot > 1e-9:
            theta = math.degrees(math.acos(max(-1.0, min(1.0, q3 / Qtot))))
        Q = float(Qtot)
    return Q, theta, [float(v) for v in z]


def _order_ring(ring: List[int], adj: List[List[int]]) -> Optional[List[int]]:
    """Return ring atoms in connected ring order (consecutive atoms bonded).
    None if the set is not a single simple cycle in the graph."""
    rs = set(ring)
    start = ring[0]
    order = [start]
    prev = None
    cur = start
    for _ in range(len(ring) - 1):
        nxt = [k for k in adj[cur] if k in rs and k != prev]
        if not nxt:
            return None
        prev, cur = cur, nxt[0]
        order.append(cur)
    # closure check
    if start not in adj[cur]:
        return None
    return order


# ---------------------------------------------------------------------------
def pucker_violations(syms: Sequence[str], P) -> List[Dict]:
    """Per-ring Cremer–Pople puckering mismatch detector.

    Returns a list of records (one per 5/6-membered ring that yields a verdict):
      {
        'ring'    : [ring atom indices, ring order],
        'N'       : ring size (5 or 6),
        'Q'       : total puckering amplitude (Å),
        'theta'   : polar pucker angle (deg) for 6-rings else None,
        'expected': 'planar' | 'puckered',
        'observed': 'planar' | 'puckered',
        'verdict' : 'OK' | 'FLAT_BUT_SHOULD_PUCKER' | 'PUCKERED_BUT_SHOULD_PLANAR',
      }
    Only rings whose hybridisation gives a definite expectation are scored;
    'either' rings are skipped (no flag).  Deterministic, graph-only."""
    P = np.asarray(P, dtype=float)
    adj = _adjacency(syms, P)
    # RING SIZES (2026-07-29, env, default = the historic 5/6 only).  The classifier only ever looked
    # at five- and six-rings, so seven- and eight-membered rings had no conformation axis at all.
    # Cremer-Pople generalises to any N (theta stays 6-ring-only, which the record below reflects), and
    # for N >= 7 the expectation is unambiguous: a saturated large ring is puckered, never planar.
    # Four-rings are deliberately NOT added -- small-ring strain has its own rules and the
    # hybridisation expectation would misfire there.
    # Metallacycles are deliberately NOT added either, and that is the more important decision: the
    # expectation here comes from _ring_hybrid_expectation, and hybridisation has no meaning for a
    # metal vertex.  The metallacycle conformation defect is already owned by the torsion band
    # (C-C|m carries a measured crystal p50 of 54 deg against our 0-5 deg), and duplicating one
    # criterion across two axes is how thresholds silently drift apart.
    _sizes = (5, 6, 7, 8) if os.environ.get("DELFIN_EYE_PUCKER_LARGE", "0") == "1" else (5, 6)
    rings = _find_rings(adj, syms, sizes=_sizes)
    out: List[Dict] = []
    for ring in rings:
        ordered = _order_ring(ring, adj)
        if ordered is None or len(ordered) not in _sizes:
            continue
        expected = _ring_hybrid_expectation(ordered, adj, P, syms)
        if expected == "either":
            continue
        Q, theta, _z = cremer_pople(P[ordered])
        N = len(ordered)
        if expected == "planar":
            observed = "puckered" if Q > Q_PLANAR_MAX else "planar"
            verdict = "PUCKERED_BUT_SHOULD_PLANAR" if observed == "puckered" else "OK"
        else:  # expected puckered
            observed = "planar" if Q < Q_SP3_MIN else "puckered"
            verdict = "FLAT_BUT_SHOULD_PUCKER" if observed == "planar" else "OK"
        out.append({
            "ring": ordered,
            "N": N,
            "Q": round(Q, 4),
            "theta": (round(theta, 1) if theta is not None else None),
            "expected": expected,
            "observed": observed,
            "verdict": verdict,
        })
    return out


# ---------------------------------------------------------------------------
def _violations_only(syms, P) -> List[Dict]:
    return [r for r in pucker_violations(syms, P) if r["verdict"] != "OK"]


if __name__ == "__main__":
    import glob
    import os
    try:
        # private calibration helper (mol2 reader), not part of Weddell
        from ccdc_metric_calibration import parse_mol2
    except ImportError:
        parse_mol2 = None

    # usage: metric_pucker.py ccdc <folder of reference .mol2 crystals>
    arg = sys.argv[1] if len(sys.argv) > 1 else ""
    CCDC = sys.argv[2] if len(sys.argv) > 2 else None
    if arg == "ccdc":
        if parse_mol2 is None:
            raise SystemExit("the crystal self-test needs the private mol2 reader "
                             "(ccdc_metric_calibration), which is not shipped")
        if not CCDC:
            raise SystemExit("usage: metric_pucker.py ccdc <folder of reference .mol2 crystals>")
        files = sorted(glob.glob(os.path.join(CCDC, "*.mol2")))
        for f in files:
            syms, Pc, _ = parse_mol2(f)
            if len(syms) < 4:
                continue
            recs = pucker_violations(syms, Pc)
            v = [r for r in recs if r["verdict"] != "OK"]
            if v:
                print(f"{os.path.basename(f):16s} rings={len(recs)} VIOL={len(v)}")
                for r in v:
                    print(f"    {r}")

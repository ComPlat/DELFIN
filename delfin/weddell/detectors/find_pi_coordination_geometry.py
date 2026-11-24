#!/usr/bin/env python3
"""find_pi_coordination_geometry.py — the metal-vs-π-plane eye (user 2026-07-04: "does Weddell see when
the metal is coordinated wrongly — keyword: metal in the π-plane?").

An η-coordinated π-face (Cp η5, arene η6, allyl η3, ...) binds the metal ABOVE the ring centroid,
along the ring normal, at a physical perpendicular distance (η6-arene ~1.5-1.8 Å, η5-Cp ~1.7-2.0 Å).
A mis-built complex can instead place the metal IN the ring plane (perpendicular distance ~0 — a
σ-like / slipped geometry that is chemically wrong for an η-face) or slip it far off the face. The
existing detectors see ring PLANARITY and η-block CONNECTIVITY but NOT this metal-vs-plane geometry.

This detector, per η-face (>=3 contiguous ring carbons each within η-contact of the same metal):
  * fit the ring plane (centroid + unit normal via covariance power-iteration);
  * d_perp   = |(M - centroid) . normal|      (should be ~1.4-2.1 Å for a true η-face)
  * lateral  = |(M - centroid) - d_perp*n|     (metal projects near the centroid: small)
  * FIRE 'metal_in_pi_plane' if d_perp < 0.90 Å (metal sits in/near the π-plane = wrong η-coord);
  * FIRE 'pi_face_slip'     if lateral > ring_radius + 0.6 (metal slipped off the π-face).
Geometry-only, license-clean, deterministic. Calibrated to be SILENT on real CCDC η-complexes
(their metal sits well above the plane) and to FIRE on the metal-in-plane construction error.
"""
from __future__ import annotations
import numpy as np

_COV = {"H":0.31,"B":0.84,"C":0.76,"N":0.71,"O":0.66,"F":0.57,"P":1.07,"S":1.05,"Cl":1.02,
        "Sc":1.70,"Ti":1.60,"V":1.53,"Cr":1.39,"Mn":1.39,"Fe":1.32,"Co":1.26,"Ni":1.24,
        "Cu":1.32,"Zn":1.22,"Y":1.90,"Zr":1.75,"Nb":1.64,"Mo":1.54,"Tc":1.47,"Ru":1.46,
        "Rh":1.42,"Pd":1.39,"Ag":1.45,"Cd":1.44,"La":2.07,"Hf":1.75,"Ta":1.70,"W":1.62,
        "Re":1.51,"Os":1.44,"Ir":1.41,"Pt":1.36,"Au":1.36,"Hg":1.32,"M2":1.4}
_METALS = set("Sc Ti V Cr Mn Fe Co Ni Cu Zn Y Zr Nb Mo Tc Ru Rh Pd Ag Cd La Hf Ta W Re Os Ir Pt Au Hg".split())
_PERP_MIN = 0.90        # metal below this above the plane = "in the pi-plane" (wrong η-coord)
_PERP_MAX = 2.60        # above this = not really η-bound (informational, not fired)
_ETA_SPREAD_MAX = 0.90  # a genuine η-face is near-equidistant; larger spread = σ-edge/slip, NOT an η-face
_ETA_LATERAL_FR = 0.80  # metal must project within this fraction of ring radius (over the centroid)


def _plane(points):
    c = points.mean(axis=0)
    M = np.zeros((3, 3))
    for p in points:
        d = p - c
        M += np.outer(d, d)
    # smallest-eigenvector = plane normal (power-iterate on M's deflation via inverse-ish: use eigh)
    w, v = np.linalg.eigh(M)
    n = v[:, 0]
    n = n / (np.linalg.norm(n) + 1e-12)
    return c, n


def _rings(syms, P):
    """Geometric carbon rings (5- or 6-membered) via covalent bonds — enough for Cp/arene η-faces."""
    n = len(syms)
    cbond = [[] for _ in range(n)]
    for i in range(n):
        if syms[i] != "C":
            continue
        for j in range(i + 1, n):
            if syms[j] != "C":
                continue
            d = float(np.linalg.norm(P[i] - P[j]))
            if d < 1.30 * (_COV["C"] + _COV["C"]):
                cbond[i].append(j); cbond[j].append(i)
    rings = []
    # find small cycles (5/6) by DFS from each carbon (bounded, deterministic)
    def dfs(start, cur, path, depth):
        last = path[-1]
        for nb in cbond[last]:
            if nb == start and depth >= 5:
                rings.append(tuple(sorted(path))); return
            if nb in path or depth >= 6:
                continue
            dfs(start, cur, path + [nb], depth + 1)
    for s in range(n):
        if syms[s] == "C" and len(cbond[s]) >= 2:
            dfs(s, s, [s], 1)
    # dedup
    uniq = []; seen = set()
    for r in rings:
        if 5 <= len(r) <= 6 and r not in seen:
            seen.add(r); uniq.append(r)
    return uniq


def analyze(syms, P):
    """Return list of pi-coordination anomalies. Empty = clean."""
    P = np.asarray(P, dtype=float)
    metals = [i for i, s in enumerate(syms) if s in _METALS]
    if not metals:
        return []
    out = []
    for ring in _rings(syms, P):
        pts = P[list(ring)]
        c, n = _plane(pts)
        rad = float(np.mean([np.linalg.norm(p - c) for p in pts]))
        for m in metals:
            # A genuine η-face = >=3 ring carbons at a TIGHT, NEAR-EQUIDISTANT M-C contact (no slack):
            # this rejects σ-bound aryls (one short M-C, rest monotonically far — cyclometalation) and
            # phenyl-edge grazes, which are correct geometries the old +0.5-slack cutoff mis-called η-faces.
            eta_cut = 1.30 * (_COV.get(syms[m], 1.4) + _COV["C"])
            dmc = sorted(float(np.linalg.norm(P[ri] - P[m])) for ri in ring)
            close = [d for d in dmc if d <= eta_cut]
            if len(close) < 3:                              # <3 tight contacts = not an η-face
                continue
            if close[-1] - close[0] > _ETA_SPREAD_MAX:      # monotonic spread = σ-edge/slip, not haptic
                continue
            v = P[m] - c
            d_perp = abs(float(np.dot(v, n)))
            lateral = float(np.linalg.norm(v - np.dot(v, n) * n))
            if d_perp < _PERP_MIN and lateral < _ETA_LATERAL_FR * rad:
                # metal collapsed INTO the π-plane WHILE projecting over the centroid = wrong η-coord
                out.append({"type": "metal_in_pi_plane", "metal": m, "ring": list(ring),
                            "d_perp": round(d_perp, 2), "n_eta": len(close),
                            "detail": f"{syms[m]} sits {d_perp:.2f} Å from the η-ring plane it caps (should be ~1.5-2.0)"})
            elif lateral > rad + 0.6:
                out.append({"type": "pi_face_slip", "metal": m, "ring": list(ring),
                            "lateral": round(lateral, 2), "d_perp": round(d_perp, 2),
                            "detail": f"{syms[m]} slipped {lateral:.2f} Å off the η-face centre (ring r~{rad:.2f})"})
    return out


def realism_penalty(syms, P):
    """Scalar penalty for the whole-system realism score: 2.0 per metal-in-plane, 1.0 per slip."""
    a = analyze(syms, P)
    return sum(2.0 if x["type"] == "metal_in_pi_plane" else 1.0 for x in a)


if __name__ == "__main__":
    import sys
    L = [l for l in open(sys.argv[1]).read().splitlines() if l.strip()]
    n = int(L[0].split()[0]); syms = []; P = []
    for ln in L[2:2 + n]:
        p = ln.split(); syms.append(p[0]); P.append([float(p[1]), float(p[2]), float(p[3])])
    import json
    print(json.dumps(analyze(syms, np.array(P)), indent=2))

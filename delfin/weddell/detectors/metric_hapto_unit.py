#!/usr/bin/env python3
"""metric_hapto_unit.py — hapto (η) coordination checked as a UNIT, not as point donors
(User 2026-05-27: "haptos are almost always broken"; 2026-05-28 piano-stool crystal case:
M(Cp)(σL) where the Cp ring was built as 5 ISOLATED σ-donors at C-C 2.97 Å instead
of a bonded ring at 1.40 Å — the detector below previously missed this because it
required the carbons to already be mutually bonded).

The core reason point-donor metrics fail on η-ligands (Cp/arene/allyl/alkene): they
treat each ring carbon as an independent donor, so a metallocene looks like 5–6 donors
collapsed onto each other (the well-known CShM hapto-artefact).  The CORRECT description
treats the coordinated π-face as one unit and checks its geometry:

  1. RING PLANARITY        — the η-set (≥4 C, e.g. Cp/arene) must be planar.  Buckled/
                              collapsed ring = broken hapto.
  2. M-OVER-CENTROID       — the metal must sit over the π-face centroid: angle between
                              the ring-plane normal and the (M→centroid) vector ≈ 0.  A
                              large angle = the face is tilted away from M / ring stood
                              on edge (broken).
  3. SLIPPAGE              — M–C distances to the η-carbons must be ~uniform for
                              symmetric η5/η6.  A large spread = ring slipped (η5→η3→η1).
  4. **RING_FAILED_TO_FORM** — ≥4 near-M carbons but NONE are mutually bonded (no
                              connected component of size ≥3 in the C-C graph): the ring
                              was never built (the piano-stool class: 5 isolated σ-Cs instead of
                              a Cp ring).  Catches the planar-failure where mode 1 is
                              vacuously satisfied because the "ring" has no edges at all.

Localises to the metal + the η-carbon set.  Geometry-only, universal, deterministic.
Thresholds are chemically-bounded and FP-validated on clean COD (η-complexes pass).
"""
from typing import List, Dict, Sequence
import numpy as np
import sys
import os

import delfin.manta._bond_decollapse as bd  # noqa: E402

HAPTO_MC_MAX = 2.80      # M–C within this = candidate η contact (tightened: 2.95 let
#                          σ-aryl ortho-C / backbone C in as spurious η sets -> FP)
MIN_HAPTO = 3            # geometric checks only for ≥3 mutually-bonded near-C (η3+);
#                          η2 alkene is FP-prone and skipped here
PLANAR_TOL = 0.40        # max out-of-plane (A) for an η≥4 ring before "buckled"
OFFAXIS_TOL_DEG = 45.0   # normal-vs-(M→centroid) angle; larger = M not over the face
SLIP_SPREAD_TOL = 1.30   # (max−min) M–C spread (A) over the η-set before "slipped"


def _adj_carbons(syms: Sequence[str], P: np.ndarray, idxs):
    """Bond adjacency restricted to the carbon set `idxs` (covalent radius)."""
    adj = {i: set() for i in idxs}
    for a in idxs:
        for b in idxs:
            if a < b:
                rr = bd._COV.get("C", 0.76) * 2.0
                if np.linalg.norm(P[a] - P[b]) < 1.30 * rr:
                    adj[a].add(b); adj[b].add(a)
    return adj


def _components(adj):
    seen = set(); comps = []
    for s in adj:
        if s in seen:
            continue
        stack = [s]; comp = set()
        while stack:
            v = stack.pop()
            if v in seen:
                continue
            seen.add(v); comp.add(v)
            stack.extend(adj[v] - seen)
        comps.append(comp)
    return comps


def hapto_unit_violations(syms: Sequence[str], P) -> List[Dict]:
    """One dict per broken η-unit: mode in {hapto_nonplanar, hapto_offaxis, hapto_slip}."""
    P = np.asarray(P, dtype=float)
    n = len(syms)
    metals = [i for i in range(n) if bd._is_metal(syms[i])]
    recs: List[Dict] = []
    for mi in metals:
        near = [i for i in range(n) if syms[i] == "C" and not bd._is_metal(syms[i])
                and np.linalg.norm(P[i] - P[mi]) < HAPTO_MC_MAX]
        if len(near) < MIN_HAPTO:
            continue
        adj = _adj_carbons(syms, P, near)
        # Mode 4 (RING_FAILED): ≥4 near-M carbons but NO connected component ≥3 — they
        # should be a Cp/arene ring but were placed as isolated σ-donor vertices.
        # Discriminators:
        #   (a) M–C distance SPREAD < 0.30 Å (a real backbone-C set has wide variation;
        #       a "would-be ring" of equally-spaced σ-Cs has near-zero spread)
        #   (b) the candidate Cs are sp²-like (≤1 H each on average), NOT sp³ alkyl
        #       (M-CH3 sets have ≥2 H per C and are valid M-alkyl coordination,
        #       not broken rings — exclude them).
        comps_all = _components(adj)
        if len(near) >= 4 and not any(len(c) >= 3 for c in comps_all):
            mc = np.array([float(np.linalg.norm(P[c] - P[mi])) for c in near])
            spread = float(mc.max() - mc.min())
            # count H per candidate C (sp²-aromatic-like ≤1 H, not sp³ CH3 with 3 H)
            mean_h = 0.0
            for c in near:
                rh = bd._COV.get("H", 0.31) + bd._COV.get("C", 0.76)
                mean_h += sum(1 for k in range(n) if syms[k] == "H"
                              and np.linalg.norm(P[k] - P[c]) < 1.30 * rh)
            mean_h /= max(1, len(near))
            # additional discriminator: each near-M C must sit in a SMALL no-metal
            # fragment (≤4 heavy atoms) — the failed piano-stool Cs are bare/isolated
            # (each in a fragment of size 1-2), while COD's legitimate 4-σ-aryl ortho-Cs
            # belong to a full 6+-member aryl/pyridyl ring.  This single check separates
            # "ring never built" (small disconnected Cs) from "valid σ-aryl multi-coord".
            adj_no_m = {i: set() for i in range(n) if not bd._is_metal(syms[i]) and syms[i] != "H"}
            for a in list(adj_no_m):
                ra = bd._COV.get(syms[a], 0.9)
                for b in list(adj_no_m):
                    if a < b and np.linalg.norm(P[a] - P[b]) < 1.30 * (ra + bd._COV.get(syms[b], 0.9)):
                        adj_no_m[a].add(b); adj_no_m[b].add(a)
            def _comp_size(seed):
                seen = {seed}; stack = [seed]
                while stack:
                    v = stack.pop()
                    for u in adj_no_m.get(v, ()):
                        if u not in seen:
                            seen.add(u); stack.append(u)
                return len(seen)
            mean_comp_size = sum(_comp_size(c) for c in near) / len(near)
            if spread < 0.30 and mean_h <= 1.2 and mean_comp_size <= 4.0:
                recs.append({"metal_idx": mi, "hapto_carbons": sorted(near),
                             "n_hapto": len(near), "mode": "hapto_ring_failed",
                             "value": round(spread, 3),
                             "mean_h_per_c": round(mean_h, 2),
                             "verdict": "FLAG"})
                continue   # don't double-flag with per-component checks
        for comp in comps_all:
            if len(comp) < MIN_HAPTO:
                continue
            cs = sorted(comp)
            pts = np.array([P[c] for c in cs])
            centroid = pts.mean(axis=0)
            mc = np.array([float(np.linalg.norm(P[c] - P[mi])) for c in cs])
            spread = float(mc.max() - mc.min())
            mode = None; val = None
            if len(cs) >= 3:
                _, _, vt = np.linalg.svd(pts - centroid)
                normal = vt[2]
                oop = max(abs(float(np.dot(P[c] - centroid, normal))) for c in cs)
                mcv = P[mi] - centroid
                nmcv = np.linalg.norm(mcv)
                ang = (np.degrees(np.arccos(float(np.clip(
                    abs(np.dot(mcv / nmcv, normal)), 0.0, 1.0)))) if nmcv > 1e-6 else 90.0)
                if len(cs) >= 4 and oop > PLANAR_TOL:
                    mode, val = "hapto_nonplanar", round(oop, 3)
                elif ang > OFFAXIS_TOL_DEG:
                    mode, val = "hapto_offaxis", round(ang, 2)
                elif spread > SLIP_SPREAD_TOL:
                    mode, val = "hapto_slip", round(spread, 3)
            elif spread > SLIP_SPREAD_TOL:           # η2 set: only the spread test
                mode, val = "hapto_slip", round(spread, 3)
            if mode:
                recs.append({"metal_idx": mi, "hapto_carbons": cs, "n_hapto": len(cs),
                             "mode": mode, "value": val, "verdict": "FLAG"})
    return recs


if __name__ == "__main__":
    # self-test: a flat η5-Cp over Fe (good) vs a buckled one (flagged).
    th = np.linspace(0, 2 * np.pi, 6)[:5]
    ring = np.array([[1.2 * np.cos(t), 1.2 * np.sin(t), 0.0] for t in th])
    good = np.vstack([[0, 0, 1.8], ring])  # Fe over centroid
    syms = ["Fe"] + ["C"] * 5
    print("good η5:", hapto_unit_violations(syms, good))
    bad = good.copy(); bad[3, 2] += 1.2   # push one C out of plane
    print("buckled η5:", hapto_unit_violations(syms, bad))
    tilt = good.copy(); tilt[0] = [2.0, 0, 0.4]  # Fe off to the side
    print("offaxis η5:", hapto_unit_violations(syms, tilt))

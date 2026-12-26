#!/usr/bin/env python3
"""metal_bond_asymmetry.py — WEDDELL detector: reference-free M-L BOND-LENGTH OUTLIER /
trans-influence RADIAL ASYMMETRY.  License-clean, deterministic, NO SMILES needed.

BLIND SPOT (proven).  The reference-free core carries a metal-ligand length term
(`whole_system_anomaly`, `md`) that is COLLAPSE-ONLY: it flags an M-L SHORTER than its seating
target (the embed crush) and by construction "never flags too long".  The CShM / coord-angle
terms are ANGULAR.  So an M-L STRETCHED while still present -- Ir-Cl 2.415->2.850 A (1.18x) with
every angle and the CShM unchanged -- passes the whole battery (full_verdict n_hard=0).  No term
compares one M-L to its chemically-equivalent partners at the SAME metal.  This detector adds that
self-referential radial comparison.

THREE self-referential comparisons at each metal (sigma donors only; hapto eta-faces collapsed +
EXCLUDED, bridging donors EXCLUDED, terminal multiple bonds M=O/M#N/M=NR/M#C EXCLUDED -- those are
legitimately short and, sharing an element with a normal dative ligand trans to them, would
otherwise masquerade as asymmetry; same exclusion the core md-term uses):

  A. SAME-ELEMENT SIBLING (target-free, HARD).  Within a group of >=2 donors of the SAME element,
     longest/shortest.  Real clean p99.9 = 1.30, p99.99 = 1.36 (the tail is Cu(II) Jahn-Teller
     axial-vs-equatorial, which MUST pass).  Flag > 1.40 (above the JT tail)  ->  0/8000 held-out.
  B. SAME-ELEMENT TRANS PAIR (target-free, HARD).  Two mutually-trans (>150 deg) donors of the SAME
     element, longer/shorter -- the pure trans-influence axis.  Its clean spread is the TIGHTEST
     (Jahn-Teller elongates BOTH trans bonds equally, so the trans RATIO stays ~1): p99.9 = 1.22,
     p99.99 = 1.26; the extreme REAL tail (Ti-alkoxide 1.28, Os-boryl 1.32) reaches 1.32, so flag
     > 1.33 (above real trans-influence)  ->  0/8000 held-out.
  C. NORMALIZED CROSS-DONOR RADIAL OUTLIER (per-element k_E normalized, lone-outlier guarded,
     GATED).  The only check that sees a LONE stretched donor with no same-element sibling (the
     Cl of a piano-stool Ir build among N/O legs).  r_i = d_i/((covr_M+covr_E)*k_E); flag the top donor
     when r_top/median(r) exceeds the bound AND it is a LONE outlier (2nd-longest not comparably
     long -> excludes symmetric Jahn-Teller trans pairs) AND absolutely elongated.

HONEST CALIBRATION (offline, license-clean; CCDC only bakes the thresholds -- ships reference-free).
Measured on 20,000 clean reference crystals (offline calibration scripts).  Key finding for C: a
single M-L stretched ~18% (the piano-stool Ir-Cl build: ratio-to-median = 1.172) sits at clean ~p96, NOT p99.9 (clean C
p99.9 = 1.37) -- real crystals routinely have larger LONE radial asymmetry (Cu(II) square-pyramidal
apical elongation; soft-metal M-P/M-S weak contacts; early-TM d0).  So C canNOT be provably-silent
HARD; to fire on that Ir-Cl build it uses threshold 1.16 -> 0.81% clean fire (Cu, the Jahn-Teller ion, excluded
as intrinsically radially-asymmetric -- 2.21% if Cu is kept).  C is therefore GATED (localizer + soft
manifold-ordering signal, never counts toward n_hard); A+B are the provably-silent HARD contribution
(0/8000 held-out clean, and they DO fire on a genuine 1.41x asymmetric/trans defect).

CN2/CN3 graceful: A/B need >=2 same-element donors; C needs >=3 donors.  A metal with no comparable
donors yields nothing (no reference-free comparison exists).

Run:  cd delfin/weddell/detectors && python metal_bond_asymmetry.py <frame.xyz>
"""
from __future__ import annotations
import sys
import os
import math
import numpy as np

_DIR = os.path.dirname(os.path.abspath(__file__))

# license-clean shared tables (same covalent radii / metal set / heavy-metalloid set the core md
# term uses) + the eye's OWN donor detector (hapto eta-collapse + angular de-shadowing) so this
# detector reads exactly the donor set CShM/coord-angle read.  All wrapped so standalone AND
# full_verdict both import cleanly.
try:
    from delfin.weddell.detectors import whole_system_anomaly as _WSA
    _is_metal = _WSA._is_metal
    _COVR = _WSA._COVR
    _HEAVY_METALLOID = _WSA._HEAVY_METALLOID
except Exception:                                             # pragma: no cover
    import delfin.manta._bond_decollapse as _bdx
    _is_metal = _bdx._is_metal
    _COVR = {"H": 0.31, "C": 0.76, "N": 0.71, "O": 0.66, "F": 0.57, "P": 1.07, "S": 1.05,
             "Cl": 1.02, "Br": 1.20, "I": 1.39}
    _HEAVY_METALLOID = set("B In Sn Sb Bi Ga Tl Ge As Te Pb Se".split())

try:
    from delfin.weddell.detectors import metric_coord_shape as _MCS
except Exception:                                            # pragma: no cover
    _MCS = None

try:
    import delfin.manta._bond_decollapse as _bd
except Exception:                                            # pragma: no cover
    _bd = None


# ============================ CALIBRATION (clean CCDC, offline) ============================
# per-element correction k_E = clean-crystal median of d_ML/(covr_M+covr_E) (20k clean crystals), so every
# donor element is centered at 1.0 and the cross-donor ratio in check C is comparable ACROSS
# elements (M-P/M-S/M-Br are intrinsically longer than the covalent sum; without k_E they read as
# false outliers).  Same-element checks A/B do NOT use k_E (it cancels S-vs-S).
_K_ELEM = {
    "N": 0.9943, "O": 0.9846, "C": 0.8906, "P": 0.9354, "Cl": 0.9647, "S": 0.9604, "Br": 0.9590,
    "I": 0.9606, "B": 0.9859, "Se": 0.9505, "F": 0.8929, "Si": 0.9383, "As": 0.9438, "Te": 0.9500,
    "Li": 1.0276,
}
_DON_CAP = 1.25             # a coordination bond is d < this*(covr_M+covr_E); beyond = weak/2nd
#                            shell (drops over-counted Pd-P 3.25 etc.), still keeps a 1.18x stretch
_TRANS_ANGLE = 150.0        # deg: two donors past this are "mutually trans"
# check A -- same-element sibling ratio  max_d/min_d  (HARD; clean p99.9 1.30 / p99.99 1.36; set
# above the Cu(II) Jahn-Teller axial-vs-equatorial real tail ~1.35 so real chemistry passes)
_SIB_RATIO = 1.40
# check B -- same-element trans-pair ratio  longer_d/shorter_d  (HARD; clean p99.9 1.22 / p99.99 1.26;
# set above the extreme REAL trans-influence tail (Ti-alkoxide 1.28, Os-boryl 1.32) so it passes)
_TRANS_RATIO = 1.33
# check C -- normalized cross-donor lone outlier  r_top/median(r)  (GATED)
_OUTLIER_RATIO = 1.16       # fires on the Ir-Cl build (1.172); 0.81% clean fire (Cu excluded), 2.21% with Cu
_OUTLIER_ABS_FLOOR = 1.08   # r_top's RAW d/covsum must also be elongated (not merely relative)
_OUTLIER_LONE_FRAC = 0.35   # 2nd-longest excess < this*top excess => a LONE outlier (not a JT pair)
_MIN_DONORS_C = 3           # need >=2 "other" donors for a robust median
# Jahn-Teller / d9 ion excluded from the RADIAL magnitude check C (intrinsic axial elongation is
# NOT a defect -- analogous to excluding hapto M-C): Cu dominates the clean C tail (63%).  A/B still
# cover Cu (same-element JT elongates a trans PAIR equally -> tight trans ratio -> A/B stay silent).
_JT_IONS = frozenset(("Cu",))
# ==========================================================================================
# Routed through the crystal-tables register (cod-reg-2412/cr4-ml): swappable
# without a code change, CSD-legacy provenance; identity without an override.
from delfin.crystaltables import table as _ct_table  # noqa: E402
_K_ELEM = _ct_table("metal_bond_asymmetry._K_ELEM", _K_ELEM,
                    generator=None, source="CSD-legacy",
                    what="per-element M-D bond correction factors (metal_bond_asymmetry)")
_DON_CAP = _ct_table("metal_bond_asymmetry._DON_CAP", _DON_CAP,
                     generator=None, source="CSD-legacy",
                                   what="coordination-bond seating cut: d < cap*(covr_M+covr_E)")
_TRANS_ANGLE = _ct_table("metal_bond_asymmetry._TRANS_ANGLE", _TRANS_ANGLE,
                         generator=None, source="CSD-legacy",
                         what="two donors past this are mutually trans (deg)")
_SIB_RATIO = _ct_table("metal_bond_asymmetry._SIB_RATIO", _SIB_RATIO,
                       generator=None, source="CSD-legacy",
                       what="same-element sibling max_d/min_d hard flag")
_TRANS_RATIO = _ct_table("metal_bond_asymmetry._TRANS_RATIO", _TRANS_RATIO,
                         generator=None, source="CSD-legacy",
                         what="same-element trans-pair longer/shorter hard flag")
_OUTLIER_RATIO = _ct_table("metal_bond_asymmetry._OUTLIER_RATIO", _OUTLIER_RATIO,
                           generator=None, source="CSD-legacy",
                           what="cross-donor lone outlier r_top/median gated flag")
# WEDDELL_COD_RECAL (family "ml"): k_E medians and the two same-element ceilings measured with the same
# rules on the COD (slots cod_recal.mba_k_elem / mba_sib_ratio / mba_trans_ratio); an element the COD table
# lacks keeps its k_E; the two ceilings are never lower than the ones above (checks A + B are hard).
from delfin.weddell.detectors import _cod_recal as _CR  # noqa: E402
_K_ELEM = _CR.recal_dict("mba_k_elem", "ml", _K_ELEM) or _K_ELEM
_SIB_RATIO = _CR.recal_scalar("mba_sib_ratio", "ml", _SIB_RATIO)
_TRANS_RATIO = _CR.recal_scalar("mba_trans_ratio", "ml", _TRANS_RATIO)


def _covsum(a, b):
    return (_COVR[a] + _COVR[b]) if (a in _COVR and b in _COVR) else None


def _is_center(sym):
    """A true coordination CENTRE: transition/f/s-block metal, NOT a heavy metalloid donor."""
    return _is_metal(sym) and sym not in _HEAVY_METALLOID


def _terminal_multiple_bond(syms, P, j, m, d, cs):
    """Terminal MULTIPLE bond (oxo/nitrido/imido/carbyne/carbonyl): a SHORT terminal O/N/C, which
    is legitimately short (M=O 1.6, Re#N 1.65) and -- being the same element as a normal dative
    ligand trans to it -- would inflate the same-element ratio to 1.4-1.6 (REAL chemistry).  Same
    recipe as the core md-term oxo/nitrido exclusion (terminal + short-vs-covalent-sum)."""
    el = syms[j]
    if el not in ("O", "N", "C", "S", "Se"):
        return False
    nh = sum(1 for k in range(len(syms)) if k != j and k != m and syms[k] != "H"
             and not _is_metal(syms[k]) and float(np.linalg.norm(P[j] - P[k])) < 2.1)
    return ((el == "O" and nh == 0 and d < 0.90 * cs) or
            (el == "N" and nh <= 1 and d < 0.90 * cs) or
            (el == "C" and nh <= 1 and d < 0.85 * cs) or
            (el in ("S", "Se") and nh == 0 and d < 0.88 * cs))   # terminal sulfido / selenido


def _sigma_donors(syms, P, m, metals):
    """Metal m's sigma donor set: eye donors (metric_coord_shape._donors = distance window +
    angular de-shadowing + eta-face collapse) MINUS hapto-ring carbons/rep, MINUS bridging donors
    (bonded to >=2 metals), MINUS terminal multiple bonds, filtered to the covalent first shell
    (d < _DON_CAP*covsum).  Returns [(idx, el, d, cs)] sorted by index (deterministic)."""
    if _MCS is None:
        return []
    _reps, claimed = _MCS._hapto_donors(syms, P, m)
    don = _MCS._donors(syms, P, m)                     # sigma + hapto reps
    out = []
    for j in don:
        if j in claimed:                              # hapto ring carbon / centroid rep
            continue
        cs = _covsum(syms[m], syms[j])
        if cs is None:
            continue
        d = float(np.linalg.norm(P[j] - P[m]))
        if d > _DON_CAP * cs:                          # weak / secondary contact, not first shell
            continue
        # bridging: coordinated to a SECOND metal (mu-bridge -> different length regime)
        nmet = 0
        for m2 in metals:
            if m2 == j:
                continue
            idl = (_bd._ideal_bond(syms[m2], syms[j]) if _bd is not None else 2.0) or 1.2
            if float(np.linalg.norm(P[j] - P[m2])) < 1.65 * idl:
                nmet += 1
        if nmet >= 2:
            continue
        if _terminal_multiple_bond(syms, P, j, m, d, cs):
            continue
        out.append((j, syms[j], d, cs))
    out.sort(key=lambda t: t[0])
    return out


def _corr_r(el, d, cs):
    k = _K_ELEM.get(el)
    return (d / cs) / k if k else None


# --------------------------- checks A + B (HARD, same-element) ---------------------------
def metal_bond_asymmetry(syms, P):
    """Same-element radial asymmetry (checks A + B).  Reference-free, target-free, provably silent
    on clean CCDC at the baked ceilings (above the real Jahn-Teller / trans-influence tail).
    Localized anomaly records."""
    P = np.asarray(P, float)
    n = len(syms)
    metals = [i for i in range(n) if _is_metal(syms[i])]
    out = []
    for m in metals:
        if not _is_center(syms[m]):
            continue
        don = _sigma_donors(syms, P, m, metals)
        if len(don) < 2:
            continue
        # ---- A: same-element sibling outlier ----
        by_el = {}
        for (j, el, d, cs) in don:
            by_el.setdefault(el, []).append((j, d))
        for el, mem in by_el.items():
            if len(mem) < 2:
                continue
            mem.sort(key=lambda t: t[1])
            (js, ds), (jl, dl) = mem[0], mem[-1]
            if ds > 0 and dl / ds > _SIB_RATIO:
                out.append({
                    "type": "ml_asym_sibling", "atoms": [m, jl],
                    "where": f"{syms[m]}{m}-{syms[jl]}{jl}",
                    "detail": f"M-{el} {dl:.2f}A is {dl/ds:.2f}x its shortest M-{el} sibling "
                              f"{syms[js]}{js} {ds:.2f}A (clean-CCDC ceiling {_SIB_RATIO:.2f}, above "
                              f"Jahn-Teller) -- one of {len(mem)} equivalent M-{el} bonds is stretched",
                    "severity": round(2.0 + (dl / ds - _SIB_RATIO) * 8.0, 3)})
        # ---- B: same-element mutually-trans pair ----
        for ai in range(len(don)):
            for bi in range(ai + 1, len(don)):
                (ja, ela, da, _), (jb, elb, db, _) = don[ai], don[bi]
                if ela != elb:
                    continue
                v1 = P[ja] - P[m]; v2 = P[jb] - P[m]
                nn = np.linalg.norm(v1) * np.linalg.norm(v2)
                if nn < 1e-9:
                    continue
                ang = math.degrees(math.acos(max(-1.0, min(1.0, float(np.dot(v1, v2) / nn)))))
                if ang < _TRANS_ANGLE:
                    continue
                dl, ds = (da, db) if da >= db else (db, da)
                jl, js = (ja, jb) if da >= db else (jb, ja)
                if ds > 0 and dl / ds > _TRANS_RATIO:
                    out.append({
                        "type": "ml_asym_trans", "atoms": [m, jl],
                        "where": f"{syms[m]}{m}-{syms[jl]}{jl}",
                        "detail": f"trans {syms[js]}{js}-M-{syms[jl]}{jl} ({ang:.0f}deg): M-{ela} "
                                  f"{dl:.2f}A / {ds:.2f}A = {dl/ds:.2f}x (clean-CCDC ceiling "
                                  f"{_TRANS_RATIO:.2f}) -- beyond real trans-influence, half-detached",
                        "severity": round(2.5 + (dl / ds - _TRANS_RATIO) * 10.0, 3)})
    out.sort(key=lambda a: (-a["severity"], a["where"]))
    return out


# --------------------------- check C (GATED, cross-donor outlier) ---------------------------
def metal_bond_asymmetry_radial(syms, P):
    """Cross-donor normalized radial outlier (check C).  Catches a LONE stretched M-L with no
    same-element sibling (the piano-stool Ir-Cl among N/O legs).  GATED: at this magnitude (~1.16x the
    metal's median) the signal overlaps real crystal asymmetry, so it is a soft localizer (never a
    hard gate).  Jahn-Teller Cu excluded from this magnitude check (intrinsic axial elongation)."""
    P = np.asarray(P, float)
    n = len(syms)
    metals = [i for i in range(n) if _is_metal(syms[i])]
    out = []
    for m in metals:
        if not _is_center(syms[m]) or syms[m] in _JT_IONS:
            continue
        don = _sigma_donors(syms, P, m, metals)
        valid = [(j, el, d, cs, _corr_r(el, d, cs)) for (j, el, d, cs) in don if _corr_r(el, d, cs)]
        if len(valid) < _MIN_DONORS_C:
            continue
        rs = sorted((x[4] for x in valid), reverse=True)
        base = float(np.median(rs))
        top, second = rs[0], rs[1]
        if base <= 0 or (top - base) <= 0:
            continue
        if (second - base) >= _OUTLIER_LONE_FRAC * (top - base):   # not a LONE outlier (JT pair)
            continue
        topx = max(valid, key=lambda x: x[4])
        j, el, d, cs, r = topx
        if d / cs < _OUTLIER_ABS_FLOOR:                            # must be absolutely elongated
            continue
        ratio = top / base
        if ratio <= _OUTLIER_RATIO:
            continue
        out.append({
            "type": "ml_asym_radial_outlier", "atoms": [m, j],
            "where": f"{syms[m]}{m}-{syms[j]}{j}",
            "detail": f"M-{el} {d:.2f}A = {d/cs/_K_ELEM.get(el,1.0):.2f}x its element-corrected "
                      f"seating length and {ratio:.2f}x the metal's other-donor median "
                      f"(clean-CCDC gate {_OUTLIER_RATIO:.2f}) -- lone stretched / mis-embedded M-L",
            "severity": round(1.5 + (ratio - _OUTLIER_RATIO) * 8.0, 3)})
    out.sort(key=lambda a: (-a["severity"], a["where"]))
    return out


# ------------------------------- full_verdict adapters -------------------------------
def adapt_metal_bond_asymmetry(syms, P, smiles=None):
    """ml_asym_sibling / _trans -- reference-free SAME-ELEMENT M-L radial asymmetry: one of >=2
    chemically-equivalent (same-element, or mutually-trans same-element) metal-donor bonds is
    STRETCHED beyond the clean-CCDC p99.99 spread (past Jahn-Teller / trans-influence).  Closes the
    collapse-only blind spot of the core `md` term (never flags too-long) for the case where a
    sibling reference exists.  Provably silent on clean (A 0.02% / B 0.01% of 20k).  SMILES unused."""
    try:
        return metal_bond_asymmetry(list(syms), np.asarray(P, float))
    except Exception:
        return []


def adapt_metal_bond_asymmetry_radial(syms, P, smiles=None):
    """ml_asym_radial_outlier -- reference-free CROSS-DONOR radial outlier: a LONE metal-donor bond
    much longer than the metal's other donors (element-corrected), with no same-element sibling to
    compare against (e.g. a single stretched Cl among N/O piano-stool legs).  GATED soft localizer
    (0.81% clean fire; the 18%-stretch magnitude overlaps real Cu(II)-JT / weak-contact chemistry),
    so it feeds manifold ORDERING and localizes, but never counts toward n_hard.  SMILES unused."""
    try:
        return metal_bond_asymmetry_radial(list(syms), np.asarray(P, float))
    except Exception:
        return []


# registry tuples for full_verdict._REGISTRY (do NOT edit full_verdict.py from here; this is the
# text to paste).  Two entries: A+B are HARD (provably silent), C is GATED (fires on the Ir-Cl build, soft).
_REGISTRY_HARD = (
    "metal_bond_asymmetry", adapt_metal_bond_asymmetry, "hard",
    "ml_asym_sibling / ml_asym_trans",
    "reference-free SAME-ELEMENT M-L radial asymmetry (sibling max/min & mutually-trans pair); "
    "closes the collapse-only `md` blind spot for a STRETCHED-but-present M-L with a same-element "
    "reference; hapto eta-faces + bridging + terminal-multiple-bonds(oxo/nitrido/sulfido) excluded; "
    "target-free, ceilings above the real JT/trans-influence tail (sibling 1.40 / trans 1.33) on "
    "20k clean crystals; 0/8000 held-out clean (same discipline as ccdc_pyramid's disordered-XRD tail)",
)
_REGISTRY_GATED = (
    "metal_bond_asymmetry_radial", adapt_metal_bond_asymmetry_radial, "gated",
    "ml_asym_radial_outlier",
    "reference-free CROSS-DONOR radial outlier (per-element k_E-normalized, lone-outlier guarded); "
    "the ONLY check for a lone stretched M-L with no same-element sibling (a piano-stool Ir-Cl 2.85 among "
    "N/O legs, fires ratio 1.17>1.16); GATED soft-localizer -- an 18% single-bond stretch is clean "
    "~p96 not p99.9, so 0.81% clean fire (Cu Jahn-Teller ion excluded); feeds ordering, not n_hard",
)
# primary handle the prompt asked for (the same-element HARD entry)
_REGISTRY = _REGISTRY_HARD


def _read_frame0(path):
    L = open(path).read().splitlines()
    n = int(L[0].split()[0]); s = []; Q = []
    for ln in L[2:2 + n]:
        t = ln.split()
        if len(t) >= 4:
            s.append(t[0]); Q.append([float(x) for x in t[1:4]])
    return s, np.array(Q, float)


if __name__ == "__main__":
    import json
    if len(sys.argv) < 2:
        print("usage: python metal_bond_asymmetry.py <frame.xyz> [more.xyz ...]")
        sys.exit(1)
    for p in sys.argv[1:]:
        s, P = _read_frame0(p)
        hard = metal_bond_asymmetry(s, P)
        gated = metal_bond_asymmetry_radial(s, P)
        print(f"\n=== {p} ===")
        print("  HARD (same-element A+B):",
              json.dumps(hard) if hard else "(silent)")
        print("  GATED (cross-donor C)  :",
              json.dumps(gated) if gated else "(silent)")

#!/usr/bin/env python3
"""find_organic_bond_length.py -- ORGANIC BOND-LENGTH / BOND-ORDER axis (Axis 10, dual ground truth,
BIDIRECTIONAL).  The ORGANIC TWIN of the M-L length axis (find_ml_bond_length).

THE GAP (b-list re-sweep 2026-07-16): the eye anchors METAL-ligand bond LENGTHS (M-L axis) and per-atom
ANGLES (graph-geometry), but NO axis checks an ORGANIC (non-metal-non-metal) bond's LENGTH against its
SMILES bond ORDER.  So a build that makes an organic bond the WRONG LENGTH FOR ITS ORDER slips through
every current axis (all 9 read 0).  Confirmed eye-silent cases:
  * one crystal: an organic C-C built 1.37 -> 1.52 A  (a C=C/aromatic-length bond STRETCHED to C-C single
            length -- bond-order LOST) -> too-long.
  * a second: C-C 1.49 -> 1.35 A  (a single COMPRESSED toward double length -- bond-order ADDED) -> too-short.
  * a third (a Co complex): organic C-C off (+ a Co-O sub-threshold the M-L axis owns).
These are the exact ORGANIC analogue of the M-L defects: `bond`/`too_short_bonds` (absolute physical
floor) and `torn_ligand_bonds` (torn/collapsed, gross) NEVER flag a 1.37->1.52 -- it is a physically
FINE bond, just WRONG for a C=C.  This axis is the calibrated, bond-ORDER-aware, crystal-anchored
length-deviation check that lives in the gap between the gross-breakage detectors.

DUAL GROUND TRUTH (CCDC authority), crystal WINS:
  (a) the CCDC crystal's OWN distance for that EXACT bond, mapped SMILES<->crystal with the SAME
      build-anchored / graph-iso correspondence the M-L axis threads.  AUTHORITATIVE -- it captures the
      real length (a genuinely strained ring bond the crystal HAS must NOT fire; build:=crystal -> 0).
  (b) a per-(element-pair, order-class) band CALIBRATED on clean reference crystals -- the no-crystal
      fallback when constructing NEW space.  UNIVERSAL: the ideal comes from the SMILES bond ORDER
      (single/double/triple/aromatic) x the element pair, calibrated from data -- NOT a hardcoded short
      list; any organic pair the calibration saw gets its own band, the rest a covalent-radii-x-order
      default.

BIDIRECTIONAL: the signed delta labels a LOST order (built TOO LONG, e.g. C=C relaxed to C-C length)
vs an ADDED order (built TOO SHORT, e.g. C-C compressed toward C=C).  Biggest-first.

XRD-silent BY CONSTRUCTION (build := crystal -> delta 0).  License-clean (the SMILES is the INPUT; CCDC
only calibrates the band + anchors the per-bond reference).  READ-ONLY -- the eye SEES it manifold-wide;
NOT folded into _mgate / NOT a never-worse floor (gate-readiness assessed on two-sided evidence first).
"""
from __future__ import annotations

import os
import sys
from collections import defaultdict

import numpy as np

from delfin.weddell import _config

_HERE = os.path.dirname(os.path.abspath(__file__))

try:
    from rdkit import Chem
    from rdkit import RDLogger
    RDLogger.DisableLog("rdApp.*")
except Exception:                                                 # pragma: no cover
    Chem = None

# REUSE the M-L axis stack -- byte-identical bond perception + the proven build<->crystal maps, so the
# two length axes never disagree about a mapping.  (find_ml_bond_length pulls COV_R / METALS itself.)
from delfin.weddell.detectors.find_ml_bond_length import (                                 # noqa: E402
    _dist, _full_graph_mapping, _ligand_map_plus_metal, _build_anchored_mapping,
    _structure_mapping, extract_crystal_fragment, ml_bonds_from_smiles,
)
from delfin.weddell.detectors.csd_rmsd_best_isomer import COV_R as _COV                    # noqa: E402

# ---------------------------------------------------------------------------------------------------
# WHAT IS AN "ORGANIC" BOND -- both endpoints are genuine COVALENT-framework (non-metal, non-H) atoms.
# A POSITIVE element set (not "everything minus metals") so ionic alkali contacts (C-Na) and dative /
# coordinate main-group "metal" bonds (Sn-C, Al-N, Sb-C -- the M-L axis's territory / not directional
# organic bonds) never enter, while the covalent metalloids (B, Si, Ge, As, Se, Te) DO.  This is the
# EXACT complement of the M-L axis (which owns every bond that touches a d/f-block coordination centre):
# a bond both-endpoints-in-_ORG_ELEMS has NO centre endpoint, so the two axes NEVER double-claim a bond.
# UNIVERSAL: the set decides only which bonds are IN scope; the ideal LENGTH still comes from the
# element-pair x SMILES-order (data-calibrated), never a hardcoded pair list.
# ---------------------------------------------------------------------------------------------------
_ORG_ELEMS = frozenset("B C N O F Si P S Cl Ge As Se Br Te I At".split())

# order-class labels + the covalent-radii-x-order fallback factor (last resort, no calibration for the
# pair): single ~ radii sum, double ~0.87x, triple ~0.79x, aromatic ~0.91x (from Cordero radii vs the
# textbook C-C 1.53 / C=C 1.34 / C#C 1.20 / aromatic 1.39 -- consistent across C-N, C-O, ...).
_ORD_NAME = {"1": "single", "2": "double", "3": "triple", "ar": "aromatic"}
_ORD_FAC = {"1": 1.00, "2": 0.87, "3": 0.79, "ar": 0.91}

# ---- thresholds (organic bonds are STIFF -> tighter than the M-L axis) -----------------------------
# CRYSTAL-ANCHORED: the crystal IS the exact truth for this bond, so the only tolerance is the LEGITIMATE
# build-vs-crystal difference (thermal + gas-phase-vs-packing).  Calibrated on clean champion builds vs
# their crystals (see `caltol` CLI): the per-bond |build - crystal| for correctly built organic bonds is
# p50~0.01, p99~0.06, p99.9~0.09 A; the b-list defects are 0.14-0.15 A (a whole order class).  0.10 A
# cleanly separates -- silent on a 0.01-0.03 thermal wobble, fires on a lost/added bond order.
_TOL_CRYST = 0.10           # crystal-anchored: flag |build - crystal| beyond this (A)
_REPORT_CRYST = 0.06        # inspect surfaces smaller deltas too (informational)
_SEV_SCALE = 0.10           # severity = |delta| / this  (0.15 A -> 1.5, 0.20 A -> 2.0)
_PRIOR_PAD = 0.05           # half-width beyond the calibrated [lo,hi] before the prior-only path flags (A)

# DE-DUP window (build length as a MULTIPLE of the covalent-radius sum): only fire on a bond that is a
# PLAUSIBLE bond but the WRONG length for its order.  A build OUTSIDE this window is GROSS breakage that
# too_short_bonds (absolute floor / collapsed) and torn_ligand_bonds (torn) already own -> ceded, never
# double-reported.  Same constants those detectors key on (eye_integrity: 0.72 collapse / 1.35 torn).
_COLLAPSE_FAC = 0.72        # build < this * cov_sum  -> collapsed  (too_short_bonds / torn owns it)
_TORN_FAC = 1.35            # build > this * cov_sum  -> torn       (torn_ligand owns it)


def _org_ceiling(e1, e2):
    """Longest a MAPPED crystal organic bond may be and still be a real bond (drops a partial /
    non-isomorphic map's phantom edge).  A valid graph AUTOMORPHISM maps an edge to an EQUIVALENT edge
    (same length in the crystal), so symmetry does not corrupt the reference -- this only rejects the
    >2 A garbage a non-isomorphic partial map produces."""
    return max(2.0, 1.35 * (_COV.get(e1, 0.77) + _COV.get(e2, 0.77)))


# ===================================================================================================
# CALIBRATED PRIOR (dual ground truth part b) -- per (element-pair, order-class), from clean CCDC.
# Keyed "elemLo|elemHi|order" -> (mu, lo, hi, n).  Filled from `calibrate <ccdc_dir> --rids <file>`.
# ===================================================================================================
_PRIOR: dict = {}           # "elemLo|elemHi|order" -> (mu, lo, hi, n)


def _pair_key(e1, e2, order):
    lo, hi = sorted((e1, e2))
    return f"{lo}|{hi}|{order}"


def _load_prior():
    import json
    path = _config.calibration_file("_org_bond_prior.json")
    if path is None or not os.path.exists(path):
        return
    try:
        d = json.load(open(path))
    except Exception:
        return
    for k, v in d.get("pair", {}).items():
        _PRIOR[k] = tuple(v)


_load_prior()


def org_prior_band(e1, e2, order):
    """(mu, lo, hi, source) for (element-pair, order): the calibrated clean-CCDC band if the pair was
    seen, else a covalent-radii-x-order default (wide -- only GROSS off-order lengths flag)."""
    key = _pair_key(e1, e2, order)
    if key in _PRIOR:
        mu, lo, hi, n = _PRIOR[key]
        return mu, lo, hi, "pair"
    cov = _COV.get(e1, 0.77) + _COV.get(e2, 0.77)
    mu = cov * _ORD_FAC.get(order, 1.0)
    return mu, mu - 0.12, mu + 0.12, "radii"


# ===================================================================================================
# 1) ORGANIC bonds from the SMILES (with their bond ORDER)
# ===================================================================================================
def organic_bonds_from_smiles(smi):
    """Every ORGANIC bond in the SMILES (both endpoints in _ORG_ELEMS), with its RDKit bond ORDER.
    RDKit atom index == build heavy-atom index (a DELFIN build preserves the RDKit heavy-atom order --
    the identity map; the graph map handles reordered / crystal structures).  Returns a list of dicts
    {a, b, ea, eb, order} where order in {"1","2","3","ar"}.  Empty if unparsable / no organic bond."""
    if Chem is None:
        return []
    m = Chem.MolFromSmiles(smi)
    if m is None:
        return []
    out = []
    for b in m.GetBonds():
        a1, a2 = b.GetBeginAtom(), b.GetEndAtom()
        s1, s2 = a1.GetSymbol(), a2.GetSymbol()
        if s1 not in _ORG_ELEMS or s2 not in _ORG_ELEMS:
            continue                                    # touches a metal / H -> not an organic bond
        bt = b.GetBondType()
        if bt == Chem.BondType.AROMATIC or b.GetIsAromatic():
            order = "ar"
        elif bt == Chem.BondType.TRIPLE:
            order = "3"
        elif bt == Chem.BondType.DOUBLE:
            order = "2"
        else:
            order = "1"
        out.append({"a": a1.GetIdx(), "b": a2.GetIdx(), "ea": s1, "eb": s2, "order": order})
    return out


# ===================================================================================================
# 2) crystal ORGANIC reference (dual ground truth part a) -- precomputed ONCE per crystal
# ===================================================================================================
def _org_ref_from_mapping(obonds, mp, ccdc_P):
    """{(a,b): crystal_distance} for each organic bond whose BOTH ends are mapped AND whose crystal
    distance is a plausible bond (<= _org_ceiling -- rejects a non-isomorphic partial map's garbage)."""
    ref = {}
    if not mp:
        return ref
    for bd in obonds:
        a, b = bd["a"], bd["b"]
        if a in mp and b in mp:
            d = _dist(ccdc_P[mp[a]], ccdc_P[mp[b]])
            if d <= _org_ceiling(bd["ea"], bd["eb"]):
                ref[(a, b)] = d
    return ref


def crystal_organic_reference(smi, ccdc_syms, ccdc_P, build_heavy_syms=None, build_heavy_P=None):
    """Precompute {(a_rdkit, b_rdkit): crystal_distance} ONCE per crystal (reused across all build
    frames).  PRIMARY = the reused full heavy-graph isomorphism (ccdc_mapping incl. the metal -> ligand
    fallback), which is EDGE-PRESERVING so every mapped organic bond is a genuine crystal bond and any
    valid automorphism maps a bond to an EQUIVALENT (equal-length) bond.  When it maps only PART of the
    graph (crystal connectivity != SMILES on some fragment), the BUILD-anchored geometric correspondence
    (symmetry-robust Hungarian-Kabsch, the SAME the M-L axis uses) recovers the rest.  Empty dict when
    neither yields a reliable map (the check falls back to the calibrated prior)."""
    if Chem is None or not ccdc_syms:
        return {}
    obonds = organic_bonds_from_smiles(smi)
    if not obonds:
        return {}
    ccdc_P = np.asarray(ccdc_P, float)
    mlb = ml_bonds_from_smiles(smi)                     # for _ligand_map_plus_metal's metal resolution
    gmp = _full_graph_mapping(smi, ccdc_syms, ccdc_P) or \
        _ligand_map_plus_metal(smi, list(ccdc_syms), ccdc_P, mlb)
    gref = _org_ref_from_mapping(obonds, gmp, ccdc_P)
    if len(gref) == len(obonds):                        # graph iso mapped EVERY organic bond -> trust it
        return gref
    if build_heavy_syms is not None and build_heavy_P is not None:
        bmp = _build_anchored_mapping(mlb, ccdc_syms, ccdc_P, build_heavy_syms, build_heavy_P)
        bref = _org_ref_from_mapping(obonds, bmp, ccdc_P)
        if len(bref) >= len(gref):                      # the anchor recovered >= as many real bonds
            return bref
    return gref


# ===================================================================================================
# 3) THE CHECK -- per structure (one frame)
# ===================================================================================================
def check_organic_bonds(syms, P, smi, crystal_ref=None, report_cryst=_REPORT_CRYST):
    """Per ORGANIC bond: build length vs EXPECTED (the crystal's own length when available, else the
    calibrated (pair, order) prior).  Flag |build - expected| beyond the band, but ONLY inside the
    plausible-bond window (gross collapse/tear ceded to too_short_bonds / torn_ligand).  BIDIRECTIONAL:
    the signed delta labels too-long (bond-order LOST) vs too-short (bond-order ADDED).

    Returns a severity-sorted anomaly list {type, where, detail, severity, delta, direction, source,
    order, a, b, build, expected}.  None only when the SMILES cannot map to this structure."""
    if Chem is None:
        return []
    m = Chem.MolFromSmiles(smi)
    if m is None:
        return []
    obonds = organic_bonds_from_smiles(smi)
    if not obonds:
        return []
    P = np.asarray(P, float)
    imap = _structure_mapping(list(syms), P, smi, m)
    if imap is None:
        return None                                     # cannot place the SMILES on this structure
    anoms = []
    for bd in obonds:
        a, b = bd["a"], bd["b"]
        if a not in imap or b not in imap:
            continue
        build = _dist(P[imap[a]], P[imap[b]])
        cov = _COV.get(bd["ea"], 0.77) + _COV.get(bd["eb"], 0.77)
        if build < _COLLAPSE_FAC * cov or build > _TORN_FAC * cov:
            continue          # GROSS breakage -> too_short_bonds (collapsed) / torn_ligand (torn) owns it
        if crystal_ref and (a, b) in crystal_ref:
            expected = crystal_ref[(a, b)]
            delta = build - expected
            source = "crystal"
            report = abs(delta) > report_cryst
        else:
            mu, lo, hi, source = org_prior_band(bd["ea"], bd["eb"], bd["order"])
            expected = mu
            delta = build - mu
            # PRIOR path fires ONLY on a CALIBRATED (pair) band -- we judge only element-pair+order
            # combos we have clean-CCDC data for.  The covalent-radii fallback is unreliable for the
            # heavy metalloids that miss COV_R (Te-F, Se-O) -> never a hard fire (informational only),
            # so the prior never manufactures a false fire from a bad default.
            if source != "pair":
                report = False
            elif build < lo - _PRIOR_PAD:
                report = True
            elif build > hi + _PRIOR_PAD:
                report = True
            else:
                report = False
        if not report:
            continue
        direction = "too-long" if delta > 0 else "too-short"
        ordn = _ORD_NAME.get(bd["order"], bd["order"])
        # a bond built LONGER than its order wants = order LOST (double/aromatic relaxed to single
        # length); SHORTER = order ADDED (single compressed toward double).
        what = (f"{bd['ea']}-{bd['eb']} {ordn} built too long (bond-order lost?)" if delta > 0
                else f"{bd['ea']}-{bd['eb']} {ordn} built too short (bond-order added?)")
        sev = abs(delta) / _SEV_SCALE
        anoms.append({
            "type": "org-too-long" if delta > 0 else "org-too-short",
            "where": f"{bd['ea']}{imap[a]}-{bd['eb']}{imap[b]}",
            "detail": (f"{bd['ea']}-{bd['eb']} {ordn} bond {build:.2f}A vs "
                       f"{'crystal' if source == 'crystal' else 'prior'} {expected:.2f}A "
                       f"(delta {delta:+.2f}A, {source}) -- {what}"),
            "severity": round(sev, 2), "delta": round(delta, 3), "direction": direction,
            "source": source, "order": bd["order"], "a": imap[a], "b": imap[b],
            "build": round(build, 3), "expected": round(expected, 3)})
    anoms.sort(key=lambda a: -a["severity"])
    return anoms


def _hard(anoms):
    """Subset past the HARD flag threshold (crystal-anchored: |delta| > _TOL_CRYST; prior-anchored: any
    reported deviation is already past the padded band)."""
    out = []
    for a in anoms:
        if a["source"] == "crystal":
            if abs(a["delta"]) > _TOL_CRYST:
                out.append(a)
        else:
            out.append(a)
    return out


# ===================================================================================================
# 4) manifold aggregation (for the validate() row)
# ===================================================================================================
def manifold_worst_organic(frames, smi, ccdc_syms=None, ccdc_P=None):
    """Per-frame worst ORGANIC bond-length/order violation over the WHOLE build manifold (not best_valid
    -- the loop must see a frame-0 defect the best-of would hide) AND best-of realized (diversity-safe).
    frames: list of (syms, P) heavy+H per build frame.  ccdc_*: the crystal (anchors the reference)."""
    ref = {}
    if ccdc_syms is not None and ccdc_P is not None and frames:
        try:
            bs, bP = frames[0]
            bh = [(bs[i], bP[i]) for i in range(len(bs)) if bs[i] != "H"]   # frame-0 anchor (heavy)
            ref = crystal_organic_reference(smi, list(ccdc_syms), np.asarray(ccdc_P, float),
                                            [s for s, _ in bh], [p for _, p in bh])
        except Exception:
            ref = {}
    worst_sev = 0.0
    worst_n = 0
    worst_where = worst_delta = worst_dir = worst_order = None
    best_clean = None                                   # best-of: min hard-count over frames
    n_anchored = len(ref)
    for syms, P in frames:
        an = check_organic_bonds(list(syms), np.asarray(P, float), smi, crystal_ref=ref)
        if an is None:
            continue
        hard = _hard(an)
        best_clean = len(hard) if best_clean is None else min(best_clean, len(hard))
        if hard and hard[0]["severity"] > worst_sev:
            worst_sev = hard[0]["severity"]
            worst_n = len(hard)
            worst_where = hard[0]["where"]
            worst_delta = hard[0]["delta"]
            worst_dir = hard[0]["direction"]
            worst_order = hard[0]["order"]
    return {
        "org_bond_worst_sev": round(worst_sev, 2),      # PER-FRAME worst hard organic length violation severity
        "org_bond_worst_n": worst_n,                    # #organic bonds violating on that worst frame
        "org_bond_worst_delta": worst_delta,            # signed A (build - expected): direction-carrying
        "org_bond_worst_dir": worst_dir,                # too-short (order added) | too-long (order lost)
        "org_bond_worst_order": worst_order,            # the SMILES order-class of the worst bond
        "org_bond_worst_where": worst_where,            # which organic bond (diagnosis)
        "org_bond_realized": (best_clean == 0) if best_clean is not None else None,  # some frame clean?
        "org_bond_n_anchored": n_anchored,              # #organic bonds anchored to the crystal (else prior)
    }


def inspect_organic(build_syms, build_P, smi, ccdc_full_syms=None, ccdc_full_P=None):
    """The ORGANIC BOND-LENGTH verdict for inspect (frame 0): biggest-first anomaly list + a header
    summary.  Anchors to the crystal when one is supplied (extracts the heavy fragment matched to the
    build's formula first -- drops counter-ions / solvent); otherwise the calibrated prior.  Returns
    {anoms, n_bonds, n_anchored, source}."""
    obonds = organic_bonds_from_smiles(smi)
    ref = {}
    if ccdc_full_syms is not None and ccdc_full_P is not None:
        fs, fp = extract_crystal_fragment(ccdc_full_syms, ccdc_full_P, build_syms)
        if fs is not None:
            try:
                bh = [(build_syms[i], np.asarray(build_P[i], float))
                      for i in range(len(build_syms)) if build_syms[i] != "H"]   # frame-0 anchor
                ref = crystal_organic_reference(smi, fs, fp, [s for s, _ in bh], [p for _, p in bh])
            except Exception:
                ref = {}
    an = check_organic_bonds(list(build_syms), np.asarray(build_P, float), smi, crystal_ref=ref)
    return {"anoms": an or [], "n_bonds": len(obonds), "n_anchored": len(ref),
            "source": "crystal" if ref else "prior"}


# ===================================================================================================
# CLI -- calibration + two-sided verification (dev / evidence; the eye verdict travels via eye.py)
# ===================================================================================================
def _read_xyz_single(path):
    from delfin.weddell.detectors.csd_rmsd_best_isomer import parse_xyz_single
    from pathlib import Path
    at = parse_xyz_single(Path(path))
    return [s for s, _ in at], [p for _, p in at]


def _read_frames(path):
    from delfin.weddell.detectors.csd_rmsd_best_isomer import parse_xyz_multiframe
    out = []
    for _lbl, at in parse_xyz_multiframe(path):
        out.append(([s for s, _ in at], np.array([p for _, p in at])))
    return out


def _crystal_fragment(ccdc_path, build_syms):
    from delfin.weddell.detectors.csd_rmsd_best_isomer import parse_xyz_single, extract_metal_fragment, heavy_only
    from collections import Counter
    from pathlib import Path
    csd = parse_xyz_single(Path(ccdc_path))
    bh = [s for s in build_syms if s != "H"]
    frag = heavy_only(extract_metal_fragment(csd, Counter(bh)))
    return [s for s, _ in frag], [p for _, p in frag]


def _cli_calibrate(ccdc_dir, rids, out_json, cap=100000):
    """Per (element-pair, order-class) band from clean CCDC crystals: map each SMILES's ORGANIC bonds
    onto the crystal (graph iso -> ligand map) and record the crystal distance; robust p0.1..p99.9 band
    per key.  License-clean: SMILES is the input, CCDC gives the length -- the band is a data prior."""
    import json
    buckets = defaultdict(list)
    n_ok = n_map = 0
    for rc in rids[:cap]:
        smi = _smiles_of(rc)
        p = os.path.join(ccdc_dir, rc + ".xyz")
        if not smi or not os.path.exists(p):
            continue
        try:
            csyms, cP = _read_xyz_single(p)
            obonds = organic_bonds_from_smiles(smi)
            if not obonds:
                continue
            ref = crystal_organic_reference(smi, csyms, cP)     # crystal-only (no build anchor)
        except Exception:
            continue
        n_ok += 1
        if not ref:
            continue
        n_map += 1
        by_idx = {(bd["a"], bd["b"]): bd for bd in obonds}
        for (a, b), d in ref.items():
            bd = by_idx.get((a, b))
            if bd is None or not (0.7 < d < 2.7):
                continue
            buckets[_pair_key(bd["ea"], bd["eb"], bd["order"])].append(d)

    def _band(vals):
        v = sorted(vals)
        n = len(v)
        mu = float(np.median(v))
        lo = v[max(0, int(0.001 * n))]
        hi = v[min(n - 1, int(round(0.999 * n)) - 1)]
        return round(mu, 3), round(lo, 3), round(hi, 3), n

    pair = {}
    for k, vals in buckets.items():
        if len(vals) >= 20:                             # enough clean observations for a robust band
            pair[k] = _band(vals)
    json.dump({"pair": pair, "n_crystals": n_ok, "n_mapped": n_map}, open(out_json, "w"), indent=0)
    print(f"[calibrate] crystals={n_ok}  mapped={n_map}  pair_keys={len(pair)}")
    print(f"[calibrate] wrote {out_json}")
    for k in ("C|C|1", "C|C|2", "C|C|3", "C|C|ar", "C|N|1", "C|N|2", "C|N|ar",
              "C|O|1", "C|O|2", "N|N|ar", "C|S|1", "C|S|ar"):
        if k in pair:
            print(f"    {k:10} mu={pair[k][0]}  band=[{pair[k][1]},{pair[k][2]}]  n={pair[k][3]}")


def _cli_caltol(builds, ccdc, rids, cap=100000):
    """Measure the per-bond |build - crystal| distribution for organic bonds over a champion build set
    -> the p99.9 that sets _TOL_CRYST (a correctly built organic bond matches the crystal to within
    thermal + packing; the defects are the tail beyond)."""
    devs = []
    n_ok = 0
    for rc in rids[:cap]:
        smi = _smiles_of(rc)
        bx = os.path.join(builds, rc + ".xyz")
        cx = os.path.join(ccdc, rc + ".xyz")
        if not (smi and os.path.exists(bx) and os.path.exists(cx)):
            continue
        try:
            frames = _read_frames(bx)
            cs, cP = _crystal_fragment(cx, frames[0][0])
            bh = [(frames[0][0][i], frames[0][1][i]) for i in range(len(frames[0][0]))
                  if frames[0][0][i] != "H"]
            ref = crystal_organic_reference(smi, cs, cP, [s for s, _ in bh], [p for _, p in bh])
            if not ref:
                continue
            syms, P = frames[0]
            imap = _structure_mapping(list(syms), np.asarray(P, float), smi, Chem.MolFromSmiles(smi))
            if imap is None:
                continue
        except Exception:
            continue
        n_ok += 1
        for bd in organic_bonds_from_smiles(smi):
            key = (bd["a"], bd["b"])
            if key not in ref or bd["a"] not in imap or bd["b"] not in imap:
                continue
            build = _dist(P[imap[bd["a"]]], P[imap[bd["b"]]])
            cov = _COV.get(bd["ea"], 0.77) + _COV.get(bd["eb"], 0.77)
            if build < _COLLAPSE_FAC * cov or build > _TORN_FAC * cov:
                continue
            devs.append(abs(build - ref[key]))

    def _pct(v, q):
        if not v:
            return None
        s = sorted(v)
        return round(s[min(len(s) - 1, int(q * len(s)))], 3)
    print(f"[caltol] scored={n_ok}  organic_bonds={len(devs)}")
    print(f"  |build-crystal| p50={_pct(devs,0.50)}  p90={_pct(devs,0.90)}  p99={_pct(devs,0.99)}  "
          f"p99.5={_pct(devs,0.995)}  p99.9={_pct(devs,0.999)}  max={round(max(devs),3) if devs else None}")


def _cli_crystal(rid, ccdc_dir):
    smi = _smiles_of(rid)
    csyms, cP = _read_xyz_single(os.path.join(ccdc_dir, rid + ".xyz"))
    fs, fp = extract_crystal_fragment(csyms, cP, csyms)
    ref = crystal_organic_reference(smi, fs if fs else csyms, fp if fs else cP)
    obonds = organic_bonds_from_smiles(smi)
    print(f"{rid}  n_org_bonds={len(obonds)}  n_crystal_anchored={len(ref)}  smi={smi}")
    for bd in obonds:
        d = ref.get((bd["a"], bd["b"]))
        print(f"  {bd['ea']}{bd['a']}-{bd['eb']}{bd['b']}  order={bd['order']:2}  "
              f"crystal={('%.3f' % d) if d else 'unmapped'}")


def _cli_check(build_xyz, rid, ccdc_dir):
    smi = _smiles_of(rid)
    frames = _read_frames(build_xyz)
    cs = cP = None
    cpath = os.path.join(ccdc_dir, rid + ".xyz")
    if os.path.exists(cpath):
        cs, cP = _crystal_fragment(cpath, frames[0][0])
    res = manifold_worst_organic(frames, smi, cs, cP)
    print(f"{rid}: {res}")
    bh = [(frames[0][0][i], frames[0][1][i]) for i in range(len(frames[0][0])) if frames[0][0][i] != "H"]
    ref = crystal_organic_reference(smi, cs, cP, [s for s, _ in bh], [p for _, p in bh]) if cs else {}
    if "--dump" in sys.argv:
        imap = _structure_mapping(frames[0][0], frames[0][1], smi, Chem.MolFromSmiles(smi))
        for bd in organic_bonds_from_smiles(smi):
            cd = ref.get((bd["a"], bd["b"]))
            bdd = _dist(frames[0][1][imap[bd["a"]]], frames[0][1][imap[bd["b"]]]) if imap else None
            print(f"    {bd['ea']}{bd['a']}-{bd['eb']}{bd['b']} order={bd['order']:2} "
                  f"crystal={('%.3f' % cd) if cd else 'None':>7} build={('%.3f' % bdd) if bdd else '?'}")
    an = check_organic_bonds(frames[0][0], frames[0][1], smi, crystal_ref=ref) or []
    for a in _hard(an):
        print(f"  [{a['type']:12}] {a['where']:16} sev {a['severity']:.2f}  {a['detail']}")


_BATCH = _config.smiles_pool()      # the `<id>;<SMILES>` pool file (WEDDELL_SMILES_POOL); None = not configured


def _smiles_of(rid):
    """SMILES of a reference id from the configured pool (``id|SMILES``, ``id;SMILES`` or
    ``id<TAB>SMILES`` lines; a ``COD`` prefix on the pool id is tolerated)."""
    if not _BATCH:
        return None
    return _config.smiles_for(rid, _BATCH)


if __name__ == "__main__":
    cmd = sys.argv[1] if len(sys.argv) > 1 else "help"
    if cmd == "calibrate":
        ccdc_dir = sys.argv[2]
        rids = [l.strip() for l in open(sys.argv[sys.argv.index("--rids") + 1]) if l.strip()] \
            if "--rids" in sys.argv else \
            sorted(os.path.splitext(f)[0] for f in os.listdir(ccdc_dir) if f.endswith(".xyz"))
        cap = int(sys.argv[sys.argv.index("--cap") + 1]) if "--cap" in sys.argv else 100000
        out = sys.argv[sys.argv.index("--out") + 1] if "--out" in sys.argv \
            else os.path.join(_config.calibration_dir(), "_org_bond_prior.json")
        _cli_calibrate(ccdc_dir, rids, out, cap)
    elif cmd == "caltol":
        builds = sys.argv[sys.argv.index("--builds") + 1]
        ccdc = sys.argv[sys.argv.index("--ccdc") + 1]
        rids = [l.strip() for l in open(sys.argv[sys.argv.index("--rids") + 1]) if l.strip()] \
            if "--rids" in sys.argv else \
            sorted(os.path.splitext(f)[0] for f in os.listdir(builds) if f.endswith(".xyz"))
        cap = int(sys.argv[sys.argv.index("--cap") + 1]) if "--cap" in sys.argv else 100000
        _cli_caltol(builds, ccdc, rids, cap)
    elif cmd == "crystal":
        _cli_crystal(sys.argv[2], sys.argv[3])
    elif cmd == "check":
        _cli_check(sys.argv[2], sys.argv[3], sys.argv[4])
    elif cmd == "verify":
        # TWO-SIDED evidence harness.
        #   --fire   <rids>  builds/<rid>.xyz vs crystal -> systems whose manifold NEVER reproduces the
        #                    crystal organic-bond lengths (per-frame worst hard), biggest-first.
        #   --silent <rids>  the crystal's OWN organic bonds vs the calibrated PRIOR band -> FALSE fires
        #                    (target ~0); AND crystal-as-build -> must be distortion-free (build:=crystal).
        builds = sys.argv[sys.argv.index("--builds") + 1] if "--builds" in sys.argv else None
        ccdc = sys.argv[sys.argv.index("--ccdc") + 1]
        if "--fire" in sys.argv:
            rids = [l.strip() for l in open(sys.argv[sys.argv.index("--fire") + 1]) if l.strip()]
            fires = []
            n_ok = 0
            for rid in rids:
                smi = _smiles_of(rid)
                bx = os.path.join(builds, rid + ".xyz")
                cx = os.path.join(ccdc, rid + ".xyz")
                if not (smi and os.path.exists(bx) and os.path.exists(cx)):
                    continue
                try:
                    frames = _read_frames(bx)
                    cs, cP = _crystal_fragment(cx, frames[0][0])
                    res = manifold_worst_organic(frames, smi, cs, cP)
                except Exception as e:
                    print(f"  [err] {rid}: {e}")
                    continue
                if res["org_bond_n_anchored"] == 0:
                    continue
                n_ok += 1
                if res["org_bond_worst_sev"] > 0:
                    fires.append((abs(res["org_bond_worst_delta"] or 0), rid, res))
            fires.sort(reverse=True)
            print(f"=== FIRE side ({n_ok} scored): {len(fires)} fire (per-frame worst, biggest-first) ===")
            for ad, rid, r in fires:
                print(f"  {rid:9} {str(r['org_bond_worst_where']):16} delta={r['org_bond_worst_delta']:+.2f}A "
                      f"order={r['org_bond_worst_order']:2} ({r['org_bond_worst_dir']:9}) "
                      f"sev={r['org_bond_worst_sev']:.2f} realized={r['org_bond_realized']} "
                      f"anchored={r['org_bond_n_anchored']}")
        if "--silent" in sys.argv:
            rids = [l.strip() for l in open(sys.argv[sys.argv.index("--silent") + 1]) if l.strip()]
            n_ok = n_fire_prior = n_fire_self = 0
            offenders = []
            for rid in rids:
                smi = _smiles_of(rid)
                cx = os.path.join(ccdc, rid + ".xyz")
                if not (smi and os.path.exists(cx)):
                    continue
                try:
                    csyms, cP = _read_xyz_single(cx)
                    fs, fp = extract_crystal_fragment(csyms, cP, csyms)
                    if fs is None:
                        continue
                    ref = crystal_organic_reference(smi, fs, fp)
                    if not ref:
                        continue
                except Exception:
                    continue
                n_ok += 1
                # (i) crystal-as-build: build := crystal -> must have NO hard violation (delta 0)
                self_an = _hard(check_organic_bonds(list(fs), np.asarray(fp, float), smi, crystal_ref=ref) or [])
                if self_an:
                    n_fire_self += 1
                # (ii) crystal's OWN length vs the calibrated PRIOR band (no-crystal path) -> false fire?
                by_idx = {(bd["a"], bd["b"]): bd for bd in organic_bonds_from_smiles(smi)}
                bad = []
                for (a, b), d in ref.items():
                    bd = by_idx.get((a, b))
                    if bd is None:
                        continue
                    mu, lo, hi, src = org_prior_band(bd["ea"], bd["eb"], bd["order"])
                    if src != "pair":                   # mirror the detector: judge only calibrated pairs
                        continue
                    if d < lo - _PRIOR_PAD or d > hi + _PRIOR_PAD:
                        bad.append(f"{bd['ea']}-{bd['eb']}({bd['order']}) {d:.2f} outside [{lo},{hi}]({src})")
                if bad:
                    n_fire_prior += 1
                    offenders.append((rid, bad))
            print(f"=== SILENT side ({n_ok} crystals) ===")
            print(f"  crystal-as-build false-fire: {n_fire_self}/{n_ok} (target 0 -- build:=crystal -> 0)")
            print(f"  prior-vs-real-crystal false-fire: {n_fire_prior}/{n_ok} (target ~0)")
            for rid, bad in offenders[:25]:
                print(f"  PRIOR-FALSE-FIRE {rid}: {'; '.join(bad)}")
    else:
        print("usage: find_organic_bond_length.py {calibrate <ccdc_dir> [--rids f] [--cap N] [--out j] "
              "| caltol --builds D --ccdc D [--rids f] [--cap N] | crystal <rid> <ccdc_dir> "
              "| check <build_xyz> <rid> <ccdc_dir> [--dump] "
              "| verify --ccdc D [--builds D] [--fire f] [--silent f]}")

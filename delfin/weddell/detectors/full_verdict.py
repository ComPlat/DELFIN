#!/usr/bin/env python3
"""WEDDELL full verdict — the AGGREGATED eye.

The reference-free core `whole_system_anomaly.whole_system_realism` produces ONE
license-clean realism SCORE (~13 geometry terms) and a ranked anomaly list.  That
score is deliberately conservative (silent on clean CCDC).  But the Weddell battery
holds ~35 further CALIBRATED anomaly detectors that each localize a DIFFERENT kind
of defect (η-ring integrity, chelate planarity, coordination-angle distortion,
macrocycle break, sp2 pyramidalization, oxo-anion geometry, X-H integrity, SMILES
topology / M-D bond loss, hapticity drift, ...).  Until now only the core score was
wired into the live eye; the rest were reachable only through the archive-CLI
`run_all_detectors` (scan a whole directory -> JSONL).

`run_full(syms, P, smiles)` runs the CALIBRATED subset of that battery on ONE
structure (frame 0), normalizes every detector to a single localized anomaly record
{type, where, detail, severity, atoms, source}, MERGES them with the core's own
anomalies, and DEDUPLICATES overlapping findings (two detectors flagging the same
collapsed bond -> one entry, all agreeing detectors listed).  The result is ONE
verdict that SEES EVERY KIND of anomaly the battery can localize.

IMPORTANT (parallel-work contract): this module does NOT touch
`whole_system_realism`'s score computation or its terms.  It only READS the core's
anomaly list and ADDS the other detectors on top.  `eye.py measure` / the score are
byte-identical.

Each wired detector is CALIBRATED to be silent on the 60-crystal clean-CCDC set
(same discipline as the core).  Detectors that false-positive on clean crystals are
GATED here (tightened threshold, documented) or LEFT OUT entirely.  See
`delfin/weddell/README.md` for the full detector -> anomaly-type -> calibration -> tier
table.  Every adapter is wrapped try/except -> [] so one detector failing never
breaks the verdict.
"""
from __future__ import annotations
import os
import numpy as _np
import sys
import math
import numpy as np
from pathlib import Path

_DET = os.path.dirname(os.path.abspath(__file__))

import warnings  # noqa: E402
# no process-wide warnings filter: run_full silences the battery's numeric
# warnings while it runs (catch_warnings), nothing else

from delfin.crystaltables import TableOverrideError, check_overrides, table  # noqa: E402

# ---------------------------------------------------------------------------
# shared helpers
# ---------------------------------------------------------------------------
def _atoms_T(syms, P):
    return [(syms[i], float(P[i][0]), float(P[i][1]), float(P[i][2])) for i in range(len(syms))]


def _lab(syms, idxs):
    return "/".join(f"{syms[i]}{i}" for i in idxs if i is not None and 0 <= i < len(syms))


_CANON_AROM = {"benzene", "pyridine", "benzofused", "pyrrol", "thiophene",
               "furan", "imidazole", "diazine", "triazine", "oxazole", "thiazole"}
_HET = {"N", "O", "P", "S", "F", "Cl", "Br", "I", "As", "Se", "Te"}


# ===========================================================================
# TIER 1 — reference-free geometry / integrity (all 0/60 on clean CCDC)
# ===========================================================================
def adapt_geometry_faults(syms, P, smiles=None):
    """geomfault_* — context-aware fragmentation / isolated-atom / over-stretch /
    collision.  New value vs core: explicit LOCALIZED fragmentation (decoordinated
    ligand vs counter-ion) + isolated-atom verdict.  Calibrated vs 197 CCDC."""
    try:
        from delfin.weddell.detectors import find_geometry_faults as _m
        r = _m.analyze_frame(_atoms_T(syms, P))
        out = []
        lbl = lambda i: f"{syms[i]}{i}"
        for e in r.get("examples", []):
            k = e.get("kind")
            if k == "collision":
                i, j = e["i"], e["j"]; ratio = e.get("ratio") or 1.0
                out.append({"type": f"geomfault_collision_{e.get('cat', 'x')}",
                            "where": f"{lbl(i)}-{lbl(j)}",
                            "detail": f"non-bonded pair at {e['d']}A (ratio {ratio} of sigma) - crushed",
                            "severity": round(max((1.0 - ratio) * 10.0 + (0.8 - e['d']) * 5.0, 1.0), 3),
                            "atoms": [i, j]})
            elif k == "overstretch":
                i, j = e["i"], e["j"]; ratio = e.get("ratio") or 1.4
                out.append({"type": "geomfault_overstretch", "where": f"{lbl(i)}-{lbl(j)}",
                            "detail": f"bonded pair stretched to {e['d']}A (ratio {ratio} of sigma) - breaking",
                            "severity": round((ratio - 1.4) * 10.0 + 1.0, 3), "atoms": [i, j]})
            elif k == "isolated":
                i = e["i"]; nn = e.get("nn_idx")
                al = [i] + ([nn] if nn is not None and nn >= 0 else [])
                out.append({"type": "geomfault_isolated", "where": lbl(i),
                            "detail": f"atom detached: nearest {e.get('nn_sym')} at {e.get('nn_dist')}A (ratio {e.get('ratio')})",
                            "severity": round((e.get('ratio', 1.5) - 1.3) * 10.0 + 1.0, 3), "atoms": al})
            elif k == "fragmented":
                out.append({"type": "geomfault_fragmented", "where": f"complex ({e.get('mode')})",
                            "detail": f"decoordinated/split fragment heavy={e.get('frag_heavy')} near_metal_ratio={e.get('near_metal_ratio')}",
                            "severity": 8.0, "atoms": []})
        return out
    except Exception:
        return []


from delfin.weddell.detectors import falsealarm2 as _FA2  # noqa: E402  (WEDDELL2_FALSEALARM2 readings)
from delfin.weddell.detectors import n_environment as _NENV  # noqa: E402  (WEDDELL2_SP2N: N band per class)
from delfin.weddell.detectors import _cod_recal as _CR  # noqa: E402  (WEDDELL_COD_RECAL, register slots cod_recal.*)


def adapt_hapto_integrity(syms, P, smiles=None):
    """hapto_* — eta^n-ring (Cp/arene/allyl/cod) INTEGRITY: slip, decoordination,
    ring C-H crush, C-C irregularity, non-planarity, exocyclic clash.  NEW type
    (core has no hapto term).  Calibrated vs 197 CCDC / 49 real eta-rings."""
    try:
        from delfin.weddell.detectors import find_hapto_integrity as _m
        r = _m.analyze_frame(_atoms_T(syms, P))
        out = []
        for ring in r.get("rings", []):
            if ring.get("is_clean", True):
                continue
            idxs = ring.get("ring_idxs", []); m = ring.get("metal_idx"); msym = ring.get("metal_sym")
            where = f"{msym}{m}-ring[" + ",".join(str(i) for i in idxs[:6]) + "]"
            ring_m = list(idxs) + ([m] if m is not None else [])
            for fl in ring.get("flags", []):
                if fl == "decoordinated" and smiles and _FA2.fa2_on() and \
                        _FA2.fa2_never_bound_group(syms, np.asarray(P, float), smiles, idxs):
                    continue    # WEDDELL2_FALSEALARM2: the SMILES bonds no carbon of this group to a metal
                if fl == "decoordinated":
                    out.append({"type": "hapto_decoord", "where": where,
                                "detail": f"eta-ring centroid {ring.get('centroid_dist')}A from {msym} (>2.5)",
                                "severity": round((ring.get('centroid_dist', 2.5) - 2.5) * 5.0 + 3.0, 3), "atoms": ring_m})
                elif fl == "slipped":
                    out.append({"type": "hapto_slip", "where": where,
                                "detail": f"slip max/min M-C = {ring.get('slip')} (>1.80)",
                                "severity": round((ring.get('slip', 1.8) - 1.8) * 5.0 + 1.5, 3), "atoms": ring_m})
                elif fl == "ch_broken":
                    out.append({"type": "hapto_ch_broken", "where": where,
                                "detail": f"ring C-H broken/crushed (min {ring.get('ch_min')}A, max {ring.get('ch_max')}A)",
                                "severity": 4.0, "atoms": idxs})
                elif fl == "cc_irregular":
                    out.append({"type": "hapto_cc_irregular", "where": where,
                                "detail": f"ring C-C std {ring.get('cc_std')}A (>0.13)",
                                "severity": round((ring.get('cc_std', 0.13) - 0.13) * 20.0 + 1.5, 3), "atoms": idxs})
                elif fl == "nonplanar":
                    out.append({"type": "hapto_nonplanar", "where": where,
                                "detail": f"ring OOP RMS {ring.get('planarity_oop')}A (>0.65)",
                                "severity": round((ring.get('planarity_oop', 0.65) - 0.65) * 5.0 + 1.5, 3), "atoms": idxs})
                elif fl == "substituent_clash":
                    out.append({"type": "hapto_substituent_clash", "where": where,
                                "detail": f"exocyclic substituent clash ({ring.get('n_substituent_clash')})",
                                "severity": 2.5, "atoms": idxs})
        return out
    except Exception:
        return []


def adapt_severe_atom_overlap(syms, P, smiles=None):
    """severe_overlap — generic severe heavy/H overlap.  Calibrated CCDC p-bands
    (heavy<0.90A, H<0.65A; false-positive 93.9%->1.5%).  Silent 0/60."""
    try:
        from delfin.weddell.detectors import find_severe_atom_overlap as _m
        r = _m.detect_severe_overlaps(list(syms), np.asarray(P, float))
        if r.get("n_severe_overlaps", 0) <= 0:
            return []
        return [{"type": "severe_overlap", "where": f"{e['atom_i']}{e['i']}-{e['atom_j']}{e['j']}",
                 "detail": f"severe overlap {e['distance']}A ({e['track']} track)",
                 "severity": round((0.9 - e['distance']) * 10.0 + 3.0, 3), "atoms": [e['i'], e['j']]}
                for e in r.get("examples", [])]
    except Exception:
        return []


def adapt_metal_atom_overlap(syms, P, smiles=None):
    """metal_overlap / metal_hydride_too_short — any atom crushed into a metal, or
    an M-H hydride shorter than the hydride window.  Silent 0/60."""
    try:
        from delfin.weddell.detectors import find_metal_atom_overlap as _m
        r = _m.detect_overlaps(list(syms), np.asarray(P, float))
        out = []
        for v in r.get("violations", []):
            mi, xi = v["metal_idx"], v["atom_idx"]
            if v["kind"] == "intra_atomic_overlap":
                out.append({"type": "metal_overlap", "where": f"{v['atom']}{xi}@{v['metal']}{mi}",
                            "detail": f"{v['atom']} at {v['distance']}A from {v['metal']} (cutoff {v['cutoff']}) - overlapping",
                            "severity": round((v['cutoff'] - v['distance']) * 10.0 + 3.0, 3), "atoms": [xi, mi]})
            elif v["kind"] == "hydride_too_short":
                out.append({"type": "metal_hydride_too_short", "where": f"H{xi}@{v['metal']}{mi}",
                            "detail": f"M-H at {v['distance']}A (< {v.get('min_expected')} window)",
                            "severity": round((v.get('min_expected', 1.45) - v['distance']) * 5.0 + 1.0, 3), "atoms": [xi, mi]})
        return out
    except Exception:
        return []


def adapt_inter_ligand_clash(syms, P, smiles=None, threshold=0.70):
    """intclash_pair — fragment-partitioned (strictly inter-ligand) vdW clash.
    GATE: detector default 0.85 fires on 19/60 clean; 0.70 is silent on all 60
    (real inter-ligand packing tail bottoms at ratio 0.725)."""
    try:
        from delfin.weddell.detectors import find_inter_ligand_clash as _m
        # smiles is handed through so the ligand split can be GRAPH-anchored instead of geometric
        # (2026-07-29): a TORN ligand otherwise falls into two connected components, and its own
        # intra-ligand clash gets reported as an inter-ligand one.  Measured: this axis fires on
        # 81.8 % of torn systems against 30.6 % of torn-free ones, so a large part of its headline
        # 77 % is relabelled intra-defect.  Only active under WEDDELL_CLASH_SMILES_FRAGMENTS.
        r = _m.find_inter_ligand_clashes(_atoms_T(syms, P), threshold=threshold, smi=smiles)
        # H...H PAIRS ON THE CORE FLOOR (2026-09-10).  0.70 x vdW sum is 1.68 A
        # for H-H, while core_hhclash fires below 1.50 A and carries the calibration (X-ray H sit
        # ~0.13 A closer to their parent; 1.6-1.7 A in a crystal is a normal contact).  Measured on
        # the corpus's own 4365 crystals, shift-corrected: nuclear H-H in 1.50-1.68 A occurs in
        # ~3 % of systems, below 1.50 A in ~0.2 %.  Two detectors on one contact must share one
        # floor; heavy-atom pairs keep the 0.70 ratio unchanged.
        _HH_FLOOR = 1.50
        out = []
        for c in r.get("clashes", []):
            if (syms[c['atom_a']] == "H" and syms[c['atom_b']] == "H"
                    and float(c['d']) >= _HH_FLOOR):
                continue
            out.append({"type": "intclash_pair",
                        "where": f"{syms[c['atom_a']]}{c['atom_a']}-{syms[c['atom_b']]}{c['atom_b']}",
                        "detail": f"inter-ligand contact {c['d']}A vs sum_vdW {c['sum_vdW']} (ratio {c['ratio']})",
                        "severity": round((threshold - c['ratio']) * 20.0 + 1.0, 3),
                        "atoms": [c['atom_a'], c['atom_b']]})
        return out
    except Exception:
        return []


def adapt_xh_integrity(syms, P, smiles=None):
    """xh_* — X-H bond integrity: collision (<0.55A), stretch (>1.30A), orphan H,
    inter-ligand H-H clash, gross M-H.  Explicitly CCDC + user-eye calibrated
    (COLLISION_ABS_FLOOR 0.55).  NEW: core has no X-H bond-length term.  Silent 0/60."""
    _sev = {"collision": 3.0, "stretch": 2.0, "orphan": 2.5, "hh_hard": 3.0,
            "hh_steric": 1.5, "m_hydride": 1.5}
    _typ = {"collision": "xh_collision", "stretch": "xh_stretch", "orphan": "xh_orphan",
            "hh_hard": "xh_hh_clash", "hh_steric": "xh_hh_clash", "m_hydride": "xh_mhydride"}
    try:
        from delfin.weddell.detectors import find_xh_integrity as _m
        r = _m.analyze_frame(_atoms_T(syms, P))
        out = []
        for cl in r.get("clashes", []):
            kind = cl.get("kind")
            if kind not in _typ:
                continue
            hi, d, pj = cl.get("h_idx"), cl.get("d"), cl.get("parent_idx")
            atoms = [a for a in (hi, pj) if a is not None]
            dtxt = f"{d}A" if d is not None else "n/a"
            out.append({"type": _typ[kind], "where": _lab(syms, atoms),
                        "detail": f"X-H {kind} d={dtxt} (parent {cl.get('parent_sym')})",
                        "severity": _sev.get(kind, 1.5), "atoms": atoms})
        return out
    except Exception:
        return []


def adapt_h_anomaly(syms, P, smiles=None):
    """h_anomaly_* — geometric H-PLACEMENT anomalies: AROMATIC_OOP, SP3_COLLAPSE,
    METHYL_INLINE, TRIANGLE_H.  Core has no H-hybridisation-placement term.
    AROMATIC_OOP / SP3_COLLAPSE re-calibrated (2026-07-15) to the p99.9 / p99.99
    tail of the 40k-clean-crystal riding-H distribution (thresholds live in
    find_h_anomaly.py); <0.01% clean file-fire each, the reference crystal silent."""
    out = []
    try:
        from delfin.weddell.detectors import find_h_anomaly as _m
        _oop_tol = _m.AROMATIC_OOP_TOL
        _sp3_tol = _m.SP3_COLLAPSE_MIN_ANGLE
        for fl in _m.find_h_anomalies(_atoms_T(syms, P)):
            c = fl.get("class")
            if c == "AROMATIC_OOP":
                oop = fl.get("oop_dist", 0.0)
                out.append({"type": "h_anomaly_arom_oop", "where": _lab(syms, [fl["h_idx"]]),
                            "detail": f"planar-3-coord CH out-of-plane {oop:.2f}A (clean p99.9 <{_oop_tol})",
                            "severity": round(1.0 + (oop - _oop_tol) / 0.35, 3), "atoms": [fl["h_idx"]]})
            elif c == "SP3_COLLAPSE":
                a = fl.get("min_angle_to_neigh", 90.0)
                out.append({"type": "h_anomaly_sp3_collapse", "where": _lab(syms, [fl["h_idx"]]),
                            "detail": f"sp3 H wedged into cone, min H-C-X angle {a:.0f} deg (clean p0.01 >{_sp3_tol:.0f}, ideal ~109)",
                            "severity": round(1.0 + (_sp3_tol - a) / 40.0, 3), "atoms": [fl["h_idx"]]})
            elif c == "METHYL_INLINE":
                s = fl.get("sum_hch", 300.0)
                idxs = fl.get("h_idxs", [fl["h_idx"]])
                out.append({"type": "h_anomaly_methyl_inline", "where": _lab(syms, idxs),
                            "detail": f"methyl collapsed to quasi-linear, sum(H-C-H)={s:.0f} deg (ideal ~309)",
                            "severity": round(1.0 + (280.0 - s) / 100.0, 3), "atoms": list(idxs)})
            elif c == "TRIANGLE_H":
                out.append({"type": "h_anomaly_triangle", "where": _lab(syms, [fl["h_idx"]]),
                            "detail": f"H bridges two heavy atoms d1={fl.get('d1')} d2={fl.get('d2')} ang={fl.get('ang')}",
                            "severity": 1.5, "atoms": [fl["h_idx"]]})
    except Exception:
        return []
    return out


def adapt_nitrate_geometry(syms, P, smiles=None):
    """nitrate_broken — free/coordinated NO3 with non-planar N, off-120 O-N-O, or
    bad N-O bond.  NEW (no core oxo-anion term; directly closes the bridging-nitrate
    M-O-N(O)-O-M blindspot seen in one reference build).  Silent on real CCDC nitrates."""
    out = []
    try:
        from delfin.weddell.detectors import find_nitrate_geometry as _m
        r = _m.detect_broken_nitrates(list(syms), np.asarray(P, float))
        for v in r.get("violations", []):
            ni, oi = v.get("N_idx"), v.get("O_idx", [])
            dev, oop = v.get("max_angle_dev", 0.0), v.get("oop_dist", 0.0)
            sev = 1.0 + dev / 20.0 + oop / 0.10
            out.append({"type": "nitrate_broken", "where": _lab(syms, [ni] + list(oi)),
                        "detail": f"NO3 broken [{','.join(v.get('reasons', []))}] angle_dev={dev} deg oop={oop}A bonds={v.get('bonds')}",
                        "severity": round(sev, 3), "atoms": [ni] + list(oi)})
    except Exception:
        return []
    return out


def adapt_macrocycle_integrity(syms, P, smiles=None):
    """macrocycle_broken — collapsed macrocycle (diameter/periphery < 0.20, ring
    size >=7).  NEW.  Silent 0/60 (conservative: misses fused-pyridine 6-ring
    macrocycles, which the chelate adapter covers)."""
    out = []
    try:
        from delfin.weddell.detectors import find_macrocycle_integrity as _m
        res = _m.analyze_frame(_atoms_T(syms, P), _m.MACROCYCLE_THRESHOLDS)
        for mc in res.get("macrocycles", []):
            if mc.get("flag") != "collapsed":
                continue
            ratio = mc.get("diameter_periphery_ratio", 0.2)
            out.append({"type": "macrocycle_broken",
                        "where": f"{mc.get('ring_class')} ring (size {mc.get('ring_size')})",
                        "detail": f"collapsed: diameter/periphery {ratio:.3f} < 0.20 (diam {mc.get('diameter')}A, perimeter {mc.get('periphery')}A)",
                        "severity": round(min(9.0, 4.0 + (0.20 - ratio) * 20.0), 3),
                        "atoms": list(mc.get("ring_atoms", []))})
        return out
    except Exception:
        return []


def adapt_ligand_specific(syms, P, smiles=None):
    """ligspec_* — specific ligand geometry: oxo-anions (nitrate/carbonate/sulfate/
    per-/chlorate), NHC carbene (N-C-N + ring OOP), M-CO band.  Subset that is 0/60
    on clean; carbonyl band-gated to [1.05,1.30]A."""
    _LIG_OXO = {"nitrate": ("ligspec_nitrate", "n_idx"), "carbonate": ("ligspec_carbonate", "c_idx"),
                "sulfate": ("ligspec_sulfate", "s_idx"), "perchlorate": ("ligspec_perchlorate", "cl_idx"),
                "chlorate": ("ligspec_chlorate", "cl_idx")}
    out = []
    try:
        from delfin.weddell.detectors import find_ligand_specific as _m
        rec = _m.analyse_frame(Path("frame.xyz"), 0, "", _atoms_T(syms, P))
        for key, (typ, idxk) in _LIG_OXO.items():
            for r in rec.get(key, []):
                if r.get("flag", "ok") == "ok":
                    continue
                c = r.get(idxk)
                out.append({"type": typ, "where": f"{key} at atom {c} ({r['flag']})",
                            "detail": str(r["flag"]), "severity": 2.0,
                            "atoms": ([c] if c is not None else []) + list(r.get("o_indices", []))})
        for r in rec.get("nhc", []):
            if r.get("flag", "ok") == "ok":
                continue
            out.append({"type": "ligspec_nhc",
                        "where": f"NHC carbene atom {r.get('carbene_idx')} ({r['flag']})",
                        "detail": f"{r['flag']} (N-C-N {r.get('n_c_n_angle')}deg, ring_oop {r.get('ring_oop_max')}A)",
                        "severity": 2.0, "atoms": ([r.get("carbene_idx")] if r.get("carbene_idx") is not None else []) + list(r.get("n_indices", []))})
        lo, hi = _MCO_LO, _M_CO_BAND[1]   # _MCO_LO = _M_CO_BAND[0] unless WEDDELL_COD_RECAL "angle" is on
        for r in rec.get("carbonyl", []):
            co = r.get("c_o_bond")
            # A real carbonyl C=O is ~1.15-1.30 (metal C#O ~1.13).  A C-O >= 1.36 is
            # NOT a carbonyl at all -- it is a SINGLE / aromatic / ether-ester C-O
            # that the functional-group classifier over-tagged as 'carbonyl'
            # (one reference build: C-O 1.397 flagged 50/50 frames = a false positive on a good
            # build).  Skip those; only a genuinely COLLAPSED (<1.05) or a stretched-
            # but-still-carbonyl (1.30..1.36) C-O is a real defect.
            if co is None or (lo <= co <= hi) or co > 1.36:
                continue
            out.append({"type": "ligspec_carbonyl",
                        "where": f"M-CO at atom {r.get('c_idx')} ({r.get('mode')})",
                        "detail": f"C-O {co:.3f}A outside physical band [{lo},{hi}]A",
                        "severity": round(min(6.0, 2.0 + abs(co - 1.16) / 0.2), 3),
                        "atoms": [a for a in (r.get("c_idx"), r.get("o_idx")) if a is not None]})
        return out
    except Exception:
        return []


def adapt_coord_geometry_realism(syms, P, smiles=None):
    """coordgeom_decoord — DECOORDINATED metal (0 donors inside 1.20x-ideal window
    though ligand heavy atoms are present).  GATE: only the decoord sub-flag is
    silent-on-clean; the raw realism flag is a noisier CShM duplicate (~33% FP)."""
    out = []
    try:
        from delfin.weddell.detectors import find_coord_geometry_realism as _m
        for r in _m.analyze_frame(_atoms_T(syms, P), default_tol=10.0):
            if not r.get("decoordinated"):
                continue
            out.append({"type": "coordgeom_decoord",
                        "where": f"metal {r.get('metal_sym')} CN{r.get('cn_observed')}",
                        "detail": f"decoordinated: {r.get('cn_observed')} donors inside 1.20x-ideal window "
                                  f"({r.get('n_ligand_heavy')} ligand heavy atoms present)",
                        "severity": 6.0, "atoms": [r.get("metal_idx")]})
        return out
    except Exception:
        return []


# ===========================================================================
# TIER 2 — GATED (each tightened to be silent, or near-silent <=1/60, on clean)
# ===========================================================================
def adapt_coord_angle_rmsd(syms, P, smiles=None):
    """coordangle_rmsd — donor-M-donor angle-RMSD vs the ideal polyhedron, AFTER
    hapto-collapsing eta-ligands to one centroid donor (de-inflates the aggregate
    CShM).  GATE: restricted to CN>=4 well-defined shapes (low-CN shape assignment
    is soft) -> ~1/60 on clean.  Complements the core CShM term."""
    try:
        from delfin.weddell.detectors import find_coord_angle_rmsd as _m
        S = list(syms); Pn = np.asarray(P, float)
        r = _m.analyze_frame(S, Pn, hapto_collapse=True)
        if not r:
            return []
        rm, shape, cn = r.get("angle_rmsd"), r.get("shape"), r.get("cn")
        if rm is None or shape in (None, "n/a", "cn_out_of_range", "unknown"):
            return []
        if cn is None or cn < 4:               # GATE: CN>=4 only (silent on clean)
            return []
        thr = _m._flag_threshold(shape)
        if rm <= thr:
            return []
        m = _m.find_metal(S, Pn)
        sev = 1.0 + (rm - thr) / max(thr, 1e-6)
        return [{"type": "coordangle_rmsd",
                 "where": f"metal {S[m] if m is not None else '?'}{m if m is not None else ''} {shape} CN{cn}",
                 "detail": f"donor-M-donor angle-RMSD {rm:.1f}deg > CCDC-p95 {thr:.1f}deg for {shape}"
                           + (" (hapto-collapsed)" if r.get('hapto') else ""),
                 "severity": round(sev, 3), "atoms": [m] if m is not None else []}]
    except Exception:
        return []


def adapt_chelate_planarity(syms, P, smiles=None):
    """chelate_oop_* — meridional tridentate / high-denticity ligand where the metal
    is out of the donor plane (>0.30A).  GATE: mer always; planar-set only when the
    donor set is majority-heteroatom (excludes Cp/arene) and oop>0.30 -> 1/60."""
    out = []
    try:
        from delfin.weddell.detectors import find_chelate_planarity as _m
        recs = _m.analyse_frame(_atoms_T(syms, P), "frame", 0, "")
        for r in recs:
            n = r.get("n_donors", 0)
            oop = r.get("oop_distance", 0.0) or 0.0
            don_syms = [syms[i] for i in r.get("donor_idxs", []) if 0 <= i < len(syms)]
            if r.get("fail_mer_planarity"):
                typ, ok = "chelate_oop_mer", True
            elif n >= 4 and oop > 0.30 and sum(1 for s in don_syms if s in _HET) * 2 >= n:
                typ, ok = "chelate_oop_planarset", True
            else:
                ok = False
            if not ok:
                continue
            out.append({"type": typ,
                        "where": f"metal {r.get('metal_el')} {n}-dentate ({r.get('donor_elements')})",
                        "detail": f"metal-out-of-donor-plane {oop:.2f}A > 0.30A cut",
                        "severity": round(min(6.0, 1.5 + oop * 2.0), 3),
                        "atoms": ([r.get("metal_idx")] if r.get("metal_idx") is not None else []) + list(r.get("donor_idxs", []))})
        return out
    except Exception:
        return []


def adapt_equivalent_bond_alternance(syms, P, smiles=None):
    """equiv_bond_alternance -- MESOMERISM (2026-09-14): two heavy-atom bonds that
    are equivalent under the automorphism group of the perceived, element-labelled graph (metals
    as vertices) must have the same length; a Kekule imprint (carboxylate 1.22/1.34, acac, amidinate,
    nitro) breaks that, the crystal does not.  Reference-free, no SMILES mapping, so it runs on
    crystals and calibrates there.  Env-gated DELFIN_EYE_EQUIV_BONDS (default OFF = new measurement);
    spread threshold WEDDELL_EQUIV_BOND_SPREAD (provisional 0.08 A until the clean-crystal p99.9 is in)."""
    if os.environ.get("DELFIN_EYE_EQUIV_BONDS", "0") != "1":
        return []
    try:
        from delfin.weddell.detectors import find_equivalent_bond_alternance as _m
        r = _m.analyze_frame(_atoms_T(syms, P))
        out = []
        for c in r.get("flags", []):
            atoms = sorted({a for b in c["bonds"] for a in b})
            out.append({"type": "equiv_bond_alternance",
                        "where": _lab(syms, atoms[:6]),
                        "detail": f"{c['n']} graph-equivalent {c['elements']} bonds built "
                                  f"{','.join(f'{x:.3f}' for x in c['lengths'])} A (local fan spread "
                                  f"{c['fan_spread']:.3f} A) -- a delocalised group must be symmetric",
                        "severity": round(1.0 + c["fan_spread"] / _m.DEFAULT_SPREAD_MAX, 3),
                        "atoms": atoms})
        return out
    except Exception:
        return []


def adapt_aromaticity(syms, P, smiles=None):
    """aromatic_homa_loss / aromatic_bla — a FLAT (max_oop<0.06 -> core silent)
    canonical aromatic ring whose bond-length pattern is destroyed: HOMA<-2.5 or
    BLA>0.25.  NON-redundant with the core aromatic-PLANARITY term.  Silent 0/60."""
    out = []
    try:
        from delfin.weddell.detectors import find_aromaticity as _m
        r = _m.analyze_frame(_atoms_T(syms, P))
        for rr in r.get("rings", []):
            if rr.get("ring_type") not in _CANON_AROM:
                continue
            homa = rr.get("homa")
            if homa is None:
                continue
            oop, bla = rr.get("max_oop", 0.0), rr.get("bla", 0.0)
            if oop >= 0.06:
                continue
            low_homa, high_bla = homa < -2.5, bla > 0.25
            if not (low_homa or high_bla):
                continue
            ra = rr.get("ring_atoms", [])
            reasons = ([f"HOMA {homa:.2f}"] if low_homa else []) + ([f"BLA {bla:.2f}A"] if high_bla else [])
            sev = 1.0 + (max(0.0, -homa - 2.5) / 5.0) + (max(0.0, bla - 0.25) / 0.25)
            out.append({"type": "aromatic_homa_loss" if low_homa else "aromatic_bla",
                        "where": _lab(syms, ra[:3]) + "..",
                        "detail": f"flat {rr.get('ring_type')} ring aromaticity destroyed: " + ", ".join(reasons)
                                  + " (crystal HOMA>-1.4, BLA<0.21)",
                        "severity": round(sev, 3), "atoms": list(ra)})
        return out
    except Exception:
        return []


# CONTEXT-AWARE clean-ceiling thresholds — RE-CALIBRATED on 50k clean CCDC crystals
# (1.13M sp2 centres, find_pyramidalization now sees every sp2 C-H).  Each threshold sits just
# ABOVE that context's clean MAX Walsh so the reference-free axis is 0/50k SILENT.  KEY finding:
# real crystals hold GENUINELY pyramidalised sp2 (strained/anti-Bredt/fused) up to ~31 deg, so a
# reference-free ceiling catches only GROSS pyramidalization universally; MODERATE defects (one
# reference build: C36 at 19 deg, statistically normal for its context: clean generic_sp2_C p999=21) are caught by the
# CCDC-anchored ccdc_pyramid axis instead (build-vs-its-own-crystal delta) -- the "experiment"
# instrument that complements this "theory" (VSEPR) one.  clean 50k max per context (+margin):
#   aromatic_C 28.7 / aromatic_N 27.5 -> 31 ; vinyl_C 31.9 -> 34 ; generic_sp2_C 31.2 -> 33 ;
#   generic_sp2_N 25.6 -> 28 ; amide_N 19.3 -> 22 ; imine_N 18.0 -> 21 ; iminium_C 16.8 / carbonyl_C
#   16.3 -> 20 ; generic_sp2_O 10.2 -> 14 ; default 24.
_M_CO_BAND = table("full_verdict._M_CO_BAND", default=(0.98, 1.30),
                   generator={"cod": "delfin.weddell.detectors.full_verdict",
                              "csd": None},
                   source="CSD-legacy",
                   what="terminal M-CO floor band, clean p0.1 (full_verdict carbonyl)")
_PYR_CTX_THR = table("full_verdict._PYR_CTX_THR",
                     default={"vinyl_C": 34.0, "generic_sp2_C": 33.0, "generic_sp2_N": 28.0, "amide_N": 22.0,
                     "imine_N": 21.0, "iminium_C": 20.0, "carbonyl_C": 20.0, "generic_sp2_O": 14.0},
                     generator={"cod": "delfin.weddell.detectors.full_verdict",
                                "csd": None},
                     source="CSD-legacy",
                     what="per-context clean Walsh ceiling (full_verdict pyramidalisation)")
_PYR_AROM_THR = table("full_verdict._PYR_AROM_THR", default=31.0,
                      generator={"cod": "delfin.weddell.detectors.full_verdict",
                                 "csd": None},
                      source="CSD-legacy",
                      what="aromatic C/N Walsh ceiling (full_verdict pyramidalisation)")
_PYR_DEFAULT = table("full_verdict._PYR_DEFAULT", default=24.0,
                     generator={"cod": "delfin.weddell.detectors.full_verdict",
                                "csd": None},
                     source="CSD-legacy",
                     what="default Walsh ceiling (full_verdict pyramidalisation)")
# WEDDELL_COD_RECAL (family "angle", register slots cod_recal.mco_lo / cod_recal.pyr_ctx_thr):
# * the terminal / bridging M-CO C-O floor (adapt_ligand_specific) = p0.1 of the per-crystal shortest M-CO
#   C-O on the COD (crystal quota), never above the floor of _M_CO_BAND;
# * the same clean maximum + margin per pyramidalisation context measured on the COD; aromatic C and N
#   merged into one ceiling as above; a context the COD table lacks keeps its ceiling, and no ceiling
#   becomes lower (a new context: than _PYR_DEFAULT).
_MCO_LO = _CR.recal_scalar("mco_lo", "angle", _M_CO_BAND[0])
_PYR_COD = _CR.recal_dict("pyr_ctx_thr", "angle",
                          dict(_PYR_CTX_THR, aromatic_C=_PYR_AROM_THR, aromatic_N=_PYR_AROM_THR),
                          default=_PYR_DEFAULT)
if _PYR_COD:
    _PYR_AROM_THR = max(v for k, v in _PYR_COD.items() if k.startswith("aromatic"))
    _PYR_CTX_THR = {k: v for k, v in _PYR_COD.items() if not k.startswith("aromatic")}
# ENVIRONMENT-aware p99.9 ceilings from the FULL 307k clean CCDC (user 2026-07-15 "build the p99.9
# environment table").  Keyed by the atom's topological environment signature -> the eye fires when an sp2
# centre exceeds its ENVIRONMENT's ceiling, on a BUILD defect OR a defective/disordered crystal
# ("the eye must also fire on defects in crystals").  Verified: C|Cc,Nc|h1 ceiling 8 deg is
# silent on 99.98% (28/144138 flagged = the disordered-XRD tail) yet catches the reference C36 (19 deg).
# Coarse-context _PYR_CTX_THR is the fallback for rare environments absent from the table.
try:
    from delfin.weddell.detectors._pyramid_table import PYRAMID_ENV_CEILING as _PYR_ENV   # DELFIN_EYE_PYRAMID_TABLE_REBUILT selects
except Exception:
    _PYR_ENV = {}


def adapt_pyramidalization(syms, P, smiles=None):
    """pyramidal_sp2 — a GROSS reference-free pyramidalization of any sp2 centre (Walsh angle),
    now including every sp2 C-H (find_pyramidalization H-as-sigma + bond-order sp2 detection).
    Context-aware clean-ceiling GATE re-calibrated 0/50k CCDC (see _PYR_CTX_THR above).  Moderate
    build defects vs the crystal are the CCDC-anchored ccdc_pyramid axis's job (this is the
    universal 'theory'/VSEPR instrument; that is the 'experiment'/CCDC instrument)."""
    out = []
    try:
        from delfin.weddell.detectors import find_pyramidalization as _m
        # R3 (2026-08-12): A mu-BRIDGING LIGHT ATOM IS NOT PYRAMIDALISED, IT IS
        # BRIDGING.  If a light atom sits as sigma neighbour on TWO or more metals
        # (mu2/mu3 nitride, oxo, alkoxide, cubane corner), the bridge itself forces the
        # Walsh angle -- that is the geometry of bridging, not a mis-planarisation.
        # Evidence on real CCDC crystals: one reference crystal is the corner of a [Cp*TiN]4 cubane,
        # Ti-N-Ti 91.9-95.1 degrees, angle sum 279 degrees; in its environment class (n=65)
        # the MEDIAN is 28.3 degrees and 42 of 65 = 64.6 % get flagged -- the threshold
        # there describes the exception, not the rule.
        # MEASURED, BOTH SIDES (one swarm run, 2026-08-12):
        #   crystal floor out-of-sample  0.608 % -> 0.548 %  (-9.9 %)
        #   OUR frames                   15.58 % -> 15.58 %  (432 -> 432 fires, MINUS ZERO)
        # That makes it the only floor fix of this family that costs no signal of its own.
        # ⛔ NOT to be confused with "ignore metal sigma entirely" (R1): that lowers the floor
        # more strongly (-45.7 %) but erases 69 % of OUR fires -- exactly where the defect
        # lives.  On the floor alone R1 looks better; measured on both sides it is
        # the worst rule in the field.
        try:
            from delfin.weddell.detectors import find_bridging_hapticity as _BH
            _METALS_R3 = _BH.METAL_SET
        except Exception:
            _METALS_R3 = frozenset()
        # 2026-09-25: DELFIN_EYE_PYRAMID_SP2_FROM_GRAPH=1 -- name the sp2 C/N centres from the
        # template (aromatic or double-bonded in the SMILES graph, mapped onto the frame by the shared
        # structure mapping), so a centre whose pi bond the construction left at single-bond length is
        # examined in BOTH arms of an A/B instead of surfacing only after the length is repaired.
        _force = None
        if smiles and os.environ.get("DELFIN_EYE_PYRAMID_SP2_FROM_GRAPH", "0") == "1":
            try:
                from rdkit import Chem as _C
                from delfin.weddell.detectors.find_ml_bond_length import _structure_mapping as _smap
                _mol = _C.MolFromSmiles(smiles)
                _imap = _smap(list(syms), _np.asarray(P, float), smiles, _mol) if _mol is not None else None
                if _imap:
                    _force = set()
                    for _at in _mol.GetAtoms():
                        if _at.GetSymbol() in ("C", "N") and _at.GetIdx() in _imap and (
                                _at.GetIsAromatic() or any(_b.GetBondTypeAsDouble() == 2.0 for _b in _at.GetBonds())):
                            _force.add(int(_imap[_at.GetIdx()]))
            except Exception:
                _force = None
        r = _m.analyze_pyramidalization(_atoms_T(syms, P), force_sp2=_force)
        # WEDDELL2_SP2N: a nitrogen is judged against the COD band of its chemical environment class
        # (conjugation partner, metal, N-H; n_environment), not against the band of its neighbour list.
        _ncls = _NENV.classify_n(syms, P) if _NENV.sp2n_on() else None
        for sp in r.get("sp2_centers", []):
            if _METALS_R3:
                _nbm = sum(1 for _i in sp.get("neighbor_idxs", [])
                           if 0 <= _i < len(syms) and syms[_i] in _METALS_R3)
                if _nbm >= 2:
                    continue
            w, ctx = sp.get("walsh_angle_deg", 0.0), str(sp.get("context", ""))
            env = str(sp.get("env_sig", ""))
            # ENVIRONMENT-aware ceiling (307k p99.9) first; coarse-context fallback for rare envs.
            thr = _PYR_ENV.get(env)
            if thr is None:
                thr = _PYR_AROM_THR if ctx.startswith("aromatic") else _PYR_CTX_THR.get(ctx, _PYR_DEFAULT)
            band = f"env[{env}] p99.9 ceiling"
            if _ncls is not None and sp.get("atom_idx") in _ncls:
                thr, band = _NENV.n_ceiling(_ncls[sp.get("atom_idx")], thr, band)
            if w <= thr:
                continue
            idx, nb = sp.get("atom_idx"), sp.get("neighbor_idxs", [])
            out.append({"type": "pyramidal_sp2", "where": _lab(syms, [idx]),
                        "detail": f"{ctx} sp2 centre pyramidalized: Walsh {w:.0f} deg "
                                  f"(planar sp2 ~0; {band} {thr:.0f})",
                        "severity": round(1.0 + (w - thr) / 20.0, 3),
                        "atoms": ([idx] if idx is not None else []) + list(nb)})
        return out
    except Exception:
        return []


def adapt_md_angle_realism(syms, P, smiles=None):
    """mdangle_unphysical — a D-M-D' coordination angle that lies >25deg from EVERY
    realistic coordination-polyhedron angle {72,90,109.47,120,144,180}.  Geometry-
    AGNOSTIC metal-centred ruler: catches distortions no fixed-polyhedron detector
    sees (e.g. a CN5 piano-stool P-Mo-C reference that coordgeom's reference set has
    no shape for).  Complements coord_angle_rmsd (which compares to the ASSIGNED
    polyhedron).  Copied path-free from the private workspace; silent 0/33 clean-CCDC TM
    (weddell 2026-07-03), FP->0 on clean COD (original calibration)."""
    try:
        from delfin.weddell.detectors import metric_md_angle_realism as _m
        out = []
        for v in _m.md_angle_realism_violations(list(syms), np.asarray(P, float)):
            mi, i, j = v["metal_idx"], v["donor_i"], v["donor_j"]
            dev = v["dev_from_ideal"]
            out.append({"type": "mdangle_unphysical",
                        "where": f"{syms[i]}{i}-{syms[mi]}{mi}-{syms[j]}{j}",
                        "detail": f"D-M-D angle {v['angle']}deg is {dev}deg from every "
                                  f"realistic coordination angle (>25 cut)",
                        "severity": round(1.0 + (dev - 25.0) / 20.0, 3),
                        "atoms": [i, mi, j]})
        return out
    except Exception:
        return []


def adapt_h_realism_extended(syms, P, smiles=None):
    """hrealism_* — collapsed/inverted methyl (ch3_umbrella) + egregious aromatic
    CH off-bisector (>40deg).  GATE: mostly redundant with h_anomaly/core; keeps
    only the non-redundant inverted-methyl + gross bisector.  Silent 0/60."""
    out = []
    try:
        from delfin.weddell.detectors import find_h_realism_extended as _m
        res = _m.find_h_realism_extended(_atoms_T(syms, P))
        for it in res.get("ch3_umbrella", []):
            s = it.get("h_c_h_sum_angle", 328.0)
            out.append({"type": "hrealism_ch3_umbrella", "where": _lab(syms, [it["c_idx"]]),
                        "detail": f"methyl {it.get('flag')} sum(H-C-H)={s} deg (ideal ~328)",
                        "severity": round(1.0 + abs(s - 328.5) / 100.0, 3),
                        "atoms": [it["c_idx"]] + list(it.get("h_indices", []))})
        for it in res.get("h_bisector_off", []):
            a = it.get("off_angle", 0.0)
            if a <= 40.0:
                continue
            out.append({"type": "hrealism_bisector", "where": _lab(syms, [it["h_idx"]]),
                        "detail": f"aromatic CH off ring bisector by {a:.0f} deg (crystal <25, egregious)",
                        "severity": round(1.0 + (a - 40.0) / 25.0, 3),
                        "atoms": [x for x in (it.get("h_idx"), it.get("parent_c_idx")) if x is not None]})
        # sp3 CH2 methylene CATASTROPHICALLY distorted (H-C-H collapsed/linearised).  HONEST calibration
        # finding (user doctrine "X-ray H is unreliable"): the reference-free proton axis is XRD-H-LIMITED
        # -- clean-CCDC riding-H H-C-H reaches 50 deg off 109.5 (6000-crystal p999 30, MAX 50), so only a
        # > 55 deg deviation stays 0/6000-silent.  NOT added (evaluated on the same 6000 clean, inseparable from real
        # chemistry): intra_h_bond 'critical' (d<1.7A occurs in 27/6000 clean = real short H-bonds) and
        # vinyl_h (H-OOP reaches 0.5A on clean XRD-H; the sp2 C-H pyramidalization is owned at the HEAVY
        # carbon by the CCDC-anchored ccdc_pyramid axis, which is not XRD-H-limited).
        for it in res.get("ch2_symmetry", []):
            ao = it.get("ang_off", 0.0)
            if ao <= 55.0:               # 6000-clean MAX 50 deg (XRD-H noise) -> only >55 is 0/6000-silent
                continue
            out.append({"type": "hrealism_ch2_distorted", "where": _lab(syms, [it["c_idx"]]),
                        "detail": f"methylene H-C-H off tetrahedral by {ao:.0f} deg (ideal 109.5; clean ceiling 55, catastrophic)",
                        "severity": round(1.0 + (ao - 55.0) / 20.0, 3),
                        "atoms": [it["c_idx"]] + list(it.get("h_indices", []))})
        return out
    except Exception:
        return []


# ===========================================================================
# TIER 3 — SMILES-referenced topology (graceful: [] when SMILES cannot be mapped)
# ===========================================================================
def _mk_mol(smiles):
    from rdkit import Chem
    mol = Chem.MolFromSmiles(smiles, sanitize=False)
    if mol is None:
        return None
    try:
        Chem.SanitizeMol(mol, sanitizeOps=Chem.SANITIZE_SETAROMATICITY
                         | Chem.SANITIZE_SETHYBRIDIZATION | Chem.SANITIZE_SYMMRINGS)
    except Exception:
        pass
    return mol


def _map_and_verify(mol, heavy_syms, adj, min_fidelity=0.90):
    """SMILES->xyz heavy map, kept ONLY if geometrically faithful.  Fidelity =
    fraction of SMILES organic heavy-heavy bonds realized as xyz contacts.  Clean
    crystals map ~0.1-0.45 (wrong order); correct DELFIN builds = 1.0.  A 0.90 gate
    => graceful degradation (return []) on any structure we cannot faithfully map,
    which is WHY the topology adapters are silent on clean CCDC."""
    from delfin.weddell.detectors import find_bridging_hapticity as BH
    smi_to_xyz = BH.map_smiles_to_xyz_heavy(mol, heavy_syms)
    if smi_to_xyz is None:
        return None
    _, smi_to_local, _ = BH._smi_heavy(mol)
    METAL = BH.METAL_SET
    n_bond = n_ok = 0
    for bond in mol.GetBonds():
        a, b = bond.GetBeginAtom(), bond.GetEndAtom()
        if a.GetAtomicNum() <= 1 or b.GetAtomicNum() <= 1:
            continue
        if a.GetSymbol() in METAL or b.GetSymbol() in METAL:
            continue
        xa = smi_to_xyz[smi_to_local[a.GetIdx()]]
        xb = smi_to_xyz[smi_to_local[b.GetIdx()]]
        if xa < 0 or xb < 0:
            continue
        n_bond += 1
        if xb in adj.get(xa, []):
            n_ok += 1
    if n_bond < 4 or (n_ok / n_bond) < min_fidelity:
        return None
    return smi_to_xyz


def adapt_md_break(syms, P, smiles=None):
    """mdbreak — a SMILES metal-donor bond that is broken in the geometry, BOTH
    directions: too-long (donor detached) or too-short (M-D collapse, e.g. an
    Os-Br at 1.21A in one reference build).  NEW SMILES-referenced connectivity axis.  Silent 0/60 (gated)."""
    try:
        if not smiles:
            return []
        from delfin.weddell.detectors import find_md_break as MD
        from delfin.weddell.detectors import find_bridging_hapticity as BH
        mol = _mk_mol(smiles)
        if mol is None:
            return []
        atoms = _atoms_T(syms, P)
        hf = BH._HAPTO_FACTOR
        heavy_idxs, adj = BH.build_xyz_graph(atoms, factor_metal=hf, factor_org=hf)
        heavy_syms = [atoms[i][0] for i in heavy_idxs]
        smi_to_xyz = _map_and_verify(mol, heavy_syms, adj)
        if smi_to_xyz is None:
            return []
        _, smi_to_local, _ = BH._smi_heavy(mol)
        METAL = BH.METAL_SET
        thr = MD._t("threshold", "threshold", 1.20)
        thr_lo = MD._t("threshold", "threshold_low", 0.85)
        out, seen = [], set()
        for bond in mol.GetBonds():
            a, b = bond.GetBeginAtom(), bond.GetEndAtom()
            ma, mb = a.GetSymbol() in METAL, b.GetSymbol() in METAL
            if ma == mb:
                continue
            metal_at, donor_at = (a, b) if ma else (b, a)
            m_li = smi_to_local.get(metal_at.GetIdx())
            d_li = smi_to_local.get(donor_at.GetIdx())
            if m_li is None or d_li is None:
                continue
            m_hx, d_hx = smi_to_xyz[m_li], smi_to_xyz[d_li]
            if m_hx < 0 or d_hx < 0:
                continue
            m_full, d_full = heavy_idxs[m_hx], heavy_idxs[d_hx]
            if (m_full, d_full) in seen:
                continue
            seen.add((m_full, d_full))
            rec = MD._md_break_record(atoms, m_full, d_full)
            ratio = rec["ratio"]
            if ratio > thr:
                direction = "too_long (donor detached)"
            elif ratio < thr_lo:
                direction = "too_short (M-D collapse)"
            else:
                continue
            out.append({"type": "mdbreak", "where": f"{rec['metal']}{m_full}-{rec['donor']}{d_full}",
                        "detail": f"M-D {direction}: observed {rec['observed']} expected {rec['expected']} "
                                  f"({rec['expected_src']}) ratio {ratio}",
                        "severity": round(3.0 + abs(ratio - 1.0) * 4.0, 3), "atoms": [m_full, d_full]})
        return out
    except Exception:
        return []


def adapt_topology_loss(syms, P, smiles=None):
    """topoloss — a metal-donor bond present in the SMILES that is MISSING in the
    geometry (order-independent multiset comparison, gated on element-multiset
    equality).  NEW connectivity axis.  Silent 0/60 (genuine, not just graceful)."""
    try:
        if not smiles:
            return []
        from delfin.weddell.detectors import find_topology_loss as TL
        from collections import Counter
        atoms = _atoms_T(syms, P)
        smi_topo = TL.smiles_topology(smiles)
        if smi_topo is None:
            return []
        if Counter(smi_topo["heavy_syms"]) != Counter(a[0] for a in atoms if a[0] != "H"):
            return []
        cmp = TL.compare_topology(smi_topo, TL.xyz_topology(atoms))
        if cmp["n_M_L_bonds_missing"] > 0:
            return [{"type": "topoloss", "where": "metal coordination sphere",
                     "detail": f"{cmp['n_M_L_bonds_missing']} metal-donor bond(s) lost vs SMILES "
                               f"(M-L intactness {cmp['M_L_intactness']}, expected {cmp['n_M_L_bonds_expected']}, "
                               f"observed {cmp['n_M_L_bonds_observed']})",
                     "severity": round(4.0 + 1.0 * cmp["n_M_L_bonds_missing"], 3), "atoms": []}]
        return []
    except Exception:
        return []


def adapt_bridging_hapticity(syms, P, smiles=None):
    """bridging_drift / cyclometal — hapticity SLIP (observed eta < SMILES-expected
    eta: a ring atom lost metal contact) or a broken metallacycle/chelate ring.
    NEW.  Silent 0/60 (fidelity-gated)."""
    try:
        if not smiles:
            return []
        from delfin.weddell.detectors import find_bridging_hapticity as BH
        mol = _mk_mol(smiles)
        if mol is None:
            return []
        atoms = _atoms_T(syms, P)
        hf = BH._HAPTO_FACTOR
        heavy_idxs, adj = BH.build_xyz_graph(atoms, factor_metal=hf, factor_org=hf)
        heavy_syms = [atoms[i][0] for i in heavy_idxs]
        heavy_pos = [(atoms[i][1], atoms[i][2], atoms[i][3]) for i in heavy_idxs]
        smi_to_xyz = _map_and_verify(mol, heavy_syms, adj)
        if smi_to_xyz is None:
            return []
        out = []
        for r in BH.detect_hapticity_drift(mol, smi_to_xyz, heavy_syms, heavy_pos, heavy_syms, heavy_pos):
            exp = r.get("expected_eta", 0)
            obs = r.get("observed_eta_final", exp)
            if obs < exp:
                lost = r.get("lost_atoms_final", [])
                out.append({"type": "bridging_drift", "where": f"eta-ring on metal idx {r.get('metal_idx')}",
                            "detail": f"hapticity slip eta{exp}->eta{obs} ({exp - obs} ring atom(s) lost metal contact)",
                            "severity": round(3.0 + 1.0 * (exp - obs), 3),
                            "atoms": ([r.get("metal_idx")] if r.get("metal_idx") is not None else []) + list(lost)})
        try:
            for c in BH.detect_chelates(mol, smi_to_xyz, heavy_syms, heavy_pos, adj):
                if not c.get("ring_intact", True):
                    out.append({"type": "cyclometal",
                                "where": f"chelate ring (size {c.get('ring_size')}) on metal idx {c.get('metal_idx')}",
                                "detail": f"metallacycle/chelate ring not bonded end-to-end (donor "
                                          f"{c.get('donor1_idx')}/{c.get('donor2_idx')} detached), bite={c.get('bite_angle')}",
                                "severity": 3.0, "atoms": list(c.get("ring_atoms", []))})
        except Exception:
            pass
        return out
    except Exception:
        return []


def adapt_smiles_geometry(syms, P, smiles=None):
    """smiles_* — the SMILES-EXACT per-atom hybridisation-geometry layer (RDKit):
    sp-not-linear (MeCN/SCN/CO/allene bent), sp2/sp3 hyb-angle wrong, aromatic-nonplanar.
    Auto-skips CCDC crystals (check_vs_smiles returns None when the xyz heavy-atom order
    does not match the RDKit order — only DELFIN builds match), so it is silent on clean.
    This makes `full` a strict superset of `measure`'s SMILES layer."""
    try:
        if not smiles:
            return []
        import re
        from delfin.weddell.detectors import smiles_geometry_check as SG
        sa = SG.check_vs_smiles(list(syms), np.asarray(P, float), smiles)
        if not sa:
            return []
        out = []
        for a in sa:
            where = a.get("where", "") or ""
            idx = [int(n) for _, n in re.findall(r"([A-Z][a-z]?)(\d+)", where)]
            out.append({"type": f"smiles_{a.get('type', 'geom')}", "where": where,
                        "detail": a.get("detail", ""), "severity": float(a.get("severity", 2.0)),
                        "atoms": idx})
        return out
    except Exception:
        return []


# ===========================================================================
# TIER 4 — extended single-structure battery (2026-07-03 fuse of the remaining
# genuine single-structure detectors).  Each was calibrated on the same 48-crystal
# class-balanced clean-CCDC set (tools/calibrate_full.py): silent (0/48) -> HARD;
# needed a tightening gate to reach 0/48 -> GATED; residual real-geometry fires ->
# ADVISORY (hard=False, never counts toward n_hard).  SMILES-referenced ones stay
# silent on crystals via the same order/map guard as the tier-3 topology adapters.
# ===========================================================================
def adapt_donor_h_toward_metal(syms, P, smiles=None):
    """donor_h_fold — a donor X-H whose H is folded back toward the metal (M-X-H below the
    CCDC-calibrated 85 deg fold floor).  Geometry-only; FOLD_DEG=85 keeps ~98% of clean
    crystals silent (0/48).  Complements xh_* / metric_h_axis (deduped by shared H atom)."""
    try:
        from delfin.weddell.detectors import find_donor_h_toward_metal as _m
        r = _m.analyze_frame(list(syms), np.asarray(P, float))
        if not r:
            return []
        out = []
        for fl in r.get("folded", []):
            di, hi = fl.get("donor_idx"), fl.get("h_idx")
            ang = fl.get("mxh_deg", 85.0)
            out.append({"type": "donor_h_fold",
                        "where": f"{fl.get('metal')}-{fl.get('donor_sym')}{di}-H{hi}",
                        "detail": f"donor {fl.get('donor_sym')}-H folded toward {fl.get('metal')}: "
                                  f"M-X-H {ang:.0f} deg (<85), M-H {fl.get('m_h_A')}A"
                                  + (" [severe <75]" if fl.get('severe') else ""),
                        "severity": round(2.0 + (85.0 - ang) / 20.0 + (1.5 if fl.get('severe') else 0.0), 3),
                        "atoms": [a for a in (hi, di) if a is not None]})
        return out
    except Exception:
        return []


def adapt_methyl_quality(syms, P, smiles=None):
    """methyl_broken — an sp3 methyl whose H-C-H angles deviate >15 deg from tetrahedral
    (collapsed / splayed CH3).  Geometry-only; 0/48 clean.  Corroborates
    h_anomaly_methyl_inline / hrealism_ch3_umbrella (deduped by the shared C+H atom set).
    WEDDELL2 W4: behind WEDDELL_METHYL_BY_GRAPH (default off) methyl MEMBERSHIP comes from the
    SMILES graph (the smiles handed through below); off, geometry-only as before."""
    try:
        from delfin.weddell.detectors import find_methyl_angle_quality as _m
        r = _m.detect_broken_methyls(list(syms), np.asarray(P, float), smiles=smiles)
        out = []
        for v in r.get("violations", []):
            ci = v.get("C_idx"); his = list(v.get("H_idx", []))
            dev = v.get("max_dev_from_tetra", 15.0)
            out.append({"type": "methyl_broken", "where": _lab(syms, [ci]),
                        "detail": f"methyl H-C-H off tetrahedral by {dev:.0f} deg (angles {v.get('angles')})",
                        "severity": round(1.0 + dev / 20.0, 3),
                        "atoms": ([ci] if ci is not None else []) + his})
        return out
    except Exception:
        return []


# DELFIN_EYE_LINEAR_HYPERVALENT_GRAPH (06.10.2026, dark).  donor_local_geom_linear assumes an
# L-type donor: the metal takes the donor's lone pair, the donor stays tetrahedral/bent, M-D-X > 155 is a
# collapse.  A heavy (period-5) Sb/Te donor can instead bind the metal as a sigma ACCEPTOR (Z-type /
# sigma-hole, M -> D): it becomes a 10-electron hypervalent seesaw centre with the metal and one substituent
# trans-axial, M-D-X 157-180 deg (7 of the 9 metal-crystal hits under the earlier eye: Au-Sb-Cl 176/177, Au-Sb-C
# 161/171, Pt-Te-Cl 179, Pd-Te-C 157).  The SMILES graph cannot say which mode a given frame is in, but it
# says WHERE both modes occur.  Crystal census of every metal-bound Sb/Te with >= 3 non-metal SMILES
# neighbours in the 6000-pool crystals (321 donor-metal pairs): M-D-X above 155 deg occurs ONLY (18 of 51)
#   (a) beyond the neutral valence: Sb with >= 4, Te with >= 3 non-metal neighbours (stiboranyl, telluronium;
#       crystal range 90-179 deg), or
#   (b) at the CENTRE of a pincer/tripod: >= 2 SMILES rings through both D and the metal (P-Sb-P, P-Te-P;
#       crystal range 103-179 deg).
# Every other Sb/Te pair (270, SbR3 monodentate or in one chelate ring) stays at <= 142 deg in the crystal, so it
# stays judged (one stibine: crystal 128, build 176 = collapse).  On (a)/(b) the eye abstains.  P/As/S/Se and
# every 1-2-substituent donor (thiolate/selenolate/telluroether) are untouched.
_HYPERVALENT_DONOR_ELEMS = frozenset({"Sb", "Te"})   # Bi is a metal for this detector
_HV_NEUTRAL_VALENCE = {"Sb": 3, "Te": 2}


def _hypervalent_donor_atoms(syms, P, smiles):
    """xyz indices of Sb/Te atoms that the SMILES graph places in a hypervalence-capable position (rule
    (a) or (b) above), mapped onto the frame by the shared structure mapping.  Empty set when unmappable."""
    try:
        from rdkit import Chem as _C
        from delfin.weddell.detectors.find_ml_bond_length import _structure_mapping as _smap
        from delfin.weddell.detectors import find_sp3_carbon_donor_geometry as _m
        mol = _C.MolFromSmiles(smiles)
        if mol is None:
            return set()
        imap = _smap(list(syms), _np.asarray(P, float), smiles, mol)
        if not imap:
            return set()
        rings = mol.GetRingInfo().AtomRings()
        out = set()
        for a in mol.GetAtoms():
            s = a.GetSymbol()
            if s not in _HYPERVALENT_DONOR_ELEMS or a.GetIdx() not in imap:
                continue
            mets = [nb.GetIdx() for nb in a.GetNeighbors() if nb.GetSymbol() in _m._METALS]
            if not mets:
                continue
            n_sub = sum(1 for nb in a.GetNeighbors() if nb.GetSymbol() not in _m._METALS) + a.GetTotalNumHs()
            d = a.GetIdx()
            pincer = max(sum(1 for r in rings if d in r and mi in r) for mi in mets) >= 2
            if n_sub > _HV_NEUTRAL_VALENCE[s] or (n_sub >= 3 and pincer):
                out.add(int(imap[d]))
        return out
    except Exception:
        return set()


def adapt_sp3_carbon_donor(syms, P, smiles=None):
    """sp3c_donor_linear — an sp3 CARBON donor collapsed toward linear at the metal (M-C-X
    > 150 deg AND a M-C-H < 90 deg simultaneously).  Specific dual-condition signature;
    0/48 clean.  New: no core sp3-carbon-donor term.

    UNIVERSAL p-block-donor linearisation: _scan_frame also emits donor_local_geom_linear for a
    heavy sigma-donor (P/S/As/Se/Sb/Te/Si/Ge/Sn/B, env DELFIN_EYE_UNIVERSAL_LOCAL_GEOM) OR a
    group-aware O/N ether/amine backbone (env DELFIN_EYE_ON_LOCAL_GEOM) collapsed to a linear
    M-D-X (>155 deg) at a genuine first-shell bond.  Both silent on clean CCDC (0/275, weak-contact
    ratio-gated); a coordinated phosphine/thioether/ether/amine MUST keep its pyramidal/bent local
    geometry (nitrate/nitro/carboxylate/N-oxide/aromatic-N/oxo-anion/aqua-H excluded for O/N)."""
    try:
        from delfin.weddell.detectors import find_sp3_carbon_donor_geometry as _m
        r = _m._scan_frame(_atoms_T(syms, P))
        if not r.get("has_violation"):
            return []
        out = []
        _hv_set = None
        for v in r.get("violations", []):
            ci, mi, xi = v.get("C_idx"), v.get("M_idx"), v.get("X_idx")
            if v.get("lone_pair_occupied"):
                # group-16 donor whose SECOND (free) lone pair is clashed by another atom
                ds = v.get("center_sym", "?")
                out.append({"type": "donor_lone_pair_clash", "where": _lab(syms, [mi, ci, xi]),
                            "detail": f"{ds}-donor free lone pair occupied by {v.get('occupant_sym')} at "
                                      f"{v.get('occupant_dist')}A (cone cos {v.get('cone_cos')}) -- the 2nd "
                                      f"sp3 lone pair must keep its tetrahedral space free",
                            "severity": round(2.5 + max(0.0, 2.9 - float(v.get('occupant_dist', 2.9))) * 3.0, 3),
                            "atoms": [a for a in (ci, mi, xi) if a is not None]})
                continue
            ang = v.get("M_C_X_angle", 150.0)
            if v.get("sp_c_bent"):
                # DELFIN_EYE_SP_C_DONOR_BENT: terminal carbonyl/isocyanide/cyanide/alkynyl C bent at the metal
                out.append({"type": "sp_c_donor_bent", "where": _lab(syms, [mi, ci, xi]),
                            "detail": f"terminal sp C-donor bent at metal: M-C-{syms[xi]} {ang:.0f} deg (<130; "
                                      f"crystal minimum 136) -- a carbonyl/isocyanide/cyanide must stay linear",
                            "severity": round(2.0 + (130.0 - ang) / 15.0, 3),
                            "atoms": [a for a in (ci, mi, xi) if a is not None]})
                continue
            if v.get("universal"):
                # heavy p-block donor (not C): honest label + element/geometry detail (no M-C-H term).
                # O/N (on_donor) are sp3 -> tetrahedral ideal ~109, threshold 140; heavy P/S/... -> 155.
                if (not v.get("on_donor") and smiles and v.get("center_sym") in _HYPERVALENT_DONOR_ELEMS
                        and os.environ.get("DELFIN_EYE_LINEAR_HYPERVALENT_GRAPH", "0") == "1"):
                    if _hv_set is None:
                        _hv_set = _hypervalent_donor_atoms(syms, P, smiles)
                    if ci in _hv_set:
                        continue
                ds = v.get("center_sym", "?"); _thr = 140.0 if v.get("on_donor") else 155.0
                out.append({"type": "donor_local_geom_linear", "where": _lab(syms, [mi, ci, xi]),
                            "detail": f"{ds}-donor linearized at metal: M-{ds}-X {ang:.0f} deg (>{_thr:.0f}), "
                                      f"{v.get('n_heavy')} substituents, M-D {v.get('M_D_dist')}A "
                                      f"(ratio {v.get('M_D_ratio')}) -- sp3 donor must stay bent/tetrahedral",
                            "severity": round(2.0 + (ang - _thr) / 15.0, 3),
                            "atoms": [a for a in (ci, mi, xi) if a is not None]})
            else:
                out.append({"type": "sp3c_donor_linear", "where": _lab(syms, [mi, ci, xi]),
                            "detail": f"sp3 C-donor linearized: M-C-X {ang:.0f} deg (>150), "
                                      f"min M-C-H {v.get('M_C_H_min')} deg (<90)",
                            "severity": round(2.0 + (ang - 150.0) / 15.0, 3),
                            "atoms": [a for a in (ci, mi, xi) if a is not None]})
        return out
    except Exception:
        return []


def adapt_sp3_flattened(syms, P, smiles=None):
    """sp3_flattened — a 4-coordinate sp3 center (C/N/B/Si) flattened to near-planar
    (tetra-volume < 0.15 -> the 'coplanar' branch).  GATE: coplanar/volume-collapse only;
    the pure max-angle>135 branch flags real strained-but-tetrahedral centers (1/48) so it
    is dropped, leaving 0/48.  Distinct from sp2 pyramidalization (that is 3-coordinate)."""
    try:
        from delfin.weddell.detectors import find_sp3_geometry as _m
        r = _m.analyze_frame(_atoms_T(syms, P))
        out = []
        for b in r.get("bad", []):
            reason = b.get("reason", "") or ""
            if "coplanar" not in reason:            # GATE: volume-collapse only (silent on clean)
                continue
            ci = b.get("center_idx")
            nb = [n[1] for n in b.get("neighbors", []) if isinstance(n, (list, tuple)) and len(n) > 1]
            vol = b.get("tetra_volume", 0.0)
            out.append({"type": "sp3_flattened", "where": _lab(syms, [ci]),
                        "detail": f"sp3 center flattened to planar: tetra-volume {vol:.3f} < 0.15 ({reason})",
                        "severity": round(2.0 + (0.15 - vol) * 5.0, 3),
                        "atoms": ([ci] if ci is not None else []) + nb})
        return out
    except Exception:
        return []


_TMC_OS_UNAWARE = {"implausible_oxo_metal", "implausible_nitrido_metal", "implausible_imido_metal"}


def adapt_tmc_bond_sanity(syms, P, smiles=None):
    """tmc_* — metal-(O/N/C) bond CHEMISTRY sanity: M-O/M-N/M-C collision, an aqua O placed
    at oxo distance (aqua_as_oxo), a bridging O treated as terminal oxo (bridging_o_as_oxo),
    a nitrido N carrying H (nitrido_with_h), an over-long M-C (mc_too_long).  GATE: the three
    element-keyed 'implausible_{oxo,nitrido,imido}_metal' bands are dropped (oxidation-state-
    unaware -> flag real short M=N/M=O on metals off their hardcoded list, 3/48); the retained
    geometric bands are 0/48 clean."""
    try:
        from delfin.weddell.detectors import find_tmc_bond_sanity as _m
        out = []
        for rec in _m._analyze_frame(_atoms_T(syms, P)):
            if not rec.get("implausible"):
                continue
            reason = rec.get("reason")
            if reason is None or reason in _TMC_OS_UNAWARE:
                continue
            mi, di = rec.get("metal_idx"), rec.get("donor_idx")
            dsym = syms[di] if di is not None and 0 <= di < len(syms) else "?"
            out.append({"type": f"tmc_{reason}", "where": _lab(syms, [mi, di]),
                        "detail": f"metal-{dsym} bond {reason} (band {rec.get('band')}, d {rec.get('dist')}A)",
                        "severity": 3.0, "atoms": [a for a in (mi, di) if a is not None]})
        return out
    except Exception:
        return []


def adapt_donor_collapse(syms, P, smiles=None):
    """donor_collapse — two donors from DIFFERENT ligand fragments swung onto one
    coordination site (inter-fragment L-M-L' angle < 50 deg).  Geometry-only, 0/48 clean.
    New: catches the angular collapse the aggregate CShM dilutes; intra-ligand chelate/hapto
    bite angles are excluded by the fragment split."""
    try:
        from delfin.weddell.detectors import metric_donor_collapse as _m
        out = []
        for v in _m.donor_collapse_violations(list(syms), np.asarray(P, float)):
            mi, i, j = v.get("metal_idx"), v.get("donor_i"), v.get("donor_j")
            ang = v.get("angle", 50.0)
            out.append({"type": "donor_collapse",
                        "where": f"{syms[i]}{i}-{syms[mi]}{mi}-{syms[j]}{j}",
                        "detail": f"inter-fragment donors collapsed onto one site: {v.get('donor_syms')} "
                                  f"L-M-L angle {ang:.0f} deg (<50)",
                        "severity": round(2.0 + (50.0 - ang) / 20.0, 3),
                        "atoms": [x for x in (mi, i, j) if x is not None]})
        return out
    except Exception:
        return []


def adapt_h_axis(syms, P, smiles=None):
    """h_axis_* — H atoms in geometrically impossible metal-axis positions: H overlapping the
    metal (H_metal_overlap), H sitting on the M-donor axis (H_on_MD_axis), a floating H with
    no parent (H_floating_no_parent), or an H shoved proximal to M through its donor
    (H_proximal_via_donor).  Geometry-only; FP->0 on clean COD (0/48 here).  Borohydride B-H
    excluded upstream."""
    try:
        from delfin.weddell.detectors import metric_h_axis as _m
        out = []
        for v in _m.h_axis_violations(list(syms), np.asarray(P, float)):
            mode = v.get("mode", "h_axis")
            hi, mi, di = v.get("h_idx"), v.get("metal_idx"), v.get("donor_idx")
            val = v.get("dist", v.get("perp", v.get("d_MH")))
            det = f"{mode}" + (f": d={round(val, 3)}A" if isinstance(val, (int, float)) else "")
            if di is not None:
                det += f" (via donor {v.get('parent_sym', '')}{di})"
            out.append({"type": f"h_axis_{mode}", "where": _lab(syms, [hi, mi]),
                        "detail": det, "severity": 3.0,
                        "atoms": [a for a in (hi, mi, di) if a is not None]})
        return out
    except Exception:
        return []


def adapt_metric_stereo(syms, P, smiles=None):
    """stereo_geom_* — REFERENCE-FREE stereo destruction geometry: a stereocenter gone planar
    (flat_stereocenter), two same-element donors fused onto one face (fused_donor), a C=C
    twisted half-way (half_rotated_db).  Ref-free (SMILES deliberately NOT passed; the R/S-
    inversion axis is owned by stereo_cip to avoid double-counting).  0/48 clean."""
    try:
        from delfin.weddell.detectors import metric_stereo as _m
        out = []
        for row in _m.stereo_violations(list(syms), np.asarray(P, float), None):
            if not isinstance(row, (list, tuple)) or len(row) < 3:
                continue
            idx, typ, issue = row[0], row[1], row[2]
            out.append({"type": f"stereo_geom_{issue}", "where": _lab(syms, [idx]),
                        "detail": f"{typ}: {issue}", "severity": 2.0,
                        "atoms": [idx] if idx is not None else []})
        return out
    except Exception:
        return []


def adapt_topodiag(syms, P, smiles=None):
    """topodiag_missing / _extra — per-bond SMILES-vs-geometry connectivity diff with element-
    pair-aware thresholds, categorized (sigma_ml / hapto_mc / mm / organic / halide_pair).
    LOCALIZES what topoloss reports in aggregate.  GATED (surfaced, not hard: topoloss owns
    the hard M-L-missing count) to avoid inflating n_hard.  Silent on clean via the
    ATOM_ORDER / HEAVY_COUNT guard (0/48, all guard-skipped)."""
    try:
        if not smiles:
            return []
        from delfin.weddell.detectors import find_topology_diagnostic_v2 as _m
        coords = [tuple(float(x) for x in P[i]) for i in range(len(syms))]
        r = _m.analyze_frame(list(syms), coords, smiles)
        if "error" in r:
            return []
        heavy_full = [i for i in range(len(syms)) if syms[i] != "H"]

        def _full(h):
            return heavy_full[h] if isinstance(h, int) and 0 <= h < len(heavy_full) else None

        # ═══ THE CATEGORY WAS COMPUTED AND THROWN AWAY (2026-08-30) ═══════════════════
        #
        # `analyze_frame` delivers per bond a `cat` out of
        #     {sigma_ml, hapto_mc, mm, organic, halide_pair}
        # and until now it stood ONLY in the running text of `detail`.  The eye, however,
        # stores only `type -> count`; the category therefore never reached a row.
        #
        # WHY THAT IS EXPENSIVE (measured 2026-08-30 on 9260 systems):
        #   only extra   1169 systems  broken_frac 0.690  clean 0.2 %   <- COLLISION
        #   only missing  785 systems  broken_frac 0.513  clean 2.0 %   <- TEAR
        # `topodiag_extra` skips by construction every pair with a metal
        # (find_topology_diagnostic_v2), so it is ALWAYS organic/halogen and
        # cannot be a metal artefact.  `topodiag_missing`, by contrast, can be `sigma_ml`
        # (too long a metal bond) OR `organic` (torn ligand bond) --
        # and exactly this split decides between two completely different
        # repairs (bond-length model versus ligand construction).  It is the ONE
        # number missing for naming the cause.
        #
        # ⚠️ DEFAULT OFF -> `fv_soft_types` stays identical character for character.  The
        #    type name is the key under which the eye counts; changing it
        #    is an instrument change and belongs behind a switch, not
        #    in the default.  With `DELFIN_EYE_TOPODIAG_CAT=1` the type is then called
        #    `topodiag_missing:sigma_ml` instead of `topodiag_missing`.
        _cat_on = os.environ.get("DELFIN_EYE_TOPODIAG_CAT", "0") == "1"

        def _t(base, b):
            if not _cat_on:
                return base
            _c = b.get("cat")
            return f"{base}:{_c}" if isinstance(_c, str) and _c else base

        out = []
        for b in r.get("missing", []):
            fi, fj = _full(b.get("i")), _full(b.get("j"))
            d, thr = b.get("dist", 0.0), b.get("thr", 1.0)
            out.append({"type": _t("topodiag_missing", b), "where": _lab(syms, [fi, fj]),
                        "detail": f"SMILES {b.get('cat')} bond {b.get('sym_i')}-{b.get('sym_j')} missing "
                                  f"(d {d}A > thr {thr}A)",
                        "severity": round(3.0 + max(0.0, (d / max(thr, 1e-6)) - 1.0), 3),
                        "atoms": [a for a in (fi, fj) if a is not None]})
        for b in r.get("extra", []):
            fi, fj = _full(b.get("i")), _full(b.get("j"))
            out.append({"type": _t("topodiag_extra", b), "where": _lab(syms, [fi, fj]),
                        "detail": f"extra {b.get('cat')} contact {b.get('sym_i')}-{b.get('sym_j')} not in SMILES "
                                  f"(d {b.get('dist')}A)",
                        "severity": 2.0, "atoms": [a for a in (fi, fj) if a is not None]})
        return out
    except Exception:
        return []


def adapt_stereo_cip(syms, P, smiles=None):
    """stereo_cip_inverted — a SMILES-declared CIP stereocenter or C=C whose sign is INVERTED
    in the built geometry (RDKit AssignStereochemistryFrom3D).  Honest: 'ok' is None (silent)
    whenever the SMILES cannot be mapped/built, so it is silent on clean crystals (0/48).  New
    hard stereo axis (topology tier); fires only on a decidable genuine inversion."""
    try:
        if not smiles:
            return []
        from delfin.weddell.detectors import stereo_consistency as _m
        xyz = f"{len(syms)}\n\n" + "\n".join(
            f"{syms[i]} {P[i][0]:.6f} {P[i][1]:.6f} {P[i][2]:.6f}" for i in range(len(syms)))
        r = _m.stereo_consistency_report(xyz, smiles)
        if r.get("ok") is not False:              # None (undecidable) or True -> silent
            return []
        out = []
        for c in r.get("mismatched_centers", []):
            out.append({"type": "stereo_cip_inverted", "where": f"stereocenter atom {c.get('atom_idx')}",
                        "detail": f"CIP center inverted: declared {c.get('declared')} vs built {c.get('actual')}",
                        "severity": 3.5, "atoms": []})
        for b in r.get("mismatched_bonds", []):
            out.append({"type": "stereo_cip_inverted", "where": f"C=C {b.get('begin_idx')}-{b.get('end_idx')}",
                        "detail": f"E/Z inverted: declared {b.get('declared')} vs built {b.get('actual')}",
                        "severity": 3.0, "atoms": []})
        return out
    except Exception:
        return []


def adapt_ez_stereo(syms, P, smiles=None):
    """stereo_ez_swapped / stereo_ez_half_rotated — a SMILES-declared C=C/C=N/N=N double
    bond built with the WRONG planar E/Z (salen/Schiff-base imine, azo) or destroyed to
    ~90 deg, found by mapping the declared reference atoms into the geometry and measuring
    the substituent dihedral (STEREOE<->trans/180, STEREOZ<->cis/0).  SMILES-referenced:
    auto-skips when no bond stereo is declared / unmappable -> 0 on clean crystals.  Robust
    to organometallics (defensive build + bond-consistency-gated map, _stereo_ref)."""
    try:
        if not smiles:
            return []
        from delfin.weddell.detectors import ez_stereo as _m
        out = []
        for r in _m.ez_violations(list(syms), np.asarray(P, float), smiles):
            if r.get("mode") != "smiles":        # ref-free half-rotated stays advisory
                continue
            sev = 3.5 if r["type"] == "ez_swapped" else 3.0
            out.append({"type": f"stereo_{r['type']}", "where": r.get("bond"),
                        "detail": r.get("detail"), "severity": sev,
                        "atoms": r.get("atoms", [])})
        return out
    except Exception:
        return []


def adapt_rs_stereo(syms, P, smiles=None):
    """stereo_rs_inverted — a SMILES-declared R/S stereocentre built with the opposite (but
    perfectly tetrahedral) handedness: an inversion that shares the correct centre's |signed
    volume| and passes every distance/flatness detector.  CIP-from-3D (AssignStereochemistryFrom3D)
    on a defensively built, bond-consistency-mapped template vs the SMILES-declared R/S; only a
    DEFINITE opposite fires (undecidable -> silent).  SMILES-referenced -> 0 on clean (no SMILES)."""
    try:
        if not smiles:
            return []
        from delfin.weddell.detectors import rs_stereo as _m
        out = []
        for r in _m.rs_violations(list(syms), np.asarray(P, float), smiles):
            out.append({"type": "stereo_rs_inverted", "where": r.get("center"),
                        "detail": r.get("detail"), "severity": 3.5,
                        "atoms": r.get("atoms", [])})
        return out
    except Exception:
        return []


def adapt_proton_state(syms, P, smiles=None):
    """proton_* — protonation-state / tautomer / mobile-H on the WRONG heavy atom: a proton missing,
    added, or on the wrong heteroatom vs the SMILES-implied per-heteroatom H-count (aqua/hydroxo/oxo,
    acid/carboxylate, amine/amido, tautomers) — heavy connectivity preserved so every other term is
    BLIND (PROVEN: one reference build with a deprotonation/tautomer -> 0 hard).  SMILES-referenced + a reference-free gross
    valence floor; auto-skip on H-stripped/unmappable -> 0 on clean."""
    try:
        from delfin.weddell.detectors import proton_state as _m
        return _m.proton_state_violations(list(syms), np.asarray(P, float), smiles)
    except Exception:
        return []


def adapt_metal_bond_asymmetry(syms, P, smiles=None):
    """ml_asym_sibling / _trans — reference-free SAME-ELEMENT M-L radial asymmetry: one of >=2
    chemically-equivalent (same-element, or mutually-trans same-element) metal-donor bonds is STRETCHED
    beyond the clean-CCDC tail (past Jahn-Teller / trans-influence).  Closes the collapse-ONLY blind spot
    of the core md term for the case where a same-element sibling reference EXISTS.  Provably silent
    (0/8000 held-out clean).  Hapto eta-faces + bridging + terminal multiple bonds excluded."""
    try:
        from delfin.weddell.detectors import metal_bond_asymmetry as _m
        return _m.metal_bond_asymmetry(list(syms), np.asarray(P, float))
    except Exception:
        return []


def adapt_metal_bond_asymmetry_radial(syms, P, smiles=None):
    """ml_asym_radial_outlier — reference-free CROSS-DONOR radial outlier: a LONE metal-donor bond much
    longer than the metal's OTHER donors (per-element k_E-normalized), with NO same-element sibling to
    compare against (e.g. a single stretched Cl among N/O piano-stool legs; one reference Ir-Cl 2.85, ratio
    1.17>1.16).  GATED soft-localizer — an 18% single-bond stretch is clean ~p96 (overlaps real Cu(II)-JT
    / weak-contact), so 0.81% clean fire; feeds manifold ORDERING + localization, never n_hard."""
    try:
        from delfin.weddell.detectors import metal_bond_asymmetry as _m
        return _m.metal_bond_asymmetry_radial(list(syms), np.asarray(P, float))
    except Exception:
        return []


def adapt_ring_conformation(syms, P, smiles=None):
    """ring_high_energy_pucker — a fully-SATURATED (all-sp3), UNCONSTRAINED 6-ring
    (isolated: not fused/spiro/bridged/cage, not chelating a metal) built as a
    BOAT/twist-boat where a CHAIR is the unambiguous minimum.  Conservative subset of
    metric_ring_conformation's pucker-TYPE descriptor; min(theta,180-theta)>=55 (> clean-CCDC
    unconstrained MAX 49.6); 0/30k clean."""
    out = []
    try:
        from delfin.weddell.detectors import metric_ring_conformation as _m
        for r in _m.high_energy_pucker_violations(list(syms), np.asarray(P, float)):
            ring = r["ring"]; dev = min(r["theta"], 180.0 - r["theta"])
            out.append({"type": "ring_high_energy_pucker",
                        "where": _lab(syms, ring[:3]) + "..",
                        "detail": f"saturated unconstrained 6-ring built {r['pucker_type']} "
                                  f"(Cremer-Pople theta {r['theta']}, Q {r['Q']}A); a chair is the minimum",
                        "severity": round(1.0 + (dev - 55.0) / 35.0, 3),
                        "atoms": list(ring)})
        return out
    except Exception:
        return []


def adapt_two_coord_angle(syms, P, smiles=None):
    """twocoord_linearized — a FREE ORGANIC 2-coordinate main-group centre (ether/thioether
    O,S,Se,Te or amine N; neighbours in {C,N,O,H}+own element) built LINEAR when VSEPR demands
    a bent angle.  The N flag DROPS the core's blanket 180 allowance -> fires only for an
    all-single-bond non-sp N.  Siloxane/phosphate/phosphazene/metal-donor excluded.  p99.9 ceiling."""
    out = []
    try:
        from delfin.weddell.detectors import metric_two_coord_angle as _m
        for v in _m.two_coord_angle_violations(list(syms), np.asarray(P, float)):
            c, nb = v["center"], v["neighbors"]; atoms = [nb[0], c, nb[1]]
            out.append({"type": "twocoord_linearized",
                        "where": _lab(syms, atoms),
                        "detail": f"free {v['element']} 2-coord angle {v['angle']}deg linearised "
                                  f"(ideal ~{v['ideal']:.0f}; ether/amine never linear; ceiling {v['linear_flag']:.0f})",
                        "severity": round(1.0 + (v["angle"] - v["linear_flag"]) / 20.0, 3),
                        "atoms": atoms})
        return out
    except Exception:
        return []


def adapt_conjugated_torsion(syms, P, smiles=None):
    """conj_torsion_* — the eye's FIRST torsion term.  A conjugated single bond joining two sp2
    units (amide omega, ester, amidinate, enone, aryl-nitro, aryl-carboxyl, biaryl) prefers
    coplanar; flags the twist beyond that TYPE's clean-CCDC p99.9 window.  Universal (type read
    from graph+geometry), bidirectional (|deviation from planar|), H-independent, metals excluded."""
    out = []
    try:
        from delfin.weddell.detectors import conjugated_torsion as _m
        r = _m.analyze_conjugated_torsion(_atoms_T(syms, P))
        for ax in r.get("axes", []):
            if not ax.get("flag"):
                continue
            idxs = ax.get("atoms", [])
            out.append({"type": f"conj_torsion_{ax['type']}",
                        "where": _lab(syms, idxs),
                        "detail": f"{ax['type']} conjugated sp2-sp2 bond twisted "
                                  f"{ax['twist_deg']:.0f} deg from coplanar "
                                  f"(clean-CCDC p99.9 ceiling {ax['threshold_deg']:.0f}; "
                                  f"conjugated pi systems prefer ~0)",
                        "severity": ax.get("severity", 1.0),
                        "atoms": list(idxs)})
        return out
    except Exception:
        return []


def adapt_too_short_bonds(syms, P, smiles=None):
    """bond_too_short — the NEGATIVE extreme of the bond term.  Flags any heavy-heavy (non-metal)
    bond shorter than the per-element-pair ABSOLUTE floor (shortest real bond = clean-CCDC p0.1,
    lowered below the legit multiple-bond shoulder).  Closes the core's blind spot: a formal
    single/aromatic bond crushed to sub-triple length (amide C-N 1.10, ester C-O 1.05) that the
    bond-order-unaware 0.72x-single core floor lets pass.  Every flag is sub-physical by design."""
    out = []
    try:
        from delfin.weddell.detectors import too_short_bonds as _m
        r = _m.analyze_too_short(_atoms_T(syms, P))
        for b in r.get("too_short", []):
            idxs = b.get("atoms", [])
            out.append({"type": "bond_too_short",
                        "where": _lab(syms, idxs),
                        "detail": f"{b['pair']} bond {b['d']:.2f}A is BELOW the physical floor "
                                  f"{b['floor']:.2f}A (shortest real {b['pair']} bond; "
                                  f"{100*b['below_frac']:.0f}% shorter -> sub-bond-order/crushed)",
                        "severity": b.get("severity", 1.0),
                        "atoms": list(idxs)})
        return out
    except Exception:
        return []


def adapt_too_short_bond_w1(syms, P, smiles=None):
    """w1_bond_too_short / w1_ml_systematic -- the WEDDELL2 W1 too-short-bond axis (paper 1,
    weakness W1).  Registered only when WEDDELL2_SHORT_BOND is on (import-time; off = the
    registry is unchanged, byte-identical verdicts).  (a) every bond of the SMILES graph against
    the element-pair / bond-order FLOOR of the shipped clean-crystal band (the low edge of
    _org_bond_prior / _ml_prior -- so a 0.35 A shortening of a typical C-C/C-N/C-O/M-L bond is
    found, which the always-on absolute-floor detector misses: that floor is the SHORTEST real
    bond and excludes metals); (b) a frame-level flag when one centre's M-L distances deviate
    systematically (all too long or all too short) from the shipped medians by more than the named
    margin -- the "systematic deviations of metal-ligand lengths are not seen at all" gap."""
    if not smiles:
        return []
    out = []
    try:
        from delfin.weddell.detectors import too_short_bond_w1 as _m
        r = _m.analyze_too_short_bond_w1(list(syms), np.asarray(P, float), smiles)
        for b in r.get("too_short", []):
            idxs = [b.get("a"), b.get("b")]
            out.append({"type": "w1_bond_too_short",
                        "where": _lab(syms, idxs),
                        "detail": f"{b['ea']}-{b['eb']} {b['order']} bond {b['d']:.3f}A is below the "
                                  f"shipped-band floor {b['floor']:.3f}A ({100*b['below_frac']:.0f}% "
                                  f"shorter than the shortest real {b['ea']}-{b['eb']} {b['order']} bond)",
                        "severity": b.get("severity", 1.0),
                        "atoms": [i for i in idxs if i is not None]})
        for c in r.get("ml_systematic", []):
            idxs = [c.get("metal")] + list(c.get("donors", []))
            out.append({"type": "w1_ml_systematic",
                        "where": _lab(syms, idxs[:7]),
                        "detail": f"{c['metal_el']} centre: all {c['n_bonds']} M-L distances deviate "
                                  f"systematically {c['direction']} from the shipped medians "
                                  f"(mean |deviation| {c['mean_dev']:.2f}A > margin {c['margin']:.2f}A)",
                        "severity": c.get("severity", 1.0),
                        "atoms": [i for i in idxs if i is not None]})
    except Exception:
        return []
    return out


def adapt_dcount_polyhedron(syms, P, smiles=None):
    """dcount_polyhedron — the d-electron count vs polyhedron-CLASS term (WEDDELL2 W2).
    A four-coordinate center whose d-count demands the OPPOSITE CN4 class from the one it was
    built as: d8 (Pd/Pt/Au/Rh/Ir, 4d/5d) built TETRAHEDRAL where square planar is expected, or
    d10 (Zn/Cd/Hg/Cu/Ag) built SQUARE PLANAR where tetrahedral is expected.  d-count from the
    SMILES via the oxidation-state eye (ionic balance; None on any ambiguity -> silent), shape +
    tau4 from metric_coord_shape.  First-row Ni(II) and every undeterminable state are NOT
    flagged.  Registered only when WEDDELL2_DCOUNT_POLY=1: off = the registry is unchanged."""
    out = []
    try:
        if not smiles:
            return []
        from delfin.weddell.detectors import dcount_polyhedron as _m
        r = _m.analyze_dcount_poly(list(syms), np.asarray(P, float), smiles)
        for f in r.get("flags", []):
            m = f["metal_sym"]
            os_ = f["os"]
            d = f["d"]
            if f["expected"] == "square_planar":
                detail = (f"d{d} {m}({os_}) CN4 center built TETRAHEDRAL (tau4 {f['tau4']:.2f}, "
                          f"{f['built']}) where square planar is expected from its d-electron count")
            else:
                detail = (f"d{d} {m}({os_}) CN4 center built SQUARE PLANAR (tau4 {f['tau4']:.2f}, "
                          f"{f['built']}) where tetrahedral is expected from its d-electron count")
            out.append({"type": "dcount_polyhedron",
                        "where": _lab(syms, f["atoms"]),
                        "detail": detail,
                        "severity": 3.0,
                        "atoms": list(f["atoms"])})
        return out
    except Exception:
        return []


def adapt_mm_distance(syms, P, smiles=None):
    """mm_distance — a metal-metal separation outside its SMILES-implied window: a written M-M
    bond torn apart, a mu-bridge whose metals drifted, or two non-bonded metals crushed
    together.  Only fires with >=2 metals.  GATED (SMILES-referenced, surfaced not hard;
    0/48 clean)."""
    try:
        if not smiles:
            return []
        from delfin.weddell.detectors import mm_distance_check as _m
        xyz = f"{len(syms)}\n\n" + "\n".join(
            f"{syms[i]} {P[i][0]:.6f} {P[i][1]:.6f} {P[i][2]:.6f}" for i in range(len(syms)))
        r = _m.mm_distance_report(xyz, smiles)
        if r.get("ok", True):
            return []
        out = []
        for p in r.get("pairs", []):
            if p.get("ok", True):
                continue
            out.append({"type": "mm_distance",
                        "where": f"{p.get('metal_a_sym')}-{p.get('metal_b_sym')} ({p.get('relation')})",
                        "detail": f"M-M {p.get('MM_distance_A')}A outside expected {p.get('expected_window')}A "
                                  f"for {p.get('relation')}",
                        "severity": 3.0, "atoms": []})
        return out
    except Exception:
        return []


def adapt_md_direction(syms, P, smiles=None):
    """mddir_* — donor lone-pair MIS-DIRECTION at the metal: coordinating through an aromatic
    face rather than the in-plane lone pair (aromatic_face), an sp3 donor anti to the metal
    (sp3_anti), or a linearized donor (donor_linearized).  ADVISORY (hard=False): the ~2/48
    clean fires are real linear/aromatic-N donors, so it must never count toward n_hard."""
    try:
        from delfin.weddell.detectors import metric_md_direction as _m
        out = []
        for v in _m.md_direction_violations(list(syms), np.asarray(P, float)):
            mi, di = v.get("metal_idx"), v.get("donor_idx")
            out.append({"type": f"mddir_{v.get('mode')}",
                        "where": f"{v.get('donor_sym')}{di}-{syms[mi]}{mi}",
                        "detail": f"donor {v.get('donor_sym')} {v.get('mode')} at metal: angle {v.get('angle')} deg",
                        "severity": 1.5, "atoms": [a for a in (mi, di) if a is not None]})
        return out
    except Exception:
        return []


# ===========================================================================
# registry — (key, fn, tier, anomaly_types, calibration_note)
# ===========================================================================
def adapt_pi_coordination(syms, P, smiles=None):
    """metal_in_pi_plane / pi_face_slip — the metal wrongly sits IN a coordinated π-ring plane
    (η-face) instead of above the ring centroid along the normal. Complements hapto_integrity's
    connectivity check with the metal-vs-plane GEOMETRY. Geometry-only, 0/40 clean CCDC; fires on
    the metal-in-plane construction error (verified: two η6 reference crystals silent @d_perp 1.72A)."""
    out = []
    try:
        from delfin.weddell.detectors import find_pi_coordination_geometry as _m
        for a in _m.analyze(syms, P):
            out.append({"type": a["type"],
                        "where": _lab(syms, [a["metal"]] + a["ring"][:2]),
                        "detail": a["detail"],
                        "severity": 2.0 if a["type"] == "metal_in_pi_plane" else 1.2,
                        "atoms": [a["metal"]] + list(a["ring"])})
        return out
    except Exception:
        return []


def adapt_smiles_topology(syms, P, smiles=None):
    """smiles_topology — per-frame heavy-atom CONNECTIVITY vs the input SMILES.
    From the SMILES we know every heavy atom's correct heavy-neighbour set (a
    nitrate N = {O,O,O}, an acetate CH3-C = {C}); a frame atom whose perceived
    heavy-neighbour set does not match ANY the SMILES expects for that element is
    a topology-breaking construction defect (broken NO3, detached substituent,
    collapsed/fused contact), LOCALISED to the atom.  License-clean (RDKit SMILES
    + geometric bonds).  Silent on clean crystals (their topology matches)."""
    if not smiles:
        return []
    try:
        from delfin.weddell.detectors import find_smiles_topology_match as _TM
        _viol = _TM.topology_match_violations(syms, P, smiles)
        if os.environ.get("DELFIN_EYE_TOPOLOGY_SECONDARY", "0") != "1":
            return _viol                          # legacy record shape (no where/detail), byte-identical
        out = []
        for v in _viol:
            i = v.get("atom")
            out.append({"type": "smiles_topology", "where": f"{v.get('element', '')}{i}",
                        "detail": v.get("note", ""), "severity": float(v.get("severity", 5.0)),
                        "atoms": [int(i)] if i is not None else []})
        return out
    except Exception:
        return []


def adapt_ring_pierced(syms, P, smiles=None):
    """ring_pierced — reference-free TOPOLOGICAL embed-collapse: a covalent bond threaded THROUGH a ring
    interior it shares no atom with (the SPACE-level thread-through that local atom/bond checks miss;
    find_ligand_collapse only sees heavy-heavy OVERLAP, not a bond through a ring HOLE).  HARD: a
    topological FACT with an empty clean base rate (0/3000 clean crystals).  Endpoints bonded to the ring
    (metallo-macrocycle axial ligands) excluded; genuine catenanes split to mechanical_interlock."""
    try:
        from delfin.weddell.detectors import ring_piercing as _m
        return _m.ring_pierced(list(syms), np.asarray(P, float))
    except Exception:
        return []


def adapt_mechanical_interlock(syms, P, smiles=None):
    """mechanical_interlock — two rings MUTUALLY threaded (each passes a bond through the other) =
    catenane; GATED so a genuine catenane never hard-gates, while the ONE-SIDED pierce (the collapse
    signature) stays HARD in ring_pierced."""
    try:
        from delfin.weddell.detectors import ring_piercing as _m
        return _m.mechanical_interlock(list(syms), np.asarray(P, float))
    except Exception:
        return []


def adapt_global_overcompaction(syms, P, smiles=None):
    """global_overcompaction — a connected fragment whose Rg/N_heavy**(1/3) is below the clean-CCDC p0.1
    for its topology bucket (chain/sparse/dense/cage): global inward collapse / interpenetration that
    local per-bond checks miss.  GATED (env-aware: compact cages overlap the collapsed tail)."""
    try:
        from delfin.weddell.detectors import ring_piercing as _m
        return _m.global_overcompaction(list(syms), np.asarray(P, float))
    except Exception:
        return []


def adapt_atropisomer_sign(syms, P, smiles=None):
    """atropisomer_sign_mismatch — AXIAL chirality (biaryl / aryl-amide atropisomer M/P): the SIGN of a
    hindered single-bond axis, which conjugated_torsion folds away ([0,90] magnitude), rs_stereo (POINT)
    never sees, and ccdc_arrangement/helicity (metal-centred) do not cover.  CIP-priority signed axial
    dihedral gated to STEREOGENIC axes; SMILES-referenced per frame with graceful degradation."""
    try:
        from delfin.weddell.detectors import atropisomer_sign as _m
        return _m.atropisomer_violations(list(syms), np.asarray(P, float), smiles)
    except Exception:
        return []


def adapt_linkage_isomer(syms, P, smiles=None):
    """linkage_mode_realized — per-frame classification of a COORDINATED ambidentate ligand's bound
    donor atom (SCN S-vs-N, nitro-N vs nitrito-O, DMSO S-vs-O, cyanide C-vs-N, ...).  DATA (severity 0)
    so it is XRD-SILENT and never counts toward n_hard; it localises the ambidentate ligand and feeds
    the MANIFOLD rollup linkage_isomer_completeness (linkage_deficit + ccdc_linkage_realized)."""
    try:
        from delfin.weddell.detectors import linkage_isomer_completeness as _m
        return _m.linkage_modes_in_frame(list(syms), np.asarray(P, float))
    except Exception:
        return []


_REGISTRY = [
    # SPACE-level embed-collapse (2026-07-15): a bond threaded through a ring / global over-compaction
    # that local atom/bond checks miss.  ring_pierced is a HARD topological fact (0/3000 clean).
    ("ring_pierced", adapt_ring_pierced, "hard",
     "ring_pierced",
     "reference-free TOPOLOGICAL embed-collapse: a covalent bond threaded through a ring interior it "
     "shares no atom with (SPACE-level thread-through that local atom/bond checks miss); graph SSSR + "
     "mean-plane point-in-polygon, no SMILES/RDKit, whole periodic table; endpoints bonded to the ring "
     "excluded, heavy-heavy bonds only; topological FACT (empty clean base rate) -> 0/3000 clean crystals; "
     "genuine catenanes split to mechanical_interlock (gated)"),
    ("mechanical_interlock", adapt_mechanical_interlock, "gated",
     "mechanical_interlock",
     "two rings MUTUALLY threaded (catenane / mechanically interlocked); real but very rare, GATED so a "
     "genuine catenane never hard-gates while the one-sided pierce (collapse signature) stays HARD"),
    ("global_overcompaction", adapt_global_overcompaction, "gated",
     "global_overcompaction",
     "reference-free GLOBAL over-compaction: a fragment whose Rg/N_heavy**(1/3) is below the clean-CCDC "
     "p0.1 for its topology bucket (chain/sparse/dense/cage) -- interpenetration / inward collapse; "
     "env-aware (cage Rg intrinsically small), GATED because compact cages overlap the collapsed tail"),
    # MANIFOLD-level stereo/completeness axes (2026-07-15).
    ("atropisomer_sign", adapt_atropisomer_sign, "topology",
     "atropisomer_sign_mismatch",
     "AXIAL chirality (biaryl / aryl-amide atropisomer M/P) -- the SIGN of a hindered single-bond axis, "
     "which conjugated_torsion folds away, rs_stereo (POINT) never sees, ccdc_arrangement/helicity "
     "(metal) do not cover; CIP-priority signed axial dihedral gated to STEREOGENIC axes (no symmetric-"
     "biphenyl FP); SMILES-referenced per frame -> auto-skip/0 on clean; the HARD crystal-vs-manifold "
     "sign floor lives in atropisomer_sign_coverage (ccdc_atropisomer_realized)"),
    ("linkage_isomer", adapt_linkage_isomer, "gated",
     "linkage_mode_realized",
     "per-frame classification of a COORDINATED ambidentate ligand's bound donor atom (SCN S-vs-N, "
     "nitro-N vs nitrito-O, DMSO S-vs-O, cyanide C-vs-N, SeCN, OCN, sulfinate); topology-keyed, "
     "reference-free, severity 0 = DATA so XRD-silent, never n_hard; localises the ambidentate ligand "
     "and feeds the MANIFOLD rollup linkage_isomer_completeness (linkage_deficit + ccdc_linkage_realized)"),
    # SMILES-topology per-frame connectivity match (user 2026-07-07: derive the MUST-shape from the
    # SMILES + localise the defect; MolBar/xyz2smiles axis).  Silent on clean crystals (0/35), catches
    # a broken NO3, collapsed contacts (C[ClClN]!=[N], C[CCCP]!=[CCC]) in reference builds.
    ("smiles_topology", adapt_smiles_topology, "hard",
     "smiles_topology (heavy-neighbour set != SMILES-expected, localised per atom)",
     "RDKit SMILES + geometric bonds; heavy-only; metals excluded; DELFIN-build (crystal topology matches)"),
    # SMILES-exact hybridisation layer (silent on crystals via order-mismatch guard)
    ("smiles_geometry", adapt_smiles_geometry, "hard",
     "smiles_sp-not-linear / _hyb-angle / _aromatic-nonplanar",
     "RDKit SMILES-derived ideals; auto-skip crystals (order guard); DELFIN-build only"),
    # tier 1 — reference-free, 0/60 on clean
    ("geometry_faults", adapt_geometry_faults, "hard",
     "geomfault_fragmented / _isolated / _overstretch / _collision_*",
     "hardcoded, calibrated vs 197 CCDC (context-aware fragmentation)"),
    ("hapto_integrity", adapt_hapto_integrity, "hard",
     "hapto_decoord / _slip / _ch_broken / _cc_irregular / _nonplanar / _substituent_clash",
     "hardcoded p99 vs 197 CCDC / 49 eta-rings"),
    ("pi_coordination", adapt_pi_coordination, "hard",
     "metal_in_pi_plane / pi_face_slip",
     "metal-vs-eta-ring-plane geometry (d_perp<0.9A + over-centroid + equidistant); recalibrated 0/600 clean CCDC"),
    ("severe_atom_overlap", adapt_severe_atom_overlap, "hard",
     "severe_overlap", "calibration_framework hook; CCDC p-bands (heavy<0.90A)"),
    ("metal_atom_overlap", adapt_metal_atom_overlap, "hard",
     "metal_overlap / metal_hydride_too_short", "heuristic relative cutoff; empirically 0/60"),
    ("inter_ligand_clash", adapt_inter_ligand_clash, "hard",
     "intclash_pair", "calibration_framework; GATED threshold 0.70 (default 0.85 -> 19/60 FP)"),
    ("xh_integrity", adapt_xh_integrity, "hard",
     "xh_collision / _stretch / _orphan / _hh_clash / _mhydride",
     "hardcoded, CCDC + user-eye calibrated (COLLISION_ABS_FLOOR 0.55)"),
    ("h_anomaly", adapt_h_anomaly, "hard",
     "h_anomaly_arom_oop / _sp3_collapse / _methyl_inline / _triangle",
     "arom_oop/sp3_collapse re-calibrated to p99.9/p99.99 of 40k clean-crystal riding-H "
     "tail (arom_oop 0.35->1.27A, sp3 70->24.35deg); <0.01% clean file-fire each"),
    ("nitrate_geometry", adapt_nitrate_geometry, "hard",
     "nitrate_broken", "hardcoded oxo-anion chemistry; silent on real CCDC nitrates"),
    ("macrocycle_integrity", adapt_macrocycle_integrity, "hard",
     "macrocycle_broken", "calibration_framework; only 'collapsed' flag (conservative)"),
    ("ligand_specific", adapt_ligand_specific, "hard",
     "ligspec_nitrate/_carbonate/_sulfate/_perchlorate/_chlorate/_nhc/_carbonyl",
     "hardcoded ligand thresholds; oxo+NHC+band-gated carbonyl subset"),
    ("coord_geometry_realism", adapt_coord_geometry_realism, "hard",
     "coordgeom_decoord", "GATED to decoord-only (raw realism flag ~33% FP / CShM dup)"),
    # tier 2 — gated, <=1/60 on clean
    ("coord_angle_rmsd", adapt_coord_angle_rmsd, "gated",
     "coordangle_rmsd", "hardcoded CCDC-p95 per-shape; GATED CN>=4 (~1/60 clean)"),
    ("chelate_planarity", adapt_chelate_planarity, "gated",
     "chelate_oop_mer / _planarset", "hardcoded 0.30A OOP; GATED heteroatom-majority (1/60)"),
    ("aromaticity", adapt_aromaticity, "gated",
     "aromatic_homa_loss / _bla", "literature HOMA; GATED flat-ring-only (0/60)"),
    ("equivalent_bond_alternance", adapt_equivalent_bond_alternance, "gated",
     "equiv_bond_alternance",
     "MESOMERISM: graph-equivalent heavy bonds (metals as vertices) must be equal in length; "
     "Kekule imprint of delocalised groups fires, crystals do not; mapping-free -> calibrates on "
     "clean crystals; env DELFIN_EYE_EQUIV_BONDS (default OFF), spread WEDDELL_EQUIV_BOND_SPREAD"),
    ("pyramidalization", adapt_pyramidalization, "hard",
     "pyramidal_sp2", "Walsh; ENVIRONMENT-aware p99.9 ceiling from 307k clean CCDC (_pyramid_env_ceilings); "
     "silent on 99.98% good, fires on the disordered-XRD tail + build defects (reference C36 19deg); HARD -> gates"),
    ("h_realism_extended", adapt_h_realism_extended, "gated",
     "hrealism_ch3_umbrella / _bisector / _ch2_distorted",
     "XRD-H-limited proton axis: inverted-methyl + bisector>40 + CH2 H-C-H>32deg; 0/6000 clean (the other "
     "4 classes are inseparable from real chemistry / owned by ccdc_pyramid -- documented in the adapter)"),
    ("md_angle_realism", adapt_md_angle_realism, "gated",
     "mdangle_unphysical", "geometry-agnostic D-M-D vs realistic-angle set; DEV_FLOOR 25deg; "
     "silent 0/33 clean-CCDC TM + FP->0 clean COD"),
    # tier 3 — SMILES-referenced topology (graceful degradation)
    # SOFT UNTIL CALIBRATED (2026-09-10): "0/60 on clean" was a tautology -- the
    # fidelity gate let the adapter run on NONE of the 60.  On the 47 of the corpus's own 4365
    # crystals where it CAN run it fires on 11 (23 %).  A floor of ~20 % cannot carry a hard
    # verdict; gated = advisory until a graph-based SMILES map gives it a real floor.
    ("md_break", adapt_md_break, "gated",
     "mdbreak", "fidelity-gated (>=0.90); reuses _md_cutoff_table; 11/47 mappable own crystals"),
    ("topology_loss", adapt_topology_loss, "topology",
     "topoloss", "element-multiset gated; M-L-missing only; 0/60 on clean"),
    # SOFT UNTIL CALIBRATED: same tautology as md_break -- cyclometal fires on
    # 8 of the 47 mappable own crystals (17 %).
    ("bridging_hapticity", adapt_bridging_hapticity, "gated",
     "bridging_drift / cyclometal", "fidelity-gated; hapticity slip vs SMILES; 8/47 mappable own crystals"),
    # tier 4 — extended single-structure battery (2026-07-03; calibrated on 48 clean CCDC)
    ("donor_h_toward_metal", adapt_donor_h_toward_metal, "hard",
     "donor_h_fold", "CCDC-calibrated FOLD_DEG 85 (~98% clean pass); 0/48 clean"),
    ("methyl_quality", adapt_methyl_quality, "hard",
     "methyl_broken", "H-C-H off-tetrahedral >15deg; 0/48 clean; dedup vs h_anomaly_methyl_inline"),
    ("sp3_carbon_donor", adapt_sp3_carbon_donor, "hard",
     "sp3c_donor_linear / donor_local_geom_linear / donor_lone_pair_clash",
     "dual M-C-X>150 AND M-C-H<90 (C); + universal p-block M-D-X heavy P/S/As/Se/Sb/Te/Si/Ge/Sn/B>155 "
     "(DELFIN_EYE_UNIVERSAL_LOCAL_GEOM) and sp3 O/N ether/amine>140 tetrahedral (DELFIN_EYE_ON_LOCAL_GEOM); "
     "+ group-16 free-lone-pair occupancy (DELFIN_EYE_LONE_PAIR); all 0/275 clean"),
    ("sp3_flattened", adapt_sp3_flattened, "gated",
     "sp3_flattened", "GATED to coplanar/volume-collapse (pure max-angle branch 1/48); 0/48 clean"),
    ("tmc_bond_sanity", adapt_tmc_bond_sanity, "gated",
     "tmc_mo/mn/mc_collision / _aqua_as_oxo / _bridging_o_as_oxo / _nitrido_with_h / _mc_too_long",
     "GATED out the 3 OS-unaware implausible_*_metal bands (3/48); geometric bands 0/48"),
    ("donor_collapse", adapt_donor_collapse, "hard",
     "donor_collapse", "inter-fragment L-M-L <50deg; 0/48 clean"),
    ("h_axis", adapt_h_axis, "hard",
     "h_axis_H_metal_overlap / _H_on_MD_axis / _H_floating_no_parent / _H_proximal_via_donor",
     "geometry-only H-axis impossibility; FP->0 clean COD; 0/48 clean"),
    ("metric_stereo", adapt_metric_stereo, "gated",
     "stereo_geom_flat_stereocenter / _fused_donor / _half_rotated_db",
     "ref-free stereo destruction (SMILES not passed); 0/48 clean"),
    ("topodiag", adapt_topodiag, "gated",
     "topodiag_missing / _extra", "per-bond SMILES diff (element-pair thr); GATED localizer for "
     "topoloss; silent on clean via order/count guard (0/48)"),
    ("stereo_cip", adapt_stereo_cip, "topology",
     "stereo_cip_inverted", "RDKit CIP-from-3D inversion vs SMILES; ok=None guard silent on clean (0/48)"),
    ("ez_stereo", adapt_ez_stereo, "topology",
     "stereo_ez_swapped / stereo_ez_half_rotated",
     "SMILES-declared C=C/C=N/N=N E/Z vs built substituent dihedral (STEREOE<->trans, STEREOZ<->cis); "
     "C=N imine + N=N azo first-class (salen); defensive organometallic build + bond-consistency map; "
     "auto-skip when SMILES declares no bond stereo/unmappable -> 0/8000 clean"),
    ("rs_stereo", adapt_rs_stereo, "topology",
     "stereo_rs_inverted",
     "SMILES-declared R/S vs CIP-from-3D on a robustly mapped template; definite-opposite only "
     "(undecidable->silent); catches DACH/DPEN/prolinate inversion; 0/8000 clean (no SMILES)"),
    ("proton_state", adapt_proton_state, "topology",
     "proton_missing / _added / _relocated / valence-floor",
     "protonation-state/tautomer/mobile-H vs SMILES per-heteroatom H-count (aqua/hydroxo/oxo, acid/"
     "carboxylate, amine/amido) -- the heavy-graph-preserving defect every other term is blind to "
     "(reference deprotonation/tautomer case); SMILES-ref + ref-free valence floor; auto-skip H-stripped -> 0 clean"),
    ("conjugated_torsion", adapt_conjugated_torsion, "hard",
     "conj_torsion_amide/_ester/_amidinate/_enone/_aryl_nitro/_aryl_carboxyl/_biaryl",
     "first torsion term: sp2-sp2 conjugated-single-bond coplanarity; per-TYPE p99.9 window on 40k "
     "clean crystals (amide 48/ester 49 STIFF; amidinate/nitro/enone/carboxyl/biaryl 86-90 WIDE=legit twist); "
     "H-independent plane, metals excluded; 0.05-0.07% clean fire = real twisted-amide tail; catches 90-deg omega"),
    ("too_short_bonds", adapt_too_short_bonds, "hard",
     "bond_too_short",
     "per-element-pair ABSOLUTE min floor = shortest real bond (p0.1 of 40k clean crystals, lowered below the "
     "multiple-bond shoulder); metals excluded; 0.72*(ri+rj) fallback; every flag sub-physical by design "
     "(verified: one clean-set crystal with C-O 0.92A = defective XRD -> the eye MUST fire); catches amide C-N crushed to 1.05"),
    ("metal_bond_asymmetry", adapt_metal_bond_asymmetry, "hard",
     "ml_asym_sibling / ml_asym_trans",
     "reference-free SAME-ELEMENT M-L radial asymmetry (sibling max/min & mutually-trans pair); closes "
     "the collapse-only md blind spot for a STRETCHED-but-present M-L WHERE A SAME-ELEMENT REFERENCE "
     "EXISTS; hapto eta-faces + bridging + terminal-multiple-bonds(oxo/nitrido/sulfido) excluded; "
     "ceilings above the real JT/trans-influence tail (sibling 1.40 / trans 1.33) on 20k clean crystals; "
     "0/8000 held-out clean"),
    ("metal_bond_asymmetry_radial", adapt_metal_bond_asymmetry_radial, "gated",
     "ml_asym_radial_outlier",
     "reference-free CROSS-DONOR radial outlier (per-element k_E-normalized, lone-outlier guarded); the "
     "ONLY check for a LONE stretched M-L with no same-element sibling (reference Ir-Cl 2.85 among N/O "
     "legs, fires 1.17>1.16); GATED soft-localizer -- an 18% single-bond stretch is clean ~p96 not "
     "p99.9, so 0.81% clean fire (Cu Jahn-Teller ion excluded); feeds ordering, not n_hard"),
    ("ring_conformation", adapt_ring_conformation, "gated",
     "ring_high_energy_pucker",
     "saturated UNCONSTRAINED 6-ring built boat/twist-boat (chair is the minimum); conservative subset "
     "of the pucker-TYPE descriptor (metric_ring_conformation = per-ring Q/theta/phi data for a "
     "conformer-completeness axis); min(theta,180-theta)>=55 > clean MAX 49.6; 0/30k clean CCDC"),
    ("two_coord_angle", adapt_two_coord_angle, "gated",
     "twocoord_linearized",
     "free ORGANIC 2-coord O/S/Se/Te/N built linear; element-keyed ideal; N drops the blanket 180 "
     "allowance (both-single + non-sp only); siloxane/phosphate/phosphazene/metal-donor excluded; "
     "LINEAR_FLAG at clean p99.9; 8/30k clean tail (~0.027%)"),
    ("mm_distance", adapt_mm_distance, "gated",
     "mm_distance", "M-M separation vs SMILES window (>=2 metals only); SMILES-ref gated; 0/48 clean"),
    ("md_direction", adapt_md_direction, "advisory",
     "mddir_aromatic_face / _sp3_anti / _donor_linearized",
     "donor lone-pair mis-direction; ADVISORY (2/48 real linear/aromatic-N donors; never hard)"),
]

def adapt_smiles_h_graph(syms, P, smiles=None):
    """smiles_h-contact / smiles_donor-h-metal -- the SMILES-referenced H layer (DELFIN_EYE_H_FOREIGN_CONTACT,
    DELFIN_EYE_DONOR_H_METAL; see smiles_geometry_check.check_h_graph).  Registered only when a switch is on."""
    try:
        if not smiles:
            return []
        import re
        from delfin.weddell.detectors import smiles_geometry_check as _SG
        out = []
        for a in _SG.check_h_graph(list(syms), np.asarray(P, float), smiles) or []:
            where = a.get("where", "") or ""
            idx = [int(n) for _, n in re.findall(r"([A-Z][a-z]?)(\d+)", where)]
            out.append({"type": f"smiles_{a['type']}", "where": where, "detail": a.get("detail", ""),
                        "severity": float(a.get("severity", 2.0)), "atoms": idx})
        return out
    except Exception:
        return []


_H_GRAPH_ENTRY = ("smiles_h_graph", adapt_smiles_h_graph, "hard",
                  "smiles_h-contact / smiles_donor-h-metal",
                  "SMILES-referenced H layer: H parent from the SMILES graph; H within 1.35 (C-H) / 1.20 (polar) x "
                  "covalent of a non-bonded heavy atom (1,4+), donor H within 1.20 x (r_M + r_H) of its metal; "
                  "crystal floor paired_floor --graph-map 08.10.2026")
if (os.environ.get("DELFIN_EYE_H_FOREIGN_CONTACT", "0") == "1"
        or os.environ.get("DELFIN_EYE_DONOR_H_METAL", "0") == "1"):
    _REGISTRY.append(_H_GRAPH_ENTRY)     # registered only when switched on: off = the registry is unchanged

# WEDDELL2 W1 (paper 1, weakness W1): the too-short-bond axis for EVERY bond of the SMILES graph
# against the shipped element-pair / bond-order band floors + the frame-level systematic M-L flag.
# Import-time registration (like the H-graph entries above): with the switch off the registry is
# unchanged -> every verdict byte-identical to before.  Named thresholds in the module
# (FLOOR_PAD, ML_SYS_MARGIN, ML_SYS_MIN_BONDS); calibrated on crystals with the WEDDELL2 calibration script (archived with the data, not shipped).
_W1_ENTRY = ("too_short_bond_w1", adapt_too_short_bond_w1, "hard",
             "w1_bond_too_short / w1_ml_systematic",
             "WEDDELL2 W1: a SMILES-graph bond below the LOW edge of its shipped clean-crystal band "
             "(org (pair,order) / M-L (M, donor, kind)); systematic per-centre M-L deviation. "
             "Switch WEDDELL2_SHORT_BOND (default off)")
if os.environ.get("WEDDELL2_SHORT_BOND", "0") == "1":
    _REGISTRY.append(_W1_ENTRY)

# WEDDELL2 W2: the d-electron count vs polyhedron-CLASS term.  Registered only when
# WEDDELL2_DCOUNT_POLY=1, so an off run is byte-identical to the pre-change verdict
# (the detector is never even imported by run_full when off).
_DCOUNT_POLY_ENTRY = ("dcount_polyhedron", adapt_dcount_polyhedron, "hard",
                      "dcount_polyhedron",
                      "WEDDELL2 W2: d8 (Pd/Pt/Au/Rh/Ir) built tetrahedral / d10 (Zn/Cd/Hg/Cu/Ag) "
                      "built square planar at CN4, from the SMILES d-electron count (hydrides "
                      "counted); Ni(II), undeterminable states and d10 centres whose ligands "
                      "impose the plane never flagged; thresholds TAU4_TD_MIN/TAU4_SP_MAX "
                      "measured on crystal structures. Switch WEDDELL2_DCOUNT_POLY (default off)")
if os.environ.get("WEDDELL2_DCOUNT_POLY", "0").strip() == "1":
    _REGISTRY.append(_DCOUNT_POLY_ENTRY)    # registered only when switched on: off = the registry is unchanged

# WEDDELL2: the COD coordinate likelihood (cod_coord_likelihood) -- a gated note per coordinate
# beyond the calibrated p99.9 line and the frame's cod_coord_score; never n_hard.  Registered
# (and the module imported) only when WEDDELL2_COD_LIKELIHOOD=1: off = the registry is unchanged.
_CODLIK = None
if os.environ.get("WEDDELL2_COD_LIKELIHOOD", "0").strip() == "1":
    from delfin.weddell.detectors import cod_coord_likelihood as _CODLIK
    _REGISTRY.append(_CODLIK.REGISTRY_ENTRY)

# WEDDELL2: the fine order (cod_fine) -- the verdict carries cod_fine = [F, F_met, max_s, n], the
# mean COD coordinate surprise of the frame, a sort position for both orders; no finding, never
# n_hard.  The module is imported only when WEDDELL2_FINE_ORDER=1: off = no field, no import.
_FINE = None
if os.environ.get("WEDDELL2_FINE_ORDER", "0").strip() == "1":
    from delfin.weddell.detectors import cod_fine as _FINE

# detectors deliberately LEFT OUT of the verdict (documented, not silently dropped)
_LEFT_OUT = {
    "find_ligand_collapse": "false-positive: 139 anomalies on 32/60 clean (1.20A heavy cut flags "
                            "real short polar/multiple bonds; nondonor-C flags legit M-C cluster carbons). "
                            "Its sound part is dominated by severe_atom_overlap + core M-D/heavy collapse.",
    "find_sigma_ligand_planarity": "not calibrated: chelate/aryl-plane OOP fires on ~37/60 clean with NO "
                                    "clean/broken separation (broken values sit inside the clean envelope).",
    "find_symmetry": "descriptive, not an anomaly detector: the only decidable flag (point-group mismatch) "
                     "needs a header/SMILES keyword the single-structure verdict does not supply; silent by "
                     "construction. Real low-symmetry complexes legitimately score low.",
    "find_substructure_integrity": "false-positive: 2/20 clean (XYZ bond-order/H perception artifacts: spurious "
                                    "P-H -> X4, C=O mis-promoted to triple). Its OFF 'detections' are the same "
                                    "artifact; signal and noise inseparable at the wrapper level.",
    "find_structure_intact": "not a per-structure detector: a JSONL aggregator over sibling detectors' outputs. "
                             "Its union-of-hard-flags logic IS this verdict layer's job (delivered by md_break + "
                             "topology_loss + the geometry adapters).",
    "find_energy_realism": "too slow + not a correctness gate: runs UFF+xTB single-points per frame (SCF, "
                           "seconds-minutes on TM complexes). Self-disclaims (strain_proxy, gating_verdict=False): "
                           "a relaxed WRONG isomer passes. Optional cheap strain flag only.",
    # --- 2026-07-03 tier-4 sweep: evaluated on the 48-crystal clean-CCDC set, left out ---
    "bond_length_distribution": "no anomaly verdict of its own (returns a raw bond list; 15% outlier tol is "
                                "generous); the bond-length-outlier sense is core 'bond' + geomfault_overstretch/"
                                "_collision (both wired).",
    "bond_order_preservation": "superseded by _v2; RDKit xyz2mol bond-order round-trip is unreliable on dative "
                               "organometallic bonds -> flags perfectly-built complexes (high FP on TMC).",
    "bond_order_preservation_v2": "archive-level wrapper (scan_archive_v2 needs a DIRECTORY of frames + a SMILES "
                                  "pool); not a single-structure detector -> belongs to the pool/manifold command.",
    "bvs_check": "unavailable: requires pymatgen (not installed on this host); and only evaluates metals whose "
                 "SMILES formal charge != 0 (ok=None otherwise).",
    "charge_balance": "non-structural: ignores the coordinates entirely (SMILES formal-charge self-consistency "
                      "only); coords_checked=False, structural_ok=None. Not a geometry verdict.",
    "cn_match": "over/extra-coordination-vs-SMILES is noisy on clean crystals (9/48 FP: dative + crystal-packing "
                "CN ambiguity); the reliable half (M-L bonds missing) is already delivered by topoloss.",
    "compute_ligand_angles": "not calibratable silent: the donor-internal M-D-X hybridisation-angle tolerance "
                             "(15 deg) fires on 25/48 clean crystals.",
    "compute_polyhedron_match": "descriptive only (mean_dev / sym_score, no pass/fail threshold); the CShM-vs-ideal "
                                "sense is core metric_coord_shape + the wired coordangle_rmsd.",
    "cshm_score": "descriptive scalar (cshm per metal, no threshold); duplicate of the core metric_coord_shape "
                  "CShM term.",
    "dihedral_realism": "eclipsed sp3-sp3 dihedral is a conformer-quality signal, not a construction defect, and is "
                        "not calibratable silent (10/48 clean fires on legit eclipsed/ring conformers).",
    "find_amine_h_orientation": "duplicate sense of find_donor_h_toward_metal (amine subset of donor-H-toward-metal); "
                                "the wired one is the broader CCDC-calibrated (FOLD_DEG 85) detector.",
    "find_failure_mode_classifier": "meta/log classifier: needs a pool-run JSONL record + an archive directory + a "
                                    "topology JSONL map; it does not analyze a single frame-0 in isolation.",
    "find_functional_group_geometry": "no public per-frame entry (only analyze_archive over a directory); distance-"
                                      "only group detection + tight sum-angle windows are high-FP; the functional-"
                                      "group geometry sense is covered by find_sp3_geometry / pyramidalization / "
                                      "nitrate_geometry / ligand_specific.",
    "find_h_clash": "not silent (2/48) and the H-near-neighbor clash sense is already covered by xh_integrity "
                    "(_hh_clash) + h_anomaly + the wired metric_h_axis.",
    "find_ligand_dimension_collapse": "high FP (24/48): flags any flat aromatic/porphyrin ligand (smallest principal "
                                      "stddev < 0.5A is a genuinely planar ligand, not a collapse). Same failure "
                                      "class as find_ligand_collapse.",
    "find_metal_specific": "descriptive (18/48): Jahn-Teller / trans-influence / electron-count sub-tests self-"
                           "disclaim (gating_verdict False) and fire on legitimate chemistry; the hard coordination.flag "
                           "duplicates coordgeom_decoord.",
    "find_stereo_correctness": "label-self-consistency (verdict_basis='self_label_not_independent_ground_truth') -> "
                               "geometry-vs-own-label FP; its one honest axis (CIP-from-3D) is delivered by the wired "
                               "stereo_cip (stereo_consistency).",
    "find_topology_diagnostic": "superseded by find_topology_diagnostic_v2 (fixes multi-frame splitting, halide-pair "
                                "false-extras, and adds per-bond element-pair categories).",
    "find_topology_preservation": "intra-file topology-DRIFT across >=2 frames of one isomer; trivially 'preserved' on "
                                  "a single frame (verdict_basis='intra_file_self_consistency'). Belongs to the "
                                  "manifold/coverage command, not the single-structure verdict.",
    "find_triangle_h": "duplicate of the already-wired h_anomaly_triangle (H bridging two heavy atoms).",
    "functional_group_realism": "extreme FP (39/48): tight 0.08A / 8deg tolerance on symmetry-equivalent neighbors "
                                "flags real crystal asymmetry; not calibratable silent.",
    "hapto_count_match": "duplicate sense of the wired bridging_drift (hapticity count vs SMILES); SMILES-referenced "
                         "eta-count comparison.",
    "hapto_realism": "duplicate of the wired hapto_integrity (geometry-only eta-ring integrity); also needs SMILES "
                     "and is stricter (planarity oop<=0.10A) -> higher FP.",
    "ligand_topology": "descriptive SMILES-only connectivity classifier (never touches the coordinates); emits a "
                       "topology class label, not an anomaly flag.",
    "metric_coord_geom": "the angle-RMS-distortion half duplicates the wired coordangle_rmsd + core CShM; its unique "
                         "hemispheric-imbalance signal is subsumed by the wired metric_donor_collapse.",
    "metric_hapto_unit": "duplicate of the wired hapto_integrity (geometry-only eta-face integrity: planarity / "
                         "M-over-centroid / slip / ring-failed).",
    "metric_inter_ligand_clash": "duplicate of the already-wired find_inter_ligand_clash (intclash_pair, calibrated "
                                 "threshold 0.70); the dedup rule keeps exactly one inter-ligand vdW-clash detector.",
    "metric_md_short_collapse": "the MD_short band (0.80x ideal) false-positives on real short crystal M-O/M-N bonds "
                                "(6/48); the MD_overlap band (<1.00A) duplicates the wired metal_overlap.",
    "nonbonded_vdw_check": "duplicate clash sense: vdw_clash_report (SMILES-graph-excluded 1-2/1-3 vdW overlap) is "
                           "covered by core + severe_atom_overlap + intclash_pair; its pi_planarity_report sub-check "
                           "(0.05A OOP tol) is extreme-FP on real aromatic rings.",
}

# core (whole_system_realism) anomaly types -> base severity for merge/dedup ranking.
# (The core does not return a per-anomaly numeric severity in worst_anomalies; this
# only orders the merged list — it does NOT touch the realism SCORE.)
_CORE_SEV = {"explode": 8.0, "decoord": 8.0, "md": 5.0, "torn": 4.0, "hclash": 4.0,
             "geom": 4.0, "clash": 2.5, "coord": 2.5, "planar": 2.5, "hhclash": 2.5,
             "angle": 2.0, "bond": 3.0}
_PROX_FAMILY = ("geomfault_collision", "geomfault_overstretch", "severe_overlap", "metal_overlap",
                "metal_hydride", "intclash_pair", "mdbreak", "xh_collision", "xh_stretch",
                "xh_hh_clash", "coordgeom_decoord")
_CORE_PROX = ("bond", "md", "clash", "torn", "hclash", "hhclash")


def _norm_atoms(a):
    return sorted({int(x) for x in (a or []) if x is not None})


def _smiles_flat_rings(syms, P, smiles):
    """Rings that MUST be planar by the SMILES: aromatic rings, and 5/6-rings in which every atom
    carries a double bond (quinone, maleimide, pyranone).  Only through a VERIFIED identity map
    (element sequence + >= 90 % bond fidelity, smiles_geometry_check); None = unknown -> the core
    keeps its degree heuristic.  2026-09-17, dark switch DELFIN_EYE_CORE_CHEM."""
    if os.environ.get("DELFIN_EYE_CORE_CHEM", "0") != "1" or not smiles:
        return None
    try:
        from delfin.weddell.detectors import smiles_geometry_check as SG
        from rdkit import Chem
        m = Chem.MolFromSmiles(smiles)
        if m is None:
            return None
        heavy = [i for i in range(len(syms)) if syms[i] != "H"]
        _fa2 = _FA2.fa2_on()
        mapping = None
        if m.GetNumAtoms() == len(heavy):
            mapping = {a.GetIdx(): heavy[a.GetIdx()] for a in m.GetAtoms()}
            if any(syms[mapping[a.GetIdx()]] != a.GetSymbol() for a in m.GetAtoms()) or \
                    SG._identity_map_fidelity(m, np.asarray(P, float), mapping) < SG._ID_MAP_MIN_FIDELITY:
                mapping = None
        if mapping is None and _fa2:
            # WEDDELL2_FALSEALARM2: the SMILES decides which rings are flat on ANY atom order (crystals,
            # metal-first builds), through the shared structure mapping instead of the degree heuristic.
            mapping = _FA2.fa2_ring_map(syms, np.asarray(P, float), smiles, m)
        if mapping is None:
            return None
        dbl = set()
        for b in m.GetBonds():
            if b.GetBondType() == Chem.BondType.DOUBLE:
                dbl.add(b.GetBeginAtomIdx())
                dbl.add(b.GetEndAtomIdx())
        out = []
        for ring in m.GetRingInfo().AtomRings():
            if not (5 <= len(ring) <= 6):
                continue
            if any(m.GetAtomWithIdx(i).GetSymbol() not in ("C", "N", "O", "S", "Se") for i in ring):
                continue
            if all(sum(1 for r2 in m.GetRingInfo().AtomRings() if i in r2) >= 3 for i in ring):
                continue                                  # fused cage (fullerene, bowl): curvature is the chemistry
            if _fa2 and (any(i not in mapping for i in ring) or _FA2.fa2_partial_hapto(m, ring)):
                continue                                  # unmapped, or folded by partial eta coordination
            if (_FA2.fa2_ring_is_flat(m, ring, dbl) if _fa2 else
                    all(m.GetAtomWithIdx(i).GetIsAromatic() for i in ring) or all(i in dbl for i in ring)):
                out.append([mapping[i] for i in ring])
        return out
    except Exception:
        return None


def core_anomalies(syms, P, top=80, smiles=None):
    """Read the CORE reference-free anomalies WITHOUT recomputing / changing the score."""
    import re
    from delfin.weddell.detectors import whole_system_anomaly as W
    _flat = _smiles_flat_rings(syms, P, smiles)
    _kinds = None
    if _flat is None and smiles and _FA2.fa2_on() and os.environ.get("DELFIN_EYE_CORE_CHEM", "0") == "1":
        _kinds = _FA2.fa2_flat_ring_kinds(smiles)      # unmappable frame: at least the KINDS of flat ring
    r = W.whole_system_realism(syms, P, top=top, arom_rings=_flat, flat_ring_kinds=_kinds)
    out = []
    for a in r.get("worst_anomalies", []):
        t = a.get("type", "")
        idx = [int(n) for _, n in re.findall(r"([A-Z][a-z]?)(\d+)", a.get("where", "") or "")]
        if t == "termgroup" and len(idx) == 2 and _FA2.fa2_on():
            idx = idx[1:]                 # where = "<element><member count>-<centre>": the count is no atom
        base = _CORE_SEV.get(t, 2.0)
        if t == "bond" and "COLLAPSED" in (a.get("detail", "") or ""):
            base = 6.0
        out.append({"type": f"core_{t}", "where": a.get("where", ""), "detail": a.get("detail", ""),
                    "severity": base, "atoms": idx, "source": "core"})
    return out, r.get("realism_score")


def _dedup(findings):
    """Merge findings that localize the SAME defect.
    (1) exact atom-set equality -> one entry (union of sources+types, max severity).
    (2) a 2-atom proximity/collapse finding is absorbed into any kept finding whose
        atom-set is a superset AND that is itself a proximity/collapse finding.
    Structure-level findings (no atoms) are deduped by (type, where).
    Behind WEDDELL2_EXPLAIN=1 the emitting detector's numeric fields
    (build/expected/delta/band_lo/band_hi) survive the merge so the explain
    hook in compact_record can read them; additive keys only -> with the
    switch off the merged record is byte-identical."""
    explain_on = os.environ.get("WEDDELL2_EXPLAIN", "").strip() in ("1", "true", "TRUE", "yes")
    _NUM = ("build", "expected", "delta", "band_lo", "band_hi") if explain_on else ()

    def _fam(t):
        return t.startswith(_PROX_FAMILY) or t in ("core_" + x for x in _CORE_PROX) \
            or any(t == "core_" + x for x in _CORE_PROX)

    exact = {}
    order = []
    for f in findings:
        atoms = _norm_atoms(f.get("atoms"))
        key = tuple(atoms) if atoms else ("S", f.get("type"), f.get("where"))
        if key not in exact:
            e = {"type": f["type"], "where": f.get("where", ""), "detail": f.get("detail", ""),
                 "severity": float(f.get("severity", 1.0)), "atoms": atoms,
                 "sources": [f.get("source", f["type"])], "types": [f["type"]]}
            if explain_on:
                for k in _NUM:
                    if f.get(k) is not None:
                        e[k] = f.get(k)
            exact[key] = e
            order.append(key)
        else:
            e = exact[key]
            e["sources"].append(f.get("source", f["type"]))
            e["types"].append(f["type"])
            if float(f.get("severity", 1.0)) > e["severity"]:
                e["severity"] = float(f.get("severity", 1.0))
                e["type"] = f["type"]; e["detail"] = f.get("detail", ""); e["where"] = f.get("where", "")
    kept = [exact[k] for k in order]
    # subset absorption for 2-atom proximity findings
    survivors = []
    for e in kept:
        if len(e["atoms"]) == 2 and _fam(e["type"]):
            aset = set(e["atoms"])
            host = None
            for o in kept:
                if o is e:
                    continue
                if aset < set(o["atoms"]) and _fam(o["type"]):
                    host = o
                    break
            if host is not None:
                host["sources"].extend(e["sources"])
                host["types"].extend(e["types"])
                host["severity"] = max(host["severity"], e["severity"])
                continue
        survivors.append(e)
    for e in survivors:
        e["sources"] = sorted(set(e["sources"]))
        e["types"] = sorted(set(e["types"]))
        e["n_detectors_agree"] = len(e["sources"])
    survivors.sort(key=lambda x: -x["severity"])
    return survivors


def run_full(syms, P, smiles=None, include_core=True):
    """Run the whole CALIBRATED battery on ONE structure (frame 0) + merge with the
    core anomalies.  Returns {score, n_findings, n_hard, findings:[...], per_detector}.

    findings: merged, deduplicated, localized anomaly records, each
      {type, where, detail, severity, atoms, sources[], types[], n_detectors_agree}.
    n_hard: findings whose max severity comes from a 'hard'/'topology'/'core' source
      (the silent-on-clean tiers) -> the number calibrated to ~0 on clean CCDC."""
    # an installed embedded override is read first: a malformed one raises
    # (slot + file) instead of the adapters below swallowing it as "no finding"
    check_overrides()
    # the battery's numeric warnings stay quiet, but only while it runs (not
    # process-wide: a re-registered crystal table must still warn)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        return _run_full_battery(syms, P, smiles, include_core)


def _run_full_battery(syms, P, smiles, include_core):
    findings = []
    per_det = {}
    score = None
    if include_core:
        ca, score = core_anomalies(syms, P, smiles=smiles)
        findings.extend(ca)
        per_det["core"] = len(ca)
    for key, fn, tier, _types, _note in _REGISTRY:
        try:
            res = fn(syms, P, smiles)
        except TableOverrideError:
            raise
        except Exception:
            res = []
        for a in res:
            a = dict(a)
            a["source"] = key
            a["_tier"] = tier
            findings.append(a)
        per_det[key] = len(res)
    tier_of = {k: t for k, _, t, _, _ in _REGISTRY}
    tier_of["core"] = "core"
    if _CODLIK is not None:
        # the likelihood's notes stay out of _dedup: a note never merges into, renames or
        # re-sources a finding of another detector (each note is its own entry, never hard)
        notes = [f for f in findings if f.get("source") == "cod_coord_likelihood"]
        findings = [f for f in findings if f.get("source") != "cod_coord_likelihood"]
        merged = _dedup(findings) + [
            {"type": f["type"], "where": f.get("where", ""), "detail": f.get("detail", ""),
             "severity": float(f.get("severity", 1.0)), "atoms": _norm_atoms(f.get("atoms")),
             "sources": [f["source"]], "types": [f["type"]]} for f in notes]
    else:
        merged = _dedup(findings)
    n_hard = 0
    for m in merged:
        tiers = {tier_of.get(s, "gated") for s in m["sources"]}
        if tiers & {"hard", "topology", "core"}:
            n_hard += 1
        m["hard"] = bool(tiers & {"hard", "topology", "core"})
    out = {"realism_score": score, "n_findings": len(merged), "n_hard": n_hard,
           "findings": merged, "per_detector": per_det}
    if _CODLIK is not None:                  # the switch is on: the likelihood as a score
        out["cod_coord_score"] = _CODLIK.verdict_score(syms, P)
    if _FINE is not None:                    # the switch is on: F as a sort position
        fine = _FINE.verdict_fine(syms, P)
        if fine is not None:                 # absent: the frame cannot be scored
            out["cod_fine"] = fine
    return out


if __name__ == "__main__":
    import json

    def _rf(path):
        L = open(path).read().splitlines(); n = int(L[0].split()[0]); s = []; Q = []
        for ln in L[2:2 + n]:
            t = ln.split()
            if len(t) >= 4:
                s.append(t[0]); Q.append([float(x) for x in t[1:4]])
        return s, np.array(Q, float)

    p = sys.argv[1]
    smi = sys.argv[2] if len(sys.argv) > 2 else None
    s, P = _rf(p)
    print(json.dumps(run_full(s, P, smi), indent=2))

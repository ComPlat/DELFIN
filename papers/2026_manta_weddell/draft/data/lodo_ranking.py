#!/usr/bin/env python3
"""lodo_ranking.py -- stability of the tool ranking when one detector class of the judge is switched off
(referee M4, item 5; not registered, decided 24.11.2026 after the readings).  No re-read: the per-frame hard
finding types of the final readings (rows fv_frame_types) and the probe's severe classes are re-evaluated with one
class removed, every other rule as in fair_heldout.py.

Endpoints that depend on the hard findings (common set, one vote per molecule, as si.fair.common.*):
  clean      >= 1 clean frame;  k2_005  a clean frame within 0.05 A of every crystal M-L distance;
  clean_k1   the first emitted frame clean;  k2_005_k1  the first emitted frame clean and within 0.05 A.
The crystal isomer and isomer coverage do not depend on the clean rule and are not re-evaluated.
Classes left out: every single judge type, eight families of types (below) and the probe's severe classes.
Ranking: the order of the level-B tool set (and of the level-A set) by each endpoint; Kendall tau-b against the
full judge, the number of tool pairs that swap order (ties within 0.05 points ignored), and whether MANTA's
position changes.  Baseline check: with nothing left out the values must equal si.fair.common.<tool>.<endpoint>.
Threshold shifts (p99 vs p99.9, +-20 %) need a re-read with changed detector thresholds; not done here.

Output: data/lodo_ranking.json (aggregates only), copied into curated_numbers.json (key lodo_ranking).
"""
from __future__ import annotations

import argparse
import json
import math
import os
import re
import sys
from collections import Counter, defaultdict
from multiprocessing import Pool

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import paper_inputs as PI  # noqa: E402

FAMILIES = {   # every type present in the readings belongs to one family; a type not listed falls into 'other'
    "contacts": ("intclash_pair", "core_clash", "severe_overlap", "geomfault_collision_heavy_heavy",
                 "donor_lone_pair_clash", "hapto_substituent_clash", "geomfault_collision_metal_x", "metal_overlap",
                 "ring_pierced", "donor_collapse"),
    "torn_connectivity": ("core_torn", "smiles_topology", "topoloss", "topodiag_missing", "geomfault_isolated",
                          "topodiag_extra", "geomfault_fragmented", "geomfault_overstretch", "core_explode", "mdbreak",
                          "core_decoord", "coordgeom_decoord", "hapto_decoord"),
    "bond_length": ("core_bond", "bond_too_short", "core_md", "metal_hydride_too_short"),
    "valence_angle": ("smiles_hyb-angle", "core_angle", "smiles_sp-not-linear", "donor_local_geom_linear",
                      "smiles_hypervalent-angle", "sp3c_donor_linear", "sp_c_donor_bent", "core_sp3donor"),
    "planarity": ("pyramidal_sp2", "smiles_aromatic-nonplanar", "core_planar", "aromatic_homa_loss",
                  "stereo_geom_flat_stereocenter", "stereo_geom_half_rotated_db", "chelate_oop_mer",
                  "conj_torsion_amide", "conj_torsion_amidinate", "conj_torsion_aryl_carboxyl",
                  "conj_torsion_aryl_nitro", "conj_torsion_enone", "conj_torsion_ester"),
    "metal_geometry": ("core_coord", "ml_asym_sibling", "pi_face_slip", "core_termgroup", "ml_asym_trans",
                       "ml_asym_radial_outlier", "core_geom", "cyclometal", "bridging_drift", "hapto_cc_irregular",
                       "hapto_slip", "hapto_nonplanar", "metal_in_pi_plane"),
    "ligand_specific": ("ligspec_nhc", "ligspec_carbonate", "ligspec_carbonyl", "ligspec_chlorate", "ligspec_nitrate",
                        "ligspec_perchlorate", "ligspec_sulfate", "nitrate_broken"),
    "hydrogen": ("core_hhclash", "core_hclash", "xh_hh_clash", "xh_stretch", "xh_orphan", "smiles_h-contact",
                 "smiles_donor-h-metal", "smiles_xh-angle", "h_axis_H_proximal_via_donor", "h_axis_H_metal_overlap",
                 "h_anomaly_triangle", "h_anomaly_sp3_collapse", "methyl_broken", "geomfault_collision_heavy_h",
                 "geomfault_collision_hh", "h_anomaly_arom_oop", "h_anomaly_methyl_inline", "h_axis_H_floating_no_parent",
                 "h_axis_H_on_MD_axis", "hrealism_bisector", "proton_extra_H", "proton_missing_H",
                 "proton_valence_impossible", "xh_collision", "xh_mhydride", "donor_h_fold", "hapto_ch_broken"),
}
SEVERE = ("A_inter", "A_intrab", "B_intra", "C_hstr", "G_broken", "D_lost", "E_extraX")
ENDPOINTS = ("clean", "k2_005", "clean_k1", "k2_005_k1")
LEVEL_B = ("manta", "mace_ext", "mace", "molsimplify", "mecobi_norelax", "architector_norelax", "molassembler", "rxembed")
LEVEL_A = ("manta", "mace_ext", "mace", "molsimplify", "mecobi", "architector", "molassembler", "rxembed")


def _lodo_eidx(path):
    import distinct as DK
    try:
        fr = DK.dk_read_frames(path)
    except Exception:
        return path, None
    first, idx = {}, []
    for _l, _e, _X, blk in fr:
        if blk not in first:
            first[blk] = len(first)
        idx.append(first[blk])
    return path, idx


def lodo_digest(label, rows_p, probe_p, emit_p, arch, ids, workers):
    """{rid: (frames, em0)}; frames = list over archive frames of (frozenset types or None, severe or None, ml)."""
    R = json.load(open(rows_p))
    R = list(R.values()) if isinstance(R, dict) else R
    rows = {r["refcode"]: r for r in R if isinstance(r, dict) and r.get("refcode") in ids and r.get("n_frames") is not None}
    rows = {k: {"n_frames": v["n_frames"], "n_hard_frames": v.get("n_hard_frames"),
                "fv_frame_types": v.get("fv_frame_types")} for k, v in rows.items()}
    del R
    probe = {}
    rx = re.compile(r'\{"rid": ?"([^"]+)"')
    for ln in open(probe_p):
        m = rx.match(ln)
        if m and m.group(1) in rows:
            if '"skip": "elements"' in ln:     # probe before the element-order fix (fair_heldout.probe_path)
                raise SystemExit(f"FATAL: {os.path.basename(probe_p)} skips frames for element order")
            p = json.loads(ln)
            probe[m.group(1)] = [f for f in p.get("frames") or []]
    emit = json.load(open(emit_p))["map"] if PI.input_exists(emit_p) else {}
    need = [r for r in rows if r in probe and rows[r]["n_frames"] != len(probe[r])]
    eidx = {}
    if need:
        with Pool(workers) as pl:
            for p, idx in pl.imap_unordered(_lodo_eidx, [os.path.join(arch, r + ".xyz") for r in need], chunksize=4):
                eidx[os.path.basename(p)[:-4]] = idx
    out = {}
    for rid, r in rows.items():
        pf = {int(f["k"]): f for f in probe.get(rid, []) if f.get("k") is not None}
        nf = len(probe[rid]) if rid in probe else r["n_frames"]
        ft = r.get("fv_frame_types")
        if ft is None and int(r.get("n_hard_frames") or 0) == 0:
            ft = [[] for _ in range(r["n_frames"])]
        ft = list(ft or [])
        ei = eidx.get(rid)
        fr = []
        for k in range(nf):
            ke = k if ei is None else ei[k]
            e = ft[ke] if ke < len(ft) else None
            ty = None if e is None else frozenset(e)
            f = pf.get(k)
            sev = None if (f is None or "skip" in f) else frozenset(c for c in SEVERE if f.get(c))
            ml = max(abs(x[0]) for x in f["ml_dev"]) if (f and f.get("ml_dev")) else None
            fr.append((ty, sev, ml))
        em = [j for j in (emit.get(rid) or []) if j < nf]
        # compact: only frames judged by both instruments can be clean; frames with the same (types, severe,
        # within 0.05 A) are equivalent for every endpoint
        cls = {(f[0], bool(f[1]), f[2] is not None and f[2] <= 0.05) for f in fr
               if f[0] is not None and f[1] is not None}
        e0 = None
        if em and fr[em[0]][0] is not None and fr[em[0]][1] is not None:
            f = fr[em[0]]
            e0 = (f[0], bool(f[1]), f[2] is not None and f[2] <= 0.05)
        out[rid] = (cls, e0, rid in emit)
    return out


def lodo_values(D, rid, drop_types, drop_probe, k2d):
    """endpoint -> (num, den) for one system with the classes left out (fair_heldout.system_values rules)."""
    rec = D.get(rid)
    if rec is None:
        return {"clean": (0.0, 1.0), "k2_005": (0.0, 1.0 if k2d else 0.0), "clean_k1": (0.0, 1.0),
                "k2_005_k1": (0.0, 1.0 if k2d else 0.0)}
    cls, e0, emok = rec

    def clean(f):
        ty, sev, _k2 = f
        return not (ty - drop_types) and (not sev or drop_probe)
    cl = [(clean(f), f[2]) for f in cls]
    v = {"clean": (1.0 if any(c for c, _k in cl) else 0.0, 1.0)}
    v["k2_005"] = (1.0 if any(c and k for c, k in cl) else 0.0, 1.0 if k2d else 0.0)
    if not emok:
        v["clean_k1"] = (math.nan, math.nan)
        v["k2_005_k1"] = (math.nan, math.nan)
    else:
        c0 = e0 is not None and clean(e0)
        v["clean_k1"] = (1.0 if c0 else 0.0, 1.0)
        v["k2_005_k1"] = (1.0 if (c0 and e0[2]) else 0.0, 1.0 if k2d else 0.0)
    return v


def kendall_tau_b(x, y):
    n = len(x)
    c = d = tx = ty = 0
    for i in range(n):
        for j in range(i + 1, n):
            a, b = x[i] - x[j], y[i] - y[j]
            if a == 0 and b == 0:
                continue
            if a == 0:
                tx += 1
            elif b == 0:
                ty += 1
            elif (a > 0) == (b > 0):
                c += 1
            else:
                d += 1
    den = math.sqrt((c + d + tx) * (c + d + ty))
    return (c - d) / den if den else 1.0


def lodo_main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--inputs", default=PI.DEFAULT_INPUTS)
    ap.add_argument("--workers", type=int, default=8)
    ap.add_argument("--out", default=os.path.join(HERE, "lodo_ranking.json"))
    a = ap.parse_args()
    cfg = PI.load_paper_inputs(a.inputs)
    fc, roots = cfg["stage1_fair"], cfg["roots"]
    sys.path.insert(0, fc["scripts"])
    import fair_heldout as FH
    cache = os.path.join(roots["private"], "fair_cache")
    sets = json.load(open(os.path.join(cache, "fair_sets.json")))
    common = sets["common"]
    ids = set(common)
    mol = json.load(open(os.path.join(cache, "stage1_molecules.json")))
    nmol = Counter(mol[r] for r in mol)
    w = {r: 1.0 / nmol[mol[r]] for r in common}
    tools = [t for t in fc["tools"]]
    D, k2det = {}, set()
    for t in tools:
        L = fc["tools"][t]["label"]
        dg = json.load(open(os.path.join(cache, f"fair_digest_{L}.json")))["sys"]
        k2det |= {r for r, rec in dg.items() if (rec.get("b") or {}).get("all") is not None}
    for t in tools:
        L = fc["tools"][t]["label"]
        rp, _rd = FH.rows_choice(roots["results"], L, bool(fc["tools"][t].get("provisional")), rows_dir=fc.get("rows_dir"))
        print(f"[lodo] {t}: {os.path.basename(rp)}", flush=True)
        D[t] = lodo_digest(L, rp, FH.probe_path(fc["extern"], L),
                           os.path.join(fc["extern"], f"emit_map_{L}.json"),
                           os.path.join(roots["results"], f"archive_{L}"), ids, a.workers)
    present = sorted({ty for t in tools for fr, _e, _o in D[t].values() for f in fr if f[0] for ty in f[0]})
    scen = {"none": (frozenset(), False), "probe_severe": (frozenset(), True)}
    for fam, tys in FAMILIES.items():
        scen["family:" + fam] = (frozenset(tys), False)
    for ty in present:
        scen["type:" + ty] = (frozenset([ty]), False)
    unassigned = sorted(set(present) - {t for v in FAMILIES.values() for t in v})
    if unassigned:
        scen["family:other"] = (frozenset(unassigned), False)

    def share(t, sc, ep):
        dt, dp = scen[sc]
        nu = de = 0.0
        for r in common:
            num, den = lodo_values(D[t], r, dt, dp, r in k2det)[ep]
            if math.isfinite(den) and den > 0:
                nu += w[r] * num
                de += w[r] * den
        return 100.0 * nu / de if de else float("nan")

    val = {sc: {t: {ep: share(t, sc, ep) for ep in ENDPOINTS} for t in tools} for sc in scen}
    out = {"_about": __doc__.split("\n\n")[0], "n_common": len(common), "families": {k: list(v) for k, v in FAMILIES.items()},
           "unassigned_types": unassigned, "baseline": val["none"], "scenarios": {}}
    for lvl, TS in (("B", LEVEL_B), ("A", LEVEL_A)):
        TS = [t for t in TS if t in tools]
        for sc in scen:
            if sc == "none":
                continue
            rec = out["scenarios"].setdefault(sc, {})
            for ep in ENDPOINTS:
                x = [val["none"][t][ep] for t in TS]
                y = [val[sc][t][ep] for t in TS]
                swaps = []
                for i in range(len(TS)):
                    for j in range(i + 1, len(TS)):
                        d0, d1 = x[i] - x[j], y[i] - y[j]
                        if abs(d0) > 0.05 and abs(d1) > 0.05 and (d0 > 0) != (d1 > 0):
                            swaps.append(f"{TS[i]}/{TS[j]}")
                rk0 = sorted(TS, key=lambda t: -val["none"][t][ep])
                rk1 = sorted(TS, key=lambda t: -val[sc][t][ep])
                rec[f"{lvl}.{ep}"] = {"tau": round(kendall_tau_b(x, y), 4), "swaps": swaps,
                                      "manta_rank": [rk0.index("manta") + 1, rk1.index("manta") + 1],
                                      "max_shift_pp": round(max(abs(b - a_) for a_, b in zip(x, y)), 3)}
    summ = {}
    for lvl in ("B", "A"):
        for ep in ENDPOINTS:
            for kind in ("family", "type", "probe"):
                sc_ = [s for s in out["scenarios"] if s.startswith(kind)]
                taus = [out["scenarios"][s][f"{lvl}.{ep}"]["tau"] for s in sc_]
                nsw = [len(out["scenarios"][s][f"{lvl}.{ep}"]["swaps"]) for s in sc_]
                mr = [out["scenarios"][s][f"{lvl}.{ep}"]["manta_rank"] for s in sc_]
                summ[f"{lvl}.{ep}.{kind}"] = {"min_tau": min(taus), "n_scenarios": len(sc_),
                                             "n_with_swap": sum(1 for n in nsw if n), "max_swaps": max(nsw),
                                             "manta_rank_changes": sum(1 for a_, b in mr if a_ != b),
                                             "worst": sc_[taus.index(min(taus))]}
    out["summary"] = summ
    json.dump(out, open(a.out, "w"), indent=1, sort_keys=True)
    print(json.dumps({"baseline": out["baseline"], "summary": summ, "unassigned": unassigned}, indent=1))


if __name__ == "__main__":
    lodo_main()

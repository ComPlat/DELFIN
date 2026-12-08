#!/usr/bin/env python3
"""analyse.py DATA PHASE OUT_JSON -- detection rates of the defect-injection test, exactly as frozen in
PLAN.md.  Reads DATA/rows_PHASE/*.json (eye), DATA/variants_PHASE.jsonl (injection metadata),
DATA/probe_PHASE.jsonl (M-L probe), DATA/rows_A (selection reading), DATA/candidates.jsonl,
DATA/kept.txt.  Writes OUT_JSON (flat keys, aggregates only, every key {"value", "def"}) and prints a
markdown table.  No refcode leaves DATA.
"""
import glob
import json
import math
import os
import sys
from collections import Counter, defaultdict

FAM = {
    "c1_clash": {"intclash_pair", "core_clash", "core_hhclash", "xh_hh_clash", "core_hclash", "severe_overlap",
                 "hapto_substituent_clash", "donor_lone_pair_clash", "ring_pierced", "smiles_h-contact",
                 "metal_overlap", "xh_collision", "geomfault_collision_heavy_heavy", "geomfault_collision_heavy_h",
                 "geomfault_collision_hh", "geomfault_collision_metal_x"},
    "c2_stretch": {"core_torn", "core_bond", "core_md", "mdbreak", "smiles_topology", "topoloss", "topodiag_missing",
                   "methyl_broken", "nitrate_broken", "hapto_ch_broken", "geomfault_fragmented",
                   "geomfault_overstretch", "core_explode", "core_termgroup"},
    "c3_short": {"bond_too_short", "core_bond", "core_md", "smiles_topology", "topodiag_extra", "severe_overlap"},
    "c4_pyr": {"pyramidal_sp2", "core_planar", "smiles_aromatic-nonplanar", "h_anomaly_arom_oop", "aromatic_homa_loss"},
    "c5_angle": {"smiles_hyb-angle", "core_angle", "core_geom", "smiles_xh-angle", "smiles_sp-not-linear",
                 "smiles_hypervalent-angle", "hrealism_bisector", "h_anomaly_triangle", "h_anomaly_methyl_inline",
                 "h_anomaly_sp3_collapse"},
}
MAG_ORDER = {"c0_control": ["control"], "c0_rigid": ["rigid"], "c1_clash": ["080", "070", "060"],
             "c2_stretch": ["030", "060", "100"], "c3_short": ["015", "025", "035"], "c4_pyr": ["015", "030", "050"],
             "c5_angle": ["10", "20", "35"], "c6_isomer": ["swap"], "c7_poly": ["1of3", "2of3", "3of3"],
             "c8_ml": ["p005", "m005", "p010", "m010", "p020", "m020", "p040", "m040"]}
MAG_LABEL = {"080": "0.80 vdW", "070": "0.70 vdW", "060": "0.60 vdW", "030": "+0.30 A", "100": "+1.00 A",
             "015": "-0.15 A", "025": "-0.25 A", "035": "-0.35 A", "10": "10 deg", "20": "20 deg", "35": "35 deg",
             "swap": "swap", "1of3": "1/3", "2of3": "2/3", "3of3": "full", "p005": "+0.05 A", "m005": "-0.05 A",
             "p010": "+0.10 A", "m010": "-0.10 A", "p020": "+0.20 A", "m020": "-0.20 A", "p040": "+0.40 A",
             "m040": "-0.40 A", "control": "-", "rigid": "-"}
PYR_LABEL = {"015": "0.15 A", "030": "0.30 A", "050": "0.50 A"}
STRETCH_LABEL = {"060": "+0.60 A"}


def dj_family(t, cls):
    return t in FAM.get(cls, ()) or (t.startswith("ligspec_") and cls in ("c2_stretch", "c3_short", "c4_pyr", "c5_angle"))


def dj_wilson(k, n, z=1.959964):
    if n == 0:
        return None, None
    p = k / n
    d = 1 + z * z / n
    c = (p + z * z / (2 * n)) / d
    h = z * math.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / d
    return round(max(0.0, c - h), 4), round(min(1.0, c + h), 4)


def dj_rows(data, phase):
    rows = {}
    for f in sorted(glob.glob(os.path.join(data, f"rows_{phase}", "*.json"))):
        for r in json.load(open(f)):
            rows[r.get("refcode")] = r
    return rows


def dj_hard(r):
    # eye.py writes fv_frame_types = None when no frame carries a hard type (battery failures are
    # counted in battery_failed_frames, checked separately); an inner None = battery failed on the frame
    if (r.get("battery_failed_frames") or 0) > 0:
        return None
    ft = r.get("fv_frame_types") or [[]]
    return None if ft[0] is None else list(ft[0])


def main():
    data, phase, outp = sys.argv[1], sys.argv[2], sys.argv[3]
    rows = dj_rows(data, phase)
    rows_a = dj_rows(data, "A")
    kept = [l.strip() for l in open(os.path.join(data, "kept.txt")) if l.strip()]
    meta, na = [], defaultdict(Counter)
    for ln in open(os.path.join(data, f"variants_{phase}.jsonl")):
        m = json.loads(ln)
        if "name" in m:
            meta.append(m)
        else:
            for c, why in (m.get("not_applicable") or {}).items():
                na[c][why.split(":")[0]] += 1
    probe = {}
    pf = os.path.join(data, f"probe_{phase}.jsonl")
    if os.path.exists(pf):
        for ln in open(pf):
            p = json.loads(ln)
            probe[p["rid"]] = p
    ctrl = {rc: rows.get(f"{rc}__c0_control_control") for rc in kept}   # phase B name: <RC>__<class>_<mag>
    ctrl_a = {rc: rows_a.get(f"{rc}__c0_control") for rc in kept}

    out = {}

    def put(key, val, d):
        out[key] = {"value": val, "def": d}

    # ---------------- sample
    cand = [json.loads(l) for l in open(os.path.join(data, "candidates.jsonl"))]
    floor = [json.loads(l) for l in open(os.path.join(data, "floor_A.jsonl"))]
    last_kept = kept[-1]
    rank = {c["rc"]: c["draw_rank"] for c in cand}
    drawn = [c for c in cand if c["draw_rank"] <= rank[last_kept]]
    el_drawn = [c for c in drawn if c["ok"]]
    fl_drawn = [f for f in floor if rank[f["rc"]] <= rank[last_kept]]
    n_clean = sum(1 for f in fl_drawn if f["state"] == "clean")
    n_hard = sum(1 for f in fl_drawn if f["state"].startswith("hard"))
    n_noiso = sum(1 for f in fl_drawn if "isomer" in f["state"])
    put("sample.drawn", len(drawn), "stage-1 refcodes drawn in md5 seed order up to the last kept crystal")
    put("sample.eligible_drawn", len(el_drawn), "drawn and eligible (crystal on disk, one metal, no hapto bond, graph map onto the SMILES)")
    put("sample.eligible_read", len(fl_drawn), "eligible drawn crystals whose untouched copy got an eye row")
    put("sample.kept", len(kept), "kept = clean untouched copy (no hard finding, crystal isomer realized), first 600 in draw order")
    put("sample.ineligible_reasons", dict(Counter((c["reason"] or "").split("_smi")[0].split("_xyz")[0] for c in drawn if not c["ok"])),
        "why drawn candidates were not eligible (count per reason)")
    put("floor.flag_rate", round(1 - n_clean / max(1, len(fl_drawn)), 4),
        "fraction of eligible drawn crystals whose untouched copy is not clean (hard finding or crystal isomer not realized)")
    put("floor.hard_rate", round(n_hard / max(1, len(fl_drawn)), 4), "fraction of eligible drawn crystals with a hard finding on the untouched copy")
    put("floor.isomer_not_realized_rate", round(n_noiso / max(1, len(fl_drawn)), 4),
        "fraction of eligible drawn crystals whose untouched copy has ccdc_isomer_realized not True")
    lo, hi = dj_wilson(len(fl_drawn) - n_clean, len(fl_drawn))
    put("floor.flag_rate_ci95", [lo, hi], "95 % Wilson interval of floor.flag_rate")
    tcount = Counter(t for f in fl_drawn for t in (f.get("types") or []))
    put("floor.hard_types", dict(tcount.most_common()), "hard finding types on the untouched copies of eligible drawn crystals (crystals per type)")
    put("sample.poly_of_kept", dict(Counter(((ctrl_a.get(rc) or {}).get("poly_ccdc") or "none").split()[0] for rc in kept)),
        "polyhedron of the crystal (poly_ccdc of the selection reading) over kept crystals")

    # ---------------- per variant
    by = defaultdict(list)
    for m in meta:
        by[(m["cls"], m["mag"])].append(m)
    table = []
    for cls, mags in MAG_ORDER.items():
        put(f"{cls}.not_applicable", dict(na.get(cls, {})), f"kept crystals where {cls} had no admissible site (count per reason)")
        for mag in mags:
            vs = by.get((cls, mag), [])
            key = f"{cls}.{mag}"
            got = [m for m in vs if m["name"] in rows]
            put(f"{key}.n_injected", len(vs), f"variants of {cls} at {mag} written")
            put(f"{key}.n_missing_row", len(vs) - len(got), "variants without an eye row (timeout or crash), not imputed")
            put(f"{key}.n_collateral", sum(1 for m in got if m["info"].get("collateral")), "variants flagged collateral (new contact < 0.75 vdW or near the metal)")
            types = Counter()
            rec = []
            for m in got:
                r = rows[m["name"]]
                rc = m["rc"]
                H = dj_hard(r)
                if H is None:
                    H = ["<battery_none>"]
                for t in set(H):
                    types[t] += 1
                c = ctrl.get(rc) or {}
                ca = ctrl_a.get(rc) or {}
                d = {"hard": len(H) > 0, "coll": bool(m["info"].get("collateral")), "H": H}
                if cls in FAM:
                    d["fam"] = any(dj_family(t, cls) for t in H)
                d["iso"] = r.get("ccdc_isomer_realized") is not True
                for fld in ("poly_match", "coord_angle_realized", "arrangement_realized", "ml_len_realized"):
                    base = c.get(fld) if c else None
                    d[fld] = (r.get(fld) is not True) if base is True else None
                d["iso_flip"] = d["iso"] if (c.get("ccdc_isomer_realized") is True) else None
                if cls == "c8_ml" or cls.startswith("c0"):
                    p = probe.get(m["name"])
                    dev = None
                    if p and not p.get("err") and p.get("frames"):
                        mlv = p["frames"][0].get("ml_dev") or []
                        if mlv:
                            dev = max(abs(x[0]) for x in mlv)
                    d["probe"] = (dev > 0.05) if dev is not None else None
                    d["probe_dev"] = dev
                    dml = m["info"].get("max_dml", 0.0) if cls == "c8_ml" else 0.0
                    d["direct"] = round(dml, 3) > 0.05
                if cls.startswith("c0"):
                    d["false_flag"] = d["hard"] or d["iso"] or any(
                        (ca.get(f) is True and r.get(f) is not True) for f in ("ml_len_realized", "poly_match", "coord_angle_realized"))
                    d["same_as_A"] = all(r.get(f) == ca.get(f) for f in
                                         ("fv_frame_types", "ccdc_isomer_realized", "ml_len_realized", "poly_match",
                                          "coord_angle_realized", "poly_build", "n_hard_frames"))
                rec.append(d)

            def rate(name, sel, pred, definition, sub=None):
                pool = [x for x in rec if sel(x)]
                pool = [x for x in pool if pred(x) is not None]
                k = sum(1 for x in pool if pred(x))
                n = len(pool)
                lo, hi = dj_wilson(k, n)
                put(f"{key}.{name}.n", n, f"denominator: {definition}")
                put(f"{key}.{name}.k", k, f"detected: {definition}")
                put(f"{key}.{name}.rate", round(k / n, 4) if n else None, f"rate: {definition}")
                put(f"{key}.{name}.ci95", [lo, hi], f"95 % Wilson interval: {definition}")
                return k, n, lo, hi

            allx = lambda x: True  # noqa: E731
            nocoll = lambda x: not x["coll"]  # noqa: E731
            row = {"cls": cls, "mag": mag}
            if cls in FAM:
                row["primary"] = rate("hard", allx, lambda x: x["hard"], f"{cls} {mag}: any hard finding on the frame")
                rate("hard_nocoll", nocoll, lambda x: x["hard"], f"{cls} {mag}: any hard finding, collateral variants excluded")
                row["family"] = rate("family", allx, lambda x: x["fam"], f"{cls} {mag}: a hard type of the class's declared family fired")
            elif cls == "c6_isomer":
                row["primary"] = rate("isomer", allx, lambda x: x["iso_flip"], "c6 swap: ccdc_isomer_realized False")
                row["restricted"] = rate("isomer_nohard", lambda x: not x["hard"], lambda x: x["iso_flip"],
                                         "c6 swap: ccdc_isomer_realized False, variants without a hard finding only")
                rate("isomer_nocoll", nocoll, lambda x: x["iso_flip"], "c6 swap: ccdc_isomer_realized False, collateral excluded")
                rate("arrangement", allx, lambda x: x["arrangement_realized"], "c6 swap: arrangement_realized flips True -> not True")
                rate("hard", allx, lambda x: x["hard"], "c6 swap: any hard finding on the frame")
                row["family"] = rate("union", allx, lambda x: bool(x["iso_flip"] or x["arrangement_realized"] or x["hard"]),
                                     "c6 swap: isomer not realized or arrangement flip or any hard finding")
            elif cls == "c7_poly":
                prim = lambda x: (None if all(x[f] is None for f in ("iso_flip", "poly_match", "coord_angle_realized"))  # noqa: E731
                                  else bool(x["iso_flip"] or x["poly_match"] or x["coord_angle_realized"]))
                row["primary"] = rate("geom", allx, prim, f"c7 {mag}: ccdc_isomer_realized, poly_match or coord_angle_realized flips from True")
                row["restricted"] = rate("geom_nohard", lambda x: not x["hard"], prim,
                                         f"c7 {mag}: as geom, variants without a hard finding only")
                rate("geom_nocoll", nocoll, prim, f"c7 {mag}: as geom, collateral excluded")
                rate("isomer", allx, lambda x: x["iso_flip"], f"c7 {mag}: ccdc_isomer_realized False")
                rate("poly_match", allx, lambda x: x["poly_match"], f"c7 {mag}: poly_match flips True -> not True")
                rate("coord_angle", allx, lambda x: x["coord_angle_realized"], f"c7 {mag}: coord_angle_realized flips True -> not True")
                row["family"] = rate("hard", allx, lambda x: x["hard"], f"c7 {mag}: any hard finding on the frame")
                pb = Counter(((rows[m["name"]].get("poly_build") or "none").split()[0]) for m in got)
                put(f"{key}.poly_build", dict(pb), f"c7 {mag}: polyhedron the eye assigns to the variant")
            elif cls == "c8_ml":
                row["primary"] = rate("ml_axis", allx, lambda x: x["ml_len_realized"], f"c8 {mag}: eye M-L axis, ml_len_realized flips True -> False")
                row["probe"] = rate("closeness_probe", allx, lambda x: x["probe"], f"c8 {mag}: probe max |d M-L - crystal| > 0.05 A (systems the probe reads)")
                row["direct"] = rate("closeness_direct", allx, lambda x: x["direct"], f"c8 {mag}: direct max |d M-L - crystal| > 0.05 A (exact mapping)")
                row["family"] = rate("hard", allx, lambda x: x["hard"], f"c8 {mag}: any hard finding on the frame")
                rate("ml_axis_nocoll", nocoll, lambda x: x["ml_len_realized"], f"c8 {mag}: ml axis, collateral excluded")
            else:
                row["primary"] = rate("false_flag", allx, lambda x: x["false_flag"],
                                      f"{cls}: any hard finding, isomer not realized, or ml_len/poly_match/coord_angle flip vs selection reading")
                row["family"] = rate("closeness_probe", allx, lambda x: x["probe"], f"{cls}: probe max |d M-L - crystal| > 0.05 A")
                rate("identical_to_selection", allx, lambda x: x["same_as_A"], f"{cls}: frame types and crystal fields identical to the selection reading")
            n_got = max(1, len(got))
            put(f"{key}.types_fired", {t: round(v / n_got, 4) for t, v in types.most_common()},
                f"{cls} {mag}: fraction of variants on which each hard type fired")
            row["types"] = types.most_common(4)
            row["n"] = len(got)
            table.append(row)

    json.dump(out, open(outp, "w"), indent=1, sort_keys=False)

    def fmt(t):
        if not t:
            return "-"
        k, n, lo, hi = t
        if n == 0:
            return "n=0"
        return f"{100 * k / n:.1f} % [{100 * lo:.1f}, {100 * hi:.1f}] ({k}/{n})"

    print("| class | magnitude | n | primary | family / secondary | extra | most frequent hard types (share) |")
    print("|---|---|---|---|---|---|---|")
    for r in table:
        lab = MAG_LABEL.get(r["mag"], r["mag"])
        if r["cls"] == "c4_pyr":
            lab = PYR_LABEL[r["mag"]]
        if r["cls"] == "c2_stretch" and r["mag"] in STRETCH_LABEL:
            lab = STRETCH_LABEL[r["mag"]]
        extra = fmt(r.get("restricted")) if "restricted" in r else (
            f"probe {fmt(r.get('probe'))}; direct {fmt(r.get('direct'))}" if r["cls"] == "c8_ml" else "")
        ty = ", ".join(f"{t} {100 * v / max(1, r['n']):.0f} %" for t, v in r["types"])
        print(f"| {r['cls']} | {lab} | {r['n']} | {fmt(r.get('primary'))} | {fmt(r.get('family'))} | {extra} | {ty} |")


if __name__ == "__main__":
    main()

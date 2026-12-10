#!/usr/bin/env python3
"""endpunkte.py -- 14.11.2026: shipped COD tables against the frozen CSD tables, MANTA at the freeze commit
(c3189ce42), same 6000-entry pool, same limits, read by the same WEDDELL freeze-F environment.

Arms: csd = frzdet_a (frozen CSD metal-ligand and realism tables), cod = frzcod (shipped configuration, no CSD
table).  Endpoints per molecule (data/per_molecule.py unit; repeat entries of one molecule averaged with
paired_bootstrap.collapse_by_molecule), paired difference cod - csd with the draft's paired bootstrap
(data/paired_bootstrap.compare_tools, B = 10 000, seed 12, percentile + BCa + Bonferroni family-wise).
Every pool entry is its own CSD family (6000 distinct refcode roots), so the molecule clusters are unions of
families: clustering by molecule is at least as coarse as clustering by family.

Per-entry columns follow data/ci_per_molecule.py (cmd_eye) and data/build_paper_data.py (system_table, isomers):
  built        build status ok (build_<run>.json)
  read         WEDDELL row with n_frames
  frames/hard  frames / hard frames (0 if not read)
  clean        read, >= 1 frame, no hard frame (the paper's clean system)
  one_clean    read and >= 1 frame without a hard finding
  valid        read, >= 1 frame, not ALARM_no_valid (ci_per_molecule) ; topo = topo_correct_frame (build_paper_data)
  cryst_raw    ccdc_isomer_realized 1/0, NaN = not determinable ; cryst_itt as ci_per_molecule
  iso_real/iso_theory  min(n_isomers_built, n_isomers_theory) / n_isomers_theory (read, theory > 0; else NaN)
  ndc          clean distinct frames (distinct.py, 0.40 A; clean = no hard WEDDELL finding and no severe class of
               the crystal-calibrated geometry check); NaN outside the systems read by both instruments in both arms
  ndc_any      >= 1 clean distinct frame
Base: every pool entry the eye read in at least one arm (eye_base, ci_per_molecule); an entry built or read in
one arm only counts as failure (0) in the other.

    python endpunkte.py --pool POOL --ids-dev DEV_IDS --distinkt DISTINKT_ccdc_.json \
        --priv OUT_ccdc_.csv --out AGG.json csd=ROWS,BUILD cod=ROWS,BUILD
Writes per-entry values only to the _ccdc_ file; the aggregate JSON holds no refcode and no crystal value.
"""
import argparse
import csv
import json
import math
import os
import sys

DRAFT = os.path.expanduser("~/draft_SMILES2xyz/data")
sys.path.insert(0, DRAFT)
import paired_bootstrap as PB  # noqa: E402
import per_molecule as PM  # noqa: E402

NAN = float("nan")


def cc_read_pool(p):
    pool = {}
    for ln in open(p):
        if "|" in ln:
            rc, smi = ln.strip().split("|", 1)
            pool[rc.strip()] = smi.strip()
    return pool


def cc_md_best(probe_p):
    """entry -> best severe-free max|M-D(build) - M-D(crystal)| (inf: no severe-free frame), entries without
    crystal M-D omitted; k2_arms.per_system (landing-9 re-measurement, md005)."""
    sys.path.insert(0, os.path.expanduser("~/agent_workspace/ANALYSE_2026_10_20_ml_targets/skripte"))
    import k2_arms as K2
    out = {}
    for ln in open(probe_p):
        r = json.loads(ln)
        k = K2.per_system(r)[0]
        if k is not None:
            out[r["rid"]] = float(k[0])
    return out


def cc_entry_table(ids, rows_p, build_p, dk, md=None):
    rows = {r["refcode"]: r for r in json.load(open(rows_p)) if isinstance(r, dict) and r.get("refcode")}
    build = json.load(open(build_p))
    out = {}
    for e in ids:
        r = rows.get(e) or {}
        read = r.get("n_frames") is not None
        nf = int(r.get("n_frames") or 0) if read else 0
        nh = int(r.get("n_hard_frames") or 0) if read else 0
        ci = r.get("ccdc_isomer_realized") if read else None
        th, bu = (r.get("n_isomers_theory"), r.get("n_isomers_built")) if read else (None, None)
        iso_ok = read and th is not None and bu is not None and th > 0
        d = dk.get(e) if dk is not None else None
        out[e] = dict(built=int(build.get(e) == "ok"), timeout=int(build.get(e) == "timeout"), read=int(read),
                      frames=nf, hard=nh, clean=int(read and nf > 0 and nh == 0), one_clean=int(read and nh < nf),
                      valid=int(read and nf > 0 and not r.get("ALARM_no_valid")),
                      topo=int(read and bool(r.get("topo_correct_frame"))),
                      hard_frac=(nh / nf if read and nf > 0 else NAN),
                      cryst_raw=(NAN if ci is None else int(bool(ci))),
                      iso_real=(min(bu, th) if iso_ok else NAN), iso_theory=(th if iso_ok else NAN),
                      iso_full=(int(bu >= th) if iso_ok else NAN),
                      ndc=(NAN if d is None else d["n_clean_distinct"]),
                      ndc_any=(NAN if d is None else int(d["n_clean_distinct"] > 0)),
                      nd=(NAN if d is None else d["n_distinct"]),
                      md005=(NAN if (md is None or e not in md) else int(md[e] <= 0.05)))
    return out


METRICS = [
    PB.Metric("built", "built", scale=100, label="built entries (%)"),
    PB.Metric("one_clean", "one_clean", scale=100, label="molecules with >= 1 frame without a hard finding (%)"),
    PB.Metric("clean", "clean", scale=100, label="clean molecules: no hard frame (%)"),
    PB.Metric("hard_pooled", "hard", "frames", scale=100, better="lower", unit="frame",
              label="hard frames / frames, pooled (%)"),
    PB.Metric("hard_mean", "hard_frac", scale=100, better="lower", label="mean per-molecule hard-frame share (%)"),
    PB.Metric("valid", "valid", scale=100, label="molecules with a valid frame (%)"),
    PB.Metric("cryst_raw", "cryst_raw", scale=100, label="crystal isomer built, determinable (%)"),
    PB.Metric("cryst_itt", "cryst_itt", scale=100, label="crystal isomer built, intention to treat (%)"),
    PB.Metric("iso_cov", "iso_real", "iso_theory", scale=100, label="isomer coverage, realised / counted (%)"),
    PB.Metric("iso_full", "iso_full", scale=100, label="molecules with full isomer coverage (%)"),
    PB.Metric("ndc_mean", "ndc", label="clean distinct frames per molecule"),
    PB.Metric("ndc_any", "ndc_any", scale=100, label="molecules with >= 1 clean distinct frame (%)"),
    PB.Metric("md005", "md005", scale=100,
              label="severe-free frame within 0.05 A of all crystal metal-donor distances (%)"),
    PB.Metric("frames_mean", "frames", better=None, label="frames per molecule"),
]


def cc_compare(ids, mol_of, T, B):
    cols_all = sorted({c for t in T for e in ids for c in T[t][e]})
    tab = {}
    for t in ("cod", "csd"):
        cols = {c: [T[t][e][c] for e in ids] for c in cols_all}
        _, coll, _ = PB.collapse_by_molecule(ids, mol_of, cols)
        tab[t] = coll
    res = PB.compare_tools(tab, ["cod", "csd"], METRICS, ref="cod", B=B, m_family=len(METRICS))
    out = {}
    for r in res:
        d = r.as_row()
        out.setdefault(r.metric, {})[("diff_cod_minus_csd" if r.kind == "difference" else r.tool)] = {
            k: (None if isinstance(v, float) and math.isnan(v) else v) for k, v in d.items()
            if k not in ("metric", "kind", "tool", "ref")}
    dis = [(r.metric, lvl) for r, lvl in PB.disagreements(res)]
    return out, dis, len(set(mol_of.get(e, e) for e in ids))


def _nan(x):
    return isinstance(x, float) and math.isnan(x)


def cc_transitions(ids, T):
    """per-entry transitions (no refcodes): systems losing / gaining a property csd -> cod."""
    c = {}
    for k in ("built", "read", "clean", "one_clean", "valid", "topo", "ndc_any", "md005"):
        ok = [(T["csd"][e][k], T["cod"][e][k]) for e in ids if not _nan(T["csd"][e][k]) and not _nan(T["cod"][e][k])]
        c[k] = dict(n=len(ok), csd=int(sum(x for x, _ in ok)), cod=int(sum(y for _, y in ok)),
                    lost_in_cod=sum(1 for x, y in ok if x and not y), gained_in_cod=sum(1 for x, y in ok if y and not x))
    det = [e for e in ids if not _nan(T["csd"][e]["cryst_raw"]) and not _nan(T["cod"][e]["cryst_raw"])]
    c["cryst_both_determinable"] = dict(
        n=len(det), csd=sum(T["csd"][e]["cryst_raw"] for e in det), cod=sum(T["cod"][e]["cryst_raw"] for e in det),
        lost_in_cod=sum(1 for e in det if T["csd"][e]["cryst_raw"] and not T["cod"][e]["cryst_raw"]),
        gained_in_cod=sum(1 for e in det if T["cod"][e]["cryst_raw"] and not T["csd"][e]["cryst_raw"]))
    both = [e for e in ids if T["csd"][e]["read"] and T["cod"][e]["read"]]
    c["both_read"] = dict(n=len(both), frames_csd=sum(T["csd"][e]["frames"] for e in both),
                          frames_cod=sum(T["cod"][e]["frames"] for e in both),
                          hard_csd=sum(T["csd"][e]["hard"] for e in both), hard_cod=sum(T["cod"][e]["hard"] for e in both))
    eq = [e for e in both if T["csd"][e]["frames"] == T["cod"][e]["frames"]]
    c["equal_frame_count"] = dict(n=len(eq), hard_csd=sum(T["csd"][e]["hard"] for e in eq),
                                  hard_cod=sum(T["cod"][e]["hard"] for e in eq),
                                  sys_up_in_cod=sum(1 for e in eq if T["cod"][e]["hard"] > T["csd"][e]["hard"]),
                                  sys_down_in_cod=sum(1 for e in eq if T["cod"][e]["hard"] < T["csd"][e]["hard"]))
    iso = [e for e in ids if not _nan(T["csd"][e]["iso_theory"]) and not _nan(T["cod"][e]["iso_theory"])]
    c["isomers_both"] = dict(n=len(iso), real_csd=sum(T["csd"][e]["iso_real"] for e in iso),
                             real_cod=sum(T["cod"][e]["iso_real"] for e in iso),
                             theory_csd=sum(T["csd"][e]["iso_theory"] for e in iso),
                             theory_cod=sum(T["cod"][e]["iso_theory"] for e in iso),
                             sys_fewer_in_cod=sum(1 for e in iso if T["cod"][e]["iso_real"] < T["csd"][e]["iso_real"]),
                             sys_more_in_cod=sum(1 for e in iso if T["cod"][e]["iso_real"] > T["csd"][e]["iso_real"]))
    nd = [e for e in ids if not _nan(T["csd"][e]["ndc"])]
    c["clean_distinct"] = dict(n=len(nd), csd=int(sum(T["csd"][e]["ndc"] for e in nd)),
                               cod=int(sum(T["cod"][e]["ndc"] for e in nd)),
                               sys_fewer_in_cod=sum(1 for e in nd if T["cod"][e]["ndc"] < T["csd"][e]["ndc"]),
                               sys_more_in_cod=sum(1 for e in nd if T["cod"][e]["ndc"] > T["csd"][e]["ndc"]),
                               distinct_csd=int(sum(T["csd"][e]["nd"] for e in nd)),
                               distinct_cod=int(sum(T["cod"][e]["nd"] for e in nd)))
    return c


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--pool", required=True)
    ap.add_argument("--ids-dev", default=None, help="development subsets (dev300 + bank): excluded in the ho subset")
    ap.add_argument("--distinkt", default=None)
    ap.add_argument("--probe", nargs=2, default=None, help="rw_probe --crystal outputs csd, cod (_ccdc_)")
    ap.add_argument("--priv", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--B", type=int, default=PB.DEFAULT_B)
    ap.add_argument("arms", nargs=2)
    a = ap.parse_args()
    if "_ccdc_" not in os.path.basename(a.priv):
        raise SystemExit("private output must carry _ccdc_")
    pool = cc_read_pool(a.pool)
    ids = sorted(pool)
    roots = {e[:6] for e in ids}
    mol_of, groups, methods, _ = PM.molecule_map(pool)
    dk = {"csd": None, "cod": None}
    md = {"csd": None, "cod": None}
    if a.probe:
        md = {"csd": cc_md_best(a.probe[0]), "cod": cc_md_best(a.probe[1])}
    if a.distinkt:
        D = json.load(open(a.distinkt))
        dk = {"csd": D["res"]["csd"], "cod": D["res"]["cod"]}
    T = {}
    for spec in a.arms:
        lab, rest = spec.split("=", 1)
        rows_p, build_p = rest.split(",")
        T[lab] = cc_entry_table(ids, rows_p, build_p, dk[lab], md[lab])
    for e in ids:
        det = any(not _nan(T[t][e]["cryst_raw"]) for t in T)
        for t in T:
            v = T[t][e]["cryst_raw"]
            T[t][e]["cryst_itt"] = NAN if not det else (0 if _nan(v) else v)
    base = [e for e in ids if any(T[t][e]["read"] for t in T)]
    with open(a.priv, "w", newline="") as fh:
        w = csv.writer(fh)
        cols = list(T["csd"][ids[0]].keys())
        w.writerow(["entry", "mol", "arm"] + cols)
        for t in T:
            for e in ids:
                w.writerow([e, mol_of[e], t] + ["" if _nan(v) else v for v in (T[t][e][c] for c in cols)])
    dev = set()
    if a.ids_dev:
        dev = {ln.strip().split("|")[0].split(";")[0] for ln in open(a.ids_dev) if ln.strip()}
    subsets = {"eye_base": base, "ho_eye_base": [e for e in base if e not in dev],
               "complete_case": [e for e in base if T["csd"][e]["read"] and T["cod"][e]["read"]]}
    out = dict(about=__doc__.split("\n\n")[0], pool_entries=len(ids), csd_family_roots=len(roots),
               molecules=len(groups), canonicalisation=dict(methods), dev_ids=len(dev),
               build_status={t: dict(ok=sum(T[t][e]["built"] for e in ids), timeout=sum(T[t][e]["timeout"] for e in ids),
                                     read=sum(T[t][e]["read"] for e in ids)) for t in T},
               build_transitions=cc_transitions(ids, T)["built"], subsets={})
    for nm, sub in subsets.items():
        est, dis, nmol = cc_compare(sub, mol_of, T, a.B)
        out["subsets"][nm] = dict(n_entries=len(sub), n_molecules=nmol, endpoints=est,
                                  percentile_bca_disagree=dis, transitions_per_entry=cc_transitions(sub, T))
        print(f"{nm}: {len(sub)} entries, {nmol} molecules", flush=True)
    json.dump(out, open(a.out, "w"), indent=1)
    print("->", a.out)


if __name__ == "__main__":
    main()

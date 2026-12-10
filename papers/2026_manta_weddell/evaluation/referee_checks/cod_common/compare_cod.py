#!/usr/bin/env python3
"""compare_cod.py -- analysis 1 (referee C, 29.11.2026): MANTA with the shipped COD tables (MANTA-COD) against the
paper's MANTA (frozen build, CSD tables; MANTA-CSD) on the paper's held-out common set, with the paper's code.

Everything per system comes from the draft's data/fair_heldout.py (imported, unchanged): build_digest, dk_flags via
distinct.py, system_values, family_table, paired_bootstrap.compare_tools (95 % percentile bootstrap over CSD
families, B = 2000, seed 12), mcnemar.
  * the common set is the paper's (fair_sets.json, 12 609 systems), fixed; MANTA-COD is NOT allowed to change it
  * determinability (k2_det, iso_det, isomer theory) is computed from the paper's ten tool digests exactly as
    fair_heldout.analysis_stage1_fair does, so MANTA-CSD reproduces the paper's si.fair.common.manta.* numbers
    (checked and printed; the paper stores 4 decimals, the run stops on a deviation > 1e-4)
  * the paper's digests are read from its private fair_cache READ-ONLY (version and input stamp checked against
    the inputs; no rebuild, nothing is written there); the MANTA-COD digest is built into this analysis' private
    folder
  * MANTA-COD unread or unbuilt systems of the common set score 0 (as an unread system scores for any tool in
    common_strict); the subset read_both (both arms read) is reported beside it
Differences are reported as COD minus CSD (the paper's code returns ref - tool with ref = CSD; sign flipped).
Out: OUT_JSON (aggregates only) + a printed table.

usage: compare_cod.py INPUTS_YAML COD_LABEL COD_BUILD_JSON COD_ROWS COD_EXTERN_DIR PRIVATE_DIR OUT_JSON [--digest-only]
"""
import json
import math
import os
import sys
from collections import Counter, defaultdict

DRAFT = os.path.expanduser("~/draft_SMILES2xyz/data")
sys.path.insert(0, DRAFT)
import fair_heldout as FH  # noqa: E402
import paired_bootstrap as PB  # noqa: E402
import paper_inputs as PI  # noqa: E402

TABLE1 = ("clean", "clean_k1", "f0_df", "iso", "distinct", "k2_005", "k2_005_k1", "k2_005_reg")


def read_paper_digest(cache_dir, L, rp, probe_p, audit_p, emit_p, n_ids):
    stamp = [[os.path.basename(p), os.path.getsize(p), int(os.path.getmtime(p))]
             for p in (rp, probe_p, audit_p, emit_p) if PI.input_exists(p)]
    d = json.load(open(os.path.join(cache_dir, f"fair_digest_{L}.json")))
    if d.get("version") != FH.DIGEST_VERSION or d.get("stamp") != stamp or d.get("n_ids") != n_ids:
        sys.exit(f"FEHLER: paper digest of {L} is stale against its inputs -- refusing to rebuild it")
    return d["sys"]


def main():
    yml, cod_L, cod_build, cod_rows, cod_ext, priv, out = sys.argv[1:8]
    digest_only = "--digest-only" in sys.argv[8:]
    cfg = PI.load_paper_inputs(yml)
    fc = cfg["stage1_fair"]
    roots = cfg["roots"]
    results, ext, scripts = roots["results"], fc["extern"], fc["scripts"]
    pcache = os.path.join(roots["private"], "fair_cache")
    smiles = FH.read_ids_smiles(fc["members"])
    ids = sorted(smiles)
    idset = set(ids)
    mol = json.load(open(os.path.join(pcache, "stage1_molecules.json")))
    assert set(mol) == idset
    nmol = Counter(mol.values())
    w = {r: 1.0 / nmol[mol[r]] for r in ids}
    fam = {r: r[:6] for r in ids}
    common = json.load(open(os.path.join(pcache, "fair_sets.json")))["common"]
    tc = fc["tools"]
    order = [t for t in FH.TOOL_ORDER if t in tc]

    # ---- the paper's ten digests (read-only) and MANTA's inputs
    D, reading, audit_ready, distinct, kreg, status = {}, {}, {}, {}, {}, {}
    for t in order:
        c = tc[t]
        L = c["label"]
        rp, rd = FH.rows_choice(results, L, bool(c.get("provisional")), c.get("rows_partial"), fc.get("rows_dir"))
        reading[t] = rp
        probe_p = FH.probe_path(ext, L)            # element-order fix of the probe (01.12.2026)
        audit_p = os.path.join(ext, f"audit_f0emit_{L}_ccdc_.jsonl")
        emit_p = os.path.join(ext, f"emit_map_{L}.json")
        audit_ready[t] = PI.input_exists(audit_p)
        D[t] = read_paper_digest(pcache, L, rp, probe_p, audit_p if audit_ready[t] else None, emit_p, len(idset))
    c = tc["manta"]
    L = c["label"]
    bs = json.load(open(c["build"]))
    status["manta"] = {r: bs.get(r, "missing") for r in ids}
    distinct["manta"], dst = FH.load_distinct(FH.distinct_path(ext, L, fc.get("rows_dir")),
                                              "rows_" + os.path.basename(reading["manta"]), FH.probe_path(ext, L))
    assert dst == "ok", dst
    kd = json.load(open(os.path.join(pcache, f"k2_registered_{L}.json")))
    assert kd.get("rows") == os.path.basename(reading["manta"])
    assert kd.get("probe", f"probe_{L}_ccdc_.jsonl") == os.path.basename(FH.probe_path(ext, L)), "K2 file on an old probe"
    kreg["manta"] = kd["sys"]

    # ---- MANTA-COD
    cod_probe = FH.probe_path(cod_ext, cod_L)
    cod_audit = os.path.join(cod_ext, f"audit_f0emit_{cod_L}_ccdc_.jsonl")
    cod_emit = os.path.join(cod_ext, f"emit_map_{cod_L}.json")
    ccache = os.path.join(priv, "fair_cache")
    os.makedirs(ccache, exist_ok=True)
    for p in (cod_rows, cod_probe, cod_emit):
        if not PI.input_exists(p):
            sys.exit(f"FEHLER: {p} missing")
    D["manta_cod"] = FH.build_digest(cod_L, cod_rows, cod_probe, cod_audit if PI.input_exists(cod_audit) else None,
                                     results, idset, scripts, ccache, 16, emit_p=cod_emit)
    if digest_only:
        print("[cod] digest written", flush=True)
        return
    audit_ready["manta_cod"] = PI.input_exists(cod_audit)
    bs = json.load(open(cod_build))
    status["manta_cod"] = {r: bs.get(r, "missing") for r in ids}
    distinct["manta_cod"], dst = FH.load_distinct(FH.distinct_path(cod_ext, cod_L), cod_rows, cod_probe)
    print(f"[cod] distinct counts: {dst}", flush=True)
    kp = os.path.join(ccache, f"k2_registered_{cod_L}.json")
    if PI.input_exists(kp):
        kd = json.load(open(kp))
        if kd.get("rows") == os.path.basename(cod_rows) and kd.get("probe", f"probe_{cod_L}_ccdc_.jsonl") == os.path.basename(cod_probe):
            kreg["manta_cod"] = kd["sys"]
    print(f"[cod] registered K2: {'ok' if 'manta_cod' in kreg else 'pending'}", flush=True)

    # ---- determinability from the paper's ten tools (fair_heldout.analysis_stage1_fair, verbatim logic)
    k2_det, iso_det, th_votes = set(), set(), defaultdict(list)
    for t in order:
        for r, rec in D[t].items():
            if (rec.get("b") or {}).get("all") is not None:
                k2_det.add(r)
            if rec.get("row") == "read":
                if rec.get("iso") is not None:
                    iso_det.add(r)
                if isinstance(rec.get("nit"), int) and rec["nit"] > 0:
                    th_votes[r].append(rec["nit"])
    theory = {r: Counter(v).most_common(1)[0][0] for r, v in th_votes.items()}
    ctx = {"k2_det": k2_det, "iso_det": iso_det, "theory": theory, "audit_ready": audit_ready, "kreg": kreg}
    tools = ["manta", "manta_cod"]
    vals = {t: {r: FH.system_values(t, r, D[t], status[t][r], distinct.get(t), ctx) for r in common} for t in tools}

    def metrics_for(t):
        ms = [m for m in FH.METRIC_DEF if m not in ("distinct", "capped") or distinct.get(t) is not None]
        if not audit_ready.get(t):
            ms = [m for m in ms if m not in ("f0_df", "f0_df_nobnd")]
        if t not in kreg:
            ms = [m for m in ms if m not in FH.REG]
        return ms

    ms = [m for m in FH.METRIC_DEF if m in metrics_for("manta") and m in metrics_for("manta_cod")]
    rd_cod = {r for r in common if (D["manta_cod"].get(r) or {}).get("row") == "read"
              and status["manta_cod"][r] in FH.BUILT}
    subsets = {"common": sorted(common), "read_both": sorted(rd_cod)}
    res_out = {"about": __doc__.split("\n\n")[0], "cod_label": cod_L, "n_common": len(common),
               "cod_build_status_on_common": dict(Counter(status["manta_cod"][r] for r in common)),
               "cod_rows_on_common": dict(Counter(str((D["manta_cod"].get(r) or {}).get("row")) for r in common)),
               "subsets": {}}
    for sname, sids in subsets.items():
        vv = {t: {r: vals[t][r] for r in sids} for t in tools}
        tab, nf = FH.family_table(tools, sids, vv, w, fam, ms)
        M = [PB.Metric(m, num=m + "_n", den=m + "_d", scale=(100.0 if m in FH.PCT else 1.0)) for m in ms]
        res = PB.compare_tools(tab, tools, M, ref="manta", B=int(fc.get("bootstrap_B", 2000)),
                               seed=int(fc.get("bootstrap_seed", 12)))
        blk = {"n_systems": len(sids), "n_families": nf, "metrics": {}}
        for r in res:
            m = r.metric
            e = blk["metrics"].setdefault(m, {})
            if r.kind == "estimate":
                e["csd" if r.tool == "manta" else "cod"] = {"est": r.est, "lo": r.lo, "hi": r.hi, "n": r.n}
            elif r.kind == "difference" and math.isfinite(r.est):
                b, cc, p = (FH.mcnemar(sids, vv, "manta", "manta_cod", m)
                            if m in FH.PCT - {"hard_frame_frac", "isocov", "capped"} else (None, None, None))
                e["cod_minus_csd"] = {"est": -r.est, "lo": -r.hi, "hi": -r.lo, "lo_fw": -r.hi_fw, "hi_fw": -r.lo_fw,
                                      "n": r.n, "csd_only": b, "cod_only": cc, "mcnemar_p": p}
        res_out["subsets"][sname] = blk
    # ---- reproduction check: MANTA-CSD on 'common' against the paper's numbers
    sj = json.load(open(os.path.join(DRAFT, "si_analysis_numbers.json")))
    dev = {}
    for m, e in res_out["subsets"]["common"]["metrics"].items():
        k = f"si.fair.common.manta.{m}"
        if k in sj and "csd" in e:
            pv = sj[k]["value"] if isinstance(sj[k], dict) else sj[k]
            dev[m] = abs(float(pv) - e["csd"]["est"])
    res_out["paper_reproduction_max_abs_dev"] = max(dev.values()) if dev else None
    res_out["paper_reproduction_n_metrics"] = len(dev)
    json.dump(res_out, open(out, "w"), indent=1, sort_keys=True)
    print(f"[cod] MANTA-CSD reproduces the paper on {len(dev)} metrics, max |dev| = {res_out['paper_reproduction_max_abs_dev']}")
    for sname in subsets:
        blk = res_out["subsets"][sname]
        print(f"== {sname}: {blk['n_systems']} systems, {blk['n_families']} families")
        for m in TABLE1 + tuple(x for x in ms if x not in TABLE1):
            e = blk["metrics"].get(m)
            if not e or "cod_minus_csd" not in e:
                continue
            d = e["cod_minus_csd"]
            print(f"{m:18s} CSD {e['csd']['est']:8.2f}  COD {e['cod']['est']:8.2f}  COD-CSD {d['est']:+7.2f} "
                  f"[{d['lo']:+.2f}, {d['hi']:+.2f}]  n {d['n']}  only CSD/COD {d['csd_only']}/{d['cod_only']}")
    if res_out["paper_reproduction_max_abs_dev"] is not None and res_out["paper_reproduction_max_abs_dev"] > 1e-4:
        sys.exit("FEHLER: MANTA-CSD does not reproduce the paper's numbers")


if __name__ == "__main__":
    main()

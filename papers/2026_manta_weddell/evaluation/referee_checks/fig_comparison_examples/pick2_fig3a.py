#!/usr/bin/env python3
"""pick2_fig3a.py -- Fig. 3a, second draw (author 30.11.2026): one held-out molecule on which each of the four
tools (MANTA, rxembed, Molassembler, MeCoBi without relaxation; level B) has EXACTLY ONE hard finding kind in its
first emitted frame, and the four kinds differ.  The finding atoms are taken from a re-run of WEDDELL's battery on
that very frame (weddell/detectors/full_verdict.run_full, as tools/judge_examples_pick.py of the draft); a
candidate is kept only if the re-run reproduces the reading (same single hard kind) for all four tools.

Run under the complete freeze eye environment (eye_env_RVF_null6k_b.txt), never with a partial one:
    bash -c 'env $(cat ~/agent_workspace/ANALYSE_2026_10_20_ml_targets/eye_env_RVF_null6k_b.txt) \
        ~/micromamba/bin/python -I pick2_fig3a.py OUT_JSON [N_RERUN]'

Output is PRIVATE (refcodes): OUT_JSON with the verified candidates, smallest first.
"""
import json
import os
import sys
from multiprocessing import Pool

import numpy as np

HOME = os.path.expanduser("~")
R = os.path.join(HOME, "agent_workspace", "MANTA2", "results")
FAIR = os.path.join(HOME, "agent_workspace", "FREEZE2_AUSWERTUNG", "out")
DET = os.path.join(HOME, "agent_workspace", "MANTA2", "weddell", "detectors")
SETS = os.path.join(R, "paper_data_private", "fair_cache", "fair_sets.json")
STAGE1 = os.path.join(HOME, "agent_workspace", "justus_batch", "competitors", "stages_v2", "stage1_v2.txt")
LABELS = {"manta": "canon_manta_freeze2_all", "rxembed": "canon_cmp_rxembed_s1_v3b",
          "molassembler": "canon_cmp_molassembler_s1_v3", "mecobi_norelax": "canon_cmp_mecobi_norelax_s1_merged_fix1b"}


def read_blocks(path):
    L = open(path).read().splitlines()
    out, i = [], 0
    while i < len(L):
        s = L[i].strip()
        if not s:
            i += 1
            continue
        n = int(s)
        rows = L[i + 2:i + 2 + n]
        out.append(([r.split()[0] for r in rows], np.array([[float(v) for v in r.split()[1:4]] for r in rows]),
                    "\n".join(rows)))
        i += 2 + n
    return out


def prefilter():
    ids = set(json.load(open(SETS))["common"])
    F = {}
    for t, L in LABELS.items():
        rows = json.load(open(os.path.join(R, "smiles_v2", f"rows_RVF_{L}_smv2.json")))
        rows = list(rows.values()) if isinstance(rows, dict) else rows
        emit = json.load(open(os.path.join(FAIR, f"emit_map_{L}.json")))["map"]
        F[t] = {}
        for r in rows:
            rid = r.get("refcode") if isinstance(r, dict) else None
            if rid not in ids or "n_frames" not in r:
                continue
            ft = r.get("fv_frame_types") or []
            em = [j for j in (emit.get(rid) or []) if j < len(ft)]
            if em:
                F[t][rid] = (sorted(set(ft[em[0]] or [])), r["n_frames"], r.get("n_hard_frames") or 0)
        del rows
        print(t, len(F[t]), flush=True)
    smi = {}
    for ln in open(STAGE1):
        rc, _, s = ln.rstrip("\n").partition(";")
        smi[rc] = s
    out = []
    for rid in set.intersection(*(set(v) for v in F.values())):
        kinds = [F[t][rid][0] for t in LABELS]
        if all(len(k) == 1 for k in kinds) and len({k[0] for k in kinds}) == 4:
            out.append((len(smi.get(rid, "")), rid, {t: F[t][rid] for t in LABELS}, smi.get(rid, "")))
    out.sort()
    print(f"prefilter: {len(out)} molecules with one distinct kind per tool", flush=True)
    return out


def rerun(a):
    rid, smi = a
    sys.path.insert(0, DET)
    import full_verdict as FV
    res = {}
    for t, L in LABELS.items():
        k0 = json.load(open(os.path.join(FAIR, f"emit_map_{L}.json")))["map"][rid][0]
        el, X, _ = read_blocks(os.path.join(R, f"archive_{L}", rid + ".xyz"))[k0]
        try:
            r = FV.run_full(el, X, smi)
        except Exception as exc:                      # noqa: BLE001
            return dict(rid=rid, error=f"{t}: {exc}")
        hard = [f for f in r.get("findings", []) if f.get("hard")]
        res[t] = dict(k=k0, types=sorted({str(f.get("type")) for f in hard}),
                      atoms=sorted({int(x) for f in hard for x in (f.get("atoms") or [])}),
                      where=[f.get("where") for f in hard], detail=[f.get("detail") for f in hard], n_atoms=len(el))
    return dict(rid=rid, tools=res)


def main(out_json, n_rerun=60):
    pre = prefilter()
    todo = [(rid, smi) for _l, rid, _f, smi in pre[:n_rerun]]
    with Pool(16) as pl:
        got = pl.map(rerun, todo)
    keep = []
    for (ls, rid, f, smi), g in zip(pre, got):
        if g.get("error"):
            continue
        ok = all(g["tools"][t]["types"] == f[t][0] for t in LABELS)
        keep.append(dict(rid=rid, reproduced=ok, len_smiles=ls, smiles=smi,
                         reading={t: dict(n_frames=f[t][1], n_hard_frames=f[t][2], kind=f[t][0][0]) for t in LABELS},
                         rerun=g["tools"]))
    json.dump(keep, open(out_json, "w"), indent=1)
    print(f"re-run {len(todo)}; reproduced for all four tools: {sum(1 for k in keep if k['reproduced'])} -> {out_json}")


if __name__ == "__main__":
    main(sys.argv[1], int(sys.argv[2]) if len(sys.argv) > 2 else 60)

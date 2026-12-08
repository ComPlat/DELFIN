#!/usr/bin/env python3
"""pick3_fig3a.py -- Fig. 3a, third draw (author 30.11.2026: "a system on which each tool has only one individual
error, coloured, the defects too").  First frames with exactly one distinct kind per tool are too rare (pick2: 2 of
5283, none reproduced), so: one held-out molecule; for each of the four tools ONE of its frames that carries
exactly one hard finding kind (a kind of Fig. 3c); the four kinds differ; each tool's kind as high as possible on
its own frequency list of Fig. 3c.  Judge frame indices are mapped to the canonical archive frame by byte-identical
atom blocks (as tools/judge_examples_pick.py); WEDDELL's battery is re-run on each chosen frame and the candidate
is kept only if all four re-runs reproduce the single kind; the finding atoms are recorded for the red marking.

Run under the complete freeze eye environment:
    bash -c 'env $(cat ~/agent_workspace/ANALYSE_2026_10_20_ml_targets/eye_env_RVF_null6k_b.txt) \
        ~/micromamba/bin/python -I pick3_fig3a.py OUT_JSON [N_RERUN]'
PRIVATE output (refcodes).
"""
import itertools
import json
import os
import sys
from multiprocessing import Pool

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))   # run with -I: the sibling module by path
from pick2_fig3a import DET, LABELS, R, SETS, STAGE1, read_blocks  # noqa: E402

# each tool's kinds in the order of their frequency in Fig. 3c (si_fair_types.csv, construction only)
PRIO = {"manta": ["smiles_topology", "smiles_hyb-angle", "pyramidal_sp2", "intclash_pair", "core_torn", "core_bond",
                  "bond_too_short", "core_hhclash", "methyl_broken", "smiles_aromatic-nonplanar", "core_planar"],
        "rxembed": ["pyramidal_sp2", "smiles_hyb-angle", "smiles_aromatic-nonplanar", "core_planar",
                    "smiles_topology", "core_coord"],
        "molassembler": ["smiles_hyb-angle", "smiles_topology", "pyramidal_sp2", "core_torn", "intclash_pair",
                         "smiles_aromatic-nonplanar", "core_planar", "core_coord", "core_bond"],
        "mecobi_norelax": ["smiles_topology", "intclash_pair", "pyramidal_sp2", "core_torn", "core_hhclash",
                           "core_bond", "bond_too_short", "smiles_hyb-angle", "methyl_broken"]}


def single_kind_frames(label, ids):
    rows = json.load(open(os.path.join(R, "smiles_v2", f"rows_RVF_{label}_smv2.json")))
    rows = list(rows.values()) if isinstance(rows, dict) else rows
    out = {}
    for r in rows:
        rid = r.get("refcode") if isinstance(r, dict) else None
        if rid not in ids:
            continue
        d = {}
        for j, tys in enumerate(r.get("fv_frame_types") or []):
            s = set(tys or [])
            if len(s) == 1:
                d.setdefault(next(iter(s)), j)
        if d:
            out[rid] = (d, r.get("n_frames"), r.get("n_hard_frames") or 0)
    del rows
    return out


def prefilter():
    ids = set(json.load(open(SETS))["common"])
    S = {t: single_kind_frames(L, ids) for t, L in LABELS.items()}
    smi = {}
    for ln in open(STAGE1):
        rc, _, s = ln.rstrip("\n").partition(";")
        smi[rc] = s
    out = []
    tools = list(LABELS)
    for rid in set.intersection(*(set(v) for v in S.values())):
        opts = [[(PRIO[t].index(k), k) for k in S[t][rid][0] if k in PRIO[t]] for t in tools]
        if not all(opts):
            continue
        best = None
        for combo in itertools.product(*opts):
            if len({k for _r, k in combo}) == 4:
                sc = sum(r for r, _k in combo)
                if best is None or sc < best[0]:
                    best = (sc, combo)
        if best:
            pick = {t: dict(kind=k, j=S[t][rid][0][k], n_frames=S[t][rid][1], n_hard_frames=S[t][rid][2])
                    for t, (_r, k) in zip(tools, best[1])}
            out.append((best[0], len(smi.get(rid, "")), rid, pick, smi.get(rid, "")))
    out.sort()
    print(f"prefilter: {len(out)} molecules", flush=True)
    return out


def rerun(a):
    rid, pick, smi = a
    sys.path.insert(0, DET)
    import full_verdict as FV
    res = {}
    for t, L in LABELS.items():
        fr = read_blocks(os.path.join(R, f"archive_{L}", rid + ".xyz"))
        seen, first = {}, []
        for k, (_e, _x, blk) in enumerate(fr):
            if blk not in seen:
                seen[blk] = len(first)
                first.append(k)
        j = pick[t]["j"]
        if j >= len(first):
            return dict(rid=rid, error=f"{t}: judge index beyond archive")
        k = first[j]
        el, X, _ = fr[k]
        try:
            r = FV.run_full(el, X, smi)
        except Exception as exc:                      # noqa: BLE001
            return dict(rid=rid, error=f"{t}: {exc}")
        hard = [f for f in r.get("findings", []) if f.get("hard")]
        res[t] = dict(k=k, types=sorted({str(f.get("type")) for f in hard}),
                      atoms=sorted({int(x) for f in hard for x in (f.get("atoms") or [])}),
                      where=[f.get("where") for f in hard], detail=[f.get("detail") for f in hard], n_atoms=len(el))
    return dict(rid=rid, tools=res)


def main(out_json, n_rerun=80):
    pre = prefilter()
    todo = [(rid, pick, smi) for _s, _l, rid, pick, smi in pre[:n_rerun]]
    with Pool(16) as pl:
        got = pl.map(rerun, todo)
    keep = []
    for (sc, ls, rid, pick, smi), g in zip(pre, got):
        if g.get("error"):
            continue
        ok = all(g["tools"][t]["types"] == [pick[t]["kind"]] for t in LABELS)
        keep.append(dict(rid=rid, reproduced=ok, prio_score=sc, len_smiles=ls, smiles=smi, pick=pick,
                         rerun=g["tools"]))
    json.dump(keep, open(out_json, "w"), indent=1)
    print(f"re-run {len(todo)}; reproduced for all four tools: {sum(1 for k in keep if k['reproduced'])} -> {out_json}")


if __name__ == "__main__":
    main(sys.argv[1], int(sys.argv[2]) if len(sys.argv) > 2 else 80)

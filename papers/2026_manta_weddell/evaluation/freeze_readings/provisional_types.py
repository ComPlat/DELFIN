"""provisional_types.py -- which hard WEDDELL finding types make frames unclean, per tool, on the provisional common
set (22.11.2026).  Question: does WEDDELL see MANTA's weaknesses especially well (types developed on MANTA
frames) while other tools' failure modes go unpenalised?
Per tool and hard type: % of frames with the type (sum of fv_frame_types counts / frames), % of systems with
the type in >= 1 frame.  Rows: MANTA nt6 (stage-1 subset of the union rows), the others final or main reading,
rxembed from the merged partial file of provisional_fair.py."""
import json
import os
import sys
from collections import Counter

H = os.path.dirname(os.path.abspath(__file__))
V = os.path.join(H, "out", "vorlaeufig")
R = os.path.expanduser("~/agent_workspace/MANTA2/results")
ROWS = {
    "manta": os.path.join(R, "rows_RVF_canon_manta_freeze2_all_nt6.json"),
    "molassembler": os.path.join(R, "rows_RVF_canon_cmp_molassembler_s1_v3.json"),
    "rxembed": os.path.join(V, "results", "rows_RVF_canon_cmp_rxembed_s1_v3b.json"),
    "mace_ext": os.path.join(R, "rows_RVF_canon_cmp_mace_ext_s1_nt6.json"),
    "molsimplify": os.path.join(R, "rows_RVF_canon_cmp_molsimplify_s1_nt6.json"),
}
common = set(json.load(open(os.path.join(V, "private", "fair_cache", "fair_sets.json")))["common"])
res = {}
for t, p in ROWS.items():
    if not os.path.exists(p):
        p = p.replace("_nt6.json", ".json")
    d = json.load(open(p))
    d = d.values() if isinstance(d, dict) else d
    fr, sysn, nf, ns = Counter(), Counter(), 0, 0
    for r in d:
        if not isinstance(r, dict) or r.get("refcode") not in common or r.get("n_frames") is None:
            continue
        ns += 1
        nf += r["n_frames"]
        ft = r.get("fv_frame_types") or []          # per frame: list of hard types (judge order)
        seen = Counter()
        for tys in ft:
            for ty in set(tys or []):
                seen[ty] += 1
        for ty, c in seen.items():
            fr[ty] += c
            sysn[ty] += 1
    res[t] = {"n_sys": ns, "n_frames": nf,
              "types": {ty: [round(100 * fr[ty] / max(1, nf), 2), round(100 * sysn[ty] / max(1, ns), 2)] for ty in fr}}
    del d
    print(f"[typen] {t}: {ns} systems, {nf} frames", flush=True)
json.dump(res, open(os.path.join(V, "typen.json"), "w"), indent=1)
alltypes = sorted({ty for t in res for ty in res[t]["types"]},
                  key=lambda ty: -max(res[t]["types"].get(ty, [0, 0])[1] for t in res))
tools = list(res)
print(f"{'type (% systems with >=1 frame / % frames)':38s}" + "".join(f"{t:>20s}" for t in tools))
for ty in alltypes[:30]:
    print(f"{ty[:38]:38s}" + "".join(f"{res[t]['types'].get(ty, [0, 0])[1]:>11.1f}/{res[t]['types'].get(ty, [0, 0])[0]:<8.1f}"
                                     for t in tools))

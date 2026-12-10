"""Mogul sample of the fair comparison -> draft data/curated_numbers.json entry 'mogul_sample' (post hoc, not registered).

Reads agent_workspace FREEZE2_AUSWERTUNG/out/mogul_sample/{summary.json,results.jsonl} (written by mogul_sample.py
and mogul_summary.py there) and stores flat keys <tool>_<field>:
  mean, median, below_pct (share of frames with realism < 0.70), clean_pct (WEDDELL: emitted frame 0 clean),
  auc (realism, WEDDELL clean vs not clean), bond_pct / angle_pct / torsion_pct (share of assessed bonds, angles,
  torsions flagged unusual, pooled over frames), diff / lo / hi (paired MANTA - tool, mean realism, 95 % CI),
plus n_sample, n_frames, n_unscored, pooled_auc and the pooled 2x2 table.
Usage: python mogul_sample_numbers.py
"""
import collections
import json
import os

W = os.path.expanduser("~/agent_workspace/FREEZE2_AUSWERTUNG/out/mogul_sample")
CUR = os.path.expanduser("~/draft_SMILES2xyz/data/curated_numbers.json")


def main():
    s = json.load(open(os.path.join(W, "summary.json")))
    last = {}
    for ln in open(os.path.join(W, "results.jsonl")):
        r = json.loads(ln)
        last[(r["tool"], r["rid"])] = r
    comp = collections.defaultdict(lambda: {k: [0, 0] for k in ("bonds", "angles", "torsions")})
    for r in last.values():
        if r["status"] == "ok":
            for k in ("bonds", "angles", "torsions"):
                comp[r["tool"]][k][0] += r[k][0]
                comp[r["tool"]][k][1] += r[k][1]
    v = {"n_sample": s["n_sample"], "n_frames": s["pooled"]["n"], "pooled_auc": s["pooled"]["auc_clean_vs_not"],
         "n_unscored": sum(t["n"] - t["ok"] for t in s["tools"].values()), "threshold": s["threshold"]}
    for k, n in s["pooled"]["table"].items():
        v["pooled_" + k.replace("|", "_")] = n
    for t, r in s["tools"].items():
        v[f"{t}_mean"] = r["mean"]
        v[f"{t}_median"] = r["median"]
        v[f"{t}_below_pct"] = r["below_thr_pct"]
        v[f"{t}_clean_pct"] = r["weddell_clean_pct"]
        v[f"{t}_auc"] = r["auc_clean_vs_not"]
        for k, name in (("bonds", "bond"), ("angles", "angle"), ("torsions", "torsion")):
            a, b = comp[t][k]
            v[f"{t}_{name}_pct"] = round(100 * b / a, 1) if a else None
        p = r.get("paired_manta_minus_tool")
        if p:
            v[f"{t}_diff"], (v[f"{t}_lo"], v[f"{t}_hi"]) = p["diff"], p["ci"]
    entry = {
        "definition": ("post hoc, not pre-registered (decided 21.11.2026 after the readings): CSD Mogul "
                       "(GeometryAnalyser, CSD 2026.1) on the first frame each tool emitted, for 300 molecules of "
                       "the common set that all eight runs built and the judge read, drawn by md5('mogul-2026-11-21|'"
                       "+refcode) before any score was seen; bonds perceived by Open Babel from the coordinates; "
                       "realism = share of assessed bonds, angles and torsions (enough CSD hits) not flagged unusual; "
                       "below_pct: realism < 0.70; WEDDELL side = emitted frame 0 clean in the fair reading; "
                       "auc = probability that a WEDDELL-clean frame has the higher realism than a not-clean one "
                       "(ties 1/2); paired diff = MANTA minus tool, mean realism over the 300 molecules, bootstrap "
                       "95 % CI (2000 resamples). First pass with the scorer's 180 s limit timed out for 510 "
                       "frames of large molecules; all re-scored with a 3600 s limit, none left unscored"),
        "source": ("agent_workspace FREEZE2_AUSWERTUNG/mogul_sample.py, mogul_summary.py (scorer "
                   "MANTA2/ccdc_tools/score_geometry_realism.py), mogul_sample_numbers.py (21.11.2026)"),
        "status": "measured"}
    # house style of the file: one entry per key, value on one line; the entry is replaced if present
    txt = open(CUR, encoding="utf-8").read()
    cur = json.loads(txt)
    if "mogul_sample" in cur:
        del cur["mogul_sample"]
        start = txt.index('\n "mogul_sample": {')
        end = txt.index('"status": "measured"}', start) + len('"status": "measured"}')
        txt = txt[:start] + txt[end + 1:] if txt[end] == "," else txt[:start].rstrip(",") + txt[end:]
    block = (' "mogul_sample": {\n  "value": ' + json.dumps(v, ensure_ascii=False) + ',\n'
             + ',\n'.join(f'  "{k}": ' + json.dumps(entry[k], ensure_ascii=False) for k in
                          ("definition", "source", "status")) + '}')
    body = txt.rstrip()
    assert body.endswith("}")
    txt = body[:-1].rstrip() + ",\n" + block + "\n}\n"
    new = json.loads(txt)
    assert set(new) == set(cur) | {"mogul_sample"}
    open(CUR, "w", encoding="utf-8").write(txt)
    print(json.dumps(v, indent=1))


if __name__ == "__main__":
    main()

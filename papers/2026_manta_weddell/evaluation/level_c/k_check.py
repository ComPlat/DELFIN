#!/usr/bin/env python3
"""k_check.py -- SERVER: k for Ebene b is TESTED, not guessed (Nutzer 05.10.2026).

    k_check.py --tool T --pre <stage0 cgall>/frames_<T>.tsv.gz --post <post stage>/post_<T>.tsv.gz
              --collected <returned cgall RD>/collected [--threads 8]
              [--stage1-summary <stage0 top>/summary_<T>.json] [--spin-choice spin_choice_<T>.tsv]
              [--target 0.95] [--min-k 3] --out-dir NEW_DIR

Ebene a relaxed EVERY frame of the CREST/GOAT systems in every allowed spin.  For every system,
pre-xTB isomer group (the isomer key of the START frame) and spin u the BEST relaxed frame is
    clean after xTB (Weddell: no hard finding) and converged first, then the fewest topology
    findings, the fewest hard findings, the lightest, then the lowest GFN2 energy OF THAT SPIN
(energies are never compared across spins).  Hit(k) = its pre-xTB rank inside its isomer group
(server/select_frames.py, the Weddell reading before xTB) is <= k.  Reported for k = 1 .. largest
group, per tool:
    hit_iso_spin    over all (system, isomer group, spin)       -> the RULE: smallest k >= min-k
                    with hit rate >= target
    hit_nontrivial  only groups larger than k (a group of <= k frames is a hit by construction)
    hit_system      (with --spin-choice) per system at the spin chosen by choose_spin.py, best over
                    all frames: rank_in_iso of that frame <= k
Core-hours per k: c = sum(wall_s x threads) / sum(natoms^2) over the Ebene-a units of this tool;
for stage 1 kh(k) = c x natoms2_x_states(k) of the stage-1 selection summary (units_per_k).
Writes OUT/k_test_<T>.json and OUT/k_test_<T>.txt (table); never overwrites.
"""
import argparse
import collections
import json
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(os.path.dirname(HERE), "tools"))
from choose_spin import lese_tsv  # noqa: E402

INF = float("inf")


def post_key(r):
    cls = r["post_cls"]
    conv = r["converged"] == "1"
    tier = 0 if (cls == "0" and conv) else (1 if cls in ("0", "1") else 2)
    num = lambda x, d: float(x) if x not in ("", None) else d  # noqa: E731
    return (tier, num(r["post_n_topo"], 99), num(r["post_n_hard"], 99), num(r["post_sev"], 1e9),
            num(r["energy"], INF))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--tool", required=True)
    ap.add_argument("--pre", required=True)
    ap.add_argument("--post", required=True)
    ap.add_argument("--collected", required=True)
    ap.add_argument("--threads", type=int, default=8)
    ap.add_argument("--stage1-summary", default="")
    ap.add_argument("--spin-choice", default="")
    ap.add_argument("--target", type=float, default=0.95)
    ap.add_argument("--min-k", type=int, default=3)
    ap.add_argument("--out-dir", required=True)
    a = ap.parse_args()
    oj = os.path.join(a.out_dir, "k_test_%s.json" % a.tool)
    ot = os.path.join(a.out_dir, "k_test_%s.txt" % a.tool)
    for p in (oj, ot):
        if os.path.exists(p):
            sys.exit("%s exists -- never overwritten" % p)
    pre = {}
    for r in lese_tsv(a.pre):
        if r["dup_of"] == "" and r["rank_in_iso"] != "":   # broken-graph frames (06.10.2026) have no rank
            pre[(r["id"], int(r["frame"]))] = (r["iso_key"], int(r["rank_in_iso"]), int(r["iso_size"]), int(r["natoms"]))
    post = lese_tsv(a.post)
    groups = collections.defaultdict(list)
    by_sys_spin = collections.defaultdict(list)
    for r in post:
        key = (r["id"], int(r["frame"]))
        if key not in pre:
            continue
        iso, rank, size, _n = pre[key]
        groups[(r["id"], iso, int(r["uhf"]))].append((post_key(r), rank, size))
        by_sys_spin[(r["id"], int(r["uhf"]))].append((post_key(r), rank, size))
    best = [min(v) for v in groups.values()]
    kmax = max([b[2] for b in best] + [a.min_k])
    table = []
    for k in range(1, kmax + 1):
        hit = sum(1 for _key, rank, _s in best if rank <= k)
        nt = [(rank, s) for _key, rank, s in best if s > k]
        table.append({"k": k, "n": len(best), "hit_iso_spin": round(hit / len(best), 4) if best else None,
                      "n_nontrivial": len(nt),
                      "hit_nontrivial": round(sum(1 for rank, _s in nt if rank <= k) / len(nt), 4) if nt else None})
    if a.spin_choice:
        ch = {r["id"]: int(r["chosen_uhf"]) for r in lese_tsv(a.spin_choice)}
        sysbest = [min(v) for (rid, u), v in by_sys_spin.items() if ch.get(rid) == u]
        for row in table:
            row["hit_system"] = round(sum(1 for _key, rank, _s in sysbest if rank <= row["k"]) / len(sysbest), 4) \
                if sysbest else None
            row["n_system"] = len(sysbest)
    k_rule = next((row["k"] for row in table if row["k"] >= a.min_k and (row["hit_iso_spin"] or 0) >= a.target), None)
    # core-hours per unit from the Ebene-a units of this tool
    sw = sn = 0.0
    for r in lese_tsv(os.path.join(a.collected, "frames_spins.tsv.gz")):
        key = (r["id"], int(r["frame"]))
        if key in pre and r["wall_s"]:
            sw += float(r["wall_s"]) * a.threads / 3600.0
            sn += pre[key][3] ** 2
    c = sw / sn if sn else None
    if a.stage1_summary and c:
        upk = json.load(open(a.stage1_summary)).get("units_per_k", {})
        for row in table:
            u = upk.get(str(row["k"]))
            if u:
                row["stage1_frames"] = u["frames"]
                row["stage1_units"] = u["units"]
                row["stage1_core_h"] = round(c * u["natoms2_x_states"], 1)
    res = {"tool": a.tool, "target": a.target, "min_k": a.min_k, "k_rule": k_rule,
           "k_rule_note": None if k_rule else "no k reaches the target -- report, do not guess",
           "core_h_per_natoms2": c, "levelA_core_h": round(sw, 1), "table": table,
           "inputs": {"pre": os.path.abspath(a.pre), "post": os.path.abspath(a.post),
                      "collected": os.path.abspath(a.collected), "stage1_summary": a.stage1_summary,
                      "spin_choice": a.spin_choice}}
    os.makedirs(a.out_dir, exist_ok=True)
    with open(oj, "w") as fh:
        json.dump(res, fh, indent=1)
    cols = ["k", "n", "hit_iso_spin", "n_nontrivial", "hit_nontrivial", "hit_system", "stage1_units", "stage1_core_h"]
    with open(ot, "w") as fh:
        fh.write("k test %s: rule = smallest k >= %d with hit_iso_spin >= %.2f -> k = %s\n"
                 % (a.tool, a.min_k, a.target, k_rule))
        fh.write("\t".join(cols) + "\n")
        for row in table:
            fh.write("\t".join(str(row.get(x, "")) for x in cols) + "\n")
    print(open(ot).read())


if __name__ == "__main__":
    main()

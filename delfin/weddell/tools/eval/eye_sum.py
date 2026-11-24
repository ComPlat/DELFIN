#!/usr/bin/env python3
"""eye_sum.py -- freeze-eye aggregates of several revalidated arms on their common systems: frames, hard frames,
broken frames, systems with a valid frame (not ALARM_no_valid), manifold_clean; paired valid lost/gained against
the first arm.   python eye_sum.py LABEL=rows_RVF_x.json [...]"""
import json
import sys


def main(argv):
    arms = [a.split("=", 1) for a in argv[1:]]
    data = {lab: {r["refcode"]: r for r in json.load(open(p))} for lab, p in arms}
    common = set.intersection(*[set(d) for d in data.values()])
    print(f"systems in all arms: {len(common)}")
    ref = arms[0][0]
    ok0 = {rid for rid in common if not data[ref][rid].get("ALARM_no_valid")}
    print("arm | frames | hard | broken | valid (lost/gained vs first) | manifold_clean | crystal isomer built (lost/gained) | isomers built | isomers missing")
    for lab, _p in arms:
        d = data[lab]
        fr = sum(int(d[r].get("n_frames") or 0) for r in common)
        hd = sum(int(d[r].get("n_hard_frames") or 0) for r in common)
        br = sum(int(d[r].get("n_broken_frames") or 0) for r in common)
        ok = {rid for rid in common if not d[rid].get("ALARM_no_valid")}
        mc = sum(1 for r in common if d[r].get("manifold_clean"))
        ci = {r for r in common if d[r].get("ccdc_isomer_realized")}
        ci0 = {r for r in common if data[ref][r].get("ccdc_isomer_realized")}
        nb = sum(int(d[r].get("n_isomers_realized_distinct") or 0) for r in common)
        nm = sum(int(d[r].get("n_isomers_missing") or 0) for r in common)
        print(f"{lab} | {fr} | {hd} | {br} | {len(ok)} ({len(ok0 - ok)}/{len(ok - ok0)}) | {mc} | {len(ci)} ({len(ci0 - ci)}/{len(ci - ci0)}) | {nb} | {nm}")
    if len(arms) > 1:
        for lab, _p in arms[1:]:
            dh = sorted(common, key=lambda r: -(int(data[lab][r].get("n_hard_frames") or 0)
                                               - int(data[ref][r].get("n_hard_frames") or 0)))
            print(f"  largest hard rises {lab}:", ", ".join(
                f"{r} {data[ref][r].get('n_hard_frames')}->{data[lab][r].get('n_hard_frames')}" for r in dh[:6]))
            print(f"  largest hard falls {lab}:", ", ".join(
                f"{r} {data[ref][r].get('n_hard_frames')}->{data[lab][r].get('n_hard_frames')}" for r in dh[::-1][:6]))


if __name__ == "__main__":
    main(sys.argv)

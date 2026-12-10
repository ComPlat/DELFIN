#!/usr/bin/env python3
"""posthoc.py DATA PHASE JSON [ROT_JSON] -- POST-HOC breakdowns (not pre-registered; decided after seeing the
pre-registered table) appended to the numbers JSON under keys "posthoc.*":
  * c6: crystal isomer flip split by whether the two swapped donors have the same element;
  * c3: detection split by bond type (C-C, C-N, other);
  * c4: detection split by centre element;
  * the rotated re-read of c0/c6/c7/c8 (rotate.py compare), when ROT_JSON is given.
"""
import json
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from analyse import dj_hard, dj_rows, dj_wilson  # noqa: E402


def main():
    data, phase, jpath = sys.argv[1], sys.argv[2], sys.argv[3]
    rows = dj_rows(data, phase)
    out = json.load(open(jpath))
    meta = [json.loads(l) for l in open(os.path.join(data, f"variants_{phase}.jsonl"))]
    meta = [m for m in meta if "name" in m and m["name"] in rows]
    acc = {}

    def add(key, hit, d):
        n, k, _ = acc.get(key, (0, 0, d))
        acc[key] = (n + 1, k + int(bool(hit)), d)

    for m in meta:
        r = rows[m["name"]]
        H = dj_hard(r)
        hard = (H is None) or len(H) > 0
        if m["cls"] == "c6_isomer":
            a, b = m["info"]["elements"].split("/")
            grp = "same_donor_element" if a == b else "different_donor_element"
            add(f"posthoc.c6_isomer.{grp}.isomer", r.get("ccdc_isomer_realized") is not True,
                f"c6 swap of two {grp.replace('_', ' ')}s: ccdc_isomer_realized False")
            if not hard:
                add(f"posthoc.c6_isomer.{grp}.isomer_nohard", r.get("ccdc_isomer_realized") is not True,
                    f"c6 swap of two {grp.replace('_', ' ')}s, no hard finding: ccdc_isomer_realized False")
        elif m["cls"] == "c3_short":
            bt = "-".join(sorted(m["info"]["elements"].split("-")))
            grp = bt if bt in ("C-C", "C-N", "C-O") else "other"
            add(f"posthoc.c3_short.{m['mag']}.{grp}.hard", hard, f"c3 {m['mag']} on a {grp} bond: any hard finding")
        elif m["cls"] == "c5_angle":
            br = m["info"].get("branch", "heavy")
            add(f"posthoc.c5_angle.{m['mag']}.{br}.hard", hard, f"c5 {m['mag']} deg, branch {br}: any hard finding")
        elif m["cls"] == "c4_pyr":
            add(f"posthoc.c4_pyr.{m['mag']}.{m['info']['element']}.hard", hard,
                f"c4 {m['mag']} at an sp2 {m['info']['element']}: any hard finding")
    for key, (n, k, d) in sorted(acc.items()):
        lo, hi = dj_wilson(k, n)
        out[key + ".n"] = {"value": n, "def": "denominator: " + d}
        out[key + ".rate"] = {"value": round(k / n, 4) if n else None, "def": "rate: " + d}
        out[key + ".ci95"] = {"value": [lo, hi], "def": "95 % Wilson interval: " + d}
        print(f"{key:55s} {k}/{n} = {100 * k / max(1, n):.1f} % [{100 * lo:.1f}, {100 * hi:.1f}]")
    if len(sys.argv) > 4 and os.path.exists(sys.argv[4]):
        for key, v in json.load(open(sys.argv[4])).items():
            out["posthoc." + key] = v
    json.dump(out, open(jpath, "w"), indent=1)


if __name__ == "__main__":
    main()

#!/usr/bin/env python3
"""select_clean.py DATA PHASE N_KEEP -- the sample rule of PLAN.md applied to the control reading.

A drawn crystal (eligible candidate, untouched copy <RC>__c0_control read by the eye) is CLEAN when
  * the eye returned a row with one frame and no battery failure,
  * the frame carries no hard finding (fv_frame_types[0] == [] and n_hard_frames == 0),
  * ccdc_isomer_realized is True.
Clean crystals are kept in draw order until N_KEEP are kept.  Writes DATA/kept.txt,
DATA/poly_kept.json ({refcode: poly_ccdc}), DATA/floor_PHASE.jsonl (per drawn crystal: clean or the
reason) and prints the aggregate floor (no refcodes).
"""
import glob
import json
import os
import sys
from collections import Counter


def dj_rows(data, phase):
    rows = {}
    for f in sorted(glob.glob(os.path.join(data, f"rows_{phase}", "*.json"))):
        for r in json.load(open(f)):
            rows[r.get("refcode")] = r
    return rows


def dj_control_state(r):
    if r is None:
        return "no_row"
    if r.get("status"):
        return f"status_{r.get('status')}"
    if r.get("n_frames") != 1 or (r.get("battery_failed_frames") or 0) > 0:
        return "battery_or_frames"
    # eye.py writes fv_frame_types = None when no frame carries a hard type (battery failures are
    # counted in battery_failed_frames, checked separately); an inner None = battery failed on the frame
    ft = r.get("fv_frame_types") or [[]]
    hard = (ft[0] is None) or len(ft[0]) > 0 or (r.get("n_hard_frames") or 0) > 0
    iso = r.get("ccdc_isomer_realized")
    if hard and iso is not True:
        return "hard+isomer"
    if hard:
        return "hard"
    if iso is not True:
        return f"isomer_{iso}"
    return "clean"


def main():
    data, phase, n_keep = sys.argv[1], sys.argv[2], int(sys.argv[3])
    rows = dj_rows(data, phase)
    elig = [json.loads(l)["rc"] for l in open(os.path.join(data, "candidates.jsonl")) if json.loads(l)["ok"]]
    read = [rc for rc in elig if f"{rc}__c0_control" in rows]
    kept, states, types = [], Counter(), Counter()
    with open(os.path.join(data, f"floor_{phase}.jsonl"), "w") as fh:
        for rc in read:
            r = rows[f"{rc}__c0_control"]
            s = dj_control_state(r)
            fh.write(json.dumps({"rc": rc, "state": s, "types": (r.get("fv_frame_types") or [[]])[0],
                                 "iso": r.get("ccdc_isomer_realized"), "poly": r.get("poly_ccdc"),
                                 "kept": s == "clean" and len(kept) < n_keep}) + "\n")
            if len(kept) >= n_keep:
                continue
            states[s] += 1
            for t in (r.get("fv_frame_types") or [[]])[0] or []:
                types[t] += 1
            if s == "clean":
                kept.append(rc)
    open(os.path.join(data, "kept.txt"), "w").write("\n".join(kept) + "\n")
    json.dump({rc: rows[f"{rc}__c0_control"].get("poly_ccdc") for rc in kept},
              open(os.path.join(data, "poly_kept.json"), "w"), indent=0)
    n_drawn = sum(states.values())
    print(json.dumps({"eligible_read": len(read), "drawn_until_quota": n_drawn, "kept": len(kept),
                      "states": dict(states), "hard_types_on_drawn": dict(types.most_common()),
                      "flag_rate_drawn": round(1 - len(kept) / max(1, n_drawn), 4),
                      "hard_rate_drawn": round(sum(v for k, v in states.items() if k.startswith("hard")) / max(1, n_drawn), 4)},
                     indent=1))


if __name__ == "__main__":
    main()

"""Check the top-k fingerprint hooks of draft data/si_analyses.py on a sample before a full run.

Usage: python topk_hook_check.py ROWS.json PKG_DIR EYEVER.json BATCH.txt N
For the first N read systems (refcode order) with a determinable crystal-isomer reading, runs the analysis' own
worker (_topk_init/_topk_one) and compares 'crystal isomer on any frame' with the reading's ccdc_isomer_realized
(which counts only topologically valid frames, so 'hook True, reading False' can be genuine).
"""
import json
import os
import sys
from collections import Counter

sys.path.insert(0, os.path.expanduser("~/draft_SMILES2xyz/data"))
import si_analyses as SA  # noqa: E402


def check_hooks():
    rows_f, pkg, ever, batch, n = sys.argv[1:6]
    E = json.load(open(ever))
    env = {k: str(v) for k, v in list(E.items()) + list((E.get("eye_switches") or {}).items())
           if isinstance(v, (str, int)) and (k.startswith("DELFIN_") or k.startswith("EYE_"))}
    SA._topk_init(env)
    smi = {}
    for l in open(batch):
        if ";" in l:
            r, s = l.split(";", 1)
            smi.setdefault(r.strip(), s.strip())
    rows = sorted((r for r in json.load(open(rows_f)) if r.get("ccdc_isomer_realized") is not None),
                  key=lambda r: r["refcode"])[: int(n)]
    c = Counter()
    for r in rows:
        rc = r["refcode"]
        _, d = SA._topk_one((rc, os.path.join(pkg, rc + "_ON.xyz"), os.path.join(pkg, rc + "_CCDC.xyz"), smi.get(rc)))
        c[(bool(d.get("cc_ok")), bool(d.get("match")), bool(r["ccdc_isomer_realized"]))] += 1
    print("(cc_ok, hook_any_frame, reading_valid_frame):", dict(c))


if __name__ == "__main__":
    check_hooks()

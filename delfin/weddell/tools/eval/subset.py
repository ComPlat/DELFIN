#!/usr/bin/env python3
"""subset.py -- drop the systems listed in an id file from a probe jsonl (key rid) or an eye rows json (key
refcode); used for the held-out 5226 of pool_6000 (minus dev300 and bench, landing rule point 5, 28.10.2026).

    python subset.py EXCLUDE_IDS IN OUT
"""
import json
import sys


def main(a):
    ex = {ln.strip() for ln in open(a[1]) if ln.strip()}
    src, dst = a[2], a[3]
    if src.endswith(".jsonl"):
        keep = [ln for ln in open(src) if json.loads(ln)["rid"] not in ex]
        open(dst, "w").writelines(keep)
    else:
        keep = [r for r in json.load(open(src)) if r["refcode"] not in ex]
        json.dump(keep, open(dst, "w"))
    print(f"{src}: kept {len(keep)}")


if __name__ == "__main__":
    main(sys.argv)

#!/usr/bin/env python3
"""lost_sys.py -- which systems lose / gain a valid frame and the crystal isomer between two revalidated arms
(refcodes + frame counts only, no crystal values).   python lost_sys.py REF=rows_RVF_a.json ARM=rows_RVF_b.json"""
import json
import sys


def main(argv):
    (la, pa), (lb, pb) = (a.split("=", 1) for a in argv[1:3])
    a = {r["refcode"]: r for r in json.load(open(pa))}
    b = {r["refcode"]: r for r in json.load(open(pb))}
    common = sorted(set(a) & set(b))

    def show(tag, key, neg):
        for rid in common:
            va = bool(a[rid].get(key)) != neg
            vb = bool(b[rid].get(key)) != neg
            if va != vb:
                d = "lost" if va else "gained"
                print(f"{tag} {d}: {rid}  frames {a[rid].get('n_frames')}->{b[rid].get('n_frames')}  "
                      f"hard {a[rid].get('n_hard_frames')}->{b[rid].get('n_hard_frames')}  "
                      f"isomers {a[rid].get('n_isomers_realized_distinct')}->{b[rid].get('n_isomers_realized_distinct')}")

    print(f"{la} -> {lb}, {len(common)} systems")
    show("valid", "ALARM_no_valid", True)
    show("crystal_isomer", "ccdc_isomer_realized", False)


if __name__ == "__main__":
    main(sys.argv)

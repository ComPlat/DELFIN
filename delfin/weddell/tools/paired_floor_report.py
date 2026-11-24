"""paired_floor_report.py -- aggregate a paired_floor.jsonl (crystal floor of the eye).

Usage: python paired_floor_report.py <floor.jsonl> [<floor2.jsonl>]
Prints per file: n, n_hard>0, mapped fractions, hard_types by crystal count, per_detector by crystal
count, top offenders.  Two files -> side-by-side (e.g. metal floor 10.09 vs organic floor 17.09).
"""
import json
import sys
from collections import Counter


def _pfr_load(path):
    rows = []
    with open(path) as fh:
        for line in fh:
            line = line.strip()
            if line:
                rows.append(json.loads(line))
    return rows


def _pfr_report(path, top=25):
    rows = _pfr_load(path)
    n = len(rows)
    hard = [r for r in rows if r.get("n_hard", 0) > 0]
    ht = Counter()
    st = Counter()
    pd = Counter()
    for r in rows:
        for k in (r.get("hard_types") or {}):
            ht[k] += 1
        for k in (r.get("soft_types") or {}):
            st[k] += 1
        for k in (r.get("per_detector") or {}):
            pd[k] += 1
    idm = sum(1 for r in rows if r.get("identity_mappable"))
    fdm = sum(1 for r in rows if r.get("fidelity_mappable"))
    hh = sum(1 for r in rows if r.get("hh"))
    print(f"== {path}")
    print(f"n={n}  n_hard>0={len(hard)} ({100.0*len(hard)/max(1,n):.1f} %)  identity_mappable={idm} ({100.0*idm/max(1,n):.1f} %)  fidelity_mappable={fdm} ({100.0*fdm/max(1,n):.1f} %)  hh-listen={hh}")
    print("-- hard_types (crystals with >=1 finding):")
    for k, v in ht.most_common(top):
        print(f"   {v:5d}  {100.0*v/max(1,n):5.2f} %  {k}")
    print("-- soft_types:")
    for k, v in st.most_common(top):
        print(f"   {v:5d}  {100.0*v/max(1,n):5.2f} %  {k}")
    print("-- per_detector:")
    for k, v in pd.most_common(top):
        print(f"   {v:5d}  {100.0*v/max(1,n):5.2f} %  {k}")
    worst = sorted(hard, key=lambda r: -r.get("n_hard", 0))[:12]
    print("-- worst crystals (rc n_hard hard_types):")
    for r in worst:
        print(f"   {r['rc']:8s} {r.get('n_hard',0):3d} {json.dumps(r.get('hard_types'))[:150]}")
    return rows


def _pfr_main():
    for p in sys.argv[1:]:
        _pfr_report(p)
        print()


if __name__ == "__main__":
    _pfr_main()

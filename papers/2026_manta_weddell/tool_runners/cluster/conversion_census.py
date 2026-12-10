#!/usr/bin/env python
"""Conversion census: how many systems of a list convert to Architector / molSimplify input.

    conversion_census.py SPECS.jsonl LIST.txt OUT_PREFIX [--compare OTHER_SPECS.jsonl]
                         [--features heldout_features.tsv] [--workers 8]

For every refcode of LIST (REFCODE;SMILES) the spec is fed to bench_convert.bench_to_architector
and bench_to_molsimplify (the exact functions bench_worker.py calls; bench_arch env).
Writes OUT_PREFIX.csv (one row per system) and OUT_PREFIX.txt (summary: categories overall and
by row / topo from --features).  With --compare the spec of a second converter is compared per
system: both ok and identical (metal, ox, cn, ligand multiset of (smiles, coordList, charge)),
both ok but different (fields named), or only one ok.
"""
import argparse
import collections
import csv
import json
import os
import sys
from concurrent.futures import ProcessPoolExecutor

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

_CENSUS_SPECS = {}


def census_load_specs(path):
    global _CENSUS_SPECS
    _CENSUS_SPECS = {}
    for l in open(path):
        r = json.loads(l)
        _CENSUS_SPECS[r["refcode"]] = r


def census_spec_fail(rec):
    if rec is None:
        return "no_spec"
    if rec.get("status") != "ok":
        return "not_expressible:" + (rec.get("bail") or rec.get("status")).split(" ")[0]
    return None


def census_convert_one(ref):
    from rdkit import RDLogger
    RDLogger.DisableLog("rdApp.*")
    import bench_convert as bc
    rec = _CENSUS_SPECS.get(ref)
    sf = census_spec_fail(rec)
    if sf:
        return ref, sf, sf, 0
    try:
        _, ae = bc.bench_to_architector(rec)
    except Exception as e:  # noqa: BLE001
        ae = "exception:" + type(e).__name__
    try:
        mi, me = bc.bench_to_molsimplify(rec)
    except Exception as e:  # noqa: BLE001
        mi, me = None, "exception:" + type(e).__name__
    return ref, ae or "ok", me or "ok", len(mi) if mi else 0


def census_lig_key(rec):
    return sorted((l["smiles"], tuple(l["coordList"]), l["charge"]) for l in rec["ligands"])


def census_compare_specs(a, b):
    if a is None or b is None:
        return "missing"
    oa, ob = a.get("status") == "ok", b.get("status") == "ok"
    if oa and not ob:
        return "only_this_ok(other:%s)" % (b.get("bail") or b.get("status")).split(":")[0]
    if ob and not oa:
        return "only_other_ok(this:%s)" % a.get("bail", a.get("status"))
    if not oa and not ob:
        return "both_fail"
    diff = [k for k in ("metal", "metal_ox", "cn") if a.get(k) != b.get(k)]
    if census_lig_key(a) != census_lig_key(b):
        diff.append("ligands")
    return "identical" if not diff else "differ:" + "+".join(diff)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("specs")
    ap.add_argument("list")
    ap.add_argument("out")
    ap.add_argument("--compare", default=None)
    ap.add_argument("--features", default=None)
    ap.add_argument("--workers", type=int, default=8)
    a = ap.parse_args()
    refs = [l.split(";", 1)[0].strip() for l in open(a.list) if l.strip()]
    with ProcessPoolExecutor(max_workers=a.workers, initializer=census_load_specs,
                             initargs=(a.specs,)) as ex:
        res = list(ex.map(census_convert_one, refs, chunksize=16))
    census_load_specs(a.specs)
    other = {}
    if a.compare:
        for l in open(a.compare):
            r = json.loads(l)
            other[r["refcode"]] = r
    feat = {}
    if a.features:
        for r in csv.DictReader(open(a.features), delimiter="\t"):
            feat[r["refcode"]] = r
    rows = []
    for ref, ae, me, ng in res:
        rec = _CENSUS_SPECS.get(ref) or {}
        cmpv = census_compare_specs(rec or None, other.get(ref)) if a.compare else ""
        f = feat.get(ref, {})
        rows.append({"refcode": ref, "metal": rec.get("metal", ""), "cn": rec.get("cn", ""),
                     "metal_ox": rec.get("metal_ox", ""), "architector": ae, "molsimplify": me,
                     "ms_geometries": ng, "hapto": rec.get("hapto", ""),
                     "compare_other": cmpv, "row": f.get("row", ""), "topo": f.get("topo", ""),
                     "cn_graph": f.get("cn", ""), "max_dent_graph": f.get("max_dent", "")})
    with open(a.out + ".csv", "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)
    L = ["specs %s  list %s  n=%d" % (a.specs, a.list, len(rows))]
    for tool in ("architector", "molsimplify"):
        c = collections.Counter(r[tool] for r in rows)
        nne = sum(v for k, v in c.items() if k.startswith("not_expressible:"))
        L.append("%s: ok %d (%.1f %% of all, %.1f %% of the %d expressible); not expressible "
                 "in the tool's input %d; tool refuses the input %d"
                 % (tool, c["ok"], 100.0 * c["ok"] / len(rows),
                    100.0 * c["ok"] / max(1, len(rows) - nne), len(rows) - nne, nne,
                    len(rows) - nne - c["ok"]))
        for k, v in c.most_common():
            if k != "ok":
                L.append("    %-45s %6d" % (k, v))
    if a.compare:
        c = collections.Counter(r["compare_other"] for r in rows)
        L.append("spec comparison with %s:" % a.compare)
        for k, v in c.most_common():
            L.append("    %-45s %6d" % (k, v))
    if feat:
        for dim in ("row", "topo", "cn_graph", "max_dent_graph"):
            L.append("by %s: n / Architector ok / molSimplify ok" % dim)
            g = collections.defaultdict(list)
            for r in rows:
                g[r[dim]].append(r)
            for k in sorted(g, key=lambda s: (len(s), s)):
                v = g[k]
                L.append("    %-12s %6d %6d %6d" % (
                    k, len(v), sum(r["architector"] == "ok" for r in v),
                    sum(r["molsimplify"] == "ok" for r in v)))
    open(a.out + ".txt", "w").write("\n".join(L) + "\n")
    print("\n".join(L))


if __name__ == "__main__":
    main()

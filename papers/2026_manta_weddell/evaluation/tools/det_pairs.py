#!/usr/bin/env python3
"""Byte-level determinism of two runs of one generator, with ONE definition for every tool.

    det_pairs.py --out OUT.json [--rows ROWS.json] [--manta-pairs LA:LB,...]

Read-only on the archives.  Frame parsing is the cluster tool's own (compare_bench_archives.cba_frames,
justus_batch/RUN_2026_10/tools), so labels/energies/coordinates are read the same way as on the
cluster.  The cluster verdict IDENTICAL is: xyz files byte-identical, OR both arms without a file
and the same status (which counts two time-outs as identical).  Here the two cases are split and
censored systems are taken out of the denominator.  Per system (systems the tool cannot express
at all are excluded):

  IDENT_BUILT     both arms produced a file and the files are byte-identical
  IDENT_FAIL      both arms produced no file and report the same failure (same status string)
  CENS_BOTH       both arms censored (time limit / killed for memory), no file in either
  CENS_ONE        exactly one arm censored (time limit / memory kill); not a determinism reading
  ND_KNOWN        (MANTA only) different and on the documented list of non-deterministic systems
  DIFF_STATUS     one arm built, the other failed without being censored
  DIFF_FAILMSG    both failed (not censored) but with different failure statuses
  DIFF_NFRAMES    both built, different number of frames
  DIFF_LABELS     both built, same number of frames, different label multiset
  DIFF_ORDER      both built, same label multiset, different order
  DIFF_ATOMS      same labels in order, different element lists
  DIFF_GEOM       same labels and atoms in order, coordinates differ by > 1e-4 A
  DIFF_TOL        same labels and atoms, coordinates within 1e-4 A (and energies within 1e-5)
  COORD_ONLY      bytes differ, but labels, elements and parsed coordinates are all equal

Comparable systems = all minus CENS_* .  Identical share = (IDENT_BUILT + IDENT_FAIL) / comparable.
"""
import argparse
import json
import os
import sys
from collections import Counter

sys.path.insert(0, os.path.expanduser("~/agent_workspace/justus_batch/RUN_2026_10/tools"))
from compare_bench_archives import cba_frames  # noqa: E402
sys.path.insert(0, os.path.expanduser("~/agent_workspace/MANTA2/weddell/detectors"))
import numpy as np  # noqa: E402
from find_determinism import kabsch_rmsd  # noqa: E402

RET = os.path.expanduser("~/agent_workspace/justus_returned/runs_2026_10")
RES = os.path.expanduser("~/agent_workspace/MANTA2/results")
MANTA_ND_KNOWN = {"TMC125903", "TMC142191", "TMC162413", "TMC156682", "TMC178431"}


def comp_arch(tool, run):
    return os.path.join(RET, "%s_%s" % (tool, run), "collected", "%s_%s" % (tool, run),
                        "archive_%s_%s" % (tool, run))


def censored(status):
    s = str(status or "")
    # 'oom' = loop.py's per-build memory limit (LOOP_PER_BUILD_MEM_GB), censored like a time limit
    return s.startswith("timeout") or s.startswith("crash(rc=-9)") or s == "oom"


def pair_verdict(xa, xb, sa, sb, ref, nd_known):
    ea, eb = os.path.exists(xa), os.path.exists(xb)
    ca, cb = censored(sa), censored(sb)
    row = {}
    if ea and eb and open(xa, "rb").read() == open(xb, "rb").read():
        return "IDENT_BUILT", row
    if not ea and not eb and sa == sb and not ca:
        return "IDENT_FAIL", row
    if ca and cb and not ea and not eb:
        return "CENS_BOTH", row
    if ca or cb:
        return "CENS_ONE", row
    if ref in nd_known:
        return "ND_KNOWN", row
    if ea != eb:
        return "DIFF_STATUS", row
    if not ea:
        return "DIFF_FAILMSG", row
    fa, fb = cba_frames(xa), cba_frames(xb)
    row["frames_a"], row["frames_b"] = len(fa), len(fb)
    if len(fa) != len(fb):
        return "DIFF_NFRAMES", row
    la, lb = [f[0] for f in fa], [f[0] for f in fb]
    if sorted(la) != sorted(lb):
        return "DIFF_LABELS", row
    if la != lb:
        return "DIFF_ORDER", row
    if any(p[2] != q[2] for p, q in zip(fa, fb)):
        return "DIFF_ATOMS", row
    dx = de = 0.0
    for p, q in zip(fa, fb):
        dx = max([dx] + [abs(u - w) for s, t in zip(p[3], q[3]) for u, w in zip(s, t)])
        if p[1] is not None and q[1] is not None:
            de = max(de, abs(p[1] - q[1]))
    row["max_dx_A"], row["max_dE"] = round(dx, 6), round(de, 8)
    row["max_kabsch_rmsd_A"] = round(max(kabsch_rmsd(np.array(p[3]), np.array(q[3]))
                                         for p, q in zip(fa, fb)), 6)
    if dx == 0.0 and de == 0.0:
        return "COORD_ONLY", row
    return ("DIFF_TOL" if dx <= 1e-4 and de <= 1e-5 else "DIFF_GEOM"), row


def competitor_pair(tool):
    a, b = comp_arch(tool, "s1"), comp_arch(tool, "rep4000")
    refs = sorted(f[:-5] for f in os.listdir(os.path.join(b, "_meta")) if f.endswith(".json"))
    rows = []
    for r in refs:
        ma = json.load(open(os.path.join(a, "_meta", r + ".json")))
        mb = json.load(open(os.path.join(b, "_meta", r + ".json")))
        if "not_expressible" in (ma.get("class"), mb.get("class")):
            rows.append({"refcode": r, "cls": "NOT_EXPRESSIBLE"})
            continue
        cls, extra = pair_verdict(os.path.join(a, r + ".xyz"), os.path.join(b, r + ".xyz"),
                                  ma["status"], mb["status"], r, set())
        rows.append(dict(refcode=r, cls=cls, status_a=ma["status"], status_b=mb["status"],
                         n_a=ma.get("n_frames"), n_b=mb.get("n_frames"),
                         rss_a=ma.get("rss_gb"), rss_b=mb.get("rss_gb"),
                         wall_a=ma.get("wall_total_s"), wall_b=mb.get("wall_total_s"), **extra))
    return {"a": a, "b": b}, rows


def read_ids(path):
    """One id per line; no file means no restriction (None)."""
    if not path:
        return None
    return {ln.strip() for ln in open(path) if ln.strip()}


def manta_pair(la, lb, ids=None):
    a, b = os.path.join(RES, "archive_" + la), os.path.join(RES, "archive_" + lb)
    sa = json.load(open(os.path.join(RES, "build_%s.json" % la)))
    sb = json.load(open(os.path.join(RES, "build_%s.json" % lb)))
    rows = []
    for r in sorted((set(sa) | set(sb)) if ids is None else ids):
        if r not in sa or r not in sb:
            rows.append({"refcode": r, "cls": "MISSING"})
            continue
        cls, extra = pair_verdict(os.path.join(a, r + ".xyz"), os.path.join(b, r + ".xyz"),
                                  sa[r], sb[r], r, MANTA_ND_KNOWN)
        rows.append(dict(refcode=r, cls=cls, status_a=sa[r], status_b=sb[r], **extra))
    return {"a": a, "b": b}, rows


def local_pair(da, db, ids=None):
    """Server-run competitor arms (KONKURRENZ_*/runner/out/<L>): archive_<L>/, build_<L>.json, status 'not_expressible'."""
    la, lb = os.path.basename(da.rstrip("/")), os.path.basename(db.rstrip("/"))
    a, b = os.path.join(da, "archive_" + la), os.path.join(db, "archive_" + lb)
    sa = json.load(open(os.path.join(da, "build_%s.json" % la)))
    sb = json.load(open(os.path.join(db, "build_%s.json" % lb)))
    rows = []
    for r in sorted((set(sa) | set(sb)) if ids is None else ids):
        if r not in sa or r not in sb:
            rows.append({"refcode": r, "cls": "MISSING"})
            continue
        if "not_expressible" in (sa[r], sb[r]):
            rows.append({"refcode": r, "cls": "NOT_EXPRESSIBLE"})
            continue
        cls, extra = pair_verdict(os.path.join(a, r + ".xyz"), os.path.join(b, r + ".xyz"),
                                  sa[r], sb[r], r, set())
        rows.append(dict(refcode=r, cls=cls, status_a=sa[r], status_b=sb[r], **extra))
    return {"a": a, "b": b}, rows


def summarise(rows):
    c = Counter(r["cls"] for r in rows)
    excl = c.get("NOT_EXPRESSIBLE", 0) + c.get("MISSING", 0)
    n = len(rows) - excl
    cens = c.get("CENS_BOTH", 0) + c.get("CENS_ONE", 0)
    comp = n - cens
    ident = c.get("IDENT_BUILT", 0) + c.get("IDENT_FAIL", 0)
    live = [r for r in rows if r["cls"] not in ("NOT_EXPRESSIBLE", "MISSING")]
    built_both = sum(1 for r in live if str(r["status_a"]) == "ok" and str(r["status_b"]) == "ok")
    status_pairs = Counter("%s|%s" % (str(r["status_a"]).split(":")[0],
                                      str(r["status_b"]).split(":")[0])
                           for r in live if r["cls"] not in ("IDENT_BUILT", "IDENT_FAIL"))
    geom = sorted(r["max_dx_A"] for r in rows if r["cls"] == "DIFF_GEOM")
    rmsd = sorted(r["max_kabsch_rmsd_A"] for r in rows if r["cls"] == "DIFF_GEOM")
    nonident = sorted(r["refcode"] for r in live
                      if r["cls"] not in ("IDENT_BUILT", "IDENT_FAIL", "CENS_BOTH"))
    return {"counts": dict(sorted(c.items())), "n_systems": n, "n_excluded": excl,
            "n_censored": cens, "n_comparable": comp, "n_identical": ident,
            "identical_share_comparable": round(ident / comp, 4) if comp else None,
            "n_built_both": built_both, "n_built_both_identical": c.get("IDENT_BUILT", 0),
            "status_pairs_of_nonidentical": dict(sorted(status_pairs.items())),
            "diff_geom_n": len(geom),
            "diff_geom_max_dx_median_A": geom[len(geom) // 2] if geom else None,
            "diff_geom_max_dx_min_A": geom[0] if geom else None,
            "diff_geom_kabsch_rmsd_median_A": rmsd[len(rmsd) // 2] if rmsd else None,
            "diff_geom_kabsch_rmsd_lt_0p01_A": sum(1 for v in rmsd if v < 0.01),
            "diff_geom_kabsch_rmsd_ge_0p1_A": sum(1 for v in rmsd if v >= 0.1),
            "nonidentical_refcodes": nonident if len(nonident) <= 60 else None}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", required=True)
    ap.add_argument("--rows", default=None, help="write per-system rows (no coordinates)")
    ap.add_argument("--manta-pairs", default="manta_pilot_srvA:manta_pilot_srvB,null6k_a:null6k_b",
                    help="MANTA build labels LA:LB,... (results/archive_<L>, results/build_<L>.json)")
    ap.add_argument("--local-pairs", default="",
                    help="server-run competitor arms NAME=DIR_A:DIR_B,... (DIR = KONKURRENZ_*/runner/out/<L>)")
    ap.add_argument("--only-local", action="store_true", help="skip the cluster competitors and MANTA pairs")
    ap.add_argument("--no-competitors", action="store_true", help="skip the cluster competitors only (MANTA and local pairs run)")
    ap.add_argument("--ids", default=None,
                    help="restrict the MANTA and local pairs to the ids in FILE (one per line); a single pair "
                         "can carry its own list as LA:LB@FILE (MANTA) or NAME=DIR_A:DIR_B@FILE (local)")
    a = ap.parse_args()
    pairs, allrows = {}, {}

    def split_ids(spec):
        if "@" in spec:
            spec, f = spec.split("@", 1)
            return spec, f
        return spec, a.ids

    def add_ids(src, f):
        return dict(src, ids_file=os.path.abspath(f)) if f else src

    for spec in filter(None, a.local_pairs.split(",")):
        spec, idf = split_ids(spec)
        name, dirs = spec.split("=")
        src, rows = local_pair(*dirs.split(":"), ids=read_ids(idf))
        pairs[name] = dict(add_ids(src, idf), **summarise(rows))
        allrows[name] = rows
    if a.only_local:
        a.manta_pairs = ""
    for tool in (() if (a.only_local or a.no_competitors) else ("mace", "architector", "molsimplify")):  # molsimplify_rep4000 returned 09.10.
        if os.path.isdir(os.path.join(comp_arch(tool, "rep4000"), "_meta")):
            src, rows = competitor_pair(tool)
            pairs[tool + "_s1_vs_rep4000"] = dict(src, **summarise(rows))
            allrows[tool] = rows
    for spec in filter(None, a.manta_pairs.split(",")):
        spec, idf = split_ids(spec)
        la, lb = spec.split(":")
        src, rows = manta_pair(la, lb, ids=read_ids(idf))
        name = "manta_%s_vs_%s" % (la, lb)
        if name in pairs and idf:
            name += "@" + os.path.splitext(os.path.basename(idf))[0]
        pairs[name] = dict(add_ids(src, idf), **summarise(rows))
        allrows[("manta_" + la) if ("manta_" + la) not in allrows else name] = rows
    doc = {"definition": __doc__.strip().splitlines()[2:], "pairs": pairs}
    json.dump(doc, open(a.out, "w"), indent=1)
    if a.rows:
        json.dump(allrows, open(a.rows, "w"), indent=0)
    for k, v in pairs.items():
        print(k, json.dumps(v["counts"]), "comparable", v["n_comparable"], "identical",
              v["n_identical"], v["identical_share_comparable"])


if __name__ == "__main__":
    main()

#!/usr/bin/env python
"""Summarise a competitor archive: success, frames, wall time, failure classes, and whether each
frame has the composition of the input SMILES (a frame with the wrong formula cannot be graph-
mapped by the eye; counted separately, not dropped).

    bench_check.py ARCHIVE_DIR [ARCHIVE_DIR ...] [--specs decomp_pool6000.jsonl]
"""
import argparse
import collections
import json
import os
import statistics


def bench_expected_formula(smiles):
    from rdkit import Chem
    m = Chem.MolFromSmiles(smiles, sanitize=False)
    m.UpdatePropertyCache(strict=False)
    c = collections.Counter()
    for a in m.GetAtoms():
        c[a.GetSymbol()] += 1
        c["H"] += a.GetTotalNumHs()
    return c


def bench_frames(path):
    ln = open(path).read().splitlines()
    i, out = 0, []
    while i < len(ln):
        if not ln[i].strip():
            i += 1
            continue
        n = int(ln[i].split()[0])
        out.append(collections.Counter(l.split()[0] for l in ln[i + 2:i + 2 + n]))
        i += 2 + n
    return out


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("archives", nargs="+")
    ap.add_argument("--specs", default=os.path.join(os.path.dirname(os.path.abspath(__file__)),
                                                    "decomp_pool6000.jsonl"))
    a = ap.parse_args()
    smi = {json.loads(l)["refcode"]: json.loads(l)["smiles"] for l in open(a.specs)}
    for arch in a.archives:
        metas = [json.load(open(os.path.join(arch, "_meta", f)))
                 for f in sorted(os.listdir(os.path.join(arch, "_meta")))]
        st = collections.Counter(m["status"].split(":")[0] if not m["status"].startswith("convert")
                                 else ":".join(m["status"].split(":")[:2]) for m in metas)
        ok = [m for m in metas if m["n_frames"] > 0]
        walls = [m.get("wall_total_s", m.get("wall_s", 0)) for m in metas]
        fr_ok = fr_bad = 0
        bad_sys = []
        for m in ok:
            exp = bench_expected_formula(smi[m["refcode"]])
            fs = bench_frames(os.path.join(arch, m["refcode"] + ".xyz"))
            nb = sum(1 for f in fs if f != exp)
            fr_bad += nb
            fr_ok += len(fs) - nb
            if nb:
                d = {k: fs[0].get(k, 0) - exp.get(k, 0) for k in set(fs[0]) | set(exp)
                     if fs[0].get(k, 0) != exp.get(k, 0)}
                bad_sys.append((m["refcode"], nb, len(fs), d))
        print("==", arch)
        print("  systems %d | with frames %d (%.0f %%)" % (len(metas), len(ok),
                                                          100.0 * len(ok) / max(1, len(metas))))
        print("  status:", dict(st.most_common()))
        if ok:
            nf = [m["n_frames"] for m in ok]
            print("  frames/system (successful): mean %.1f median %s min %d max %d"
                  % (statistics.mean(nf), statistics.median(nf), min(nf), max(nf)))
        print("  wall/system: mean %.0f s median %.0f s max %.0f s (all systems)"
              % (statistics.mean(walls), statistics.median(walls), max(walls)))
        print("  frames with SMILES composition: %d ok, %d wrong" % (fr_ok, fr_bad))
        for b in bad_sys:
            print("    composition mismatch %s: %d/%d frames, first frame delta %s" % b)

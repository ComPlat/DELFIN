#!/usr/bin/env python3
"""seed_reuse.py -- re-use xTB units of an EARLIER run (Stufe 2, server, 12.-15.10.2026) in a prepared Ebene-C RD,
only where the unit is provably the same computation.

    seed_reuse.py --new RD --old OLD_RD [--dry-run]

A unit (id, frame, uhf) of RD/shards/shard_NNNN.txt is copied (JSON + .out.gz, bytes unchanged) into
RD/res/shard_NNNN/units/<id>/ only if ALL hold:
  * OLD_RD has a FINAL unit JSON for (id, frame, uhf) (res/shard_*/units/<id>/f<k>_u<u>.json, "final": true);
  * the start frame is the same: units_index coord_sha of (id, frame) equal in both RDs, and charge equal;
  * the program and protocol are the same: run_meta threads, timeout_s and protocol equal; xtb sha256 equal
    (provenance_server.json), the same archive folder (realpath) and the same tool name.
server/local_shard.sh then skips these units (xtb_unit.unit_is_final) and packs them into the shard tar like
freshly computed ones.  Every decision is written to RD/reuse_units.tsv (id frame uhf decision reason sha256 of the
copied JSON) and RD/reuse_summary.json; nothing in OLD_RD is touched.  Standard library only.
"""
import argparse
import collections
import csv
import glob
import hashlib
import json
import os
import shutil
import sys


def sha(p):
    h = hashlib.sha256()
    with open(p, "rb") as fh:
        for b in iter(lambda: fh.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


def units_index(rd):
    with open(os.path.join(rd, "units_index.tsv")) as fh:
        return {(r["id"], int(r["frame"])): r for r in csv.DictReader(fh, delimiter="\t")}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--new", required=True)
    ap.add_argument("--old", required=True)
    ap.add_argument("--dry-run", action="store_true")
    a = ap.parse_args()
    out_tsv = os.path.join(a.new, "reuse_units.tsv")
    if os.path.exists(out_tsv):
        sys.exit("%s exists -- seeding runs once" % out_tsv)
    mn, mo = json.load(open(os.path.join(a.new, "run_meta.json"))), json.load(open(os.path.join(a.old, "run_meta.json")))
    pn = json.load(open(os.path.join(a.new, "provenance_server.json")))
    po = json.load(open(os.path.join(a.old, "provenance_server.json")))
    checks = {
        "threads": mn.get("threads") == mo.get("threads"),
        "timeout_s": float(mn.get("timeout_s")) == float(mo.get("timeout_s")),
        "protocol": mn.get("protocol") == mo.get("protocol"),
        "tool": mn.get("tool") == mo.get("tool"),
        "archive_realpath": os.path.realpath(mn.get("archive", "")) == os.path.realpath(mo.get("archive", "")),
        "xtb_sha256": pn.get("xtb_sha256") == po.get("xtb_sha256"),
        "xtb_lock_sha256": pn.get("xtb_explicit_lock_sha256") == po.get("xtb_explicit_lock_sha256"),
    }
    if not all(checks.values()):
        sys.exit("protocol differs -- nothing re-used: %s" % json.dumps(checks))
    ui_n, ui_o = units_index(a.new), units_index(a.old)
    old_units = {}
    for p in glob.glob(os.path.join(a.old, "res", "shard_*", "units", "*", "f*_u*.json")):
        rid = os.path.basename(os.path.dirname(p))
        k, u = os.path.basename(p)[1:-5].split("_u")
        old_units[(rid, int(k), int(u))] = p
    c = collections.Counter()
    rows = []
    for sh in sorted(glob.glob(os.path.join(a.new, "shards", "shard_*.txt"))):
        n = os.path.basename(sh)[6:-4]
        with open(sh) as fh:
            for ln in fh:
                if not ln.strip():
                    continue
                rid, k, u, q = ln.split("\t")[:4]
                key = (rid, int(k), int(u))
                p = old_units.get(key)
                rn, ro = ui_n.get((rid, int(k))), ui_o.get((rid, int(k)))
                if p is None:
                    dec, why = "compute", "no_old_unit"
                elif ro is None or rn is None or rn["coord_sha"] != ro["coord_sha"]:
                    dec, why = "compute", "start_frame_differs"
                elif str(rn["charge"]) != str(ro["charge"]) or str(rn["charge"]) != q.strip():
                    dec, why = "compute", "charge_differs"
                else:
                    try:
                        j = json.load(open(p))
                    except (OSError, ValueError):
                        j = {}
                    if j.get("final") is not True or int(j.get("uhf", -1)) != int(u) or int(j.get("charge", 99)) != int(q):
                        dec, why = "compute", "old_unit_not_final_or_mismatch"
                    else:
                        dec, why = "reuse", "identical_start_charge_protocol"
                h = ""
                if dec == "reuse":
                    h = sha(p)
                    if not a.dry_run:
                        dst = os.path.join(a.new, "res", "shard_%s" % n, "units", rid)
                        os.makedirs(dst, exist_ok=True)
                        for src in (p, p[:-5] + ".out.gz"):
                            if os.path.exists(src):
                                shutil.copy2(src, os.path.join(dst, os.path.basename(src)))
                c[dec + ":" + why] += 1
                rows.append((rid, k, u, dec, why, h))
    if not a.dry_run:
        with open(out_tsv, "w") as fh:
            fh.write("id\tframe\tuhf\tdecision\treason\told_json_sha256\n")
            fh.writelines("\t".join(map(str, r)) + "\n" for r in rows)
        with open(os.path.join(a.new, "reuse_summary.json"), "w") as fh:
            json.dump({"old": os.path.abspath(a.old), "checks": checks, "counts": dict(c)}, fh, indent=1)
    print(json.dumps({"checks": checks, "counts": dict(c), "dry_run": a.dry_run}))


if __name__ == "__main__":
    main()

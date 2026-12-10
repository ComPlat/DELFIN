#!/usr/bin/env python3
"""cost_estimate.py -- core-hours of Ebene C per tool, from MEASURED unit times (no guessing).

    cost_estimate.py ref  --rd RD [RD ...]                      measured cost of finished xTB runs
    cost_estimate.py tool --archive DIR --ids LIST --spin-table T [--none-slots 3] [--smiles BATCH]
                          [--k 3] [--workers 8] [--c-ref CORE_S_PER_NATOMS2] --out NEW.json

ref:  per RD: units, timeouts, sum(wall_s x threads) in core-hours, mean core-s per unit, and the model constant
      c = sum(wall_s x threads) / sum(natoms^2) (the unit cost model of server/k_check.py).
tool: the units Ebene C would compute for one tool on the 1000 molecules, from its archive alone (no WEDDELL):
      distinct frames (byte-identical atom blocks once), graph rule (isomer_key.graph_status against the SMILES;
      broken frames are never relaxed), isomer groups (isomer_key.schluessel_sicher), spin states per frame
      (spin_slots.spin_states_all) -> units and sum(natoms^2 x states) for "all graph-valid frames" (Methods level
      a) and for "k per isomer" (the k best; here the first k of each group, the count does not depend on which).
      Core-hours = c_ref x sum(natoms^2 x states).  Needs numpy (+ RDKit with --smiles): run with the
      micromamba xtb_env interpreter, like select_frames.py.
"""
import argparse
import collections
import glob
import json
import os
import sys
from multiprocessing import Pool

PKG = os.path.expanduser("~/agent_workspace/justus_batch/RUN_2026_10_xtb")
sys.path.insert(0, os.path.join(PKG, "tools"))
sys.path.insert(0, os.path.join(PKG, "server"))


def ref(rds):
    out = {}
    for rd in rds:
        meta = json.load(open(os.path.join(rd, "run_meta.json")))
        th = int(meta.get("threads", 1))
        n = nto = 0
        cs = n2 = 0.0
        stat = collections.Counter()
        for p in glob.glob(os.path.join(rd, "res", "shard_*", "units", "*", "f*_u*.json")):
            j = json.load(open(p))
            n += 1
            stat[j.get("status")] += 1
            nto += int(bool(j.get("timeout")))
            cs += float(j.get("wall_s") or 0) * th
            n2 += float(j.get("natoms") or 0) ** 2
        out[os.path.basename(rd.rstrip("/"))] = {
            "units": n, "status": dict(stat), "timeouts": nto, "core_h": round(cs / 3600, 2),
            "core_s_per_unit": round(cs / max(n, 1), 2), "c_core_s_per_natoms2": cs / max(n2, 1)}
    return out


_G = {}


def one(rid):
    from frame_select import distinct_index, frame_blocks
    from isomer_key import graph_status, schluessel_sicher
    from spin_slots import spin_states_all
    from xtb_unit import archive_frames
    a, table, smiles = _G["a"], _G["table"], _G["smiles"]
    path = os.path.join(a.archive, rid + ".xyz")
    if not os.path.exists(path):
        return rid, None
    blocks = frame_blocks(path)
    frames = archive_frames(path)
    didx = distinct_index(blocks)
    ref_ = None
    if smiles:
        from select_frames import smiles_ref
        ref_ = smiles_ref(smiles.get(rid))
    srow = table.get(rid)
    charge = int(srow["charge"] or 0) if srow else 0
    seen, rows = set(), []
    for k, (_c, _blk, n) in enumerate(blocks):
        if didx[k] in seen:
            continue
        seen.add(didx[k])
        gs = "unchecked"
        if ref_ is not None:
            try:
                gs = graph_status(frames[k][1], ref_)
            except Exception:  # noqa
                gs = "unchecked"
        if gs == "broken":
            rows.append((None, n, 0, "broken"))
            continue
        key = schluessel_sicher(frames[k][1], k)["key"] if a.k else ""
        ns = 0
        if srow is not None:
            try:
                ns = len(spin_states_all(srow, frames[k][1], charge, a.none_slots)[0])
            except Exception:  # noqa
                ns = 0
        rows.append((key, n, ns, gs))
    return rid, rows


def tool(a):
    from spin_slots import read_spin_table
    from select_frames import load_smiles
    ids = sorted({ln.split(";")[0].split()[0] for ln in open(a.ids) if ln.strip() and not ln.startswith("#")})
    table = read_spin_table(a.spin_table)
    smiles = load_smiles([a.smiles]) if a.smiles else {}
    _G.update(a=a, table=table, smiles=smiles)
    with Pool(a.workers) as pool:
        res = pool.map(one, ids, chunksize=4)
    c = collections.Counter()
    s_all = s_k = 0
    for rid, rows in res:
        if rows is None:
            c["no_archive_file"] += 1
            continue
        c["systems"] += 1
        c["frames_distinct"] += len(rows)
        c["frames_broken"] += sum(1 for r in rows if r[3] == "broken")
        ok = [r for r in rows if r[3] != "broken"]
        c["systems_with_valid_frame"] += int(bool(ok))
        c["units_all"] += sum(r[2] for r in ok)
        s_all += sum(r[1] ** 2 * r[2] for r in ok)
        if a.k:
            g = collections.defaultdict(list)
            for r in ok:
                g[r[0]].append(r)
            c["isomer_groups"] += len(g)
            sel = [r for v in g.values() for r in v[:a.k]]
            c["frames_k"] += len(sel)
            c["units_k"] += sum(r[2] for r in sel)
            s_k += sum(r[1] ** 2 * r[2] for r in sel)
    out = {"archive": os.path.abspath(a.archive), "k": a.k, "counts": dict(c),
           "natoms2_x_states_all": s_all, "natoms2_x_states_k": s_k, "c_ref": a.c_ref}
    if a.c_ref:
        out["core_h_all"] = round(a.c_ref * s_all / 3600, 1)
        out["core_h_k"] = round(a.c_ref * s_k / 3600, 1)
    return out


def main():
    ap = argparse.ArgumentParser()
    sub = ap.add_subparsers(dest="mode", required=True)
    r = sub.add_parser("ref")
    r.add_argument("--rd", nargs="+", required=True)
    t = sub.add_parser("tool")
    t.add_argument("--archive", required=True)
    t.add_argument("--ids", required=True)
    t.add_argument("--spin-table", required=True)
    t.add_argument("--none-slots", type=int, default=3)
    t.add_argument("--smiles", default="")
    t.add_argument("--k", type=int, default=3)
    t.add_argument("--workers", type=int, default=8)
    t.add_argument("--c-ref", type=float, default=0.0)
    t.add_argument("--out", required=True)
    a = ap.parse_args()
    res = ref(a.rd) if a.mode == "ref" else tool(a)
    if a.mode == "tool":
        if os.path.exists(a.out):
            sys.exit("%s exists" % a.out)
        with open(a.out, "w") as fh:
            json.dump(res, fh, indent=1)
    print(json.dumps(res, indent=1))


if __name__ == "__main__":
    main()

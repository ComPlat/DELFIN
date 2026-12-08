"""Emitted frame order -> position in the canonical archive, per system.

The judge and the probe read the canonical archive (archive_canon_<L>): the tool's frames sorted by the md5 of the
atom block, ties by original index (FREEZE2_AUSWERTUNG/canon_one.sh).  Every per-frame list of the fair comparison
is therefore indexed in canonical order, and "frame 0" there is NOT the frame the tool emitted first.  The
first-frame endpoints (pre-registration addendum 1: the first frame a user receives) need the emitted order.

For every held-out system this maps the first KMAX emitted frames (original archive, archive_<L without canon_>)
to their canonical indices by exact atom-block identity (the block as distinkt.dk_read_frames returns it, the
same definition the judge-index mapping uses); the j-th copy of a block in emitted order is the j-th copy in
canonical order (stable sort).  A system whose two files do not hold the same multiset of blocks is reported as
'mismatch' and left out of the map.
Usage: python emit_map.py CANON_LABEL ORIG_DIR[,ORIG_DIR2] IDS_FILE OUT.json [WORKERS]
"""
import json
import os
import sys
from collections import defaultdict
from concurrent.futures import ProcessPoolExecutor

sys.path.insert(0, os.path.expanduser("~/agent_workspace/ANALYSE_2026_10_20_ml_targets/skripte"))
import distinkt as DK  # noqa: E402

KMAX = 10
R = os.path.expanduser("~/agent_workspace/MANTA2/results")


def job(args):
    rid, cpath, opaths = args
    op = next((p for p in opaths if os.path.exists(p)), None)
    if op is None or not os.path.exists(cpath):
        return rid, "missing"
    try:
        cb = [f[3] for f in DK.dk_read_frames(cpath)]
        ob = [f[3] for f in DK.dk_read_frames(op)]
    except Exception as e:  # noqa: BLE001
        return rid, f"error {type(e).__name__}"
    if len(cb) != len(ob):
        return rid, "mismatch"
    pos = defaultdict(list)
    for j, b in enumerate(cb):
        pos[b].append(j)
    take = defaultdict(int)
    m = []
    for b in ob:
        lst = pos.get(b)
        if not lst or take[b] >= len(lst):
            return rid, "mismatch"
        m.append(lst[take[b]])
        take[b] += 1
    return rid, m[:KMAX]


def main():
    lab, odirs, idsf, dst = sys.argv[1], sys.argv[2].split(","), sys.argv[3], sys.argv[4]
    workers = int(sys.argv[5]) if len(sys.argv) > 5 else 16
    ids = [ln.strip() for ln in open(idsf) if ln.strip()]
    cdir = os.path.join(R, f"archive_{lab}")
    tasks = [(rid, os.path.join(cdir, rid + ".xyz"), [os.path.join(d, rid + ".xyz") for d in odirs])
             for rid in ids if os.path.exists(os.path.join(cdir, rid + ".xyz"))]
    res, st = {}, defaultdict(int)
    with ProcessPoolExecutor(max_workers=workers) as ex:
        for rid, v in ex.map(job, tasks, chunksize=50):
            if isinstance(v, list):
                res[rid] = v
                st["ok"] += 1
                st["first_is_canonical_first"] += v[0] == 0
            else:
                st[v] += 1
    out = {"label": lab, "orig": odirs, "kmax": KMAX, "status": dict(st), "map": res}
    json.dump(out, open(dst, "w"))
    print(lab, dict(st))


if __name__ == "__main__":
    main()

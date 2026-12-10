"""Inputs for the top-k analysis (draft data/si_analyses.py, analysis 'topk') on the FROZEN pool build in EMITTED order.

Usage: python topk_pool_inputs.py ROWS.json CANON_ARCHIVE ORIG_DIR1[,ORIG_DIR2] PKG_DIR1[,PKG_DIR2,...] EYEVER.json OUT_PREFIX

The reading (ROWS, fv_frame_types) indexes the byte-distinct frames of the CANONICAL archive, which is md5-sorted, so
its frame 0 is not the frame a user receives first.  Top-k asks for the first k frames as emitted.  Per read entry this
writes the emitted-order, byte-distinct frames (first occurrence of each atom block in the original archive, the order
the tool emitted them) as <OUT_PREFIX>/eyepkg/<REF>_ON.xyz, links the crystal of the eye package as <REF>_CCDC.xyz,
and re-orders the row's per-frame hard types to that order (the multiset of blocks must equal the canonical one, else
the entry is skipped and counted).  Outputs (private, refcodes): <dir>/rows_<name>.json, <dir>/eyepkg_<name>/,
<dir>/eyever_<name>.json, so that si_analyses.eyepkg_of / eyever_of find them next to the rows file.
"""
import json
import os
import shutil
import sys
from collections import Counter
from concurrent.futures import ProcessPoolExecutor


def topk_blocks(path):
    """[(comment, block lines)] of every frame of an xyz file."""
    out = []
    with open(path) as fh:
        lines = fh.read().splitlines()
    i = 0
    while i < len(lines) and lines[i].strip():
        n = int(lines[i].split()[0])
        out.append((lines[i + 1], tuple(lines[i + 2:i + 2 + n])))
        i += n + 2
    return out


def topk_entry(args):
    rc, ft, canon, origs, pkgs, outpkg = args
    op = next((os.path.join(d, rc + ".xyz") for d in origs if os.path.exists(os.path.join(d, rc + ".xyz"))), None)
    cc = next((os.path.join(d, rc + "_CCDC.xyz") for d in pkgs if os.path.exists(os.path.join(d, rc + "_CCDC.xyz"))),
              None)
    if op is None or cc is None:
        return rc, None, "no original archive" if op is None else "no crystal"
    cb = topk_blocks(os.path.join(canon, rc + ".xyz"))
    cdist, cidx = [], {}
    for _c, b in cb:
        if b not in cidx:
            cidx[b] = len(cdist)
            cdist.append(b)
    ob = topk_blocks(op)
    odist, seen = [], set()
    for c, b in ob:
        if b not in seen:
            seen.add(b)
            odist.append((c, b))
    if Counter(b for _c, b in odist) != Counter(cdist):
        return rc, None, "block sets differ"
    if ft is not None and len(ft) != len(cdist):
        return rc, None, "reading length differs"
    with open(os.path.join(outpkg, rc + "_ON.xyz"), "w") as fh:
        for c, b in odist:
            fh.write(f"{len(b)}\n{c}\n" + "\n".join(b) + "\n")
    link = os.path.join(outpkg, rc + "_CCDC.xyz")
    if not os.path.lexists(link):
        os.symlink(os.path.realpath(cc), link)
    new_ft = None if ft is None else [ft[cidx[b]] for _c, b in odist]
    return rc, new_ft, "ok"


def build_topk_inputs():
    rows_f, canon, origs, pkgs, ever, prefix = sys.argv[1:7]
    if "_ccdc_" not in prefix:
        sys.exit("OUT_PREFIX must carry _ccdc_ (refcodes, coordinates)")
    d, name = os.path.dirname(prefix), os.path.basename(prefix)
    outpkg = os.path.join(d, f"eyepkg_{name}")
    os.makedirs(outpkg, exist_ok=True)
    rows = json.load(open(rows_f))
    tasks = [(r["refcode"], r.get("fv_frame_types"), canon, origs.split(","), pkgs.split(","), outpkg)
             for r in rows if r.get("n_frames") is not None]
    res, st = {}, Counter()
    with ProcessPoolExecutor(max_workers=16) as ex:
        for rc, ft, s in ex.map(topk_entry, tasks, chunksize=20):
            st[s] += 1
            if s == "ok":
                res[rc] = ft
    out = []
    for r in rows:
        rc = r.get("refcode")
        if rc in res:
            r = dict(r, fv_frame_types=res[rc], topk_frame_order="emitted (byte-distinct, first occurrence)")
            out.append(r)
        elif r.get("n_frames") is None:
            out.append(r)
    json.dump(out, open(os.path.join(d, f"rows_{name}.json"), "w"))
    shutil.copy(ever, os.path.join(d, f"eyever_{name}.json"))
    print(dict(st))


if __name__ == "__main__":
    build_topk_inputs()

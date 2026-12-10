#!/usr/bin/env python3
"""remap_rows.py -- a WEDDELL reading of the CANONICAL archive (frames sorted by md5 of the atom block,
FREEZE2_AUSWERTUNG/canon_one.sh) re-indexed onto the SAME frames in the tool's OWN order.

    remap_rows.py --rows rows_RVF_canon_cmp_<L>.json --canon archive_canon_cmp_<L> --orig archive_cmp_<L>
                  --out NEW.json [--ids LIST]

Why: server/select_frames.py (the ranking rule of the Methods) maps row["fv_frame_types"][d] onto the DISTINCT
atom blocks of the archive it is given, in first-occurrence order, and breaks ties by "the generator's own
order".  The frozen reading was taken on the canonical archive; giving select_frames.py the canonical archive
would make the md5 order the tie break.  Here the per-distinct-frame list is permuted onto the original
archive's distinct order, matched by the atom-block BYTES (canonicalisation copies the blocks verbatim).
Nothing else of the row is changed; only the fields the selection reads are kept (refcode, status, n_frames,
n_hard_frames, fv_frame_types, fv_sev_by_type) plus _remap (ok | block_set_differs | frame_count_mismatch |
no_canon_file).  A row whose block sets differ gets n_frames = -1 -> select_frames.py reads it as unread
(cls 2) and the count is printed.  Standard library only.
"""
import argparse
import collections
import json
import os
import sys

sys.path.insert(0, os.path.join(os.path.expanduser("~/agent_workspace/justus_batch/RUN_2026_10_xtb"), "tools"))
from frame_select import distinct_index, frame_blocks  # noqa: E402

KEEP = ("refcode", "status", "n_frames", "n_hard_frames", "fv_frame_types", "fv_sev_by_type")


def distinct_blocks(path):
    blocks = frame_blocks(path)
    didx = distinct_index(blocks)
    order = []
    for (_c, blk, _n), d in zip(blocks, didx):
        if d == len(order):
            order.append(blk)
    return order, len(blocks)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--rows", required=True)
    ap.add_argument("--canon", required=True)
    ap.add_argument("--orig", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--ids", default="")
    a = ap.parse_args()
    if os.path.exists(a.out):
        sys.exit("%s exists -- never overwritten" % a.out)
    with open(a.rows) as fh:
        d = json.load(fh)
    rows = d if isinstance(d, list) else d.get("rows", [])
    keep_ids = None
    if a.ids:
        with open(a.ids) as fh:
            keep_ids = {ln.split(";")[0].split()[0] for ln in fh if ln.strip() and not ln.startswith("#")}
    out, c = [], collections.Counter()
    for r in rows:
        if not isinstance(r, dict) or not r.get("refcode"):
            continue
        rid = r["refcode"]
        if keep_ids is not None and rid not in keep_ids:
            continue
        o = {k: r.get(k) for k in KEEP}
        pc, po = os.path.join(a.canon, rid + ".xyz"), os.path.join(a.orig, rid + ".xyz")
        if r.get("status") == "formula_mismatch":
            o["_remap"] = "formula_mismatch"         # select_frames: unread, tool order
        elif not (os.path.exists(pc) and os.path.exists(po)):
            o["_remap"] = "no_canon_file"
            o["n_frames"] = -1
        else:
            bc, nc = distinct_blocks(pc)
            bo, no = distinct_blocks(po)
            if nc != no or sorted(bc) != sorted(bo):
                o["_remap"] = "block_set_differs"
                o["n_frames"] = -1
            elif r.get("n_frames") not in (len(bc), nc):
                o["_remap"] = "frame_count_mismatch"     # left as is: select_frames reports it
            else:
                ft = r.get("fv_frame_types")
                if ft is not None and r.get("n_frames") == len(bc) and len(ft) == len(bc):
                    pos = {blk: i for i, blk in enumerate(bc)}
                    o["fv_frame_types"] = [ft[pos[blk]] for blk in bo]
                    o["_remap"] = "ok"
                elif ft is not None and r.get("n_frames") == nc and nc != len(bc):
                    o["_remap"] = "archive_frame_indexing_not_supported"
                    o["n_frames"] = -1
                else:
                    o["_remap"] = "ok"              # no per-frame list (no hard frame or no reading): order-free
        c[o["_remap"]] += 1
        out.append(o)
    os.makedirs(os.path.dirname(os.path.abspath(a.out)), exist_ok=True)
    with open(a.out, "w") as fh:
        json.dump(out, fh)
    print(json.dumps({"rows": len(out), "remap": dict(c), "out": a.out}))


if __name__ == "__main__":
    main()

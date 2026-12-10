"""Concatenate the finished per-chunk rows of a running WEDDELL reading into one provisional rows file.

Usage: python merge_chunks.py OUT_ccdc_.json CHUNK.json [CHUNK.json ...]
Systems of chunks that are still running are simply absent (they count as unread downstream).  The final rows
file of loop.py replaces this one as soon as the reading ends.
"""
import json
import sys


def merge_rows():
    dst = sys.argv[1]
    if "_ccdc_" not in dst:
        sys.exit("output name must contain _ccdc_")
    out, seen = [], set()
    for f in sys.argv[2:]:
        rows = json.load(open(f))
        if isinstance(rows, dict):
            rows = list(rows.values())
        for r in rows:
            if r.get("refcode") not in seen:
                seen.add(r.get("refcode"))
                out.append(r)
    json.dump(out, open(dst, "w"))
    print(f"{len(sys.argv) - 2} chunks, {len(out)} rows, {sum(1 for r in out if r.get('n_frames') is not None)} read")


if __name__ == "__main__":
    merge_rows()

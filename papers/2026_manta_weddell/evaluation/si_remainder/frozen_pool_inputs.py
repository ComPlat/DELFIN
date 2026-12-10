"""Inputs of draft data/build_paper_data.py for the FROZEN pool build read with the FINAL WEDDELL version.

Usage: python frozen_pool_inputs.py ROWS.json ARCHIVE_DIR POOL.txt FLOOR.jsonl BUILDER_OUT.json GAP_OUT.txt LABEL

1. Builder table (bauer_frames_* format, read by build_paper_data.load_builder): per entry the harness probe
   (_eine_datei: frames, constructor frames, probe agreement).  'erst' -- the path of the molecule -- is the
   CONSTRUCTOR when the entry carries at least one constructor frame, else the legacy path.  At the freeze commit a
   constructor entry also carries appended legacy frames, and the canonical archive is md5-sorted, so the first
   frame no longer names the path (the probe's own 'erst' is kept as 'erst_probe').
2. Realitygap table in the format of the loop's [reality] lines (build_paper_data.parse_realitygap): frames
   carrying each hard type in the reading (per-frame types fv_frame_types), against the share of the pool's own
   crystals carrying it in the paired crystal floor read with the same WEDDELL version (FLOOR.jsonl,
   weddell/tools/paired_floor.py --graph-map); gap = ours - crystal, mass = frames x gap.
Writes no refcode into GAP_OUT; BUILDER_OUT carries refcodes and must stay private.
"""
import json
import os
import sys
from collections import Counter
from concurrent.futures import ProcessPoolExecutor

sys.path.insert(0, os.path.expanduser("~/agent_workspace/MANTA2/harness"))
from builder_per_frame_classification import _eine_datei  # noqa: E402


def probe_entry(path):
    return os.path.basename(path)[:-4], _eine_datei(path)


def make_inputs():
    rows_f, adir, pool_f, floor_f, b_out, g_out, label = sys.argv[1:8]
    if "paper_data_private" not in b_out and "_ccdc_" not in b_out:
        sys.exit("builder table carries refcodes: write it to paper_data_private/ or a _ccdc_ name")
    pool = {l.split("|", 1)[0].strip() for l in open(pool_f) if "|" in l}
    rows = [r for r in json.load(open(rows_f)) if r.get("refcode") in pool]
    files = [os.path.join(adir, r["refcode"] + ".xyz") for r in rows
             if os.path.exists(os.path.join(adir, r["refcode"] + ".xyz"))]
    B = {}
    with ProcessPoolExecutor(max_workers=16) as ex:
        for rc, res in ex.map(probe_entry, files, chunksize=50):
            if res is None:
                continue
            n, fl, fm, fb, lb, erst = res
            B[rc] = {"n": n, "ff_lab": fl, "ff_m0": fm, "ff_beide": fb, "lg_beide": lb,
                     "erst": "FFFREI" if fl > 0 else "LEGACY", "erst_probe": erst}
    json.dump(B, open(b_out, "w"))
    # realitygap
    nfr = nhard = nsys = 0
    tc = Counter()
    for r in rows:
        n = r.get("n_frames")
        if n is None:
            continue
        nsys += 1
        nfr += n
        nhard += r.get("n_hard_frames") or 0
        for t in (r.get("fv_frame_types") or []):
            for x in set(t or []):
                tc[x] += 1
    recs = [json.loads(l) for l in open(floor_f) if l.strip()]
    nc = len(recs)
    cc = Counter(t for r in recs for t in (r.get("hard_types") or {}))
    lines = [f"[reality] {label}: {nsys} systems, {nfr} frames vs {nc} clean crystals (SMILES-bearing)",
             f"[reality] frames carrying a HARD finding: {nhard}/{nfr} ({100.0 * nhard / nfr:.1f} %)  "
             "<- the absolute level, not a delta",
             "[reality] type                            frames    ours  crystal     gap     mass"]
    out, limited = [], []
    for t, f in tc.items():
        ours = 100.0 * f / nfr
        cry = 100.0 * cc.get(t, 0) / nc
        gap = ours - cry
        if gap <= 0:
            limited.append(t)
            continue
        out.append((f * gap / 100.0, t, f, ours, cry, gap))
    for mass, t, f, ours, cry, gap in sorted(out, reverse=True):
        lines.append(f"[reality] {t:30s} {f:8d} {ours:6.2f}% {cry:6.2f}% {gap:+6.2f}% {mass:8.1f}")
    lines.append("[reality] detector-limited (gap<=0, threshold not construction): " + ", ".join(sorted(limited)))
    open(g_out, "w").write("\n".join(lines) + "\n")
    print(f"builder: {len(B)} entries ({sum(1 for v in B.values() if v['erst'] == 'FFFREI')} with constructor frames); "
          f"realitygap: {nsys} systems, {nfr} frames, {nhard} hard, {len(out)} types, crystals {nc}")


if __name__ == "__main__":
    make_inputs()

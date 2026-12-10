#!/usr/bin/env python3
"""extract_fig3a.py -- write the first EMITTED frame of each tool for held-out molecules into figure asset
folders (built structures only, no crystal coordinates, no refcode in the files) and each tool's reading
(frames, hard frames, hard kinds of the shown frame) as readings.json.

The canonical archives (archive_canon_*) are md5-sorted; the emitted frame 0 is found through the emit map
(emit_map_<label>.json), as in data/fair_heldout.py.

usage: extract_fig3a.py OUT_DIR REFCODE                     one molecule into OUT_DIR
       extract_fig3a.py --many OUT_BASE REFCODE [REFCODE ...] OUT_BASE/K1, K2, ... (mapping in OUT_BASE/map_ccdc_.tsv)
"""
import json
import os
import sys

R = os.path.expanduser("~/agent_workspace/MANTA2/results")
FAIR = os.path.expanduser("~/agent_workspace/FREEZE2_AUSWERTUNG/out")
LABELS = {"manta": "canon_manta_freeze2_all", "rxembed": "canon_cmp_rxembed_s1_v3b",
          "molassembler": "canon_cmp_molassembler_s1_v3", "mecobi_norelax": "canon_cmp_mecobi_norelax_s1_merged_fix1b"}
STAGE1 = os.path.expanduser("~/agent_workspace/justus_batch/competitors/stages_v2/stage1_v2.txt")


def read_xyz_blocks(path):
    lines = open(path).read().splitlines()
    out, i = [], 0
    while i < len(lines):
        if not lines[i].strip():
            i += 1
            continue
        n = int(lines[i].split()[0])
        out.append(lines[i:i + n + 2])
        i += n + 2
    return out


def rows_of(label, rcs):
    rows = json.load(open(os.path.join(R, "smiles_v2", f"rows_RVF_{label}_smv2.json")))
    rows = list(rows.values()) if isinstance(rows, dict) else rows
    return {r["refcode"]: r for r in rows if isinstance(r, dict) and r.get("refcode") in rcs}


def extract(targets):
    """targets: {refcode: out_dir}"""
    rcs = set(targets)
    smi = {}
    for ln in open(STAGE1):
        rc, _, s = ln.rstrip("\n").partition(";")
        if rc in rcs:
            smi[rc] = s
    per = {rc: {} for rc in rcs}
    for t, L in LABELS.items():
        emit = json.load(open(os.path.join(FAIR, f"emit_map_{L}.json")))["map"]
        rows = rows_of(L, rcs)
        for rc, out_dir in targets.items():
            os.makedirs(out_dir, exist_ok=True)
            j = emit[rc][0]
            blk = list(read_xyz_blocks(os.path.join(R, f"archive_{L}", rc + ".xyz"))[j])
            blk[1] = f"{t} first emitted frame"      # no identifier in the comment line
            open(os.path.join(out_dir, f"{t}.xyz"), "w").write("\n".join(blk) + "\n")
            r = rows[rc]
            ft = r.get("fv_frame_types") or []
            per[rc][t] = dict(n_frames=r["n_frames"], n_hard_frames=r.get("n_hard_frames") or 0,
                              hard0_types=sorted(set(ft[j] or [])) if j < len(ft) else None)
        del rows
    for rc, out_dir in targets.items():
        open(os.path.join(out_dir, "input.smi"), "w").write(smi[rc] + "\n")
        json.dump(per[rc], open(os.path.join(out_dir, "readings.json"), "w"), indent=1)


if __name__ == "__main__":
    if sys.argv[1] == "--many":
        base = sys.argv[2]
        tg = {rc: os.path.join(base, f"K{i + 1}") for i, rc in enumerate(sys.argv[3:])}
        os.makedirs(base, exist_ok=True)
        with open(os.path.join(base, "map_ccdc_.tsv"), "w") as fh:
            for rc, d in tg.items():
                fh.write(f"{os.path.basename(d)}\t{rc}\n")
        extract(tg)
    else:
        extract({sys.argv[2]: sys.argv[1]})

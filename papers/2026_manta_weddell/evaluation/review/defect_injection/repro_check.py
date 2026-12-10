#!/usr/bin/env python3
"""repro_check.py -- does the eye, as this test runs it (eye_env.sh + run_eye.sh interpreter), reproduce a
FINAL reading?  Added 24.11.2026 after the Pillow incident (the delfin env lost Pillow 12:40-14:08 UTC) and
the finding that the micromamba base python has no stk at all (loop.py runs the eye with envs/delfin).

  repro_check.py make DATA PHASE PKG N        N systems of a final eye package PKG (seed md5('repro|'+rc),
                                              ON file < 60 kB), symlinked into DATA/pkg_PHASE/chunkNNNN
                                              (5 per chunk) + DATA/pool_PHASE.txt (Batch.txt SMILES)
  repro_check.py compare DATA PHASE ROWS      field-by-field comparison with the final rows file ROWS
Prints aggregate agreement only.
"""
import glob
import hashlib
import json
import os
import sys

FIELDS = ("n_frames", "fv_frame_types", "n_hard_frames", "ccdc_isomer_realized", "ml_len_realized", "poly_match",
          "poly_build", "coord_angle_realized", "arrangement_realized", "n_isomers_built", "isomer_coverage_pct")
BATCH = os.path.expanduser("~/agent_workspace/MANTA2/Batch.txt")


def dj_make(data, phase, pkg, n):
    rcs = []
    for p in glob.glob(os.path.join(pkg, "*_ON.xyz")):
        rc = os.path.basename(p)[:-7]
        if os.path.exists(os.path.join(pkg, rc + "_CCDC.xyz")) and os.path.getsize(p) < 60000:
            rcs.append(rc)
    rcs.sort(key=lambda r: hashlib.md5(("repro|" + r).encode()).hexdigest())
    rcs = rcs[:n]
    want = set(rcs)
    smi = {}
    for ln in open(BATCH):
        r, _, s = ln.rstrip("\n").partition(";")
        if r in want:
            smi.setdefault(r, s)
    out = os.path.join(data, f"pkg_{phase}")
    with open(os.path.join(data, f"pool_{phase}.txt"), "w") as fh:
        for k, rc in enumerate(rcs):
            cd = os.path.join(out, f"chunk{k // 5:04d}")
            os.makedirs(cd, exist_ok=True)
            for suf in ("_ON.xyz", "_CCDC.xyz"):
                os.symlink(os.path.realpath(os.path.join(pkg, rc + suf)), os.path.join(cd, rc + suf))
            fh.write(f"{rc}|{smi.get(rc, '')}\n")
    print(f"{len(rcs)} systems -> pkg_{phase}")


def dj_compare(data, phase, rows_path):
    mine = {}
    for f in glob.glob(os.path.join(data, f"rows_{phase}", "*.json")):
        for r in json.load(open(f)):
            mine[r["refcode"]] = r
    ref = {r["refcode"]: r for r in json.load(open(rows_path)) if r.get("refcode") in mine}
    agree = {f: 0 for f in FIELDS}
    full = 0
    for rc, r in mine.items():
        q = ref.get(rc)
        if q is None:
            continue
        ok = True
        for f in FIELDS:
            if r.get(f) == q.get(f):
                agree[f] += 1
            else:
                ok = False
        full += ok
    print(json.dumps({"n_mine": len(mine), "n_in_final": len(ref), "all_fields_equal": full,
                      "per_field_equal": agree}, indent=1))


if __name__ == "__main__":
    if sys.argv[1] == "make":
        dj_make(sys.argv[2], sys.argv[3], sys.argv[4], int(sys.argv[5]))
    else:
        dj_compare(sys.argv[2], sys.argv[3], sys.argv[4])

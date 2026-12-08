#!/usr/bin/env python3
"""heldout2_numbers.py -- 24.11.2026: MANTA on the second held-out set (LOCKBOX2: all 1000, random 875, macrocycle
class 125) and, for comparison with identical definitions, on the first held-out set (stage1_v2, 21 119), from the
ONE full-set reading of the frozen build by the final WEDDELL version (rows_RVF_canon_manta_freeze2_all_nt6, the
reading of curated.freeze2_fullset).  Pure analysis of an existing reading: no build, no new reading.

Definitions are those of the scale section, imported from FREEZE2_AUSWERTUNG/fullset_scale.py (not re-implemented):
per distinct molecule, one_clean = >= 1 frame without a hard finding (judge only), all_clean = no hard frame,
hard_mean = mean over read molecules of the hard-frame fraction, crystal isomer on a valid frame per determinable
molecule; *_all over every molecule of the list (not built / not read = not clean), *_read over read molecules.
Per-entry cache: FREEZE2_AUSWERTUNG/out/fullset_entries_ccdc_.json (written by fullset_scale.py from the same rows
and archive).  Intervals: percentile bootstrap over molecules (B 2000, seed 12, as fullset_scale).

Usage: python heldout2_numbers.py OUT.json
Aggregates only in OUT.json (no refcodes).
"""
import json
import os
import sys

HOME = os.path.expanduser("~")
sys.path.insert(0, f"{HOME}/agent_workspace/FREEZE2_AUSWERTUNG")
import fullset_scale as FS  # noqa: E402

R = f"{HOME}/agent_workspace/MANTA2/results"
O = f"{HOME}/agent_workspace/FREEZE2_AUSWERTUNG/out"
LISTS = {"heldout2_all": f"{HOME}/agent_workspace/LOCKBOX2/lockbox2_all_ccdc_.txt",
         "heldout2_random": f"{HOME}/agent_workspace/LOCKBOX2/lockbox2_random_ccdc_.txt",
         "heldout2_macrocycle": f"{HOME}/agent_workspace/LOCKBOX2/lockbox2_northstar_ccdc_.txt",
         "heldout1": f"{HOME}/agent_workspace/justus_batch/competitors/stages_v2/stage1_v2.txt"}
B = 2000


def read_list(path):
    pool = {}
    for line in open(path):
        line = line.strip()
        if not line:
            continue
        sep = ";" if ";" in line else "|"
        rc, smi = line.split(sep, 1)
        pool[rc.strip()] = smi.strip()
    return pool


def main():
    out = sys.argv[1]
    status = json.load(open(f"{R}/build_canon_manta_freeze2_all.json"))
    E = json.load(open(f"{O}/fullset_entries_ccdc_.json"))
    print("cache entries", len(E), flush=True)
    rows_list = json.load(open(f"{R}/rows_RVF_canon_manta_freeze2_all_nt6.json"))
    if isinstance(rows_list, dict):
        rows_list = list(rows_list.values())
    rows = {r["refcode"]: r for r in rows_list}
    print("rows", len(rows), flush=True)
    builder = {rc: ("FFFREI" if rec["arch_ff"] > 0 else "LEGACY") for rc, rec in E.items()}
    J = {"reading": "rows_RVF_canon_manta_freeze2_all_nt6", "B": B, "seed": 12, "scopes": {}}
    for scope, path in LISTS.items():
        sp = read_list(path)
        missing = [rc for rc in sp if rc not in status]
        st = {rc: status[rc] for rc in sp if rc in status}
        mol_of, groups, _, _ = FS.molecule_map(sp)
        M = FS.fs_molecules(groups, E, rows, st)
        d = {"n_entries": len(sp), "n_not_in_build_record": len(missing), "counts": FS.fs_counts(M),
             "headline": FS.fs_headline(M, B)}
        xi, _S, _Mi = FS.fs_crystal_isomer(rows_list, sp, mol_of, builder, B)
        d["isomers"] = xi
        J["scopes"][scope] = d
        print(scope, json.dumps(d["counts"]), flush=True)
        print(scope, json.dumps(d["headline"]["all"]), flush=True)
        print(scope, json.dumps(xi), flush=True)
    json.dump(J, open(out, "w"), indent=1)


if __name__ == "__main__":
    main()

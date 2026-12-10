#!/usr/bin/env python3
"""pick_fig3a.py -- candidates for the new Fig. 3a ("each tool fails in its own way", author 30.11.2026).

One held-out molecule of the common set, four tools at level B (construction only): MANTA, rxembed, Molassembler,
MeCoBi without relaxation.  Wanted: in the FIRST EMITTED frame each tool shows a finding of its own most frequent
kind in Fig. 3c, and few others, so the panel reads as four different failure modes on one molecule.

Reads the final rows (rows_RVF_<label>_smv2.json; fv_frame_types per canonical frame) and the emit maps
(emit_map_<label>.json: canonical index of the emitted frames), exactly the sources of data/fair_heldout.py.
PRIVATE output (refcodes): OUT_TSV.  Nothing here is copied into the draft.

usage: pick_fig3a.py OUT_TSV
"""
import json
import os
import sys

R = os.path.expanduser("~/agent_workspace/MANTA2/results")
FAIR = os.path.expanduser("~/agent_workspace/FREEZE2_AUSWERTUNG/out")
SETS = os.path.join(R, "paper_data_private/fair_cache/fair_sets.json")
LABELS = {"manta": "canon_manta_freeze2_all", "rxembed": "canon_cmp_rxembed_s1_v3b",
          "molassembler": "canon_cmp_molassembler_s1_v3", "mecobi_norelax": "canon_cmp_mecobi_norelax_s1_merged_fix1b"}
# the most frequent hard kinds of each tool in Fig. 3c (si_fair_types.csv, construction only)
WANT = {"manta": {"intclash_pair", "core_torn", "core_bond"},
        "rxembed": {"pyramidal_sp2", "smiles_hyb-angle"},
        "molassembler": {"smiles_hyb-angle", "smiles_topology"},
        "mecobi_norelax": {"smiles_topology", "intclash_pair", "core_torn"}}


HARD12 = {"intclash_pair", "core_torn", "core_bond", "bond_too_short", "smiles_topology", "smiles_hyb-angle",
          "pyramidal_sp2", "smiles_aromatic-nonplanar", "core_planar", "core_coord", "core_hhclash", "methyl_broken"}


def first_types(label, ids):
    rows = json.load(open(os.path.join(R, "smiles_v2", f"rows_RVF_{label}_smv2.json")))
    rows = list(rows.values()) if isinstance(rows, dict) else rows
    emit = json.load(open(os.path.join(FAIR, f"emit_map_{label}.json")))["map"]
    out = {}
    for r in rows:
        rid = r.get("refcode") if isinstance(r, dict) else None
        if rid not in ids or "n_frames" not in r:
            continue
        ft = r.get("fv_frame_types") or []
        em = [j for j in (emit.get(rid) or []) if j < len(ft)]
        if not em:
            continue
        out[rid] = (sorted(set(ft[em[0]] or []) & HARD12), r["n_frames"], r.get("n_hard_frames") or 0,
                    r.get("smiles") or r.get("input_smiles") or "")
    del rows
    return out


def main(out_tsv):
    ids = set(json.load(open(SETS))["common"])
    stage1 = os.path.expanduser("~/agent_workspace/justus_batch/competitors/stages_v2/stage1_v2.txt")
    SMI = {}
    for ln in open(stage1):
        if ";" in ln:
            rc, smi_ = ln.rstrip("\n").split(";", 1)
            SMI[rc] = smi_
    F = {}
    for t, L in LABELS.items():
        F[t] = first_types(L, ids)
        print(f"{t}: {len(F[t])} molecules with an emitted frame 0", flush=True)
    both = set.intersection(*(set(v) for v in F.values()))
    cands = []
    for rid in both:
        ok, extra, score = True, 0, 0
        for t in LABELS:
            ty = set(F[t][rid][0])
            if not ty & WANT[t]:
                ok = False
                break
            extra += len(ty - WANT[t])
            score += len(ty)
        if not ok:
            continue
        # distinct failure modes: the four tools' wanted kinds should differ
        kinds = [sorted(set(F[t][rid][0]) & WANT[t]) for t in LABELS]
        n_distinct = len({k[0] for k in kinds})
        smi = SMI.get(rid, "")
        cands.append((-n_distinct, extra, score, len(smi), rid, kinds, smi))
    cands.sort()
    with open(out_tsv, "w") as fh:
        fh.write("refcode\tn_distinct\textra\tlen_smiles\t" + "\t".join(f"{t}_f0" for t in LABELS) + "\tframes\tsmiles\n")
        for nd, extra, score, ls, rid, kinds, smi in cands:
            cols = [",".join(F[t][rid][0]) for t in LABELS]
            frames = ";".join(f"{t}:{F[t][rid][2]}/{F[t][rid][1]}" for t in LABELS)
            fh.write(f"{rid}\t{-nd}\t{extra}\t{ls}\t" + "\t".join(cols) + f"\t{frames}\t{smi}\n")
    print(f"{len(both)} molecules read by all four; {len(cands)} candidates -> {out_tsv}")


if __name__ == "__main__":
    main(sys.argv[1])

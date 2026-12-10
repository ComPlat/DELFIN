#!/usr/bin/env python3
"""build_c.py -- the Ebene-C frames of one tool: per molecule the k best frames of every isomer (WEDDELL reading
BEFORE relaxation, select_frames.py rank_in_iso <= k), relaxed with GFN2-xTB, in the ONE spin state chosen for that
molecule and tool (choose_spin.py: spin rule + metrics, never energies across spins).  The result is laid out like
a returned construction run so that FREEZE2_AUSWERTUNG/cmp_part.sh reads it with exactly the Ebene-A chain
(canonical order, probe, eye) and the same endpoint programs apply:

    build_c.py --pre STAGE0/frames_<T>.tsv.gz --stage POST_STAGE --reading-archive MANTA2/results/archive_ecx_<L>
               --choice CHOICE/spin_choice_<T>.tsv --units RD/collected/frames_spins.tsv.gz --ids LIST --k K
               --label ec_<L>_k<K> --out-run NEW_DIR [--converged-only]

Writes NEW_DIR/collected/<label>/archive_<label>/<ID>.xyz (frames ordered by pre-relaxation rank in the molecule,
comment "<ID> frame<j> f<k>_u<u> rank_in_iso=<r> iso=<key> conv=<0|1>|ebeneC"), build_<label>.json (per id of LIST:
ok | no_input_frame | all_graph_broken | no_relaxed_geometry), and NEW_DIR/ebene_c_frames.tsv (one row per selected
frame, written or not).  A unit without an xTB geometry (no_geometry) is never replaced by its start frame.
Unconverged units (last geometry, time-out = result) are kept unless --converged-only (open decision,
SPEZIFIKATION.md).  Standard library only (+ the package's frame_select.frame_blocks).
"""
import argparse
import collections
import json
import os
import sys

sys.path.insert(0, os.path.expanduser("~/agent_workspace/justus_batch/RUN_2026_10_xtb/tools"))
from choose_spin import lese_tsv  # noqa: E402
from frame_select import frame_blocks  # noqa: E402


def main():
    ap = argparse.ArgumentParser()
    for x in ("--pre", "--stage", "--reading-archive", "--choice", "--units", "--ids", "--label", "--out-run"):
        ap.add_argument(x, required=True)
    ap.add_argument("--k", type=int, required=True)
    ap.add_argument("--converged-only", action="store_true")
    a = ap.parse_args()
    if os.path.exists(a.out_run):
        sys.exit("%s exists -- never overwritten" % a.out_run)
    ids = sorted({ln.split(";")[0].split()[0] for ln in open(a.ids) if ln.strip() and not ln.startswith("#")})
    pre = collections.defaultdict(list)
    for r in lese_tsv(a.pre):
        pre[r["id"]].append(r)
    chosen = {r["id"]: int(r["chosen_uhf"]) for r in lese_tsv(a.choice)}
    unit = {(r["id"], int(r["frame"]), int(r["uhf"])): r for r in lese_tsv(a.units)}
    tool = os.path.basename(a.pre)[len("frames_"):-len(".tsv.gz")]
    jmap = {(r["id"], int(r["frame"]), int(r["uhf"])): int(r["j"])
            for r in lese_tsv(os.path.join(a.stage, "readmap_%s.tsv" % tool))}
    adir = os.path.join(a.out_run, "collected", a.label, "archive_" + a.label)
    os.makedirs(adir)
    build, rows, nfr = {}, [], 0
    for rid in ids:
        fr = pre.get(rid)
        if not fr:
            build[rid] = "no_input_frame"
            continue
        sel = [r for r in fr if r["rank_in_iso"] not in ("", None) and int(r["rank_in_iso"]) <= a.k]
        if not sel:
            build[rid] = "all_graph_broken"
            continue
        u = chosen.get(rid)
        sel.sort(key=lambda r: (int(r["rank_in_sys"]), int(r["frame"])))
        p = os.path.join(a.reading_archive, rid + ".xyz")
        bl = frame_blocks(p) if os.path.exists(p) else []
        out = []
        for r in sel:
            k = int(r["frame"])
            un = unit.get((rid, k, u)) if u is not None else None
            j = jmap.get((rid, k, u)) if u is not None else None
            conv = un is not None and un.get("converged") == "1"
            keep = j is not None and j < len(bl) and (conv or not a.converged_only)
            rows.append([rid, k, r["iso_key"], r["rank_in_iso"], r["rank_in_sys"], "" if u is None else u,
                         "" if un is None else un.get("status", ""), int(conv), int(keep)])
            if keep:
                out.append("%d\n%s frame%d f%d_u%d rank_in_iso=%s iso=%s conv=%d|ebeneC\n%s\n" % (
                    bl[j][2], rid, len(out), k, u, r["rank_in_iso"], r["iso_key"], int(conv), bl[j][1]))
        if out:
            with open(os.path.join(adir, rid + ".xyz"), "w") as fh:
                fh.write("".join(out))
            build[rid] = "ok"
            nfr += len(out)
        else:
            build[rid] = "no_relaxed_geometry"
    with open(os.path.join(a.out_run, "collected", a.label, "build_%s.json" % a.label), "w") as fh:
        json.dump(build, fh, indent=0, sort_keys=True)
    with open(os.path.join(a.out_run, "ebene_c_frames.tsv"), "w") as fh:
        fh.write("id\tframe\tiso_key\trank_in_iso\trank_in_sys\tchosen_uhf\txtb_status\tconverged\twritten\n")
        fh.writelines("\t".join(map(str, r)) + "\n" for r in rows)
    print(json.dumps({"label": a.label, "k": a.k, "molecules": len(ids), "build": dict(collections.Counter(build.values())),
                      "frames": nfr, "converged_only": a.converged_only, "out": os.path.abspath(a.out_run)}))


if __name__ == "__main__":
    main()

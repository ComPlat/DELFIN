#!/usr/bin/env python3
"""cfg_for_candidate.py -- copy of figures_config.yaml whose selection.fig5_system points at one candidate folder
(made by extract_fig3a.py or extract3_fig3a.py), with the tools' readings (hard kinds restricted to those of
Fig. 3c; finding atoms when given).  For previews only; the draft's own config is not touched.

usage: cfg_for_candidate.py CONFIG_IN CANDIDATE_DIR CONFIG_OUT
"""
import json
import os
import sys

HARD12 = ["intclash_pair", "core_torn", "core_bond", "bond_too_short", "smiles_topology", "smiles_hyb-angle",
          "pyramidal_sp2", "smiles_aromatic-nonplanar", "core_planar", "core_coord", "core_hhclash", "methyl_broken"]


def main(cin, cdir, cout):
    lines = open(cin).read().splitlines()
    i0 = next(i for i, ln in enumerate(lines) if ln.startswith("  fig5_system:"))
    i1 = next(i for i in range(i0 + 1, len(lines)) if lines[i].startswith("  # CHOSEN (30.09.)"))
    rd = json.load(open(os.path.join(cdir, "readings.json")))
    blk = ["  fig5_system:", f"    local: {os.path.abspath(cdir)}", "    id: L-preview", "    smiles: input.smi",
           "    tools: {manta: manta.xyz, rxembed: rxembed.xyz, molassembler: molassembler.xyz, "
           "mecobi_norelax: mecobi_norelax.xyz}", "    per_tool:"]
    for t, v in rd.items():
        h0 = [h for h in (v.get("hard0") or v.get("hard0_types") or []) if h in HARD12]
        at = f", atoms: [{', '.join(str(a) for a in v['atoms'])}]" if v.get("atoms") is not None else ""
        if v.get("extra"):
            at += f", extra: [{', '.join(str(a) for a in v['extra'])}]"
        blk.append(f"      {t}: {{n_frames: {v['n_frames']}, n_hard_frames: {v['n_hard_frames']}, "
                   f"hard0: [{', '.join(h0)}]{at}}}")
    open(cout, "w").write("\n".join(lines[:i0] + blk + lines[i1:]) + "\n")


if __name__ == "__main__":
    main(*sys.argv[1:4])

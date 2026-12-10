#!/usr/bin/env python3
"""extract3_fig3a.py -- write the frames chosen by pick3_fig3a.py (one frame per tool with exactly one hard kind,
re-run verified) into preview / asset folders: <tool>.xyz (neutral comment line, no identifier), input.smi and
readings.json {tool: {n_frames, n_hard_frames, hard0: [kind], atoms: [finding atoms, 0-based]}}.

usage: extract3_fig3a.py CANDS3_JSON OUT_BASE INDEX [INDEX ...]     -> OUT_BASE/C<INDEX>
"""
import json
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from extract_fig3a import read_xyz_blocks  # noqa: E402   (the xyz block reader of the first draw)
from pick2_fig3a import LABELS, R  # noqa: E402


def main(cj, base, idxs):
    C = json.load(open(cj))
    for ix in idxs:
        c = C[int(ix)]
        d = os.path.join(base, f"C{ix}")
        os.makedirs(d, exist_ok=True)
        open(os.path.join(d, "input.smi"), "w").write(c["smiles"] + "\n")
        rd = {}
        for t, L in LABELS.items():
            k = c["rerun"][t]["k"]
            blk = list(read_xyz_blocks(os.path.join(R, f"archive_{L}", c["rid"] + ".xyz"))[k])
            blk[1] = f"{t} frame with one hard finding"
            open(os.path.join(d, f"{t}.xyz"), "w").write("\n".join(blk) + "\n")
            rd[t] = dict(n_frames=c["pick"][t]["n_frames"], n_hard_frames=c["pick"][t]["n_hard_frames"],
                         hard0=[c["pick"][t]["kind"]], atoms=c["rerun"][t]["atoms"])
        json.dump(rd, open(os.path.join(d, "readings.json"), "w"), indent=1)
        print(d)


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2], sys.argv[3:])

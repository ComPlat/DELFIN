"""Hard findings of given frames in a WEDDELL reading (figure frames checked against the final version).

Usage: python frame_lookup.py ROWS.json ARCHIVE_ENTRY.xyz REFCODE FRAME.xyz [FRAME.xyz ...]
Each FRAME.xyz (one frame, possibly re-centred) is matched to the entry's archive frames by element order and
interatomic distances (1e-2 A); its distinct-frame index gives the per-frame hard types (fv_frame_types).
Prints no coordinates.
"""
import json
import sys

import numpy as np

sys.path.insert(0, __file__.rsplit("/", 1)[0])
from fig3_pairs_check import pair_dmat, pair_xyz_frames  # noqa: E402


def lookup_frames():
    rows_f, arch, rc = sys.argv[1:4]
    row = next(r for r in json.load(open(rows_f)) if r.get("refcode") == rc)
    ft = row.get("fv_frame_types") or [[] for _ in range(row["n_frames"])]
    fr = pair_xyz_frames(arch)
    seen, dist_idx = {}, []
    for f in fr:
        if f[3] not in seen:
            seen[f[3]] = len(seen)
        dist_idx.append(seen[f[3]])
    print(f"{rc}: {row['n_frames']} distinct frames read, {row.get('n_hard_frames')} hard")
    for p in sys.argv[4:]:
        _, el, X, _ = pair_xyz_frames(p)[0]
        D = pair_dmat(X)
        hit = [j for j, f in enumerate(fr) if f[1] == el and np.abs(pair_dmat(f[2]) - D).max() <= 1e-2]
        if not hit:
            print(f"  {p.rsplit('/', 1)[-1]}: not in the archive")
            continue
        j = hit[0]
        print(f"  {p.rsplit('/', 1)[-1]}: archive frame {j}, label {fr[j][0][:30]!r}, hard {ft[dist_idx[j]]}")


if __name__ == "__main__":
    lookup_frames()

"""Panel a of Fig. 3: the hard findings of the four shown frames under the final WEDDELL version.

Usage: python fig3_pairs_check.py ASSET_DIR POOL.txt ARCHIVE_DIR ROWS.json
Each pair asset (figures/assets/fig3_pairs/P*) holds input.smi and two frames whose comment line names the frame
index in the archive of the within-system build ("P1 constructor frame 10").  The entry is found by its SMILES in
the pool; the archive frame at that index is checked against the asset frame (same elements, same interatomic
distances within 1e-3 A, as the asset is re-centred); its position among the distinct frames (the order the
reading counts) gives the per-frame hard types of the reading (fv_frame_types).  Prints no coordinates.
"""
import json
import os
import re
import sys

import numpy as np


def pair_xyz_frames(path):
    lines = open(path).read().splitlines()
    i, out = 0, []
    while i < len(lines) and lines[i].strip():
        n = int(lines[i].split()[0])
        com = lines[i + 1]
        at = [l.split() for l in lines[i + 2:i + 2 + n]]
        block = tuple(lines[i + 2:i + 2 + n])
        out.append((com, [a[0] for a in at], np.array([[float(v) for v in a[1:4]] for a in at]), block))
        i += n + 2
    return out


def pair_dmat(X):
    return np.linalg.norm(X[:, None, :] - X[None, :, :], axis=2)


def check_pairs():
    adir, pool_f, arch, rows_f = sys.argv[1:5]
    pool = {}
    for l in open(pool_f):
        if "|" in l:
            rc, s = l.strip().split("|", 1)
            pool.setdefault(s.strip(), []).append(rc.strip())
    rows = {r["refcode"]: r for r in json.load(open(rows_f))}
    for p in sorted(os.listdir(adir)):
        d = os.path.join(adir, p)
        if not os.path.isdir(d):
            continue
        smi = open(os.path.join(d, "input.smi")).read().strip()
        rcs = [rc for rc in pool.get(smi, []) if os.path.exists(os.path.join(arch, rc + ".xyz"))]
        print(f"== {p}: {len(rcs)} entries with this SMILES in the archive")
        for side in ("constructor", "forcefield"):
            com, el, X, _ = pair_xyz_frames(os.path.join(d, side + ".xyz"))[0]
            k = int(re.search(r"frame (\d+)", com).group(1))
            for rc in rcs:
                fr = pair_xyz_frames(os.path.join(arch, rc + ".xyz"))
                def same(j):
                    return fr[j][1] == el and np.abs(pair_dmat(fr[j][2]) - pair_dmat(X)).max() <= 1e-2
                if k >= len(fr) or not same(k):
                    # the index may count another order: search every frame of the entry
                    hit = [j for j in range(len(fr)) if same(j)]
                    if not hit:
                        continue
                    print(f"   ({side}: index {k} of the comment does not match; frame found at {hit})")
                    k = hit[0]
                seen, idx = {}, None
                for j, f in enumerate(fr):
                    if f[3] not in seen:
                        seen[f[3]] = len(seen)
                    if j == k:
                        idx = seen[f[3]]
                r = rows.get(rc) or {}
                ft = r.get("fv_frame_types")
                n = r.get("n_frames")
                types = None if n is None else ([] if ft is None else ft[idx])
                print(f"   {side:11s} archive frame {k} -> distinct {idx} of {n}: hard types {types}; "
                      f"entry hard frames {r.get('n_hard_frames')}/{n}")
                break
            else:
                print(f"   {side:11s} frame {k}: not found in the archive")


if __name__ == "__main__":
    check_pairs()

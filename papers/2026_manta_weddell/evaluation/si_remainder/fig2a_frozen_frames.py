"""Fig. 2a from the FROZEN build: the constructor frames of one system, their axial donor pair, handedness and hard
findings under the final WEDDELL version; writes the chosen frames for the figure asset.

Usage: python fig2a_frozen_frames.py ROWS_EMITTED.json ARCHIVE_EMITTED_DIR REFCODE OUT_DIR
ROWS_EMITTED / ARCHIVE_EMITTED_DIR: the emitted-order reading and frames (topk_pool_inputs.py), so that the per-frame
hard types align with the frames.  For each constructor frame (polyhedron label, harness probe) of a five-coordinate
metal with two bidentate N,O ligands and one aqua ligand: the axial donor pair (largest donor-metal-donor angle),
classified N,N / N,O / O,O by the elements of the two chelate donors, and a handedness sign (triple product of the
first chelate's N and O and the aqua O, all from the metal; the two chelates are equivalent under the C2 of the
N,N and O,O isomers, and the N,O isomer takes the chelate whose N is axial).  The first frame of each
(class, sign) in emitted order is written as OUT_DIR/NNN__axial_<cls>_<a|b>.xyz with its comment line.
"""
import json
import os
import sys

import numpy as np

sys.path.insert(0, os.path.expanduser("~/agent_workspace/MANTA2/harness"))
from faltung_pfadanteil_ffree_gegen_legacy import _POLY  # noqa: E402
from bauer_je_frame_klassifikation import _KOPF  # noqa: E402

COV = {"H": 0.31, "C": 0.76, "N": 0.71, "O": 0.66, "Br": 1.20, "Zn": 1.22}


def frames_of(path):
    lines = open(path).read().splitlines()
    out, i = [], 0
    while i < len(lines) and lines[i].strip():
        n = int(lines[i].split()[0])
        at = [l.split() for l in lines[i + 2:i + 2 + n]]
        out.append((lines[i + 1], [a[0] for a in at], np.array([[float(v) for v in a[1:4]] for a in at]),
                    lines[i:i + 2 + n]))
        i += n + 2
    return out


def classify_frame(el, X):
    m = el.index("Zn")
    D = np.linalg.norm(X[:, None] - X[None], axis=2)
    donors = [j for j in range(len(el)) if j != m and D[m, j] < 2.6 and el[j] in ("N", "O")]
    # ligand components without the metal
    adj = {j: [k for k in range(len(el)) if k != j and k != m and j != m
               and D[j, k] < 1.25 * (COV.get(el[j], 0.8) + COV.get(el[k], 0.8))] for j in range(len(el))}
    comp, cid = {}, 0
    for s in range(len(el)):
        if s == m or s in comp:
            continue
        st = [s]
        comp[s] = cid
        while st:
            x = st.pop()
            for y in adj[x]:
                if y not in comp:
                    comp[y] = cid
                    st.append(y)
        cid += 1
    by = {}
    for d in donors:
        by.setdefault(comp[d], []).append(d)
    chel = [v for v in by.values() if len(v) == 2]
    aqua = [v[0] for v in by.values() if len(v) == 1 and el[v[0]] == "O"]
    if len(chel) != 2 or len(aqua) != 1 or len(donors) != 5:
        return None
    u = {d: (X[d] - X[m]) / np.linalg.norm(X[d] - X[m]) for d in donors}
    pairs = [(np.degrees(np.arccos(np.clip(u[a] @ u[b], -1, 1))), a, b) for i, a in enumerate(donors)
             for b in donors[i + 1:]]
    ang, a, b = max(pairs)
    if a in aqua or b in aqua:
        return None
    cls = "".join(sorted(el[a] + el[b]))
    cls = {"NN": "NN", "NO": "NO", "OO": "OO"}[cls]
    if cls == "NO":
        lig = next(c for c in chel if any(el[d] == "N" and d in (a, b) for d in c))
    else:
        lig = chel[0]
    n_ = next(d for d in lig if el[d] == "N")
    o_ = next(d for d in lig if el[d] == "O")
    sign = np.sign(np.cross(X[n_] - X[m], X[o_] - X[m]) @ (X[aqua[0]] - X[m]))
    return cls, int(sign), round(float(ang), 1)


def write_fig2a_frames():
    rows_f, adir, rc, out = sys.argv[1:5]
    row = next(r for r in json.load(open(rows_f)) if r.get("refcode") == rc)
    ft = row.get("fv_frame_types") or [[] for _ in range(row["n_frames"])]
    fr = frames_of(os.path.join(adir, rc + ".xyz"))
    assert len(fr) == len(ft), (len(fr), len(ft))
    os.makedirs(out, exist_ok=True)
    seen, k = {}, 0
    for i, (com, el, X, raw) in enumerate(fr):
        m = _KOPF.match(com.strip())
        lab = m.group(3).strip() if m else com
        if not _POLY.match(lab):
            continue
        c = classify_frame(el, X)
        print(f"frame {i:3d} {lab:30s} {c} hard={ft[i]}")
        if c is None:
            continue
        key = (c[0], c[1])
        if key in seen:
            continue
        seen[key] = i
    order = sorted(seen, key=lambda kk: ({"NN": 0, "NO": 1, "OO": 2}[kk[0]], -kk[1]))
    for n, (cls, sg) in enumerate(order):
        i = seen[(cls, sg)]
        nm = f"{n:03d}__axial_{cls}_{'a' if sg > 0 else 'b'}.xyz"
        raw = fr[i][3]
        with open(os.path.join(out, nm), "w") as fh:
            fh.write(raw[0] + "\n" + f"Zn bis(5,7-dibromo-8-quinolinolate) aqua, axial {cls[0]},{cls[1]} isomer "
                     f"(frozen build, emitted frame {i}; final WEDDELL hard types: {ft[i] or 'none'})\n"
                     + "\n".join(raw[2:]) + "\n")
        print(f"wrote {nm} <- frame {i}, hard {ft[i]}")


if __name__ == "__main__":
    write_fig2a_frames()

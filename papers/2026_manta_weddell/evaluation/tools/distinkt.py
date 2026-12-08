#!/usr/bin/env python3
"""distinkt.py -- landing rule points 2 and 4 (user 28.10.2026) on distinct frames (29.10.2026).

Per system and arm: the built frames are reduced to DISTINCT frames (greedy leader clustering in archive order:
a frame is a near-duplicate of an earlier leader when their heavy-atom RMSD after optimal superposition, minimised
over permutations of same-element atoms, is <= THR).  The permutation search is Kabsch + per-element Hungarian
assignment, iterated to a fixed point from the identity start (frames of one system share the atom order) and,
when that start does not reach THR, from 24 principal-axis starts (global symmetry swaps).  Proper rotations only:
mirror images stay distinct.  (Same family as the eye's csd_rmsd_best_isomer.hungarian_kabsch_iter, which seeds
from ten fixed rotations; principal-axis seeds are used here because two frames of one system can differ by an
arbitrary global rotation.  The selftest checks dk_rmsd_multistart <= the eye's value on perturbed copies.)
Exact lower bound used as a prefilter: rms over element-pair classes of the sorted pairwise heavy distances
<= 2 x RMSD, so pairs with bound > THR are never near-duplicates.

clean frame = eye (rows fv_frame_types) without a hard finding AND probe without a severe class
(A_inter A_intrab B_intra C_hstr G_broken D_lost E_extraX); a frame the probe skipped or the eye did not judge is
not clean.  Point 2: clean DISTINCT frames per arm (absolute, and systems where they fall against the first arm).
Point 4: on systems whose frame count is equal in both arms (raw count, and distinct count), hard frames must not
rise (eye hard; probe severe reported alongside).

    python distinkt.py --thr 0.10 [--workers 32] [--json OUT] REF=ARCHIVE_LABEL,ROWS.json,PROBE.jsonl ARM=...
    python distinkt.py --selftest
Prints aggregates and refcodes with frame counts only (no crystal values)."""
import json
import os
import sys
from collections import defaultdict
from itertools import permutations, product
from multiprocessing import Pool
from pathlib import Path

import numpy as np
from scipy.optimize import linear_sum_assignment

R = Path.home() / "agent_workspace/MANTA2/results"
SEVERE = ("A_inter", "A_intrab", "B_intra", "C_hstr", "G_broken", "D_lost", "E_extraX")


# ---------------------------------------------------------------- geometry
def dk_read_frames(path):
    L = Path(path).read_text().splitlines()
    out, i = [], 0
    while i < len(L):
        s = L[i].strip()
        if not s:
            i += 1
            continue
        n = int(s)
        lbl = L[i + 1]
        el, xyz = [], []
        for ln in L[i + 2:i + 2 + n]:
            p = ln.split()
            el.append(p[0])
            xyz.append([float(p[1]), float(p[2]), float(p[3])])
        out.append((lbl, el, np.array(xyz), "\n".join(L[i + 2:i + 2 + n])))
        i += 2 + n
    return out


def dk_heavy(el, X):
    idx = [k for k, e in enumerate(el) if e != "H"]
    return [el[k] for k in idx], X[idx]


def dk_kabsch(A, B):
    """proper rotation Rm minimising |A Rm - B| for centred A, B; returns Rm, rmsd."""
    U, S, Vt = np.linalg.svd(A.T @ B)
    d = np.sign(np.linalg.det(U @ Vt))
    Rm = U @ np.diag([1.0, 1.0, d]) @ Vt
    diff = A @ Rm - B
    return Rm, float(np.sqrt((diff * diff).sum() / len(A)))


def dk_groups(el):
    g = defaultdict(list)
    for k, e in enumerate(el):
        g[e].append(k)
    return {e: np.array(v) for e, v in g.items()}


def dk_refine(A, B, groups, perm, it=12):
    """iterate Kabsch <-> per-element Hungarian from permutation perm (B[perm] matches A); min RMSD seen."""
    best = np.inf
    for _ in range(it):
        Rm, r = dk_kabsch(A, B[perm])
        best = min(best, r)
        AR = A @ Rm
        new = perm.copy()
        for e, ix in groups.items():
            if len(ix) == 1:
                continue
            C = ((AR[ix][:, None, :] - B[ix][None, :, :]) ** 2).sum(-1)
            ri, ci = linear_sum_assignment(C)
            new[ix[ri]] = ix[ci]
        if np.array_equal(new, perm):
            break
        perm = new
    return min(best, dk_kabsch(A, B[perm])[1])


_ROTS = []


def dk_axis_rots():
    if not _ROTS:
        for p in permutations(range(3)):
            for s in product((1, -1), repeat=3):
                M = np.zeros((3, 3))
                for i in range(3):
                    M[i, p[i]] = s[i]
                if np.linalg.det(M) > 0:
                    _ROTS.append(M)
    return _ROTS


def dk_paxes(X):
    _, V = np.linalg.eigh(X.T @ X)
    if np.linalg.det(V) < 0:
        V[:, 0] = -V[:, 0]
    return V


def dk_rmsd_same_order(elA, A, elB, B):
    """identity start (same atom order), refined over same-element permutations."""
    if list(elA) != list(elB):
        return np.inf
    A = A - A.mean(0)
    B = B - B.mean(0)
    return dk_refine(A, B, dk_groups(elA), np.arange(len(A)))


def dk_rmsd_multistart(elA, A, elB, B):
    """24 principal-axis starts (proper rotations), each refined; for differently ordered/rotated structures."""
    if sorted(elA) != sorted(elB):
        return np.inf
    A = A - A.mean(0)
    B = B - B.mean(0)
    byel = defaultdict(list)
    for k, e in enumerate(elB):
        byel[e].append(k)
    B = B[np.array([byel[e].pop(0) for e in elA])]      # B in A's element order
    groups = dk_groups(elA)
    VA, VB = dk_paxes(A), dk_paxes(B)
    best = np.inf
    # principal axes well separated in both structures -> only the 4 proper sign choices can align them;
    # near-degenerate moments (ratio < 1.15) -> all 24 axis permutations/signs
    wa = np.sort(np.linalg.eigvalsh(A.T @ A))
    wb = np.sort(np.linalg.eigvalsh(B.T @ B))
    sep = min(min(w[1] / max(w[0], 1e-9), w[2] / max(w[1], 1e-9)) for w in (wa, wb))
    rots = dk_axis_rots() if sep < 1.15 else [M for M in dk_axis_rots() if np.allclose(np.abs(M), np.eye(3))]
    for M in rots:
        AR = A @ (VA @ M @ VB.T)
        perm = np.arange(len(A))
        for e, ix in groups.items():
            if len(ix) == 1:
                continue
            C = ((AR[ix][:, None, :] - B[ix][None, :, :]) ** 2).sum(-1)
            ri, ci = linear_sum_assignment(C)
            perm[ix[ri]] = ix[ci]
        best = min(best, dk_refine(A, B, groups, perm))
    return best


def dk_invariant(el, X):
    """sorted pairwise distances per element-pair class."""
    D = np.sqrt(((X[:, None, :] - X[None, :, :]) ** 2).sum(-1))
    cls = defaultdict(list)
    for i, j in zip(*np.triu_indices(len(el), 1)):
        a, b = el[i], el[j]
        cls[(a, b) if a <= b else (b, a)].append(D[i, j])
    return {k: np.sort(np.array(v)) for k, v in cls.items()}


def dk_lower_bound(ia, ib):
    """exact lower bound on the permutation-minimised RMSD: rms of sorted pair-distance differences / 2."""
    if ia.keys() != ib.keys():
        return np.inf
    s, n = 0.0, 0
    for k in ia:
        a, b = ia[k], ib[k]
        if len(a) != len(b):
            return np.inf
        s += float(((a - b) ** 2).sum())
        n += len(a)
    return 0.5 * np.sqrt(s / max(1, n))


def dk_leaders(frames, thr, idx=None):
    """greedy leader clustering of heavy-atom frames [(el, X)] restricted to idx; returns the leader indices."""
    idx = list(range(len(frames))) if idx is None else list(idx)
    leaders, inv = [], {}
    for k in idx:
        el, X = frames[k]
        inv[k] = dk_invariant(el, X)
        dup = False
        for L in leaders:
            if dk_lower_bound(inv[k], inv[L]) > thr:
                continue
            elL, XL = frames[L]
            r = dk_rmsd_same_order(el, X, elL, XL)
            if r > thr:
                r = min(r, dk_rmsd_multistart(el, X, elL, XL))
            if r <= thr:
                dup = True
                break
        if not dup:
            leaders.append(k)
    return leaders


# ---------------------------------------------------------------- per system
def dk_flags(row, prow, nf, eye_idx=None):
    """per frame: (hard_eye, severe_probe, clean); None where unjudged."""
    ft = row.get("fv_frame_types")
    if ft is None and int(row.get("n_hard_frames") or 0) == 0:
        ft = [[] for _ in range(nf)]
    ft = list(ft or [])
    pf = {int(f["k"]): f for f in ((prow or {}).get("frames") or []) if "k" in f}
    out = []
    for k in range(nf):
        ke = k if eye_idx is None else eye_idx[k]     # eye frame of archive frame k (eye drops byte-identical copies)
        e = ft[ke] if ke < len(ft) else None
        hard = None if e is None else bool(e)
        f = pf.get(k)
        sev = None if (f is None or "skip" in f) else any(f.get(c) for c in SEVERE)
        f_skip = f is not None and "skip" in f
        out.append((hard, sev, (hard is False) and (sev is False), (hard is False) and (sev is False or f_skip)))
    return out


def dk_system(args):
    rid, arch, row, prow, thr = args
    p = R / f"archive_{arch}" / f"{rid}.xyz"
    if not p.exists():
        return rid, None
    fr = dk_read_frames(p)
    hv = [dk_heavy(el, X) for _, el, X, _b in fr]
    nf = len(hv)
    # the eye reads the archive with each byte-identical atom block once (loop._distinct_frames_copy,
    # DELFIN_EYE_DISTINCT_FRAMES); its per-frame lists are indexed in that reduced order, the probe's in
    # archive order -> map every archive frame to its eye frame (a copy takes its original's verdict)
    first, eye_idx = {}, []
    for _l, _e, _X, blk in fr:
        if blk not in first:
            first[blk] = len(first)
        eye_idx.append(first[blk])
    fl = dk_flags(row, prow, nf, eye_idx)
    clean_idx = [k for k in range(nf) if fl[k][2]]
    clean2_idx = [k for k in range(nf) if fl[k][3]]   # probe-skipped frames judged by the eye alone
    hard_idx = [k for k in range(nf) if fl[k][0]]
    _cap = int(os.environ.get("DK_MAX_FRAMES", "0") or 0)
    _gek = _cap > 0 and len(clean_idx) > _cap
    if _cap > 0 and len(clean_idx) > _cap:
        # Obergrenze fuer alle Werkzeuge gleich (19.11.2026): nur die ersten _cap sauberen Frames (Archivreihenfolge)
        # werden geclustert, die Zahl ist dann eine UNTERGRENZE und das System wird als gekappt gemeldet.
        clean_idx = clean_idx[:_cap]
    if os.environ.get("DK_NUR_ENDPUNKT") == "1":
        # Vergleichslauf (19.11.2026): nur der vorregistrierte Endpunkt "distinkte saubere Frames" wird geclustert,
        # exakt wie sonst; die Zaehlungen ueber ALLE bzw. harte Frames (Landeregel P4, MANTA-Arme) stehen auf -1.
        return rid, {"n": nf, "n_distinct": -1, "n_clean": len([k for k in range(nf) if fl[k][2]]), "clean_gekappt": _gek,
                     "n_clean_distinct": len(dk_leaders(hv, thr, clean_idx)), "n_hard": len(hard_idx),
                     "n_clean2": len(clean2_idx), "n_clean2_distinct": -1, "n_hard_distinct": -1,
                     "n_sev": sum(1 for f in fl if f[1]), "n_unjudged": sum(1 for f in fl if f[0] is None or f[1] is None),
                     "eye_n_frames": row.get("n_frames"), "eye_n_hard": row.get("n_hard_frames"), "n_unique": len(first)}
    return rid, {"n": nf, "n_distinct": len(dk_leaders(hv, thr)), "n_clean": len([k for k in range(nf) if fl[k][2]]),
                 "n_clean_distinct": len(dk_leaders(hv, thr, clean_idx)), "n_hard": len(hard_idx),
                 "n_clean2": len(clean2_idx), "n_clean2_distinct": len(dk_leaders(hv, thr, clean2_idx)),
                 "n_hard_distinct": len(dk_leaders(hv, thr, hard_idx)),
                 "n_sev": sum(1 for f in fl if f[1]), "n_unjudged": sum(1 for f in fl if f[0] is None or f[1] is None),
                 "eye_n_frames": row.get("n_frames"), "eye_n_hard": row.get("n_hard_frames"), "n_unique": len(first)}


def dk_load_arm(spec):
    arch, rows_p, probe_p = spec.split(",")
    rows = {r["refcode"]: r for r in json.load(open(rows_p if "/" in rows_p else R / rows_p))
            if isinstance(r, dict) and "n_frames" in r}
    probe = {}
    for ln in open(probe_p):
        r = json.loads(ln)
        probe[r["rid"]] = r
    return arch, rows, probe


def main(argv):
    if "--selftest" in argv:
        return dk_selftest()
    thr = float(argv[argv.index("--thr") + 1])
    workers = int(argv[argv.index("--workers") + 1]) if "--workers" in argv else 32
    jout = argv[argv.index("--json") + 1] if "--json" in argv else None
    arms = [a.split("=", 1) for a in argv[1:] if "=" in a and not a.startswith("--")]
    data = {lab: dk_load_arm(spec) for lab, spec in arms}
    common = set.intersection(*[set(rows) & set(probe) for _, rows, probe in data.values()])
    common = sorted(rid for rid in common if all((R / f"archive_{data[l][0]}" / f"{rid}.xyz").exists() for l in data))
    if "--only" in argv:                       # restrict to named systems (timing / inspection)
        keep = set(argv[argv.index("--only") + 1].split(","))
        common = [r for r in common if r in keep]
    if os.environ.get("DK_NUR_ENDPUNKT") == "1":
        print("DK_NUR_ENDPUNKT=1: nur distinkte saubere Frames geclustert; n_distinct, n_hard_distinct, n_clean2_distinct = -1")
    print(f"threshold {thr:.3f} A; systems in all arms (eye row + probe row + archive): {len(common)}")
    res = {}
    with Pool(workers) as pl:
        for lab, (arch, rows, probe) in data.items():
            jobs = [(rid, arch, rows[rid], probe.get(rid), thr) for rid in common]
            res[lab] = dict(pl.imap_unordered(dk_system, jobs, chunksize=1))
    labs = [l for l, _ in arms]
    ref = labs[0]
    keys = ("n", "n_distinct", "n_hard", "n_hard_distinct", "n_sev", "n_clean", "n_clean_distinct", "n_clean2",
            "n_clean2_distinct", "n_unjudged")
    print("arm          " + " ".join(f"{k:>16s}" for k in keys) + "  hard/distinct")
    for lab in labs:
        s = {k: sum(res[lab][rid][k] for rid in common) for k in keys}
        print(f"{lab:12s} " + " ".join(f"{s[k]:16d}" for k in keys)
              + f"  {s['n_hard_distinct'] / max(1, s['n_distinct']):.3f}")
    mism = [(lab, rid) for lab in labs for rid in common
            if res[lab][rid]["eye_n_frames"] not in (None, res[lab][rid]["n_unique"])]
    if mism:
        print(f"WARNING: eye n_frames != byte-distinct archive frames in {len(mism)} (arm, system) pairs, e.g. {mism[:5]}")
    for lab in labs[1:]:
        a, b = res[ref], res[lab]
        ca, cb = sum(a[r]["n_clean_distinct"] for r in common), sum(b[r]["n_clean_distinct"] for r in common)
        fell = sorted((b[r]["n_clean_distinct"] - a[r]["n_clean_distinct"], r) for r in common
                      if b[r]["n_clean_distinct"] < a[r]["n_clean_distinct"])
        lost_all = [r for r in common if a[r]["n_clean_distinct"] > 0 and b[r]["n_clean_distinct"] == 0]
        gained = [r for r in common if a[r]["n_clean_distinct"] == 0 and b[r]["n_clean_distinct"] > 0]
        print(f"\n== {ref} -> {lab}")
        print(f"P2 clean distinct frames {ca} -> {cb} ({cb - ca:+d}); systems falling {len(fell)}, rising "
              f"{sum(1 for r in common if b[r]['n_clean_distinct'] > a[r]['n_clean_distinct'])}; "
              f"systems with >= 1 clean distinct frame {sum(1 for r in common if a[r]['n_clean_distinct'])} -> "
              f"{sum(1 for r in common if b[r]['n_clean_distinct'])} (lost {len(lost_all)} {lost_all[:10]}, "
              f"gained {len(gained)})")
        c2a, c2b = sum(a[r]["n_clean2_distinct"] for r in common), sum(b[r]["n_clean2_distinct"] for r in common)
        f2 = sum(1 for r in common if b[r]["n_clean2_distinct"] < a[r]["n_clean2_distinct"])
        print(f"P2b (probe-skipped frames judged by the eye alone) clean distinct {c2a} -> {c2b} ({c2b - c2a:+d}); "
              f"systems falling {f2}; systems with >= 1: {sum(1 for r in common if a[r]['n_clean2_distinct'])} -> "
              f"{sum(1 for r in common if b[r]['n_clean2_distinct'])}")
        print("   largest falls: " + ", ".join(f"{r} {a[r]['n_clean_distinct']}->{b[r]['n_clean_distinct']}"
                                            for _, r in fell[:12]))
        for key, hk, nm in (("n", "n_hard", "raw"), ("n_distinct", "n_hard_distinct", "distinct")):
            eq = [r for r in common if a[r][key] == b[r][key]]
            ha, hb = sum(a[r][hk] for r in eq), sum(b[r][hk] for r in eq)
            up = sorted(((b[r][hk] - a[r][hk]), r) for r in eq if b[r][hk] > a[r][hk])
            dn = sum(1 for r in eq if b[r][hk] < a[r][hk])
            sv = ""
            if key == "n":
                sa, sb = sum(a[r]["n_sev"] for r in eq), sum(b[r]["n_sev"] for r in eq)
                sv = f"; probe severe {sa} -> {sb} ({sb - sa:+d})"
            print(f"P4 ({nm} frame count equal, {len(eq)} systems): hard {ha} -> {hb} ({hb - ha:+d}); "
                  f"systems up {len(up)} / down {dn}{sv}")
            if up:
                print("   up: " + ", ".join(f"{r} +{d}" for d, r in sorted(up, reverse=True)[:12]))
    if jout:
        json.dump({"thr": thr, "arms": dict(arms), "systems": common, "res": res}, open(jout, "w"))


def dk_selftest():
    rng = np.random.default_rng(0)
    el = ["Fe", "N", "N", "C", "C", "C", "O"]
    X = rng.normal(size=(7, 3)) * 2
    Q, _ = np.linalg.qr(rng.normal(size=(3, 3)))
    if np.linalg.det(Q) < 0:
        Q[:, 0] = -Q[:, 0]
    Y = X @ Q + 0.3
    perm = np.array([0, 2, 1, 5, 3, 4, 6])
    assert dk_rmsd_same_order(el, X, el, Y) < 1e-6
    assert dk_rmsd_multistart(el, X, [el[k] for k in perm], Y[perm]) < 1e-6, "permuted copy"
    Z = Y.copy(); Z[3] += 0.5
    r = dk_rmsd_same_order(el, X, el, Z)
    assert dk_lower_bound(dk_invariant(el, X), dk_invariant(el, Z)) <= r + 1e-9, "lower bound violated"
    M = X * np.array([1, 1, -1])                       # mirror image stays distinct
    assert dk_rmsd_multistart(el, X, el, M) > 0.1
    assert dk_leaders([(el, X), (el, Y), (el, Z), (el, M)], 0.05) == [0, 2, 3]
    try:                                               # against the eye's own permutation RMSD
        sys.path.insert(0, str(Path.home() / "agent_workspace/MANTA2/weddell/detectors"))
        import csd_rmsd_best_isomer as CR
        for t in range(20):
            W = (Y + rng.normal(size=Y.shape) * 0.15)[perm]
            mine = dk_rmsd_multistart(el, X, [el[k] for k in perm], W)
            eye = CR.hungarian_kabsch_iter(list(zip(el, X)), list(zip([el[k] for k in perm], W)))["rmsd"]
            assert mine <= eye + 1e-6, (t, mine, eye)
        print("against hungarian_kabsch_iter: 20/20 <=")
    except ImportError:
        print("eye module not importable -- comparison skipped")
    print("selftest ok")


if __name__ == "__main__":
    main(sys.argv)

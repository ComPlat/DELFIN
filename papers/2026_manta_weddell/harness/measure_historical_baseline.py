#!/usr/bin/env python
"""measure_historical_baseline.py — pre-compute the MULTI-METRIC eye verdict of ALL historical pools
so the 50k ship-gate ("is current better than the historical pools?") is instant + NOT RMSD-based.

For every built <refcode>.xyz in every MANTA/POOLS/<pool>/ that has a CCDC crystal, compute the eye's
topology-first multi-metric (NO RMSD as a criterion):
  * topology_correct : does ANY frame match the crystal heavy-atom connectivity graph AND is realistic
                       (Weddell realism < 3)?  = the crystal topology was built.
  * n_broken / n_frames : frames with realism >= 3 (over-strained/torn) — 'jede Struktur perfekt'.
Aggregate per refcode over all pools -> the BEST historical result (topology if ANY pool got it; fewest
broken).  Streamed to ONE file (jsonl, resumable) so it survives interruption and runs beside the 50k.

Output (ONE file): results/historical_eye_baseline.jsonl  — one line per pool*refcode, plus a rolling
per-refcode best in results/historical_eye_best.json at the end.
"""

# Paths of the paper's working tree: PAPER_WORKSPACE (default ~/agent_workspace) and PAPER_HOME
# (default ~) replace the absolute locations of the original runs (see papers/2026_manta_weddell/README.md).
def _paper_path(rel, workspace=False):
    import os as _os
    if workspace:
        base = _os.environ.get('PAPER_WORKSPACE') or _os.path.expanduser('~/agent_workspace')
    else:
        base = _os.environ.get('PAPER_HOME') or _os.path.expanduser('~')
    return _os.path.join(base, rel)

import sys, os, glob, json, hashlib
import numpy as np
M2 = _paper_path("MANTA2", workspace=True)
sys.path.insert(0, M2 + "/weddell/detectors"); sys.path.insert(0, M2 + "/weddell/scorers")
sys.path.insert(0, M2 + "/ccdc_tools"); sys.path.insert(0, _paper_path("ComPlat/DELFIN"))
import whole_system_anomaly as W
import csd_rmsd_best_isomer as R
import ensure_crystals as EC
import metric_coord_shape as MCS          # CN-gate: calibrated donor model (tight C-window)
import delfin.manta._bond_decollapse as bd      # license-clean _is_metal

# COORDINATION-NUMBER GATE (2026-07-06) — SAME as eye.py: a frame that builds the wrong metal-CN is
# NOT topology-correct (the graph-key skips metals -> coord-blind).  Keeps this historical baseline
# consistent with the re-gated OFF/ON so the champion ranking is apples-to-apples.
def _metal_cns(syms, P):
    try:
        ms = [i for i in range(len(syms)) if bd._is_metal(syms[i])]
        return tuple(sorted(len(MCS._donors(list(syms), np.asarray(P, float), m)) for m in ms))
    except Exception:
        return None


def _cns_ok(ccns, syms, P):
    if ccns is None:
        return True
    fc = _metal_cns(syms, P)
    if fc is None or len(fc) != len(ccns):
        return fc == ccns
    return sum(abs(a - b) for a, b in zip(fc, ccns)) <= 1

# CHAMPION POOLS only (the named 50k full builds) — ranking these coordination-aware on a fixed
# COMMON SUBSET is the fair "best pool?" answer; the 240-pool full scan was ~130h + coord-blind.
_CHAMPIONS = [
    "MOGUL-PRIMARY-STABLE-VOLLPOOL50K-bac9070-2026-06-08",
    "HEAD-0121834-clashrank-VOLLPOOL50K-2026-06-12",
    "HEAD-b25c8b4-loop2-VOLLPOOL50K-2026-06-14",
    "golden-6f552e1-fffree-VOLLPOOL50K-2026-06-12",
    "STACK-c1af612-chelate+pucker-VOLLPOOL50K-2026-06-13",
    "FULLSTACK-6835621-VOLLPOOL-2026-06-16",
    "V2R-50K-2026-06-23", "V2-50K-2026-06-22",
    "SHIP-DECOLL-LIGRIGID-50K-2026-06-24", "SHIP-DECOLLAPSE-50K-2026-06-24",
    "ULTIMATE-V13-50k-combined-ff76b01-VOLLPOOL-2026-06-07",
    "FULLSTACK-BESTOFALL-f333bcc9-BEST50K-2026-06-18",
]
_PBASE = _paper_path("MANTA/POOLS", workspace=True)
POOLS = [f"{_PBASE}/{p}/" for p in _CHAMPIONS if os.path.isdir(f"{_PBASE}/{p}")]
# fixed COMMON SUBSET: deterministic sample of refcodes built by current OFF that have a crystal
# (so OFF/ON re-gated on the same set are directly comparable to each champion).
def _common_subset(n=800, seed=42):
    import random
    arc = glob.glob(M2 + "/pools/built/archive_50k_OFF/*.xyz")
    rcs = sorted(os.path.basename(x)[:-4] for x in arc)
    random.Random(seed).shuffle(rcs)
    out = []
    for rc in rcs:
        if len(out) >= n:
            break
        if EC.crystal_path(rc) is not None:
            out.append(rc)
    return set(out)
SUBSET = _common_subset()
OUT = M2 + "/results/historical_champion_cnaware.jsonl"
BEST = M2 + "/results/historical_champion_cnaware_best.json"


def _gkey(syms, P):
    try:
        _, nbr = W._neighbors(list(syms), np.asarray(P, float))
    except Exception:
        return None
    lab = [str(s) for s in syms]
    for _ in range(3):
        lab = [hashlib.md5((lab[i] + "|" + "".join(sorted(lab[j] for j in nbr[i]))).encode()).hexdigest()[:8]
               for i in range(len(syms))]
    return tuple(sorted(lab))


def verdict(frames, csd_heavy_syms, csd_gkey, csd_cns):
    from collections import Counter
    n_broken = 0; topo = False
    tgt = Counter(csd_heavy_syms)
    for _lbl, at in frames:
        s = [a for a, _ in at]; P = np.array([p for _, p in at])
        rs = W.whole_system_realism(s, P)["realism_score"]
        if rs >= 3.0:
            n_broken += 1
            continue
        fh = R.heavy_only(at)
        # topology-correct = ligand-skeleton graph match AND coordination-number match (the CN-gate)
        if Counter(a for a, _ in fh) == tgt and _gkey([a for a, _ in fh], [p for _, p in fh]) == csd_gkey \
                and _cns_ok(csd_cns, s, P):
            topo = True
    return {"topo": topo, "n_broken": n_broken, "n_frames": len(frames)}


def main():
    done_pools = set()
    if os.path.exists(OUT):
        for l in open(OUT):
            try: done_pools.add(json.loads(l)["pool"])
            except Exception: pass
    fh_out = open(OUT, "a")
    for pool_dir in POOLS:
        pool = os.path.basename(pool_dir.rstrip("/"))
        if pool in done_pools:
            continue
        xyzs = [x for x in glob.glob(pool_dir + "*.xyz")
                if os.path.basename(x)[:-4] in SUBSET]   # fixed common subset (fair + fast)
        n_scored = 0
        for xf in xyzs:
            rc = os.path.basename(xf)[:-4]
            c = EC.crystal_path(rc)
            if c is None:
                continue
            try:
                cat = R.parse_xyz_single(__import__("pathlib").Path(str(c)))
                ch = R.heavy_only(cat)
                if not ch:
                    continue
                csd_gkey = _gkey([a for a, _ in ch], [p for _, p in ch])
                csd_cns = _metal_cns([a for a, _ in ch], [p for _, p in ch])
                frames = list(R.parse_xyz_multiframe(xf))
                if not frames:
                    continue
                v = verdict(frames, [a for a, _ in ch], csd_gkey, csd_cns)
                v.update({"pool": pool, "refcode": rc})
                fh_out.write(json.dumps(v) + "\n"); fh_out.flush()
                n_scored += 1
            except Exception:
                continue
        print(f"[hist] {pool}: {n_scored} systems scored", flush=True)
    fh_out.close()
    # aggregate per-refcode BEST historical (topology if any; fewest broken)
    best = {}
    for l in open(OUT):
        try: r = json.loads(l)
        except Exception: continue
        rc = r["refcode"]; b = best.get(rc)
        better = (b is None or (r["topo"] and not b["topo"]) or
                  (r["topo"] == b["topo"] and r["n_broken"] < b["n_broken"]))
        if better:
            best[rc] = {"topo": r["topo"], "n_broken": r["n_broken"], "n_frames": r["n_frames"], "pool": r["pool"]}
    json.dump(best, open(BEST, "w"))
    ntopo = sum(1 for v in best.values() if v["topo"])
    print(f"[hist] DONE: {len(best)} refcodes, {ntopo} build crystal-topology in SOME historical pool -> {BEST}", flush=True)


if __name__ == "__main__":
    main()

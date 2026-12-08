"""Glance into the past — for a refcode, find the BEST historical-pool build vs its CCDC
crystal (scored by the calibration-free localizer), and compare to a current build.

The eye keeps all 240 MANTA/POOLS in view: if any past pool built a system BETTER than
current main (lower symmetry-corrected RMSD-vs-crystal, fewer topology/coordination
defects), that's a recoverable regression.

usage:
  python historical_best.py <REFCODE> [<current_build.xyz>]
  python historical_best.py --scan <REF1,REF2,...> [<current_dir>]   # batch, TSV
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

import sys, os, glob, re
sys.path.insert(0, _paper_path("MANTA2/detectors", workspace=True))
from gen_vs_ref import localize  # noqa: E402

POOLS = _paper_path("MANTA/POOLS", workspace=True)
CCDC = _paper_path("quality_framework/CCDC_all/clean_v2", workspace=True)
KOMBI = _paper_path("MANTA2/EYE/archive/EYE_2026_07_02/kombi", workspace=True)


def _ccdc_ref(rid):
    for c in (f"{KOMBI}/{rid}_4_CCDC.xyz", f"{CCDC}/{rid}.xyz"):
        if os.path.exists(c):
            return c
    return None


def _pool_builds(rid):
    """All historical-pool xyz files for this refcode (filename carries the refcode, often
    decorated e.g. 042-RID.xyz or archive/best_*/RID.xyz)."""
    hits = []
    for pat in (f"{POOLS}/*/*{rid}*.xyz", f"{POOLS}/*/*/*{rid}*.xyz",
                f"{POOLS}/*/*/*/*{rid}*.xyz", f"{POOLS}/*/*/*/*/*{rid}*.xyz"):
        hits += glob.glob(pat)
    # keep only files whose stem's refcode token equals rid (avoid substring collisions)
    out = []
    for h in hits:
        toks = re.findall(r"[A-Z]{6}\d{0,2}", os.path.basename(h))
        if rid in toks:
            out.append(h)
    return sorted(set(out))


def _quality(build, ccdc):
    """Lower is better: (topology_broken, donor_missing, symmRMSD-or-big)."""
    d = localize(build, ccdc)
    if not d:
        return None
    topo = 1 if (d["gvr_n_donor_missing"] > 0 or d["gvr_bond_delta_by_eltpair"]) else 0
    rmsd = d.get("gvr_symm_rmsd_vs_ccdc")
    rmsd = rmsd if rmsd is not None else 9.99          # non-isomorphic (topology changed)
    return (topo, d["gvr_n_donor_missing"], round(rmsd, 3), d)


def best_historical(rid):
    ccdc = _ccdc_ref(rid)
    if not ccdc:
        return None, []
    import hashlib
    scored = []; seen = set()
    for b in _pool_builds(rid):
        try:
            h = hashlib.md5(open(b, "rb").read()).hexdigest()
        except Exception:
            continue
        if h in seen:                                   # identical build across many pools -> score once
            continue
        seen.add(h)
        q = _quality(b, ccdc)
        if q:
            pool = b.replace(POOLS + "/", "").split("/")[0]
            scored.append((q[0], q[1], q[2], pool, b))
    scored.sort()                                       # topo, donor_miss, rmsd
    return (scored[0] if scored else None), scored


def main():
    if sys.argv[1] == "--scan":
        rids = sys.argv[2].split(",")
        cur_dir = sys.argv[3] if len(sys.argv) > 3 else None
        print("refcode\tbest_pool\tbest_topo\tbest_donorMiss\tbest_RMSD\tcurrent_RMSD\tpast_beats_current")
        for rid in rids:
            best, _ = best_historical(rid)
            cur = None
            if cur_dir:
                cf = f"{cur_dir}/{rid}.xyz"
                if os.path.exists(cf) and _ccdc_ref(rid):
                    q = _quality(cf, _ccdc_ref(rid))
                    cur = q[2] if q else None
            if best:
                beats = "YES" if (cur is not None and best[2] < cur - 0.05) else ""
                print(f"{rid}\t{best[3]}\t{best[0]}\t{best[1]}\t{best[2]}\t{cur}\t{beats}")
            else:
                print(f"{rid}\t(no pool build / no CCDC)\t\t\t\t{cur}\t")
        return
    rid = sys.argv[1]
    best, scored = best_historical(rid)
    print(f"{rid}: {len(scored)} historical pool builds vs CCDC")
    for topo, dm, rmsd, pool, _ in scored[:8]:
        print(f"  topo_broken={topo} donor_miss={dm} RMSD={rmsd}  {pool}")
    if len(sys.argv) > 2 and best:
        q = _quality(sys.argv[2], _ccdc_ref(rid))
        cur = q[2] if q else None
        print(f"\ncurrent build RMSD={cur}  |  best historical RMSD={best[2]} ({best[3]})"
              f"  ->  {'PAST IS BETTER (recoverable regression)' if cur is not None and best[2] < cur - 0.05 else 'current >= past'}")


if __name__ == "__main__":
    main()

#!/usr/bin/env python3
"""calibrate_full.py — silence calibration harness for the extended full_verdict battery.

Runs each CANDIDATE single-structure detector RAW on a fixed, class-balanced set of clean
crystals from the user's OWN reference corpus and reports, per detector, how many clean
crystals it fires on (false-positive rate).  A detector must be silent (≈0/48) to wire as
HARD; otherwise it is GATED (tightened) or set ADVISORY (hard=False).  This is the discipline
the existing ~20 adapters already passed.  Not a build — pure measurement, license-clean (no
ccdc import).

Two inputs, both the user's own data (see delfin.weddell._config):
  --crystals DIR   folder of reference crystal structures as <id>.xyz files
                   (default: WEDDELL_CRYSTAL_DIR / EYE_CCDC_DIR)
  --pool FILE      text file with one <id>|<SMILES> (or <id>;<SMILES>) line per system, so a
                   crystal id can be paired with its SMILES for the SMILES-referenced probes
                   (default: WEDDELL_SMILES_POOL / EYE_SMILES_POOL)
  --calset FILE    optional list of crystal ids (one per line) forming the fixed calibration
                   set for `raw` and `full`; without it a deterministic random sample of 48
                   crystals from --crystals is used

Usage:  python3 -m delfin.weddell.tools.calibrate_full [raw|full|big [N]|sens [N]] [--crystals DIR] [--pool FILE]
  raw   -> baseline: call each candidate detector directly, count clean fires (default)
  full  -> run full_verdict.run_full on the set, report per_detector + n_hard (post-wiring)
  big   -> broad false-positive audit on N random clean crystals
  sens  -> detection rate on injected construction defects over N random clean crystals
"""
import os, sys, warnings
warnings.filterwarnings("ignore")
import numpy as np  # noqa: E402
from delfin.weddell import _config  # noqa: E402

CCDC = _config.crystal_dir()      # folder of <id>.xyz reference crystals (may be None)
BATCH = _config.smiles_pool()     # <id>|<SMILES> pool file (may be None)

CALSET = []                       # crystal ids of the fixed calibration set (--calset FILE)
CALSET_SIZE = 48                  # size of the deterministic fallback sample when no --calset is given

_SMI = {}


def _load_smiles():
    """Fill _SMI from the pool file once (``<id>|<SMILES>`` or ``<id>;<SMILES>`` lines)."""
    if _SMI or not BATCH or not os.path.exists(BATCH):
        return
    for _l in open(BATCH):
        for _sep in ("|", ";"):
            if _sep in _l:
                _r, _s = _l.rstrip().split(_sep, 1)
                _SMI.setdefault(_r.strip(), _s.strip())
                break


def _require_crystals():
    if not CCDC or not os.path.isdir(CCDC):
        sys.exit("calibrate_full: no reference crystal folder (pass --crystals DIR or set "
                 "WEDDELL_CRYSTAL_DIR)")


def _read_frame0(path):
    L = open(path).read().splitlines(); n = int(L[0].split()[0]); s = []; P = []
    for ln in L[2:2 + n]:
        t = ln.split()
        if len(t) >= 4:
            s.append(t[0]); P.append([float(x) for x in t[1:4]])
    return s, np.array(P, float)


def _load():
    """The fixed calibration set: the ids of --calset, or a deterministic sample when none is given."""
    _require_crystals()
    _load_smiles()
    if not CALSET:
        return _load_big(CALSET_SIZE)
    out = []
    for rid in CALSET:
        p = os.path.join(CCDC, rid + ".xyz")
        if not os.path.exists(p):
            continue
        s, P = _read_frame0(p)
        out.append((rid, s, P, _SMI.get(rid)))
    return out


def _load_big(n=600, seed=42):
    """Large RANDOM clean-crystal sample — the lesson of the pi-detector: 48 is too small to
    expose false positives that only surface on a broad set. Deterministic (fixed seed)."""
    import random
    _require_crystals()
    _load_smiles()
    files = sorted(f[:-4] for f in os.listdir(CCDC) if f.endswith(".xyz"))
    random.Random(seed).shuffle(files)
    out = []
    for rid in files:
        if len(out) >= n:
            break
        try:
            s, P = _read_frame0(os.path.join(CCDC, rid + ".xyz"))
        except Exception:
            continue
        out.append((rid, s, P, _SMI.get(rid)))
    return out


def _atoms_T(s, P):
    return [(s[i], float(P[i][0]), float(P[i][1]), float(P[i][2])) for i in range(len(s))]


def _xyz_str(s, P):
    return f"{len(s)}\n\n" + "\n".join(f"{s[i]} {P[i][0]:.6f} {P[i][1]:.6f} {P[i][2]:.6f}"
                                       for i in range(len(s)))


# --- candidate raw probes: name -> fn(rid,s,P,smi)->int(n_violations) -----------------
def _probes():
    probes = {}

    def donor_h(s, P, smi):
        from delfin.weddell.detectors import find_donor_h_toward_metal as m
        r = m.analyze_frame(list(s), np.asarray(P, float))
        return (r or {}).get("n_folded", 0)
    probes["find_donor_h_toward_metal"] = donor_h

    def methyl(s, P, smi):
        from delfin.weddell.detectors import find_methyl_angle_quality as m
        return m.detect_broken_methyls(list(s), np.asarray(P, float)).get("n_broken_methyls", 0)
    probes["find_methyl_angle_quality"] = methyl

    def sp3cd(s, P, smi):
        from delfin.weddell.detectors import find_sp3_carbon_donor_geometry as m
        return m._scan_frame(_atoms_T(s, P)).get("n_violations", 0)
    probes["find_sp3_carbon_donor_geometry"] = sp3cd

    def sp3g(s, P, smi):
        from delfin.weddell.detectors import find_sp3_geometry as m
        return m.analyze_frame(_atoms_T(s, P)).get("n_sp3_bad", 0)
    probes["find_sp3_geometry"] = sp3g

    def hclash(s, P, smi):
        from delfin.weddell.detectors import find_h_clash as m
        return len(m.find_h_clash(_atoms_T(s, P)))
    probes["find_h_clash"] = hclash

    def tmc(s, P, smi):
        from delfin.weddell.detectors import find_tmc_bond_sanity as m
        r = m.analyze_frame(_atoms_T(s, P)) if hasattr(m, "analyze_frame") else None
        return (r or {}).get("n_implausible", 0)
    probes["find_tmc_bond_sanity_frame"] = tmc

    def donorcol(s, P, smi):
        from delfin.weddell.detectors import metric_donor_collapse as m
        return len(m.donor_collapse_violations(list(s), np.asarray(P, float)))
    probes["metric_donor_collapse"] = donorcol

    def haxis(s, P, smi):
        from delfin.weddell.detectors import metric_h_axis as m
        return len(m.h_axis_violations(list(s), np.asarray(P, float)))
    probes["metric_h_axis"] = haxis

    def mddir(s, P, smi):
        from delfin.weddell.detectors import metric_md_direction as m
        return len(m.md_direction_violations(list(s), np.asarray(P, float)))
    probes["metric_md_direction"] = mddir

    def mdshort(s, P, smi):
        from delfin.weddell.detectors import metric_md_short_collapse as m
        return len(m.md_short_collapse_violations(list(s), np.asarray(P, float)))
    probes["metric_md_short_collapse"] = mdshort

    def mstereo(s, P, smi):
        from delfin.weddell.detectors import metric_stereo as m
        return len(m.stereo_violations(list(s), np.asarray(P, float), smi))
    probes["metric_stereo(smi)"] = mstereo

    def mstereo_geom(s, P, smi):
        from delfin.weddell.detectors import metric_stereo as m
        return len(m.stereo_violations(list(s), np.asarray(P, float), None))
    probes["metric_stereo(geom)"] = mstereo_geom

    def ligangle(s, P, smi):
        from delfin.weddell.detectors import compute_ligand_angles as m
        atoms_sp = [(s[i], np.asarray(P[i], float)) for i in range(len(s))]
        return len(m.coord_angle_realism_check(atoms_sp))
    probes["compute_ligand_angles"] = ligangle

    def mcoordgeom(s, P, smi):
        from delfin.weddell.detectors import metric_coord_geom as m
        return len(m.coord_geom_violations(list(s), np.asarray(P, float)))
    probes["metric_coord_geom"] = mcoordgeom

    def amineh(s, P, smi):
        from delfin.weddell.detectors import find_amine_h_orientation as m
        vs = m.find_amine_h_violations(_atoms_T(s, P))
        return sum(1 for v in vs if v.get("n_h_pointing_toward_m", 0) > 0)
    probes["find_amine_h_orientation"] = amineh

    def triangle(s, P, smi):
        from delfin.weddell.detectors import find_triangle_h as m
        return len(m.find_triangle_h_in_frame(_atoms_T(s, P)))
    probes["find_triangle_h"] = triangle

    def hapto_unit(s, P, smi):
        from delfin.weddell.detectors import metric_hapto_unit as m
        return len(m.hapto_unit_violations(list(s), np.asarray(P, float)))
    probes["metric_hapto_unit"] = hapto_unit

    def dimcol(s, P, smi):
        from delfin.weddell.detectors import find_ligand_dimension_collapse as m
        return m.detect_collapse(list(s), np.asarray(P, float)).get("n_collapse_violations", 0)
    probes["find_ligand_dimension_collapse"] = dimcol

    def milc(s, P, smi):
        from delfin.weddell.detectors import metric_inter_ligand_clash as m
        return len(m.inter_ligand_clash_violations(list(s), np.asarray(P, float)))
    probes["metric_inter_ligand_clash"] = milc

    def metspec(s, P, smi):
        from delfin.weddell.detectors import find_metal_specific as m
        recs = m.analyse_frame(_atoms_T(s, P))
        n = 0
        for r in recs:
            for k, sub in r.items():
                if isinstance(sub, dict) and sub.get("flag") not in (None, "ok") and sub.get("applicable", True):
                    n += 1
        return n
    probes["find_metal_specific"] = metspec

    return probes


# SMILES-referenced probes (may auto-skip on crystals via order mismatch)
def _smi_probes():
    probes = {}

    def topodiag(s, P, smi):
        if not smi:
            return None
        from delfin.weddell.detectors import find_topology_diagnostic_v2 as m
        r = m.analyze_frame(list(s), [tuple(P[i]) for i in range(len(s))], smi)
        if "error" in r:
            return -1  # skipped
        return r.get("n_missing", 0) + r.get("n_extra", 0)
    probes["find_topology_diagnostic_v2"] = topodiag

    def stereocip(s, P, smi):
        if not smi:
            return None
        from delfin.weddell.detectors import stereo_consistency as m
        r = m.stereo_consistency_report(_xyz_str(s, P), smi)
        ok = r.get("ok")
        if ok is None:
            return -1
        return r.get("n_mismatched_centers", 0) + r.get("n_mismatched_bonds", 0)
    probes["stereo_consistency"] = stereocip

    def cnm(s, P, smi):
        if not smi:
            return None
        from delfin.weddell.detectors import cn_match as m
        try:
            exp = m.expected_cn_from_smiles(smi)
            obs = m.observed_cn_in_frame(_atoms_T(s, P))
            r = m.compare_cn(exp, obs)
        except Exception:
            return -1
        miss = r.get("missing_donors") or []
        extra = r.get("extra_donors") or []
        over = r.get("over_coordinated") or []
        n = (len(miss) if isinstance(miss, list) else miss) + \
            (len(extra) if isinstance(extra, list) else extra) + \
            (len(over) if isinstance(over, list) else over)
        return n
    probes["cn_match"] = cnm

    def mmd(s, P, smi):
        if not smi:
            return None
        from delfin.weddell.detectors import mm_distance_check as m
        r = m.mm_distance_report(_xyz_str(s, P), smi)
        pairs = r.get("pairs") or []
        return sum(p.get("n_violations", 0) if isinstance(p.get("n_violations"), int)
                   else (0 if p.get("ok", True) else 1) for p in pairs)
    probes["mm_distance_check"] = mmd

    def fgr(s, P, smi):
        if not smi:
            return None
        from delfin.weddell.detectors import functional_group_realism as m
        r = m.equivalent_neighbor_consistency(_xyz_str(s, P), smi)
        return r.get("n_bond_violations", 0) + r.get("n_angle_violations", 0)
    probes["functional_group_realism"] = fgr

    def dih(s, P, smi):
        if not smi:
            return None
        from delfin.weddell.detectors import dihedral_realism as m
        r = m.eclipsed_dihedral_report(_xyz_str(s, P), smi)
        return r.get("n_eclipsed", 0)
    probes["dihedral_realism"] = dih

    def hapto_cnt(s, P, smi):
        if not smi:
            return None
        from delfin.weddell.detectors import hapto_count_match as m
        r = m.hapto_count_match_report(_xyz_str(s, P), smi)
        if r.get("ok") is None:
            return -1
        return r.get("n_violations", 0)
    probes["hapto_count_match"] = hapto_cnt

    return probes


def raw():
    data = _load()
    print(f"# calibration set: {len(data)} clean crystals (of {len(CALSET) or CALSET_SIZE} requested)\n")
    print(f"{'detector':38s} {'fires/N':>8s}  {'skips':>5s}  examples")
    all_probes = list(_probes().items()) + list(_smi_probes().items())
    for name, fn in all_probes:
        fires = 0; skips = 0; ex = []
        for rid, s, P, smi in data:
            try:
                n = fn(s, P, smi)
            except Exception as e:
                ex.append(f"{rid}!{type(e).__name__}")
                continue
            if n is None:
                skips += 1
            elif n == -1:
                skips += 1
            elif n > 0:
                fires += 1
                if len(ex) < 6:
                    ex.append(f"{rid}({n})")
        print(f"{name:38s} {fires:3d}/{len(data):<4d}  {skips:5d}  {', '.join(ex)}")


def full():
    from delfin.weddell.detectors import full_verdict as FV
    data = _load()
    from collections import Counter
    per = Counter(); hard_fire = 0; hard_ex = []
    firing_dets = Counter()
    for rid, s, P, smi in data:
        r = FV.run_full(s, P, smi)
        for k, v in r["per_detector"].items():
            per[k] += v
        if r["n_hard"] > 0:
            hard_fire += 1
            hard_ex.append(f"{rid}:nhard={r['n_hard']}")
            for m in r["findings"]:
                if m.get("hard"):
                    for src in m["sources"]:
                        firing_dets[src] += 1
    print(f"# full_verdict.run_full over {len(data)} clean crystals")
    print(f"n_hard>0 on: {hard_fire}/{len(data)} crystals")
    for e in hard_ex:
        print("   ", e)
    print("\nper_detector totals (raw findings emitted, pre-dedup):")
    for k, v in sorted(per.items(), key=lambda x: -x[1]):
        print(f"   {k:30s} {v}")
    print("\nhard-source contributions to n_hard (post-dedup):")
    for k, v in firing_dets.most_common():
        print(f"   {k:30s} {v}")


def sens(n=200):
    """TWO-SIDED calibration — the OTHER half of `big`.  `big` proves the eye is SILENT on clean
    crystals (no false alarms).  `sens` proves it is SHARP: take clean crystals, inject the defects
    construction actually makes (collapse / decoord / torn / clash + hapto-specific slip / metal-
    in-plane / pucker), and measure the DETECTION rate.  A defect the eye misses = a blindspot to
    sharpen.  Universal defects hit every structure; hapto defects only structures with an η-ring."""
    from delfin.weddell.detectors import full_verdict as FV
    from delfin.weddell.detectors import find_pi_coordination_geometry as _PI
    from collections import defaultdict
    _MET = set("Sc Ti V Cr Mn Fe Co Ni Cu Zn Y Zr Nb Mo Tc Ru Rh Pd Ag Cd La Ce Pr Nd Sm Eu Gd "
               "Tb Dy Ho Er Yb Lu Th U Hf Ta W Re Os Ir Pt Au Hg Na K Ca Mg".split())

    _cur_smi = [None]  # set per structure below

    def _fires(s, P):
        try:
            return FV.run_full(s, np.asarray(P, float), _cur_smi[0])["n_hard"] > 0
        except Exception:
            return False

    def _bonds(s, P):
        import delfin.manta._bond_decollapse as bd
        return bd._geometric_bonds(s, P)

    def _eta_ring(s, P):
        # a metal-capped 5/6 all-C ring via the pi detector's own ring finder (clean single ring)
        mets = [i for i in range(len(s)) if s[i] in _MET]
        for m in mets:
            for ring in _PI._rings(s, P):
                cs = [ri for ri in ring if np.linalg.norm(P[ri] - P[m]) < 2.7]
                if len(cs) >= 5:
                    return m, list(ring)
        return None, None

    data = _load_big(n)
    hit = defaultdict(int); tot = defaultdict(int); miss = defaultdict(list)

    def _rec(defect, rc, fired):
        tot[defect] += 1
        if fired:
            hit[defect] += 1
        elif len(miss[defect]) < 10:
            miss[defect].append(rc)

    for rc, s, P, smi in data:
        _cur_smi[0] = smi   # real-use: the eye sees the SMILES (topology/CN checks active)
        mets = [i for i in range(len(s)) if s[i] in _MET]
        # ---- universal defects (any structure) ----
        # 1) collapse a real bond to ~55% length (HEAVY-HEAVY only: the eye intentionally ignores
        #    X-ray-unreliable H bonds, so an H-bond mutation is not a valid sensitivity probe)
        bs = [(a, b) for a, b in _bonds(s, P) if s[a] != "H" and s[b] != "H"]
        if bs:
            i, j = bs[len(bs) // 2]
            Pm = P.copy(); Pm[j] = P[i] + (P[j] - P[i]) * 0.55
            _rec("collapse", rc, _fires(s, Pm))
            # 2a) MILD torn: stretch a bond to 1.4x (realistic construction tear, in-window)
            Pm = P.copy(); Pm[j] = P[i] + (P[j] - P[i]) * 1.4
            _rec("torn_mild", rc, _fires(s, Pm))
            # 2b) GROSS torn: 1.7x (known hard gap — 2nd-sphere-contact ambiguity, documented)
            Pm = P.copy(); Pm[j] = P[i] + (P[j] - P[i]) * 1.7
            _rec("torn_gross", rc, _fires(s, Pm))
        # 3) clash: drive two non-bonded heavy atoms together (0.8 A)
        heavy = [k for k in range(len(s)) if s[k] != "H"]
        if len(heavy) >= 2:
            a, b = heavy[0], heavy[len(heavy) // 2]
            if a != b:
                Pm = P.copy(); v = P[b] - P[a]; nv = np.linalg.norm(v)
                if nv > 1e-3:
                    Pm[b] = P[a] + v / nv * 0.8
                    _rec("clash", rc, _fires(s, Pm))
        # 4) decoordinate a metal donor (push the nearest donor to 3.6 A)
        if mets:
            m = mets[0]
            don = sorted((float(np.linalg.norm(P[k] - P[m])), k) for k in range(len(s))
                         if k != m and s[k] != "H")
            if don and don[0][0] < 3.0:
                k = don[0][1]; Pm = P.copy(); v = P[k] - P[m]; Pm[k] = P[m] + v / np.linalg.norm(v) * 3.8
                _rec("decoord_metal", rc, _fires(s, Pm))
        # ---- hapto defects (only η-ring structures) ----
        m, ring = _eta_ring(s, P)
        if m is not None:
            pts = P[ring]; c = pts.mean(0); nrm = np.linalg.svd(pts - c)[2][2]
            rad = float(np.mean([np.linalg.norm(p - c) for p in pts]))
            # metal into the ring plane
            Pm = P.copy(); Pm[m] = c + 0.05 * nrm
            _rec("hapto_metal_in_plane", rc, _fires(s, Pm))
            # slip the ring laterally off the metal
            lat = np.cross(nrm, [1, 0, 0]); lat = lat / (np.linalg.norm(lat) + 1e-9)
            Pm = P.copy()
            for k in ring:
                Pm[k] = P[k] + lat * 1.6
            _rec("hapto_slip", rc, _fires(s, Pm))
            # pucker the ring
            Pm = P.copy()
            for ii, k in enumerate(ring):
                Pm[k] = P[k] + nrm * (0.4 if ii % 2 else -0.4)
            _rec("hapto_pucker", rc, _fires(s, Pm))

    print(f"# SENSITIVITY (detection rate on injected construction defects, {len(data)} clean crystals)")
    print(f"{'defect':24s} {'detect':>10s}   blind-examples")
    for d in ("collapse", "torn_mild", "torn_gross", "clash", "decoord_metal",
              "hapto_metal_in_plane", "hapto_slip", "hapto_pucker"):
        if tot[d]:
            rate = 100 * hit[d] / tot[d]
            flag = "  <-- BLINDSPOT" if rate < 85 else ""
            print(f"{d:24s} {hit[d]:4d}/{tot[d]:<4d} {rate:4.0f}%  {' '.join(miss[d][:6])}{flag}")


def big(n=600):
    """Broad FP audit: run the whole battery on N random clean crystals and report, per
    detector, on how many crystals it fires (a hidden-FP finder — this is what would have caught
    the pi-detector's sigma-aryl false positives at 40-sample calibration time)."""
    from delfin.weddell.detectors import full_verdict as FV
    from collections import Counter
    data = _load_big(n)
    tier_of = {k: t for k, _, t, _, _ in FV._REGISTRY}
    tier_of["core"] = "core"
    fires = Counter()          # crystals with >=1 raw finding, per detector
    hard_fires = Counter()     # crystals with a HARD/topology/core finding, per detector
    ex = {}
    nhard_crystals = 0
    for rid, s, P, smi in data:
        try:
            r = FV.run_full(s, P, smi)
        except Exception:
            continue
        seen = set()
        for k, v in r["per_detector"].items():
            if v > 0:
                fires[k] += 1
        if r["n_hard"] > 0:
            nhard_crystals += 1
        for m in r["findings"]:
            if m.get("hard"):
                for src in m["sources"]:
                    if src not in seen:
                        hard_fires[src] += 1; seen.add(src)
                        ex.setdefault(src, []).append(rid)
    N = len(data)
    print(f"# BROAD FP AUDIT — full_verdict battery over {N} random clean crystals")
    print(f"# crystals with ANY hard finding: {nhard_crystals}/{N} ({100*nhard_crystals/max(N,1):.1f}%)\n")
    print(f"{'detector':30s} {'tier':9s} {'hard-FP/N':>10s} {'anyfire/N':>10s}  examples")
    keys = sorted(set(list(fires) + list(hard_fires)),
                  key=lambda k: (-hard_fires.get(k, 0), -fires.get(k, 0)))
    for k in keys:
        t = tier_of.get(k, "gated")
        flag = "  <-- HARD FP!" if (t in ("hard", "topology", "core") and hard_fires.get(k, 0) > 0) else ""
        print(f"{k:30s} {t:9s} {hard_fires.get(k,0):5d}/{N:<4d} {fires.get(k,0):5d}/{N:<4d}  "
              f"{', '.join(ex.get(k, [])[:6])}{flag}")


if __name__ == "__main__":
    import argparse
    _ap = argparse.ArgumentParser(description="silence/sensitivity calibration of the full_verdict battery "
                                              "on the user's own clean crystals")
    _ap.add_argument("mode", nargs="?", default="raw", choices=["raw", "full", "big", "sens"])
    _ap.add_argument("n", nargs="?", type=int, default=None, help="sample size for big/sens")
    _ap.add_argument("--crystals", default=None,
                     help="folder of reference crystal <id>.xyz files (default: WEDDELL_CRYSTAL_DIR)")
    _ap.add_argument("--pool", default=None,
                     help="<id>|<SMILES> pool file pairing crystal ids with SMILES (default: WEDDELL_SMILES_POOL)")
    _ap.add_argument("--calset", default=None,
                     help="file with one crystal id per line: the fixed calibration set for raw/full")
    _a = _ap.parse_args()
    if _a.crystals:
        CCDC = _a.crystals
    if _a.pool:
        BATCH = _a.pool
    if _a.calset:
        CALSET = [l.strip().split()[0] for l in open(_a.calset) if l.strip() and not l.startswith("#")]
    mode = _a.mode
    if mode == "full":
        full()
    elif mode == "big":
        big(_a.n if _a.n is not None else 600)
    elif mode == "sens":
        sens(_a.n if _a.n is not None else 200)
    else:
        raw()

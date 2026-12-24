"""Generator of WEDDELL's embedded crystal statistics (``_embedded_bands.json``).

Some WEDDELL detectors keep crystal-measured numbers in their code instead of a
calibration file: element-pair bond floors, p99.9 torsion windows, hydrogen
geometry tails, metal-ligand ratios, ...  This module measures exactly those
statistics on a folder of crystal structures, with the procedure each detector
documents (same quantity, same perception code -- the detector's own functions
are called --, same percentile, same sample size and seed, same minimum count),
and writes them as ONE table.  Behind ``WEDDELL_COD_RECAL`` the detectors read
the table instead of their built-in numbers (``delfin/weddell/detectors/_cod_recal.py``).

The shipped table ``delfin/weddell/calibration/_embedded_bands.json`` is built
from the COD metal set of the WEDDELL tables::

    python -m delfin.crystaltables.generators.weddell_embedded build \\
        --corpus /path/to/cod_metal_xyz --ids delfin/weddell/calibration/cod/cod_metal.ids.gz \\
        --exclude-suffix 0 --part calib \\
        --source "COD 2026-05-21 (Crystallography Open Database, CC0), ..." \\
        --out _embedded_bands.json --workers 16

A CSD licence holder builds the same table from the CSD export
(``tools/calibration/export_csd_corpus.py``) with ``--corpus <export> --source "CSD <version> ..."``
and ``--out`` OUTSIDE the repository (the ``weddell/`` folder of
``delfin crystal-tables``, i.e. ``WEDDELL_CALIBRATION_DIR``); WEDDELL then reads
that table instead of the shipped one.  Without ``--part`` every structure of
the corpus is used.

Corpus split (``--part``): ids ending in ``--exclude-suffix`` are never read
(the project's lockbox); the rest is split by ``crc32(<split-seed>:<id>) %
--holdout-mod``: residue 0 is the hold-out part (``holdout``), every other
residue the calibration part (``calib``).  ``split`` writes both id lists.

Keys with fewer observations than the table's minimum count get NO value: the
detector then applies its rule for a key it does not know (its default or its
covalent-radii fallback); such keys are listed under ``thin`` with their count.
"""
from __future__ import annotations

import argparse
import gzip
import json
import math
import os
import random
import sys
import zlib
from multiprocessing import Pool

import numpy as np

TABLE_NAME = "_embedded_bands.json"
FORMAT_VERSION = 1
MIN_N_DEFAULT = 30          # below this a percentile is a handful of structures, not a statistic

# Which detector family each table belongs to (the WEDDELL_COD_RECAL families).
FAMILY = {
    "too_short_floors_min": "bond", "too_short_floors_oldmin": "bond", "too_short_floors": "bond",
    "neosilyl_mcsi_max": "bond",
    "conj_type_thr": "torsion", "conj_jag_tol": "torsion",
    "mco_lo": "angle", "pyr_ctx_thr": "angle",
    "h_arom_oop_tol": "h", "h_sp3_collapse_min": "h", "h_methyl_hch_sum_min": "h",
    "xh_m_h_min": "h", "donor_h_fold_deg": "h", "methyl_angle_tol": "h",
    "mba_k_elem": "ml", "mba_sib_ratio": "ml", "mba_trans_ratio": "ml", "coord_angle_flag": "ml",
    "rgn_floor": "rest", "two_coord_linear_flag": "rest", "two_coord_ideal": "rest",
    "two_coord_sharp_flag": "rest",
}

# (sample size, seed) of each measurement, as documented by the detector that reads it.  0 = every
# structure of the corpus: used where the documented sample was an accident of what was at hand (the
# 5733 paired crystals; 3000 / 800-structure samples) and leaves rare keys with a few dozen observations,
# so that a tail percentile or a minimum would be one structure (measured on the COD: the 5733-sample
# C-S minimum sits 0.15 A above real thiocarbonyls; 5 of 12 shapes thin at 800).
SAMPLES = {
    "too_short_min": (0, 0),        # too_short_bonds._FLOORS_MIN (first made on 5733 paired crystals)
    "too_short_raw": (40000, 0),    # too_short_bonds._FLOORS / _FLOORS_OLDMIN: 40 000 structures
    "neosilyl": (0, 0),             # whole_system_anomaly sp3-donor M-C-Si: every structure
    "carbonyl": (0, 0),             # full_verdict M-CO band: every structure
    "pyramid": (50000, 0),          # full_verdict._PYR_CTX_THR: 50 000 structures
    "conj_type": (40000, 0),        # conjugated_torsion --calibrate: 40 000, seed 0
    "conj_jag": (0, 0),             # conjugated_torsion --calibrate-planar (first made on 3000)
    "h_anomaly": (40000, 1),        # find_h_anomaly: 40 000, seed 1
    "xh": (0, 0),                   # find_xh_integrity M_H_MIN: every structure
    "donor_h": (25000, 42),         # find_donor_h_toward_metal --calibrate: 25 000, seed 42
    "methyl": (25000, 0),           # find_methyl_angle_quality: 25 000
    "mba": (20000, 0),              # metal_bond_asymmetry: 20 000
    "coord_angle": (0, 42),         # find_coord_angle_rmsd --calibrate (first made on 800, seed 42)
    "rgn": (0, 0),                  # ring_piercing (first made on about 3000)
    "two_coord": (30000, 0),        # metric_two_coord_angle: 30 000
}

# Hand rules of the detectors that sit on top of a statistic (chemistry or a margin, not data).
# too_short_bonds: pairs whose real shortest bond is a populated multiple bond -> the floor stays
# below that bond (the detector's "MB-lowered" values; chemistry: the known shortest real bond).
MB_LOWERED = {("C", "C"): 1.160, ("C", "P"): 1.520, ("C", "S"): 1.480, ("N", "N"): 1.090,
              ("B", "B"): 1.490, ("C", "Se"): 1.690, ("Si", "Si"): 2.230, ("P", "Se"): 2.050}
# too_short_bonds "narrow" pairs (floor just below the clean minimum) and "floor = min" pairs.
NARROW = {("N", "Si"), ("Br", "C"), ("O", "Si"), ("As", "C"), ("B", "O"), ("C", "Sn"), ("C", "I"),
          ("S", "S")}
FLOOR_IS_MIN = {("P", "P"), ("C", "Te")}
NARROW_GAP = 0.02
# full_verdict._PYR_CTX_THR = clean maximum of the context + the detector's margin.
PYR_MARGIN = {"vinyl_C": 2.1, "generic_sp2_C": 1.8, "generic_sp2_N": 2.4, "amide_N": 2.7,
              "imine_N": 3.0, "iminium_C": 3.2, "carbonyl_C": 3.7, "generic_sp2_O": 3.8,
              "aromatic_C": 2.3, "aromatic_N": 3.5}
# metric_two_coord_angle: LINEAR_FLAG = ceil(p99.9) + margin, SHARP_FLAG = floor(p0.1) - margin.
TWO_COORD_LIN_MARGIN = {"O": 10.0, "S": 12.0, "Se": 15.0, "Te": 16.0, "N": 7.0}
TWO_COORD_SHARP_MARGIN = {"O": 8.0, "S": 6.0, "Se": 6.0, "Te": 6.0, "N": 9.0}
# Values set by hand inside / above a clean percentile bracket: kept while the new corpus still puts
# them there, else moved to the bracket's middle (inside) or to the bracket + the detector's margin (above).
HAND_INSIDE = {"h_methyl_hch_sum_min": (280.0, 0.001, 0.01),     # sum of HCH, between p0.001 and p0.01
               "methyl_angle_tol": (25.0, 99.9, 99.99)}          # max |HCH - 109.47|, between p99.9 and p99.99
HAND_ABOVE = {"mba_sib_ratio": (1.40, 99.99, 0.04),              # above p99.99 (+0.04)
              "mba_trans_ratio": (1.33, 99.99, 0.07)}            # above p99.99 (+0.07)


# --------------------------------------------------------------------------- corpus
def _read_ids(path):
    opener = gzip.open if path.endswith(".gz") else open
    out = []
    with opener(path, "rt", encoding="utf-8") as fh:
        for ln in fh:
            s = ln.strip()
            if not s or s.startswith("#"):
                continue
            s = os.path.basename(s.split("|")[0].split(";")[0].split()[0])
            if s.endswith(".xyz"):
                s = s[:-4]
            if s.startswith("COD"):
                s = s[3:]
            out.append(s)
    return out


def holdout_residue(rid: str, seed: str, mod: int) -> int:
    return zlib.crc32(f"{seed}:{rid}".encode()) % mod


def corpus_parts(corpus, ids=None, exclude_suffix="", holdout_mod=5, split_seed="codrecal2412"):
    """Sorted (calib, holdout) id lists of the corpus folder (only ids with a non-empty xyz)."""
    have = {f[:-4] for f in os.listdir(corpus)
            if f.endswith(".xyz") and os.path.getsize(os.path.join(corpus, f)) > 0}
    pool = sorted(set(_read_ids(ids)) & have) if ids else sorted(have)
    if exclude_suffix:
        pool = [r for r in pool if not r.endswith(exclude_suffix)]
    calib, hold = [], []
    for r in pool:
        (hold if holdout_residue(r, split_seed, holdout_mod) == 0 else calib).append(r)
    return calib, hold


def sample_ids(ids, size, seed):
    """The detectors' own sampling: sorted list, random.Random(seed).sample when smaller."""
    ids = sorted(ids)
    if size and size < len(ids):
        return sorted(random.Random(seed).sample(ids, size))
    return ids


def read_frame0(path):
    with open(path, encoding="utf-8", errors="replace") as fh:
        lines = fh.read().splitlines()
    n = int(lines[0].split()[0])
    syms, xyz = [], []
    for ln in lines[2:2 + n]:
        t = ln.split()
        syms.append(t[0])
        xyz.append([float(t[1]), float(t[2]), float(t[3])])
    return syms, np.array(xyz, dtype=float)


# --------------------------------------------------------------------------- collectors
# Each collector maps (syms, P) of one structure to {key: [values]}; keys are strings.

def _pairkey(a, b):
    return f"{a}|{b}" if a <= b else f"{b}|{a}"


def c_too_short(syms, P, lower_cut):
    from delfin.weddell.detectors import too_short_bonds as T
    idx = [i for i, s in enumerate(syms) if s != "H" and s not in T._METALS and s in T._COV_R]
    out = {}
    if len(idx) < 2:
        return out
    Q = P[idx]
    r = np.array([T._COV_R[syms[i]] for i in idx])
    D = np.sqrt(((Q[:, None, :] - Q[None, :, :]) ** 2).sum(-1))
    for a in range(len(idx)):
        for b in range(a + 1, len(idx)):
            d = float(D[a, b])
            cs = r[a] + r[b]
            if d > 1.30 * cs or d < 1e-6:
                continue
            if lower_cut and d < T._FALLBACK_K * cs:
                continue
            out.setdefault(_pairkey(syms[idx[a]], syms[idx[b]]), []).append(d)
    return out


def c_too_short_min(syms, P):
    return c_too_short(syms, P, True)


def c_too_short_raw(syms, P):
    return c_too_short(syms, P, False)


def c_neosilyl(syms, P):
    """whole_system_anomaly's coordinated sp3-carbon donor M-C-X angle (FALSEALARM2 off)."""
    from delfin.weddell.detectors import whole_system_anomaly as W
    n = len(syms)
    D = np.sqrt(((P[:, None, :] - P[None, :, :]) ** 2).sum(-1))
    out = {}
    for m in range(n):
        if not W._is_metal(syms[m]):
            continue
        for c in range(n):
            if syms[c] != "C" or c == m or float(D[c, m]) > 2.6:
                continue
            heavy = [k for k in range(n) if k != c and k != m and syms[k] != "H"
                     and not W._is_metal(syms[k]) and float(D[c, k]) < 1.9]
            nh = sum(1 for k in range(n) if syms[k] == "H" and float(D[c, k]) < 1.3)
            if len(heavy) != 1 or nh < 1:
                continue
            x = heavy[0]
            if float(D[c, x]) < 0.92 * (W._ideal(syms[c], syms[x]) or 1.5):
                continue
            v1 = P[m] - P[c]
            v2 = P[x] - P[c]
            ang = float(np.degrees(np.arccos(np.clip(
                np.dot(v1, v2) / (np.linalg.norm(v1) * np.linalg.norm(v2) + 1e-9), -1.0, 1.0))))
            out.setdefault("Si" if syms[x] == "Si" else "other", []).append(ang)
    return out


def _xyz_tuples(syms, P):
    return [(s, float(p[0]), float(p[1]), float(p[2])) for s, p in zip(syms, P)]


def c_carbonyl(syms, P):
    from delfin.weddell.detectors import find_ligand_specific as L
    atoms = _xyz_tuples(syms, P)
    adj, coords = L.build_bond_graph(atoms)
    v = [r["c_o_bond"] for r in L.detect_carbonyl(atoms, adj, coords) if r.get("c_o_bond") is not None]
    return {"*": v} if v else {}


def c_pyramid(syms, P):
    from delfin.weddell.detectors import find_pyramidalization as Y
    out = {}
    for sp in Y.analyze_pyramidalization(_xyz_tuples(syms, P)).get("sp2_centers", []):
        out.setdefault(str(sp.get("context", "")), []).append(float(sp.get("walsh_angle_deg", 0.0)))
    return out


def c_conj_type(syms, P):
    from delfin.weddell.detectors import conjugated_torsion as CT
    out = {}
    for ax in CT.analyze_conjugated_torsion(_xyz_tuples(syms, P))["axes"]:
        out.setdefault(ax["type"], []).append(float(ax["twist_deg"]))
    return out


def c_conj_jag(syms, P):
    from delfin.weddell.detectors import conjugated_torsion as CT
    typed, mol = CT._axes_typed(_xyz_tuples(syms, P))
    out = {}
    if mol is None:
        return out
    bg = CT._conj_bond_folds(mol)
    for i, j, t, fold in typed:
        out.setdefault(t, []).append(float(CT._jag(mol, i, j, fold, bg)))
    return out


def c_h_anomaly(syms, P):
    """Every eligible hydrogen of find_h_anomaly with its value (the thresholds are opened so that
    each eligible H reports; the eligibility rules are the detector's)."""
    from delfin.weddell.detectors import find_h_anomaly as H
    saved = (H.AROMATIC_OOP_TOL, H.SP3_COLLAPSE_MIN_ANGLE, H.METHYL_HCH_SUM_MIN)
    H.AROMATIC_OOP_TOL, H.SP3_COLLAPSE_MIN_ANGLE, H.METHYL_HCH_SUM_MIN = -1.0, 1.0e9, 1.0e9
    try:
        flags = H.find_h_anomalies(_xyz_tuples(syms, P))
    finally:
        H.AROMATIC_OOP_TOL, H.SP3_COLLAPSE_MIN_ANGLE, H.METHYL_HCH_SUM_MIN = saved
    out = {}
    for f in flags:
        c = f.get("class")
        if c == "AROMATIC_OOP":
            out.setdefault("oop", []).append(float(f["oop_dist"]))
        elif c == "SP3_COLLAPSE" and f["min_angle_to_neigh"] < 999.0:
            out.setdefault("sp3_min_angle", []).append(float(f["min_angle_to_neigh"]))
        elif c == "METHYL_INLINE":
            out.setdefault("methyl_hch_sum", []).append(float(f["sum_hch"]))
    return out


def c_xh(syms, P):
    """find_xh_integrity: H whose nearest heavy atom is a terminal-hydride metal -> d(M-H)."""
    from delfin.weddell.detectors import find_xh_integrity as X
    heavy = [i for i, s in enumerate(syms) if s != "H"]
    if not heavy:
        return {}
    v = []
    for h, s in enumerate(syms):
        if s != "H":
            continue
        d = np.linalg.norm(P[heavy] - P[h], axis=1)
        k = int(np.argmin(d))
        ps = syms[heavy[k]]
        if X._is_metal_sym(ps) and X._is_terminal_hydride_metal(ps) and float(d[k]) <= X.M_H_MAX:
            v.append(float(d[k]))
    return {"*": v} if v else {}


def c_donor_h(syms, P):
    from delfin.weddell.detectors import find_donor_h_toward_metal as DH
    m = DH.find_metal(syms, P)
    if m is None:
        return {}
    rm = DH.COV.get(syms[m], 1.5)
    v = []
    for x, s in enumerate(syms):
        if s not in DH.DONOR_H_ELEMS:
            continue
        if float(np.linalg.norm(P[x] - P[m])) >= DH._DONOR_TOL * (rm + DH.COV.get(s, 0.75)):
            continue
        for h in DH.bonded_h(syms, P, x):
            v1 = P[m] - P[x]
            v2 = P[h] - P[x]
            n1, n2 = np.linalg.norm(v1), np.linalg.norm(v2)
            if n1 < 1e-6 or n2 < 1e-6:
                continue
            v.append(math.degrees(math.acos(float(np.clip(np.dot(v1, v2) / (n1 * n2), -1, 1)))))
    return {"*": v} if v else {}


def c_methyl(syms, P):
    """find_methyl_angle_quality geometric membership (3 H within 1.30 A): max |HCH - 109.47|."""
    v = []
    hs = [j for j, s in enumerate(syms) if s == "H"]
    for i, s in enumerate(syms):
        if s != "C" or not hs:
            continue
        d = np.linalg.norm(P[hs] - P[i], axis=1)
        nb = [hs[k] for k in range(len(hs)) if d[k] < 1.30]
        if len(nb) != 3:
            continue
        angs = []
        for a in range(3):
            for b in range(a + 1, 3):
                v1, v2 = P[nb[a]] - P[i], P[nb[b]] - P[i]
                n1, n2 = np.linalg.norm(v1), np.linalg.norm(v2)
                if n1 < 1e-6 or n2 < 1e-6:
                    continue
                angs.append(float(np.degrees(np.arccos(max(-1.0, min(1.0, np.dot(v1, v2) / (n1 * n2)))))))
        if angs:
            v.append(max(abs(a - 109.47) for a in angs))
    return {"*": v} if v else {}


def c_mba(syms, P):
    from delfin.weddell.detectors import metal_bond_asymmetry as MB
    n = len(syms)
    metals = [i for i in range(n) if MB._is_metal(syms[i])]
    out = {}
    for m in metals:
        if not MB._is_center(syms[m]):
            continue
        don = MB._sigma_donors(syms, P, m, metals)
        for (_j, el, d, cs) in don:
            out.setdefault("k|" + el, []).append(d / cs)
        if len(don) < 2:
            continue
        by_el = {}
        for (_j, el, d, _cs) in don:
            by_el.setdefault(el, []).append(d)
        for el, ds in by_el.items():
            if len(ds) >= 2 and min(ds) > 0:
                out.setdefault("sib", []).append(max(ds) / min(ds))
        for a in range(len(don)):
            for b in range(a + 1, len(don)):
                (ja, ela, da, _), (jb, elb, db, _) = don[a], don[b]
                if ela != elb:
                    continue
                v1, v2 = P[ja] - P[m], P[jb] - P[m]
                nn = np.linalg.norm(v1) * np.linalg.norm(v2)
                if nn < 1e-9:
                    continue
                ang = math.degrees(math.acos(max(-1.0, min(1.0, float(np.dot(v1, v2) / nn)))))
                if ang < MB._TRANS_ANGLE:
                    continue
                dl, ds = max(da, db), min(da, db)
                if ds > 0:
                    out.setdefault("trans", []).append(dl / ds)
    return out


def c_coord_angle(syms, P):
    from delfin.weddell.detectors import find_coord_angle_rmsd as CA
    r = CA.analyze_frame(list(syms), np.asarray(P, float))
    if not r or r.get("angle_rmsd") is None:
        return {}
    return {str(r.get("shape") or "unknown"): [float(r["angle_rmsd"])]}


def c_rgn(syms, P):
    from delfin.weddell.detectors import ring_piercing as RP
    out = {}
    for r in RP.rg_records(list(syms), np.asarray(P, float)):
        out.setdefault(r["bucket"], []).append(float(r["rg_norm"]))
    return out


def c_two_coord(syms, P):
    from delfin.weddell.detectors import metric_two_coord_angle as TC
    out = {}
    for r in TC.two_coord_angle_descriptors(list(syms), np.asarray(P, float)):
        if r.get("flaggable"):
            out.setdefault(r["element"], []).append(float(r["angle"]))
    return out


COLLECTORS = {
    "too_short_min": c_too_short_min, "too_short_raw": c_too_short_raw, "neosilyl": c_neosilyl,
    "carbonyl": c_carbonyl, "pyramid": c_pyramid, "conj_type": c_conj_type, "conj_jag": c_conj_jag,
    "h_anomaly": c_h_anomaly, "xh": c_xh, "donor_h": c_donor_h, "methyl": c_methyl, "mba": c_mba,
    "coord_angle": c_coord_angle, "rgn": c_rgn, "two_coord": c_two_coord,
}


def _measure_one(task):
    path, names = task
    res = {}
    try:
        syms, P = read_frame0(path)
    except (OSError, ValueError, IndexError):
        return res, {nm: 1 for nm in names}
    err = {}
    for nm in names:
        try:
            res[nm] = COLLECTORS[nm](syms, P)
        except Exception:                      # one unreadable structure never stops the table
            err[nm] = 1
    return res, err


def collect_measurements(corpus, ids, names, workers, sizes=None):
    """{measurement: {key: sorted values}}, {measurement: n_structures}, {measurement: n_errors}."""
    sel = {}
    for nm in names:
        size, seed = (sizes or SAMPLES)[nm]
        sel[nm] = set(sample_ids(ids, size, seed))
    union = sorted(set().union(*sel.values())) if sel else []
    tasks = [(os.path.join(corpus, r + ".xyz"), tuple(nm for nm in names if r in sel[nm])) for r in union]
    vals = {nm: {} for nm in names}
    errs = {nm: 0 for nm in names}
    if workers > 1:
        with Pool(workers) as pool:
            results = list(pool.imap(_measure_one, tasks, chunksize=32))
    else:
        results = [_measure_one(t) for t in tasks]
    for res, err in results:                   # merged in sorted-id order: deterministic
        for nm, d in res.items():
            for k, v in d.items():
                vals[nm].setdefault(k, []).extend(v)
        for nm, e in err.items():
            errs[nm] += e
    for nm in vals:
        for k in vals[nm]:
            vals[nm][k].sort()
    return vals, {nm: len(sel[nm]) for nm in names}, errs


# --------------------------------------------------------------------------- reducers
def lin_pct(sorted_vals, q):
    """Linear-interpolation percentile (numpy 'linear'; the detectors' own _percentile)."""
    if not sorted_vals:
        return float("nan")
    if len(sorted_vals) == 1:
        return float(sorted_vals[0])
    pos = q / 100.0 * (len(sorted_vals) - 1)
    lo = int(math.floor(pos))
    hi = min(lo + 1, len(sorted_vals) - 1)
    return float(sorted_vals[lo] * (1 - (pos - lo)) + sorted_vals[hi] * (pos - lo))


def min_clean(sorted_vals):
    """too_short_bonds.calibrate: the shortest value with >= 2 more values within 0.02 A above it."""
    for k in range(len(sorted_vals) - 2):
        if sorted_vals[k + 2] - sorted_vals[k] <= 0.02:
            return sorted_vals[k]
    return sorted_vals[0]


def _table_doc(rule, sample, values, n, min_n, keys_all):
    thin = {k: n.get(k, 0) for k in sorted(keys_all) if k not in values}
    return {"rule": rule, "sample": sample, "min_n": min_n,
            "values": {k: values[k] for k in sorted(values)},
            "n": {k: n[k] for k in sorted(n)}, "thin": thin}


def _per_key(vals, min_n, fn):
    values, n = {}, {}
    for k, v in vals.items():
        n[k] = len(v)
        if len(v) >= min_n:
            values[k] = fn(k, v)
    return values, n


def _pair_of(k):
    a, b = k.split("|")
    return (a, b)


def _hand_inside(name, x):
    hand, qlo, qhi = HAND_INSIDE[name]
    lo, hi = lin_pct(x, qlo), lin_pct(x, qhi)
    return hand if lo <= hand <= hi else round((lo + hi) / 2.0, 1)


def _hand_above(name, x):
    hand, q, margin = HAND_ABOVE[name]
    p = lin_pct(x, q)
    return hand if hand > p else round(p + margin, 2)


def _floor_value(k, x):
    p = lin_pct(x, 0.1)
    pk = _pair_of(k)
    if pk in MB_LOWERED:
        p = min(p, MB_LOWERED[pk])
    elif pk in NARROW:
        p = min(p, min_clean(x) - NARROW_GAP)
    elif pk in FLOOR_IS_MIN:
        p = min(p, min_clean(x))
    return round(p, 3)


def _reduce_bond(vals, S, T):
    v = vals.get("too_short_min")
    if v is not None:
        val, n = _per_key(v, 200, lambda k, x: round(min_clean(x) * 0.99, 4))
        T["too_short_floors_min"] = _table_doc(
            "min_clean x 0.99 (lower cut 0.72 x covsum), n >= 200", S["too_short_min"], val, n, 200, v)
    v = vals.get("too_short_raw")
    if v is not None:
        nomb = {k: x for k, x in v.items() if _pair_of(k) not in MB_LOWERED}
        val, n = _per_key(nomb, 200, lambda k, x: round(x[0] * 0.99, 4))
        T["too_short_floors_oldmin"] = _table_doc(
            "min x 0.99 (no lower cut), n >= 200, multiple-bond pairs excluded", S["too_short_raw"], val, n,
            200, nomb)
        val, n = _per_key(v, 200, _floor_value)
        T["too_short_floors"] = _table_doc(
            "p0.1 (no lower cut), n >= 200; multiple-bond pairs capped at the chemical floor, narrow pairs "
            "at min_clean - 0.02, floor-is-min pairs at min_clean", S["too_short_raw"], val, n, 200, v)
    v = vals.get("neosilyl")
    if v is not None:
        val, n = _per_key({"Si": v.get("Si", [])}, MIN_N_DEFAULT, lambda k, x: float(round(lin_pct(x, 99.9))))
        T["neosilyl_mcsi_max"] = _table_doc("p99.9 of the sp3-donor M-C-Si angle, rounded to 1 deg",
                                            S["neosilyl"], val, n, MIN_N_DEFAULT, {"Si"})


def _reduce_torsion_angle(vals, S, T):
    v = vals.get("conj_type")
    if v is not None:
        val, n = _per_key(v, MIN_N_DEFAULT, lambda k, x: round(lin_pct(x, 99.9), 1))
        T["conj_type_thr"] = _table_doc("p99.9 of the twist per conjugation type", S["conj_type"], val, n,
                                        MIN_N_DEFAULT, v)
    v = vals.get("conj_jag")
    if v is not None:
        val, n = _per_key(v, MIN_N_DEFAULT, lambda k, x: round(lin_pct(x, 99.9), 1))
        T["conj_jag_tol"] = _table_doc("p99.9 of the smoothness jag per conjugation type", S["conj_jag"], val,
                                       n, MIN_N_DEFAULT, v)
    v = vals.get("carbonyl")
    if v is not None:
        val, n = _per_key({"*": v.get("*", [])}, MIN_N_DEFAULT, lambda k, x: round(lin_pct(x, 0.1), 2))
        T["mco_lo"] = _table_doc("p0.1 of the M-CO C-O length (terminal + bridging)", S["carbonyl"], val, n,
                                 MIN_N_DEFAULT, {"*"})
    v = vals.get("pyramid")
    if v is not None:
        val, n = _per_key({k: x for k, x in v.items() if k in PYR_MARGIN}, MIN_N_DEFAULT,
                          lambda k, x: round(x[-1] + PYR_MARGIN[k], 1))
        T["pyr_ctx_thr"] = _table_doc("clean maximum Walsh angle per context + the detector's margin",
                                      S["pyramid"], val, n, MIN_N_DEFAULT, set(PYR_MARGIN))


def _reduce_h(vals, S, T):
    v = vals.get("h_anomaly")
    if v is not None:
        val, n = _per_key({"*": v.get("oop", [])}, MIN_N_DEFAULT, lambda k, x: round(lin_pct(x, 99.9), 2))
        T["h_arom_oop_tol"] = _table_doc("p99.9 of the H out-of-plane distance at a planar 3-coordinate parent",
                                         S["h_anomaly"], val, n, MIN_N_DEFAULT, {"*"})
        val, n = _per_key({"*": v.get("sp3_min_angle", [])}, MIN_N_DEFAULT,
                          lambda k, x: round(lin_pct(x, 0.01), 2))
        T["h_sp3_collapse_min"] = _table_doc(
            "p0.01 of the minimum H-P-X angle at a non-planar 3-coordinate parent", S["h_anomaly"], val, n,
            MIN_N_DEFAULT, {"*"})
        val, n = _per_key({"*": v.get("methyl_hch_sum", [])}, MIN_N_DEFAULT,
                          lambda k, x: _hand_inside("h_methyl_hch_sum_min", x))
        T["h_methyl_hch_sum_min"] = _table_doc(
            "hand value kept while inside [p0.001, p0.01] of the HCH sum, else the bracket middle",
            S["h_anomaly"], val, n, MIN_N_DEFAULT, {"*"})
    v = vals.get("xh")
    if v is not None:
        val, n = _per_key({"*": v.get("*", [])}, MIN_N_DEFAULT, lambda k, x: round(lin_pct(x, 0.01), 2))
        T["xh_m_h_min"] = _table_doc("p0.01 of d(M-H), terminal-hydride metals", S["xh"], val, n,
                                     MIN_N_DEFAULT, {"*"})
    v = vals.get("donor_h")
    if v is not None:
        val, n = _per_key({"*": v.get("*", [])}, MIN_N_DEFAULT, lambda k, x: float(math.floor(lin_pct(x, 0.1))))
        T["donor_h_fold_deg"] = _table_doc("floor(p0.1) of the coordinated-donor M-X-H angle", S["donor_h"],
                                           val, n, MIN_N_DEFAULT, {"*"})
    v = vals.get("methyl")
    if v is not None:
        val, n = _per_key({"*": v.get("*", [])}, MIN_N_DEFAULT, lambda k, x: _hand_inside("methyl_angle_tol", x))
        T["methyl_angle_tol"] = _table_doc(
            "hand value kept while inside [p99.9, p99.99] of max |HCH - 109.47|, else the bracket middle",
            S["methyl"], val, n, MIN_N_DEFAULT, {"*"})


def _reduce_ml_rest(vals, S, T):
    v = vals.get("mba")
    if v is not None:
        kv = {k[2:]: x for k, x in v.items() if k.startswith("k|")}
        val, n = _per_key(kv, MIN_N_DEFAULT, lambda k, x: round(lin_pct(x, 50.0), 4))
        T["mba_k_elem"] = _table_doc("median of d(M-E)/covsum per donor element", S["mba"], val, n,
                                     MIN_N_DEFAULT, kv)
        for name, key in (("mba_sib_ratio", "sib"), ("mba_trans_ratio", "trans")):
            val, n = _per_key({"*": v.get(key, [])}, MIN_N_DEFAULT, lambda k, x, nm=name: _hand_above(nm, x))
            T[name] = _table_doc("hand value kept while above p99.99, else p99.99 + the detector's margin",
                                 S["mba"], val, n, MIN_N_DEFAULT, {"*"})
    v = vals.get("coord_angle")
    if v is not None:
        val, n = _per_key(v, MIN_N_DEFAULT, lambda k, x: math.ceil(lin_pct(x, 95.0) * 2.0) / 2.0)
        T["coord_angle_flag"] = _table_doc("p95 of the per-structure angle RMSD per shape, rounded up to 0.5",
                                           S["coord_angle"], val, n, MIN_N_DEFAULT, v)
    v = vals.get("rgn")
    if v is not None:
        val, n = _per_key(v, MIN_N_DEFAULT, lambda k, x: round(lin_pct(x, 0.1), 3))
        T["rgn_floor"] = _table_doc("p0.1 of rg_norm per ring-density bucket", S["rgn"], val, n,
                                    MIN_N_DEFAULT, v)
    v = vals.get("two_coord")
    if v is not None:
        keys = {k: x for k, x in v.items() if k in TWO_COORD_LIN_MARGIN}
        val, n = _per_key(keys, MIN_N_DEFAULT,
                          lambda k, x: float(math.ceil(lin_pct(x, 99.9)) + TWO_COORD_LIN_MARGIN[k]))
        T["two_coord_linear_flag"] = _table_doc("ceil(p99.9) + the detector's margin, flaggable free centres",
                                                S["two_coord"], val, n, MIN_N_DEFAULT, set(TWO_COORD_LIN_MARGIN))
        val, n = _per_key(keys, MIN_N_DEFAULT, lambda k, x: round(lin_pct(x, 50.0), 1))
        T["two_coord_ideal"] = _table_doc("median angle", S["two_coord"], val, n, MIN_N_DEFAULT,
                                          set(TWO_COORD_LIN_MARGIN))
        val, n = _per_key(keys, MIN_N_DEFAULT,
                          lambda k, x: float(math.floor(lin_pct(x, 0.1)) - TWO_COORD_SHARP_MARGIN[k]))
        T["two_coord_sharp_flag"] = _table_doc("floor(p0.1) - the detector's margin", S["two_coord"], val, n,
                                               MIN_N_DEFAULT, set(TWO_COORD_LIN_MARGIN))


def reduce_all(vals, samples):
    """All tables of the measurements in ``vals`` (a measurement not collected gives no table)."""
    T = {}
    _reduce_bond(vals, samples, T)
    _reduce_torsion_angle(vals, samples, T)
    _reduce_h(vals, samples, T)
    _reduce_ml_rest(vals, samples, T)
    for name in T:
        T[name]["family"] = FAMILY[name]
    return T


def stats_of(vals):
    """Percentile summary per measurement and key (for reports; aggregates only)."""
    out = {}
    for nm, d in vals.items():
        out[nm] = {}
        for k, x in sorted(d.items()):
            if not x:
                continue
            out[nm][k] = {"n": len(x), "min": round(x[0], 4)}
            for q in (0.001, 0.01, 0.1, 1, 50, 95, 99, 99.9, 99.99):
                out[nm][k][f"p{q}"] = round(lin_pct(x, q), 4)
            out[nm][k]["max"] = round(x[-1], 4)
    return out


# --------------------------------------------------------------------------- CLI
def _all_ids(args):
    have = sorted(f[:-4] for f in os.listdir(args.corpus)
                  if f.endswith(".xyz") and os.path.getsize(os.path.join(args.corpus, f)) > 0)
    if args.ids:
        keep = set(_read_ids(args.ids))
        have = [r for r in have if r in keep]
    if args.exclude_suffix:
        have = [r for r in have if not r.endswith(args.exclude_suffix)]
    return have


def build_table(args):
    if args.part == "all":
        ids = _all_ids(args)
    else:
        calib, hold = corpus_parts(args.corpus, args.ids, args.exclude_suffix, args.holdout_mod, args.split_seed)
        ids = calib if args.part == "calib" else hold
    names = list(COLLECTORS) if not args.only else [s for s in args.only.split(",") if s]
    sizes = dict(SAMPLES)
    if args.sample_override:
        for nm in names:
            sizes[nm] = (args.sample_override, sizes[nm][1])
    vals, samples, errs = collect_measurements(args.corpus, ids, names, args.workers, sizes)
    tables = reduce_all(vals, samples)
    gen = (f"delfin.crystaltables.generators.weddell_embedded build --part {args.part} "
           f"--exclude-suffix {args.exclude_suffix or '-'} --holdout-mod {args.holdout_mod} "
           f"--split-seed {args.split_seed}")
    doc = {"source": args.source, "generator": gen, "format": FORMAT_VERSION,
           "corpus_structures": len(ids), "errors": errs, "tables": tables}
    with open(args.out, "w", encoding="utf-8") as fh:
        json.dump(doc, fh, indent=1, sort_keys=True)
        fh.write("\n")
    if args.stats_out:
        with open(args.stats_out, "w", encoding="utf-8") as fh:
            json.dump(stats_of(vals), fh, indent=1, sort_keys=True)
            fh.write("\n")
    print(f"wrote {args.out}: {len(tables)} tables from {len(ids)} structures")
    return 0


def write_split(args):
    calib, hold = corpus_parts(args.corpus, args.ids, args.exclude_suffix, args.holdout_mod, args.split_seed)
    for name, part in (("calib", calib), ("holdout", hold)):
        with open(os.path.join(args.out_dir, f"{name}.ids"), "w", encoding="utf-8") as fh:
            fh.write("".join(r + "\n" for r in part))
    print(f"calib {len(calib)}  holdout {len(hold)}")
    return 0


def _inside_repo(path):
    repo = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
    return os.path.abspath(path).startswith(repo + os.sep)


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    sub = ap.add_subparsers(dest="cmd", required=True)
    for nm in ("build", "split"):
        p = sub.add_parser(nm)
        p.add_argument("--corpus", required=True, help="folder of <id>.xyz (one complete structure each)")
        p.add_argument("--ids", default=None, help="restrict to these ids (one per line, .gz ok)")
        p.add_argument("--exclude-suffix", default="", help="never read ids ending in this (lockbox)")
        p.add_argument("--holdout-mod", type=int, default=5)
        p.add_argument("--split-seed", default="codrecal2412")
        if nm == "build":
            p.add_argument("--part", choices=("calib", "holdout", "all"), default="all")
            p.add_argument("--source", required=True,
                           help="provenance label, e.g. 'COD 2026-05-21 ...' or 'CSD 2026.1 ...'")
            p.add_argument("--out", required=True)
            p.add_argument("--stats-out", default=None, help="also write the percentile summary (aggregates)")
            p.add_argument("--only", default="", help="comma list of measurements (default: all)")
            p.add_argument("--sample-override", type=int, default=0, help="testing: one sample size for all")
            p.add_argument("--workers", type=int, default=1)
        else:
            p.add_argument("--out-dir", required=True)
    args = ap.parse_args(argv)
    if args.cmd == "build" and _inside_repo(args.out) and "CSD" in args.source.upper():
        sys.exit("refusing to write a CSD-derived table inside the repository")
    return build_table(args) if args.cmd == "build" else write_split(args)


if __name__ == "__main__":
    sys.exit(main())

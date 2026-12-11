#!/usr/bin/env python3
"""Generate ``_core_p999_bands.py``: p99.9 tail bands of the core bond and
angle terms of ``whole_system_anomaly`` (used only with ``DELFIN_CORE_P999=1``).

The band of a bond or angle is the 0.1 % tail of its distribution over a
corpus of clean crystal structures: a value beyond the band is as rare as a
bad refinement.  The script reproduces the core's EXACT bond and angle
populations by importing ``whole_system_anomaly`` and reusing its helpers and
exclusion logic (H, metal, 1-3 geminal and cis-ligand pairs for bonds; the
element-aware VSEPR bucket for two-coordinate angles), so the derived band is
a faithful 0.1 % boundary for the same pairs and angles the detector judges.

  BONDS: signed rel = (d - ideal)/ideal per element pair.
     stretch band  = p99.9 of rel   (too-long boundary)
     compress band = -(p0.1 of rel)  (too-short boundary magnitude)
     pairs with fewer than MIN_N observations fall back to the global band.
  ANGLES: deviation from the hybridisation ideal (nearest allowed angle for
     two-coordinate centres, |angle - expected| otherwise), p99.9 per
     (coordination number, element) bucket; global fallback.

The sample is drawn with ``random.Random(seed).sample`` from the sorted file
list, so the same corpus, sample size and seed give the same table.

Usage
-----
    calibrate_core_p999.py --corpus DIR --out-table _core_p999_bands.py
                           [--sample 40000] [--seed 0] [--workers 8]
                           [--source-label "COD ..."] [--out-json calib.json]
"""
from __future__ import annotations

import argparse
import json
import math
import os
import random
import sys
from concurrent.futures import ProcessPoolExecutor

import numpy as np

from delfin.weddell.detectors import whole_system_anomaly as W
from delfin.weddell.tools.calibration import _common

MIN_N = 200          # min clean observations to bake a per-pair / per-bucket band
GENERATOR = "delfin/weddell/tools/calibration/calibrate_core_p999.py"


def _pct(sv, q):
    """Linear-interpolated percentile of a sorted list."""
    if not sv:
        return float("nan")
    if len(sv) == 1:
        return sv[0]
    pos = q / 100.0 * (len(sv) - 1)
    lo = int(math.floor(pos))
    hi = min(lo + 1, len(sv) - 1)
    return sv[lo] * (1 - (pos - lo)) + sv[hi] * (pos - lo)


def _angle_bucket(ce, hv_n):
    """The (coordination-number, element) key and the allowed-ideal set, exactly
    as the core derives the deviation."""
    if hv_n == 2:
        if ce in ("O", "S", "Se", "Te"):
            allowed = (109.5,)
        elif ce == "C":
            allowed = (120.0, 180.0)
        elif ce in ("P", "As", "Sb"):
            allowed = (95.0, 109.5)
        elif ce == "N":
            allowed = (109.5, 120.0, 180.0)
        else:
            allowed = (109.5, 120.0, 180.0)
        return (str(hv_n), ce), allowed, None
    return (str(hv_n), ce), None, W._expected_angle(hv_n)


def collect_population(syms, P, bond_rel, angle_dev):
    """Mirror the core's bond + angle measurement population exactly, appending
    the signed bond rel per element pair and the angle dev per bucket."""
    n = len(syms)
    P = np.asarray(P, dtype=float)
    _diff = P[:, None, :] - P[None, :, :]
    D = np.sqrt((_diff * _diff).sum(-1))
    bonds, nbr = W._neighbors(syms, P)
    _metals = [k for k in range(n) if W._is_metal(syms[k])]
    _coordM = [set() for _ in syms]
    if _metals:
        for a in range(n):
            if syms[a] == "H" or W._is_metal(syms[a]):
                continue
            for m in _metals:
                if float(D[a, m]) < 3.0:
                    _coordM[a].add(m)
    # --- BONDS (identical guards to the core bond term) ---
    for i, j in bonds:
        if syms[i] == "H" or syms[j] == "H":
            continue
        if W._is_metal(syms[i]) or W._is_metal(syms[j]):
            continue
        d = float(D[i, j])
        if any(float(D[i, k]) < d - 0.05 and float(D[j, k]) < d - 0.05
               for k in (set(nbr[i]) & set(nbr[j]))):
            continue
        if (_coordM[i] & _coordM[j]) and d >= 1.3:
            continue
        ideal = W._ideal(syms[i], syms[j]) or 1.5
        rel = (d - ideal) / ideal
        key = (syms[i], syms[j]) if syms[i] <= syms[j] else (syms[j], syms[i])
        bond_rel.setdefault(key, []).append(rel)
    # --- ANGLES (identical guards to the core angle term) ---
    for c in range(n):
        if syms[c] == "H" or syms[c] == "B" or W._is_metal(syms[c]):
            continue
        hv = [k for k in nbr[c] if syms[k] != "H" and not W._is_metal(syms[k])]
        if len(hv) < 2 or len(hv) >= 5:
            continue
        bucket, allowed, exp = _angle_bucket(syms[c], len(hv))
        two = (len(hv) == 2)
        for a in range(len(hv)):
            for b in range(a + 1, len(hv)):
                if hv[b] in nbr[hv[a]]:
                    continue
                v1 = P[hv[a]] - P[c]
                v2 = P[hv[b]] - P[c]
                nn = np.linalg.norm(v1) * np.linalg.norm(v2)
                if nn < 1e-9:
                    continue
                ang = math.degrees(math.acos(max(-1, min(1, float(np.dot(v1, v2) / nn)))))
                dev = (min(abs(ang - t) for t in allowed) if two else abs(ang - exp))
                angle_dev.setdefault(bucket, []).append(dev)


def sample_files(corpus, sample, seed):
    files = [os.path.join(corpus, f) for f in os.listdir(corpus) if f.endswith(".xyz")]
    files = [f for f in files if os.path.getsize(f) > 0]
    files.sort()
    if sample and sample < len(files):
        files = random.Random(seed).sample(files, sample)
    return files


def _population_of(files):
    bond_rel, angle_dev = {}, {}
    n_ok = 0
    for f in files:
        try:
            s, P = W._read_frame0(f)
            if len(s) >= 2:
                collect_population(s, P, bond_rel, angle_dev)
                n_ok += 1
        except Exception as e:  # noqa: BLE001 - a broken file must not stop the scan
            print("  ERR", os.path.basename(f), e, file=sys.stderr)
    return n_ok, bond_rel, angle_dev


def calibrate_core(files, workers=1):
    print(f"[calib] scanning {len(files)} files", flush=True)
    bond_rel, angle_dev = {}, {}
    n_ok = 0
    parts = _common.chunks(files, max(1, workers * 4))
    if workers > 1:
        with ProcessPoolExecutor(max_workers=workers) as ex:
            results = list(ex.map(_population_of, parts))
    else:
        results = [_population_of(p) for p in parts]
    for k_ok, br, ad in results:
        n_ok += k_ok
        for k, v in br.items():
            bond_rel.setdefault(k, []).extend(v)
        for k, v in ad.items():
            angle_dev.setdefault(k, []).extend(v)

    all_rel = [r for v in bond_rel.values() for r in v]
    all_rel.sort()
    g_stretch = _pct(all_rel, 99.9)
    g_compress = -_pct(all_rel, 0.1)

    bond_out = {}
    for key, vals in bond_rel.items():
        vals.sort()
        bond_out["-".join(key)] = {
            "n": len(vals),
            "stretch_p999": round(_pct(vals, 99.9), 4),
            "compress_p999": round(-_pct(vals, 0.1), 4),
            "p50": round(_pct(vals, 50), 4),
            "p1": round(_pct(vals, 1), 4), "p99": round(_pct(vals, 99), 4),
            "min": round(vals[0], 4), "max": round(vals[-1], 4),
        }

    all_dev = [d for v in angle_dev.values() for d in v]
    all_dev.sort()
    g_angle = _pct(all_dev, 99.9)

    angle_out = {}
    for bucket, vals in angle_dev.items():
        vals.sort()
        angle_out["|".join(bucket)] = {
            "n": len(vals),
            "dev_p999": round(_pct(vals, 99.9), 3),
            "p50": round(_pct(vals, 50), 3), "p99": round(_pct(vals, 99), 3),
            "max": round(vals[-1], 3),
        }

    return {
        "n_files": n_ok, "min_n": MIN_N,
        "global_bond_stretch_p999": round(g_stretch, 4),
        "global_bond_compress_p999": round(g_compress, 4),
        "global_angle_dev_p999": round(g_angle, 3),
        "bond": bond_out, "angle": angle_out,
    }


def emit_table(cal, source_label, generator_args):
    """Render the ``_core_p999_bands.py`` content from a calibration result."""
    L = list(_common.source_lines(source_label, GENERATOR, generator_args))
    L.append(f'# AUTO-GENERATED (n_files={cal["n_files"]}).  p99.9 TAIL bands for the Weddell CORE')
    L.append('# bond + angle terms, used ONLY when DELFIN_CORE_P999=1 (byte-identical to the hand-tuned')
    L.append('# core when off).  A bond/angle beyond its band lies in the defective ~0.1% tail -> the eye')
    L.append('# fires (bad-refinement / disordered XRD OR a broken build).  BIDIRECTIONAL: bonds carry')
    L.append('# a stretch (too-long) AND a compress (too-short) band; angle dev covers sharp AND wide.')
    L.append(f'# Global fallback for pairs/buckets with < {cal["min_n"]} clean observations.')
    L.append('')
    L.append(f'GLOBAL_BOND_STRETCH_P999 = {cal["global_bond_stretch_p999"]}')
    L.append(f'GLOBAL_BOND_COMPRESS_P999 = {cal["global_bond_compress_p999"]}')
    L.append(f'GLOBAL_ANGLE_DEV_P999 = {cal["global_angle_dev_p999"]}')
    L.append('')
    L.append('# (element_a, element_b) -> (stretch_p999, compress_p999)  [signed rel = (d-ideal)/ideal]')
    L.append('BOND_P999 = {')
    baked = [(k, v) for k, v in cal["bond"].items() if v["n"] >= cal["min_n"]]
    baked.sort(key=lambda x: -x[1]["n"])
    for name, r in baked:
        a, b = name.split("-")
        L.append(f'    ("{a}", "{b}"): ({r["stretch_p999"]:.4f}, {r["compress_p999"]:.4f}),  '
                 f'# n={r["n"]}  (p50 {r["p50"]:+.3f}, p1 {r["p1"]:+.3f}, p99 {r["p99"]:+.3f})')
    L.append('}')
    L.append(f'# {len(baked)} pairs baked; all others -> (GLOBAL_BOND_STRETCH_P999, GLOBAL_BOND_COMPRESS_P999)')
    L.append('')
    L.append('# hyb bucket -> p99.9 angle deviation (deg).  "2|<El>" = 2-coordinate <El> (VSEPR-aware);')
    L.append('# "3"/"4" = >=3 heavy neighbours (sp2/sp3 ideal).  Below the band = silent; above = fires.')
    L.append('ANGLE_P999 = {')
    ab = [(k, v) for k, v in cal["angle"].items() if v["n"] >= cal["min_n"]]
    ab.sort(key=lambda x: -x[1]["n"])
    for name, r in ab:
        L.append(f'    "{name}": {r["dev_p999"]:.2f},  # n={r["n"]}  (p50 {r["p50"]:.1f}, p99 {r["p99"]:.1f}, max {r["max"]:.1f})')
    L.append('}')
    L.append(f'# {len(ab)} buckets baked; all others -> GLOBAL_ANGLE_DEV_P999')
    L.append('')
    return "\n".join(L)


def run(corpus, out_table, sample=40000, seed=0, workers=1, source_label="unknown corpus",
        out_json=None):
    files = sample_files(corpus, sample, seed)
    cal = calibrate_core(files, workers)
    args = f"--sample {sample} --seed {seed} (files scanned: {len(files)})"
    if out_json:
        with open(out_json, "w", encoding="utf-8") as fh:
            json.dump(cal, fh, indent=2)
    with open(out_table, "w", encoding="utf-8") as fh:
        fh.write(emit_table(cal, source_label, args))
    print(f"[calib] n_files={cal['n_files']}  global stretch={cal['global_bond_stretch_p999']}  "
          f"compress={cal['global_bond_compress_p999']}  angle={cal['global_angle_dev_p999']}  -> {out_table}")
    return cal


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--corpus", required=True, help="folder of single-structure <id>.xyz files")
    ap.add_argument("--out-table", required=True, help="path of the _core_p999_bands.py to write")
    ap.add_argument("--out-json", default=None, help="optional full calibration result (JSON)")
    ap.add_argument("--sample", type=int, default=40000)
    ap.add_argument("--seed", type=int, default=0)
    ap.add_argument("--workers", type=int, default=1)
    ap.add_argument("--source-label", default="unknown corpus", help="provenance written into the header")
    a = ap.parse_args(argv)
    run(a.corpus, a.out_table, a.sample, a.seed, a.workers, a.source_label, a.out_json)
    return 0


if __name__ == "__main__":
    sys.exit(main())

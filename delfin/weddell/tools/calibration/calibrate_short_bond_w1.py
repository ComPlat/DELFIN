#!/usr/bin/env python3
"""WEDDELL2 W1 calibration: the flag rate of the too-short-bond detector on a crystal pool.

Run by the COORDINATOR on the held-out crystal directory (600 crystals) -- NOT in CI, which has
no crystal data.  It takes a directory of crystal xyz files plus their SMILES and reports:

  * the FLAG RATE on the crystals (the false-alarm rate the detector adds on TOP of the judge,
    which already flags ~3.0 % -- the target is NO new false alarms, i.e. a rate near 0);
  * the per-flag-type breakdown (w1_bond_too_short organic / M-L, w1_ml_systematic) and the
    distribution of how many flags a flagged crystal carries (a genuine defect-injection crystal
    shows ONE crushed bond; a systematic over-flag shows many);
  * the SENSITIVITY of the chosen thresholds: for each crystal, one typical bond (a mapped C-C /
    C-N / C-O, else an M-L) is shortened by 0.35 A and the detector re-run -- the report shows
    what fraction of those 0.35 A test cases still fires.  ~100 % (every one found) is expected
    for a well-chosen floor -- the same 0.35 A shortening the paper injects; if the pad/margin is
    too conservative, this column exposes it before the paper number is measured.

Thresholds are the detector's named parameters (FLOOR_PAD, ML_SYS_MARGIN, ML_SYS_MIN_BONDS);
pass them here to tune them without a code change -- the report states exactly what was used.

Layout
------
    <crystal_dir>/<id>.xyz           one structure per file (frame 0 is used; multi-frame ok)
    <pool>  --smiles-pool            one line per structure:  <id>|<SMILES>   (or <id>;<SMILES>)
    (without --smiles-pool, an optional <id>.smi file next to each xyz is read; structures
    without a SMILES are counted and reported, since the detector needs one to know its bonds)

Usage
-----
    calibrate_short_bond_w1.py /path/to/crystals --smiles-pool /path/to/pool.txt
        [--floor-pad 0.0] [--ml-sys-margin 0.25] [--ml-sys-min-bonds 3] [--max-crystals 0]
"""
from __future__ import annotations

import argparse
import os
import sys

import numpy as np

try:
    from rdkit import Chem
    from rdkit import RDLogger
    RDLogger.DisableLog("rdApp.*")
except Exception:  # pragma: no cover
    Chem = None

from delfin.weddell.detectors.too_short_bond_w1 import (  # noqa: E402
    ML_SYS_MARGIN, ML_SYS_MIN_BONDS, FLOOR_PAD, analyze_too_short_bond_w1, ml_bonds_from_smiles)
from delfin.weddell.detectors.find_organic_bond_length import organic_bonds_from_smiles  # noqa: E402
from delfin.weddell.detectors.too_short_bond_w1 import (  # noqa: E402
    _structure_mapping)

SHORTEN = 0.35        # the paper-1 injected defect size
_TYPICAL_ORG = ("C", "C"), ("C", "N"), ("C", "O")    # the typical organic bonds the task names


def _read_xyz_frame0(path):
    """(symbols, coords) of frame 0 of an xyz file (multi-frame tolerated)."""
    lines = open(path).read().strip().splitlines()
    if not lines:
        return None
    try:
        n = int(lines[0].split()[0])
    except Exception:
        return None
    syms, P = [], []
    for ln in lines[2:2 + n]:
        t = ln.split()
        if len(t) >= 4:
            syms.append(t[0])
            P.append([float(t[1]), float(t[2]), float(t[3])])
    return None if len(syms) < 2 else (syms, np.array(P, float))


def _load_smiles(pool_file, crystal_dir, ids):
    """id -> SMILES from the pool file (<id>|<smi> or <id>;<smi>), else an <id>.smi file."""
    smi = {}
    if pool_file:
        for ln in open(pool_file):
            ln = ln.strip()
            if not ln or ln.startswith("#"):
                continue
            for sep in ("|", ";"):
                if sep in ln:
                    k, v = ln.split(sep, 1)
                    smi[k.strip()] = v.strip()
                    break
    for i in ids:
        if i in smi:
            continue
        p = os.path.join(crystal_dir, i + ".smi")
        if os.path.exists(p):
            smi[i] = open(p).read().strip()
    return smi


def _shorten_one_typical_bond(syms, P, smi, shift=SHORTEN):
    """Coordinates of a copy with ONE typical bond shortened by `shift` (A): a mapped
    C-C / C-N / C-O, else a mapped M-L.  Returns (P', (kind, bond_label)) or (None, None)."""
    try:
        imap = _structure_mapping(list(syms), np.asarray(P, float), smi,
                                  Chem.MolFromSmiles(smi)) if Chem is not None else None
    except Exception:
        imap = None
    if not imap:
        return None, None

    def _do(a, b, label):
        if a not in imap or b not in imap:
            return None
        ia, ib = imap[a], imap[b]
        d = float(np.linalg.norm(P[ia] - P[ib]))
        if d - shift <= 0.0:
            return None
        u = (P[ib] - P[ia]) / d
        Q = P.copy()
        Q[ib] = P[ia] + u * (d - shift)
        return Q, label

    for bd in organic_bonds_from_smiles(smi):
        pair = tuple(sorted((bd["ea"], bd["eb"])))
        if pair in _TYPICAL_ORG:
            r = _do(bd["a"], bd["b"], f"org {bd['ea']}-{bd['eb']} {bd['order']}")
            if r:
                return r
    for bd in ml_bonds_from_smiles(smi):
        r = _do(bd["m"], bd["l"], f"ml {bd['metal']}-{bd['donor']} {bd['kind']}")
        if r:
            return r
    return None, None


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("crystal_dir", help="directory of crystal <id>.xyz files")
    ap.add_argument("--smiles-pool", default="", help="one <id>|<SMILES> (or <id>;<SMILES>) per line")
    ap.add_argument("--floor-pad", type=float, default=FLOOR_PAD)
    ap.add_argument("--ml-sys-margin", type=float, default=ML_SYS_MARGIN)
    ap.add_argument("--ml-sys-min-bonds", type=int, default=ML_SYS_MIN_BONDS)
    ap.add_argument("--max-crystals", type=int, default=0, help="0 = all")
    ap.add_argument("--shorten", type=float, default=SHORTEN, help="sensitivity test size (A)")
    args = ap.parse_args()

    ids = sorted(f[:-4] for f in os.listdir(args.crystal_dir) if f.endswith(".xyz"))
    if args.max_crystals:
        ids = ids[:args.max_crystals]
    smi = _load_smiles(args.smiles_pool, args.crystal_dir, ids)
    n_no_smiles = sum(1 for i in ids if i not in smi or not smi[i])

    n_flag = 0
    n_run = 0
    n_org = n_ml = n_sys = 0
    flags_per = []
    sens_n = sens_hit = 0
    sens_hit_by = {"org": 0, "ml": 0}
    examples = []

    for i in ids:
        data = _read_xyz_frame0(os.path.join(args.crystal_dir, i + ".xyz"))
        if data is None:
            continue
        syms, P = data
        if i not in smi or not smi[i]:
            continue
        n_run += 1
        r = analyze_too_short_bond_w1(syms, P, smi[i],
                                      floor_pad=args.floor_pad,
                                      ml_sys_margin=args.ml_sys_margin,
                                      ml_sys_min_bonds=args.ml_sys_min_bonds)
        nts = len(r["too_short"])
        nsys = len(r["ml_systematic"])
        if nts or nsys:
            n_flag += 1
            flags_per.append(nts + nsys)
            for b in r["too_short"]:
                if b["source"] == "org":
                    n_org += 1
                else:
                    n_ml += 1
            n_sys += nsys
            if len(examples) < 10:
                examples.append((i, nts + nsys,
                                 "; ".join(f"{b['ea']}-{b['eb']}{b['order']} {b['d']}A<{b['floor']}A"
                                           for b in r["too_short"][:3])))
        # sensitivity: one typical bond shortened by `shift` -> must still fire
        Q, label = _shorten_one_typical_bond(syms, P, smi[i], args.shorten)
        if Q is None:
            continue
        sens_n += 1
        r2 = analyze_too_short_bond_w1(syms, Q, smi[i],
                                       floor_pad=args.floor_pad,
                                       ml_sys_margin=args.ml_sys_margin,
                                       ml_sys_min_bonds=args.ml_sys_min_bonds)
        hit = bool(r2["too_short"] or r2["ml_systematic"])
        sens_hit += hit
        if hit and (label or "").startswith("org"):
            sens_hit_by["org"] += 1
        elif hit:
            sens_hit_by["ml"] += 1

    rate = 100.0 * n_flag / n_run if n_run else 0.0
    sens_rate = 100.0 * sens_hit / sens_n if sens_n else 0.0
    print("WEDDELL2 W1 calibration report")
    print(f"  crystal dir            : {args.crystal_dir}")
    print(f"  structures (xyz)       : {len(ids)}   run (with SMILES) : {n_run}   no SMILES : {n_no_smiles}")
    print(f"  thresholds             : FLOOR_PAD={args.floor_pad}  ML_SYS_MARGIN={args.ml_sys_margin}"
          f"  ML_SYS_MIN_BONDS={args.ml_sys_min_bonds}")
    print(f"  FLAG RATE on crystals  : {n_flag}/{n_run} = {rate:.2f} %   (target: ~0, the judge already flags ~3.0 %)")
    print(f"    per-bond too-short   : {n_org + n_ml}  (organic {n_org}, M-L {n_ml})   systematic centres: {n_sys}")
    if flags_per:
        print(f"    flags per flagged crystal: min {min(flags_per)}, median "
              f"{sorted(flags_per)[len(flags_per)//2]}, max {max(flags_per)}")
    for i, nf, det in examples:
        print(f"      {i}: {nf} flags ({det})")
    print(f"  SENSITIVITY ({args.shorten:.2f} A shortening of one typical bond, re-run)  : "
          f"{sens_hit}/{sens_n} = {sens_rate:.2f} %   (target: 100 %; organic {sens_hit_by['org']}, M-L {sens_hit_by['ml']})")
    if rate > 0:
        print("  NOTE: the detector flags crystals.  Inspect the examples above; raise FLOOR_PAD and/or")
        print("        ML_SYS_MARGIN (this script's knobs, no code change) and re-run until the rate is ~0.")
    elif sens_rate < 100.0:
        print("  NOTE: some 0.35 A test cases are missed -- the floor is too conservative.  Lower FLOOR_PAD")
        print("        (the wide sigma M-L bands are the known exception: a 0.35 A shortening of their")
        print("        median is within the real crystal band; that is what the systematic flag covers).")
    else:
        print("  OK: no new false alarms on crystals, and every 0.35 A test case is found.")
    return 0


if __name__ == "__main__":
    sys.exit(main())

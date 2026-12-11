"""native_geometry_analyser_pool.py — runs the NATIVE CCDC Mogul (GeometryAnalyser) over a
whole pool of XYZ structures and aggregates the gold-standard CSD severity.

License: CSD Python API usage for internal research = allowed. Output is
DERIVED statistics (z-scores, unusual-flags) for OUR structures — not raw CSD
data. Never redistributes the CSD database. The output JSON (``--out``) is a
derived report and is not part of the distribution.

Pipeline per XYZ:
  XYZ --(openbabel perceive bonds)--> mol2 --(CCDC MoleculeReader)--> Molecule
  --> GeometryAnalyser.analyse_molecule --> per-bond/angle z-scores + unusual

Aggregates per pool:
  n_structs, n_bonds, n_angles, n_unusual_bonds, n_unusual_angles,
  frac_unusual, mean_abs_z_bond, mean_abs_z_angle, p90_abs_z

Runs under: run_csd_python_api native_geometry_analyser_pool.py <pool_dir> --sample N --out FILE
"""
from __future__ import annotations
import argparse, glob, json, os, sys, subprocess, tempfile, statistics

# The CSD Python API is imported lazily inside the functions that use it, so the
# module imports on a machine without a CSD licence.


def xyz_to_mol2(xyz_path, mol2_path):
    """openbabel perceives bonds from 3D coords."""
    r = subprocess.run(["obabel", xyz_path, "-O", mol2_path],
                       capture_output=True, text=True, timeout=60)
    return os.path.exists(mol2_path) and os.path.getsize(mol2_path) > 0


def analyse_one(xyz_path, ga, tmpdir):
    from ccdc.io import MoleculeReader  # license-guard: allow
    mol2 = os.path.join(tmpdir, "m.mol2")
    if not xyz_to_mol2(xyz_path, mol2):
        return None
    try:
        mol = MoleculeReader(mol2)[0]
    except Exception:
        return None
    try:
        a = ga.analyse_molecule(mol)
    except Exception:
        return None
    zb, za = [], []
    ub = ua = nb = na = 0
    for b in a.analysed_bonds:
        if b.z_score is None or b.nhits is None or b.nhits < 5:
            continue
        nb += 1
        zb.append(abs(b.z_score))
        if b.unusual:
            ub += 1
    for ang in a.analysed_angles:
        if ang.z_score is None or ang.nhits is None or ang.nhits < 5:
            continue
        na += 1
        za.append(abs(ang.z_score))
        if ang.unusual:
            ua += 1
    return {"n_bonds": nb, "n_angles": na, "n_unusual_bonds": ub,
            "n_unusual_angles": ua, "z_bonds": zb, "z_angles": za}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("pool_dir")
    ap.add_argument("--sample", type=int, default=500)
    ap.add_argument("--out", required=True)
    args = ap.parse_args()

    xyzs = sorted(glob.glob(os.path.join(args.pool_dir, "*.xyz")))
    if not xyzs:
        # try per-isomer subdirs
        xyzs = sorted(glob.glob(os.path.join(args.pool_dir, "**", "*.xyz"), recursive=True))
    xyzs = xyzs[:args.sample]
    if not xyzs:
        json.dump({"error": "no_xyz", "pool": args.pool_dir}, open(args.out, "w"))
        return

    try:
        from ccdc.conformer import GeometryAnalyser  # license-guard: allow
    except ImportError as e:
        raise RuntimeError("native_geometry_analyser_pool needs the CSD Python API "
                           "(run it under the CSD wrapper with your own licence)") from e
    ga = GeometryAnalyser()
    n_ok = 0
    tot_b = tot_a = tot_ub = tot_ua = 0
    all_zb, all_za = [], []
    with tempfile.TemporaryDirectory() as tmp:
        for x in xyzs:
            r = analyse_one(x, ga, tmp)
            if r is None:
                continue
            n_ok += 1
            tot_b += r["n_bonds"]; tot_a += r["n_angles"]
            tot_ub += r["n_unusual_bonds"]; tot_ua += r["n_unusual_angles"]
            all_zb.extend(r["z_bonds"]); all_za.extend(r["z_angles"])

    def pct(v, p):
        if not v:
            return None
        v = sorted(v); k = int(p/100.0*(len(v)-1))
        return round(v[k], 4)

    out = {
        "pool": os.path.basename(args.pool_dir.rstrip("/")),
        "method": "native_ccdc_mogul_GeometryAnalyser",
        "n_structs_analysed": n_ok,
        "n_structs_total": len(xyzs),
        "n_bonds": tot_b, "n_angles": tot_a,
        "n_unusual_bonds": tot_ub, "n_unusual_angles": tot_ua,
        "frac_unusual_bonds": round(tot_ub/tot_b, 4) if tot_b else None,
        "frac_unusual_angles": round(tot_ua/tot_a, 4) if tot_a else None,
        "mean_abs_z_bond": round(statistics.mean(all_zb), 4) if all_zb else None,
        "mean_abs_z_angle": round(statistics.mean(all_za), 4) if all_za else None,
        "p90_abs_z_bond": pct(all_zb, 90),
        "p90_abs_z_angle": pct(all_za, 90),
    }
    json.dump(out, open(args.out, "w"), indent=2)
    print(f"native-mogul {out['pool']}: {n_ok} structs, "
          f"frac_unusual_bonds={out['frac_unusual_bonds']}, "
          f"mean|z|_bond={out['mean_abs_z_bond']}")


if __name__ == "__main__":
    main()

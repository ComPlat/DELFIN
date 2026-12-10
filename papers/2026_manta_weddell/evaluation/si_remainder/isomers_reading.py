"""Isomer coverage per molecule from one WEDDELL reading, with the paper's definitions (pending item ~line 408).

Usage: python isomers_reading.py --rows ROWS.json --pool POOL.txt --label L --out OUT.json [--B 10000]

Uses the draft's own code (data/build_paper_data.system_table, molecule_systems; data/per_molecule.molecule_map)
so that the numbers are defined exactly as isomers.*_per_molecule in paper_numbers.json:
  pooled coverage  = sum_m min(n_built, n_theory) / sum_m n_theory over read molecules with n_theory > 0
  crystal isomer   = mean over the molecule's entries with a determinable crystal-isomer reading, summed
                     over molecules / determinable molecules
  in expected      = same for ccdc_isomer_in_expected
Per-molecule cluster bootstrap (data/paired_bootstrap.py, percentile 95 %, seed 12).  With --ref ROWS2 a paired
difference (this reading minus ROWS2) on the molecules determinable in both is added (same pool).
The path column is not needed here (builder = {}), so the split by path is not computed.
"""
import argparse
import json
import math
import os
import sys

import numpy as np

sys.path.insert(0, os.path.expanduser("~/draft_SMILES2xyz/data"))
from build_paper_data import read_pool_smiles, load_rows, system_table, molecule_systems  # noqa: E402
from per_molecule import molecule_map  # noqa: E402
from paired_bootstrap import Metric, compare_tools  # noqa: E402

NAN = float("nan")


def molecule_iso_table(rows_path, pool, mol_of):
    rows = [r for r in load_rows(rows_path) if r.get("refcode") in pool]
    S = system_table(rows, {}, pool)
    M = molecule_systems(S, mol_of)
    T = {}
    for m in M:
        d = {"read": 1.0 if m["read"] else 0.0}
        nt, nb = m.get("n_theory"), m.get("n_built")
        if m["read"] and nt is not None and nb is not None and nt > 0:
            d["th"], d["re"] = float(nt), float(min(nb, nt))
            d["full"] = 1.0 if nb >= nt else 0.0
        else:
            d["th"] = d["re"] = d["full"] = NAN
        d["xi"] = m["xtal_iso_frac"] if (m["read"] and m.get("xtal_iso_frac") is not None) else NAN
        d["xe"] = m["xtal_in_exp_frac"] if m.get("xtal_in_exp_frac") is not None else NAN
        T[m["refcode"]] = d
    return T


def as_cols(T, keys):
    return {c: np.array([T[k][c] if k in T else NAN for k in keys]) for c in ("th", "re", "full", "xi", "xe")}


def run():
    ap = argparse.ArgumentParser()
    ap.add_argument("--rows", required=True)
    ap.add_argument("--ref")
    ap.add_argument("--pool", required=True)
    ap.add_argument("--label", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--B", type=int, default=10000)
    a = ap.parse_args()
    pool = read_pool_smiles(a.pool)
    mol_of, groups, _, _ = molecule_map(pool)
    A = molecule_iso_table(a.rows, pool, mol_of)
    tabs = {"this": A}
    if a.ref:
        tabs["ref"] = molecule_iso_table(a.ref, pool, mol_of)
    keys = sorted(set().union(*[set(t) for t in tabs.values()]))
    table = {k: as_cols(t, keys) for k, t in tabs.items()}
    mets = [Metric("pooled_coverage_pct", "re", "th", 100.0, "higher", "isomer"),
            Metric("full_coverage_pct", "full", None, 100.0, "higher", "molecule"),
            Metric("crystal_isomer_pct_of_determinable", "xi", None, 100.0, "higher", "molecule"),
            Metric("crystal_isomer_in_expected_pct", "xe", None, 100.0, "higher", "molecule")]
    R = compare_tools(table, list(tabs), mets, ref="this", B=a.B, m_family=len(mets))
    out = {"label": a.label, "rows": os.path.basename(a.rows), "ref": os.path.basename(a.ref) if a.ref else None,
           "pool": os.path.basename(a.pool), "n_molecules_with_row": len(A),
           "n_molecules_read": int(sum(d["read"] for d in A.values())),
           "n_molecules_with_theory": int(sum(1 for d in A.values() if math.isfinite(d["th"]))),
           "sum_theory": float(np.nansum([d["th"] for d in A.values()])),
           "sum_realised": float(np.nansum([d["re"] for d in A.values()])),
           "n_crystal_determinable": int(sum(1 for d in A.values() if math.isfinite(d["xi"]))),
           "results": []}
    for r in R:
        d = r.as_row()
        out["results"].append({k: (None if isinstance(v, float) and not math.isfinite(v) else v) for k, v in d.items()})
    json.dump(out, open(a.out, "w"), indent=1)
    for r in out["results"]:
        print(r["metric"], r["kind"], r["tool"], r["n"], round(r["est"], 3) if r["est"] is not None else None,
              r["lo"], r["hi"])


if __name__ == "__main__":
    run()

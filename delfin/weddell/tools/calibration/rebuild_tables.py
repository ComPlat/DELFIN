#!/usr/bin/env python3
"""Rebuild every calibration table of Weddell from a folder of crystal structures.

One command, one corpus, all tables -- with the parameters the shipped tables
were generated with, so that the same corpus gives the same files.  The
shipped tables (``delfin/weddell/calibration``) come from the Crystallography
Open Database (COD, CC0).  A CSD licensee points the script at an export of
the CSD (one single-complex ``<refcode>.xyz`` per structure, see
``delfin/weddell/calibration/README.md``) and obtains the CSD-calibrated
tables in a folder OUTSIDE the repository; ``WEDDELL_CALIBRATION_DIR`` then
makes Weddell prefer them.

Tables and their generators (parameters = those of the shipped tables)

  _donor_hyb_bands.tsv        find_donor_hybridisation.derive_bands   first N sorted files (--donor-hyb-n)
  _ml_prior.json              find_ml_bond_length  calibrate           all ids, --cap
  _ml_multiple_bond_bands.tsv tools/calibration/ml_multiple_bond_bands from _ml_prior.json, n >= 50
  _hydride_prior.json         find_hydride_donor   calibrate           all ids, --cap
  _torsion_landscape.json     find_torsion         calibrate           all ids, --cap, floor 0.004
  _org_bond_prior.json        find_organic_bond_length calibrate       organic corpus + SMILES pool, --org-cap
  _metal_overlap_floor.json   find_metal_atom_overlap --ratios/--floors whole corpus, nmin 200
  _core_p999_bands.py         tools/calibration/calibrate_core_p999    --core-sample, --core-seed
  _bond_sig_bands.py          tools/calibration/bond_sig_bands         whole corpus, min_n 200
  _pyramid_env_ceilings.py    tools/calibration/pyramid_env_ceilings   whole corpus, min_n 100, floor 8 deg
  _torsion_l1.tsv, _torsion_bands.tsv, _torsion_sigbands.tsv
                              tools/calibration/torsion_band_tables    whole corpus, min_n 200 (L1 pairs and bins)
  _cshm_bands.json            tools/calibration/cshm_bands            15 000 structures drawn with seed 0
  _embedded_bands.json        crystaltables/generators/weddell_embedded build   whole corpus (read with
                              WEDDELL_COD_RECAL; each table also the embedded slot cod_recal.<table>)

Every output carries a provenance marker (``# source: <label>`` / ``"source"``)
and ``GENERATED.tsv`` in the output folder lists the files with their sha256.
``--ids-dir`` may hold ``<table>.ids`` files (one id per line) that restrict
the structures a table is derived from; that is how the CSD tables are rebuilt
from the recorded refcode lists.

Usage
-----
    rebuild_tables.py --corpus DIR --out DIR --source-label "COD 2026-05-21 ..."
                      [--organic-corpus DIR --smiles-pool FILE]
                      [--only donor_hyb_bands ml_prior ...] [--workers 8]
                      [--ids-dir DIR] [--cap 100000] [--org-cap 3000]
                      [--donor-hyb-n 60000] [--core-sample 40000] [--core-seed 0]
"""
from __future__ import annotations

import argparse
import contextlib
import os
import sys
import time
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

from delfin.weddell.tools.calibration import _common

TABLES = (
    "donor_hyb_bands",
    "ml_prior",
    "ml_multiple_bond_bands",
    "hydride_prior",
    "torsion_landscape",
    "org_bond_prior",
    "metal_overlap_floor",
    "core_p999_bands",
    "bond_sig_bands",
    "pyramid_env_ceilings",
    "torsion_bands",
    "cshm_bands",
    "embedded_bands",
)

FILES = {
    "pyramid_env_ceilings": "_pyramid_env_ceilings.py",
    "donor_hyb_bands": "_donor_hyb_bands.tsv",
    "ml_prior": "_ml_prior.json",
    "ml_multiple_bond_bands": "_ml_multiple_bond_bands.tsv",
    "hydride_prior": "_hydride_prior.json",
    "torsion_landscape": "_torsion_landscape.json",
    "org_bond_prior": "_org_bond_prior.json",
    "metal_overlap_floor": "_metal_overlap_floor.json",
    "core_p999_bands": "_core_p999_bands.py",
    "bond_sig_bands": "_bond_sig_bands.py",
    "torsion_bands": "_torsion_bands.tsv",   # also writes _torsion_l1.tsv and _torsion_sigbands.tsv
    "cshm_bands": "_cshm_bands.json",
    "embedded_bands": "_embedded_bands.json",
}
EXTRA_FILES = ("_torsion_l1.tsv", "_torsion_sigbands.tsv")   # written by the torsion_bands table


DEFAULTS = {
    "cap": 100000,
    "org_cap": 3000,
    "donor_hyb_n": 60000,
    "core_sample": 40000,
    "core_seed": 0,
    "floor_nmin": 200,
    "bond_min_n": 200,
    "me_min_n": 50,
    "pyr_min_n": 100,
    "tors_min_n": 200,
    "cshm_n": 15000,
}


def _ids_for(table, corpus, ids_dir):
    if ids_dir:
        p = os.path.join(ids_dir, table + ".ids")
        if os.path.isfile(p):
            ids = _common.read_ids(p)
            print(f"[{table}] {len(ids)} ids from {p}", flush=True)
            return ids
    return _common.corpus_ids(corpus)


def _overlap_shard(args):
    corpus, k, n, out_path = args
    from delfin.weddell.detectors import find_metal_atom_overlap as MO
    with open(out_path, "w", encoding="utf-8") as fh, contextlib.redirect_stdout(fh):
        MO.scan_ratios(Path(corpus), shard=(k, n))
    return out_path


def build_table(table, a, label):
    out = os.path.join(a.out, FILES[table])
    gen_args = ""
    t0 = time.time()
    if table == "donor_hyb_bands":
        from delfin.weddell.detectors import find_donor_hybridisation as DH
        DH.derive_bands(a.donor_hyb_n, out_path=out, corpus_dir=a.corpus)
        gen_args = f"--calibrate {a.donor_hyb_n} (first {a.donor_hyb_n} sorted files)"
        _common.prepend_header(out, _common.source_lines(label, "detectors/find_donor_hybridisation.py", gen_args))
    elif table == "ml_prior":
        from delfin.weddell.detectors import find_ml_bond_length as ML
        ids = _ids_for(table, a.corpus, a.ids_dir)
        ML._cli_calibrate(a.corpus, ids, out, a.cap)
        _common.stamp_json(out, label, "detectors/find_ml_bond_length.py", f"calibrate --cap {a.cap} ({len(ids)} ids)")
    elif table == "ml_multiple_bond_bands":
        from delfin.weddell.tools.calibration import ml_multiple_bond_bands as ME
        prior = os.path.join(a.out, FILES["ml_prior"])
        if not os.path.isfile(prior):
            raise SystemExit(f"[{table}] needs {prior}: build ml_prior first")
        ME.run(prior, out, a.me_min_n, label)
    elif table == "hydride_prior":
        from delfin.weddell.detectors import find_hydride_donor as HY
        ids = _ids_for(table, a.corpus, a.ids_dir)
        HY._cli_calibrate(a.corpus, ids, out, a.cap)
        _common.stamp_json(out, label, "detectors/find_hydride_donor.py", f"calibrate --cap {a.cap} ({len(ids)} ids)")
    elif table == "torsion_landscape":
        from delfin.weddell.detectors import find_torsion as TO
        ids = _ids_for(table, a.corpus, a.ids_dir)
        TO._cli_calibrate(a.corpus, ids, out, a.cap)
        _common.stamp_json(out, label, "detectors/find_torsion.py", f"calibrate --cap {a.cap} ({len(ids)} ids)")
    elif table == "org_bond_prior":
        if not a.organic_corpus or not a.smiles_pool:
            print(f"[{table}] skipped: needs --organic-corpus and --smiles-pool", flush=True)
            return None
        os.environ["WEDDELL_SMILES_POOL"] = os.path.abspath(a.smiles_pool)
        from delfin.weddell import _config
        from delfin.weddell.detectors import find_organic_bond_length as OB
        ids = _ids_for(table, a.organic_corpus, a.ids_dir)
        pool_ids = _common.pool_id_set(a.smiles_pool)
        with_smiles = [i for i in ids if _config.strip_cod_prefix(i) in pool_ids]
        print(f"[{table}] {len(with_smiles)} of {len(ids)} structures have a SMILES in the pool", flush=True)
        OB._cli_calibrate(a.organic_corpus, with_smiles, out, a.org_cap)
        _common.stamp_json(out, label, "detectors/find_organic_bond_length.py",
                           f"calibrate --cap {a.org_cap} ({len(with_smiles)} ids with SMILES)")
    elif table == "metal_overlap_floor":
        from delfin.weddell.detectors import find_metal_atom_overlap as MO
        n = max(1, a.workers)
        tmp = os.path.join(a.out, "_metal_overlap_ratios")
        os.makedirs(tmp, exist_ok=True)
        jobs = [(a.corpus, k, n, os.path.join(tmp, f"ratios_{k:03d}.tsv")) for k in range(n)]
        if n > 1:
            with ProcessPoolExecutor(max_workers=n) as ex:
                paths = list(ex.map(_overlap_shard, jobs))
        else:
            paths = [_overlap_shard(j) for j in jobs]
        MO.build_floor_table(paths, out, nmin=a.floor_nmin)
        for p in paths:
            os.remove(p)
        os.rmdir(tmp)
        _common.stamp_json(out, label, "detectors/find_metal_atom_overlap.py",
                           f"--ratios (whole corpus) + --floors, nmin {a.floor_nmin}")
    elif table == "core_p999_bands":
        from delfin.weddell.tools.calibration import calibrate_core_p999 as CP
        CP.run(a.corpus, out, a.core_sample, a.core_seed, a.workers, label)
    elif table == "bond_sig_bands":
        from delfin.weddell.tools.calibration import bond_sig_bands as BS
        ids = _ids_for(table, a.corpus, a.ids_dir)
        BS.run(a.corpus, out, a.workers, a.bond_min_n, label, ids=ids)
    elif table == "pyramid_env_ceilings":
        from delfin.weddell.tools.calibration import pyramid_env_ceilings as PE
        ids = _ids_for(table, a.corpus, a.ids_dir)
        PE.run(out, corpus=a.corpus, workers=a.workers, min_n=a.pyr_min_n, source_label=label, ids=ids)
    elif table == "torsion_bands":
        from delfin.weddell.tools.calibration import torsion_band_tables as TT
        ids = None
        if a.ids_dir and os.path.isfile(os.path.join(a.ids_dir, table + ".ids")):
            ids = _ids_for(table, a.corpus, a.ids_dir)
        TT.run(a.corpus, a.out, a.workers, DEFAULTS["tors_min_n"], DEFAULTS["tors_min_n"], label, ids=ids)
    elif table == "cshm_bands":
        from delfin.weddell.tools.calibration import cshm_bands as CB
        ids = _ids_for(table, a.corpus, a.ids_dir)
        CB.run(a.corpus, out, ids, DEFAULTS["cshm_n"], label)
    elif table == "embedded_bands":
        from delfin.crystaltables.generators import weddell_embedded as WE
        argv = ["build", "--corpus", a.corpus, "--source", label, "--out", out, "--workers", str(a.workers)]
        if a.ids_dir and os.path.isfile(os.path.join(a.ids_dir, table + ".ids")):
            argv += ["--ids", os.path.join(a.ids_dir, table + ".ids")]
        rc = WE.main(argv)
        if rc:
            raise SystemExit(f"[{table}] generator exited with {rc}")
    else:
        raise SystemExit(f"unknown table {table}")
    print(f"[{table}] done in {time.time() - t0:.0f} s -> {out}", flush=True)
    return out


def write_generated(out_dir):
    rows = []
    for name in sorted(set(FILES.values()) | set(EXTRA_FILES)):
        p = os.path.join(out_dir, name)
        if os.path.isfile(p):
            rows.append((name, _common.sha256_of(p), _common.read_source(p) or ""))
    with open(os.path.join(out_dir, "GENERATED.tsv"), "w", encoding="utf-8") as fh:
        fh.write("# file\tsha256\tsource\n")
        for r in rows:
            fh.write("\t".join(r) + "\n")
    return rows


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--corpus", required=True, help="folder of single-complex <id>.xyz files (metal complexes)")
    ap.add_argument("--organic-corpus", default=None, help="folder of organic <id>.xyz files (for _org_bond_prior)")
    ap.add_argument("--smiles-pool", default=None, help="<id>|<SMILES> pool of the organic corpus")
    ap.add_argument("--out", required=True, help="output folder (never the repository)")
    ap.add_argument("--source-label", required=True, help='provenance, e.g. "COD 2026-05-21, cleaned ..." or "CSD 2026.1 ..."')
    ap.add_argument("--only", nargs="*", default=None, choices=TABLES, help="subset of tables")
    ap.add_argument("--workers", type=int, default=8)
    ap.add_argument("--ids-dir", default=None, help="folder with <table>.ids lists restricting the input")
    ap.add_argument("--cap", type=int, default=DEFAULTS["cap"])
    ap.add_argument("--org-cap", type=int, default=DEFAULTS["org_cap"])
    ap.add_argument("--donor-hyb-n", type=int, default=DEFAULTS["donor_hyb_n"])
    ap.add_argument("--core-sample", type=int, default=DEFAULTS["core_sample"])
    ap.add_argument("--core-seed", type=int, default=DEFAULTS["core_seed"])
    ap.add_argument("--floor-nmin", type=int, default=DEFAULTS["floor_nmin"])
    ap.add_argument("--bond-min-n", type=int, default=DEFAULTS["bond_min_n"])
    ap.add_argument("--me-min-n", type=int, default=DEFAULTS["me_min_n"])
    ap.add_argument("--pyr-min-n", type=int, default=DEFAULTS["pyr_min_n"])
    a = ap.parse_args(argv)
    os.makedirs(a.out, exist_ok=True)
    tables = a.only or list(TABLES)
    for t in tables:
        build_table(t, a, a.source_label)
    rows = write_generated(a.out)
    print("[rebuild] GENERATED.tsv:")
    for name, sha, src in rows:
        print(f"  {sha[:16]}  {name:30s} {src}")
    return 0


if __name__ == "__main__":
    sys.exit(main())

"""Calibrate ``cod_coord_likelihood.P999``: the line of the COD coordinate likelihood.

The line is the 99.9th percentile of the per-crystal largest surprise s, read OUT of sample: the
formula families (heavy-atom formula) of the corpus are split by a fixed hash into a calibration
share and the rest; the table is built from the rest only (the shipped builder,
``delfin.crystaltables.cod_coord_build``), and every calibration crystal is scored against it.  A
crystal of a family the table never saw is what a user's new structure is, so the line is honest
for the full table too (a fuller table only lowers s).

    python -m delfin.weddell.tools.calibration.cod_coord_threshold XYZ_DIR [XYZ_DIR ...]
        [--exclude FORMULAS.txt] [--share 0.2] [--salt cod_coord_threshold] [--workers N]
        [--percentile 99.9] [--table-out TABLE] [--tsv-out FILE] [--source-label LABEL]

XYZ_DIR: the COD folder (CC0), or a licence holder's own CSD export (the line then belongs to the
CSD table; CSD-derived numbers are licensed data, never commit them).  --exclude: formulas that
take part in neither the table nor the calibration (the families of a test set).  --tsv-out writes
the embedded override file ``cod_coord_likelihood.P999.tsv`` (``<crystal-tables>/embedded/``).
Deterministic: the same corpus and arguments give the same line.
"""
from __future__ import annotations

import argparse
import hashlib
import os
import tempfile
from multiprocessing import Pool
from typing import List, Optional, Sequence

import numpy as np

from delfin.crystaltables import cod_coord_build as B

GENERATOR = "delfin/weddell/tools/calibration/cod_coord_threshold.py"
_TABLE = None


def held_out(formula: str, share: float, salt: str) -> bool:
    """Whether a formula family belongs to the calibration share (a fixed hash of the formula)."""
    h = int(hashlib.sha256(f"{salt}:{formula}".encode()).hexdigest()[:8], 16)
    return h < share * 0x100000000


def _cc_init(path):
    global _TABLE
    from delfin.weddell.detectors.cod_coord_likelihood import CodCoordTable
    _TABLE = CodCoordTable(path)


def _cc_max_s(path) -> Optional[float]:
    from delfin.weddell.detectors import cod_coord_likelihood as L
    try:
        syms, P = L.read_cod_xyz(path)
        rows, _ = L.cod_score_rows(_TABLE, syms, P)
    except Exception:  # noqa: BLE001 - an unreadable crystal is not part of the statistic
        return None
    return max((r[3] for r in rows), default=None)


def _cc_formula(path) -> Optional[tuple]:
    from delfin.weddell.detectors import cod_coord_likelihood as L
    try:
        syms, _P = L.read_cod_xyz(path)
    except Exception:  # noqa: BLE001
        return None
    ok = any(e in L.METALS for e in syms) and len(syms) <= B.MAX_ATOMS
    return path, B.heavy_formula(syms), ok


def calibrate_cod_line(dirs: Sequence[str], exclude: set, share: float, salt: str, workers: int,
                       percentile: float, table_out: Optional[str], label: str) -> dict:
    """The line and its counts (see the module doc)."""
    files = B.xyz_files(dirs)
    with Pool(max(1, workers)) as pool:
        fam = [r for r in pool.map(_cc_formula, files, chunksize=256) if r is not None]
    keep = [(p, f) for p, f, ok in fam if ok and f not in exclude and held_out(f, share, salt)]
    cal = [p for p, _f in keep]
    cal_families = {f for _p, f in keep}
    arrays = B.build_arrays(files, set(exclude) | cal_families, workers, kind="calibration", source=label)
    with tempfile.TemporaryDirectory() as tmp:
        path = table_out or os.path.join(tmp, "calibration_table.npz")  # license-guard: allow -- built here
        B.write_cod_table(arrays, path)
        with Pool(max(1, workers), initializer=_cc_init, initargs=(path,)) as pool:
            stats: List[float] = [s for s in pool.map(_cc_max_s, cal, chunksize=64) if s is not None]
    if not stats:
        raise SystemExit("no calibration crystal could be scored: the corpus has no held-out family "
                         "(raise --share) or the table built from the rest is empty")
    line = float(np.percentile(np.array(stats, float), percentile))
    return {"line": round(line, 4), "calibration_crystals": len(stats), "calibration_families": len(cal_families),
            "beyond": int(sum(1 for s in stats if s > line)), "percentile": percentile, "share": share,
            "salt": salt, "excluded_families": len(exclude)}


def main(argv: Optional[Sequence[str]] = None) -> int:
    ap = argparse.ArgumentParser(prog="python -m delfin.weddell.tools.calibration.cod_coord_threshold",
                                 description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("dirs", nargs="+")
    ap.add_argument("--exclude")
    ap.add_argument("--share", type=float, default=0.2)
    ap.add_argument("--salt", default="cod_coord_threshold")
    ap.add_argument("--workers", type=int, default=4)
    ap.add_argument("--percentile", type=float, default=99.9)
    ap.add_argument("--table-out")
    ap.add_argument("--tsv-out")
    ap.add_argument("--source-label", default="COD (Crystallography Open Database, CC0)")
    a = ap.parse_args(argv)
    rec = calibrate_cod_line(a.dirs, B.read_formulas(a.exclude), a.share, a.salt, a.workers, a.percentile,
                             a.table_out, a.source_label)
    print(f"calibration families {rec['calibration_families']}, crystals {rec['calibration_crystals']}, "
          f"p{a.percentile} of the per-crystal max s = {rec['line']:.4f}, beyond {rec['beyond']}")
    if a.tsv_out:
        with open(a.tsv_out, "w", encoding="utf-8") as fh:
            fh.write(f"# source: {a.source_label}\n# generator: {GENERATOR} share {a.share} salt {a.salt} "
                     f"percentile {a.percentile}\n# mode: replace\nvalue\t{rec['line']}\n")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

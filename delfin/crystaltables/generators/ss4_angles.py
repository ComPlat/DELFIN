"""Generator of the SS-4 seesaw reference angles (``metric_coord_shape.SS4_ANGLES``).

The CN4 seesaw reference of ``delfin/weddell/detectors/metric_coord_shape.py`` is built
from TWO angles: the angle of the axial pair and the angle of the equatorial pair, the two
pairs in perpendicular planes (C2v).  A seesaw has ONE nearly linear axial pair and a
clearly bent equatorial pair -- SF4 is 173.1 and 101.6 deg (Tolles and Gwinn, J. Chem.
Phys. 1962, 36, 1119, DOI 10.1063/1.1732702) -- and the continuous-shape-measure reference
for four-coordinate transition metals is the cis-divacant octahedron, 180 and 90 deg
(Cirera, Alemany, Alvarez, Chem. Eur. J. 2004, 10, 190, DOI 10.1002/chem.200305074).

This module MEASURES those two angles over a folder of crystal structures, so the shipped
default is a measurement and not a guess::

    python -m delfin.crystaltables.generators.ss4_angles \
        --corpus /path/to/cod_crystals --ids /path/to/dev_ids.txt \
        --exclude-suffix 0 --workers 8

Selection (a window on the ANGLES alone, never on an eye's own labels -- that would be
circular): over the four-coordinate metal and main-group centres take the two largest
L-M-L angles ``a >= b``; a centre is seesaw-like when ``a >= 160`` and ``80 <= b <= 135``.
The window is the sense of the tau4 index of Yang, Powell and Houser (Dalton Trans. 2007,
955, DOI 10.1039/b617136b), which reads the same two largest angles.  The default is
(median a, median b) to 0.1 deg, with ``n`` printed in the slot's text.  When FEWER THAN
200 such centres exist the cis-divacant octahedron (180.0, 90.0) is used instead, with the
source "literature" -- said out loud, never quietly.

Corpus split: ids ending in ``--exclude-suffix`` are NEVER read (the project's lockbox), as
in ``weddell_embedded.py``.

The centre's donors are read by the detector's own perception code
(``metric_coord_shape._donors``), so the measured centres are exactly the centres the
detector will classify.
"""
from __future__ import annotations

import argparse
import json
import math
import os
import statistics
import sys

import numpy as np

# --- the window (a window on angles alone; see the module docstring for why) --------------
#: the two largest L-M-L angles must be at least this wide (a nearly linear axial pair)
A_MIN_DEG = 160.0
#: the second pair must be bent within this band (a clearly bent equatorial pair, tau4 sense)
B_LO_DEG = 80.0
B_HI_DEG = 135.0
#: below this many seesaw-like centres the literature shape is used and the source says so
MIN_N = 200
#: the literature fallback: the cis-divacant octahedron of Cirera, Alemany and Alvarez
LITERATURE_ANGLES = (180.0, 90.0)

#: the source label of a measured default, and of the fallback when it is not measured
COD_SOURCE = "COD"
LITERATURE_SOURCE = "literature"


def is_seesaw_like(a_deg, b_deg):
    """Is this centre's angle pair inside the seesaw window?  (a >= b, both from the centre.)"""
    return a_deg >= A_MIN_DEG and B_LO_DEG <= b_deg <= B_HI_DEG


def ss4_angles_from_centres(angle_pairs):
    """(axial, equatorial) in degrees to 0.1, and whether they were measured or literature.

    ``angle_pairs`` is the iterable of ``(a, b)`` of the four-coordinate centres that passed
    the window.  Fewer than :data:`MIN_N` of them is not a measurement: the cis-divacant
    octahedron is returned with the source "literature" instead.
    """
    pairs = [(float(a), float(b)) for a, b in angle_pairs]
    if len(pairs) < MIN_N:
        return LITERATURE_ANGLES, LITERATURE_SOURCE, len(pairs)
    a_med = round(float(statistics.median(p[0] for p in pairs)), 1)
    b_med = round(float(statistics.median(p[1] for p in pairs)), 1)
    return (a_med, b_med), COD_SOURCE, len(pairs)


def centre_angle_pairs(syms, P):
    """The ``(a, b)`` of every four-coordinate metal/main-group centre, and which were kept.

    Returns ``(kept, n_cn4)``: the angle pairs inside the window, and how many four-coordinate
    centres there were at all (so a caller can say whether the window or the sample was small).
    The donors come from the detector's own perception, and the two largest L-M-L angles are
    computed exactly as ``metric_coord_shape.coord_shape`` computes them.
    """
    import delfin.manta._bond_decollapse as bd
    from delfin.weddell.detectors import metric_coord_shape as MCS

    kept, n_cn4 = [], 0
    for m in range(len(syms)):
        if not bd._is_metal(syms[m]):
            continue
        don = MCS._donors(syms, P, m)
        if len(don) != 4:
            continue
        n_cn4 += 1
        V = np.array([P[j] - P[m] for j in don], float)
        Vn = MCS._norm_rows(V)
        angs = sorted((math.degrees(math.acos(np.clip(float(np.dot(Vn[i], Vn[j])), -1.0, 1.0)))
                       for i in range(4) for j in range(i + 1, 4)), reverse=True)
        a, b = angs[0], angs[1]
        if is_seesaw_like(a, b):
            kept.append((a, b))
    return kept, n_cn4


def corpus_ids(corpus, ids=None, exclude_suffix="0"):
    """The sorted id list to measure: the corpus folder's xyz files, minus the lockbox suffix.

    The corpus reader is the weddell generator's own (``read_frame0``, ``_read_ids``): one
    format, one id-list syntax, gzip ids included -- a second copy here would drift from it.
    """
    from delfin.crystaltables.generators.weddell_embedded import _read_ids
    have = {f[:-4] for f in os.listdir(corpus)
            if f.endswith(".xyz") and os.path.getsize(os.path.join(corpus, f)) > 0}
    pool = sorted(have)
    if ids:
        pool = sorted(set(pool) & set(_read_ids(ids)))
    if exclude_suffix:
        pool = [r for r in pool if not r.endswith(exclude_suffix)]
    return pool


def _one(path):
    from delfin.crystaltables.generators.weddell_embedded import read_frame0
    try:
        syms, P = read_frame0(path)
        kept, n_cn4 = centre_angle_pairs(syms, P)
        return kept, n_cn4
    except (OSError, ValueError, IndexError):
        return [], 0


def measure(corpus, ids=None, exclude_suffix="0", workers=1, limit=None):
    """Run the measurement over the corpus.  Returns ``(pairs, n_cn4_total, n_structures)``."""
    paths = [os.path.join(corpus, f"{rid}.xyz") for rid in corpus_ids(corpus, ids, exclude_suffix)]
    if limit:
        paths = paths[:limit]
    if workers > 1 and len(paths) > 1:
        import multiprocessing as mp
        with mp.Pool(min(workers, len(paths))) as pool:
            results = pool.map(_one, paths, chunksize=8)
    else:
        results = [_one(p) for p in paths]
    pairs = [p for r in results for p in r[0]]
    return pairs, sum(r[1] for r in results), len(results)


def main(argv=None):
    ap = argparse.ArgumentParser(prog="python -m delfin.crystaltables.generators.ss4_angles",
                                 description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--corpus", required=True, help="folder of <id>.xyz (COD, CC0)")
    ap.add_argument("--ids", default=None, help="the id list file (one id per line)")
    ap.add_argument("--exclude-suffix", default="0",
                    help="never read an id ending in this suffix (the lockbox; default 0)")
    ap.add_argument("--workers", type=int, default=1)
    ap.add_argument("--limit", type=int, default=None, help="measure at most this many structures")
    ap.add_argument("--out", default=None, help="write the slot override TSV here")
    ap.add_argument("--json", action="store_true", help="print the measurement as JSON")
    a = ap.parse_args(argv)

    pairs, n_cn4, n_struct = measure(a.corpus, a.ids, a.exclude_suffix, a.workers, a.limit)
    angles, source, n = ss4_angles_from_centres(pairs)
    rec = {"angles": list(angles), "source": source, "n": n, "n_cn4_centres": n_cn4,
           "n_structures": n_struct, "window": {"a_min": A_MIN_DEG, "b_lo": B_LO_DEG,
                                                "b_hi": B_HI_DEG}, "min_n": MIN_N}
    if a.json:
        print(json.dumps(rec, indent=2))
    else:
        print(f"SS-4 angles (axial, equatorial) = {angles[0]}, {angles[1]} deg   "
              f"source={source}   n={n} of {n_cn4} four-coordinate centres "
              f"in {n_struct} structures")
        if source == LITERATURE_SOURCE:
            print(f"fewer than {MIN_N} seesaw-like centres -> the cis-divacant octahedron "
                  f"(180.0, 90.0), source {LITERATURE_SOURCE}")
    if a.out:
        os.makedirs(os.path.dirname(os.path.abspath(a.out)) or ".", exist_ok=True)
        with open(a.out, "w", encoding="utf-8") as fh:
            # the slot's own format: ``value<TAB>v1 v2`` (as ``export-defaults`` writes it)
            fh.write(f"# source: {source}\n")
            fh.write(f"value\t{angles[0]} {angles[1]}\n")
        print(f"wrote {a.out}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
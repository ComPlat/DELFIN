"""Build the COD internal-coordinate table, spec cod_coord_v1 (the table WEDDELL's cod_coord_likelihood reads).

    python -m delfin.crystaltables.cod_coord_build XYZ_DIR [XYZ_DIR ...] OUT_TABLE [--exclude FORMULAS.txt]
                                [--workers N] [--kind ship|measure|test] [--source LABEL] [--float]

XYZ_DIR: a folder of xyz files, one complete molecule each (first line the atom count).  The COD
folder gives the table DELFIN ships (COD, CC0); a CSD licence holder passes the folder of an own
CSD export instead (replace) or both folders (extend: one statistic over both).  A CSD-derived
table is licensed data: never publish or commit it.  A file whose COD ID (its leading digits)
ends in 0 belongs to the lockbox and is never read: it is left out with a loud count on stderr.

Structures without a metal, with more than 400 atoms, or whose heavy-atom formula ("C29 Cu1 I1 P2":
heavy elements sorted, count always written) is in FORMULAS.txt are skipped.  Per coordinate type and
key level a histogram on a fixed grid (GRID: lo, hi, step, bandwidth), smoothed with
scipy.ndimage.gaussian_filter1d (sigma = bandwidth / step; mode 'reflect' for the angle types LML,
MDX, A, T, 'constant' for ML and B), density p = (smooth + 1/nbins) / (sum(smooth) + 1), q_b = mass
of every bin whose density is <= p_b, floored at 0.5 / (N + 1); s_b = -ln q_b for keys with N >= 20,
stored in whole thousandths as uint16 (meta s_format "uint16", s_per_unit 1000; --float keeps the
float32 values of the format before).  The coordinates are those of the scorer (a torsion over a
linear fragment is left out in both).  Keys sorted as strings.

OUT_TABLE ending in .tsv.gz: gzipped text with a provenance header (``# source:``, ``# generator:``,
``# meta:``) and one row per key (key, N, the s of every bin centre) -- the format DELFIN ships.
Any other name: npz (members in sorted order, fixed zip times 1980-01-01, deflate level 6).  Both
are byte-deterministic: the same input gives the same bytes whatever the worker count.
"""
from __future__ import annotations

import argparse
import gzip
import io
import json
import os
import re
import sys
import zipfile
from collections import Counter
from multiprocessing import Pool
from typing import Dict, Iterable, List, Optional, Sequence, Tuple

import numpy as np
from scipy.ndimage import gaussian_filter1d

GRID = {"ML": (1.2, 3.8, 0.005, 0.015), "B": (0.9, 2.9, 0.002, 0.008), "LML": (0.0, 180.0, 0.5, 1.5),
        "MDX": (0.0, 180.0, 0.5, 1.5), "A": (0.0, 180.0, 0.5, 1.5), "T": (0.0, 180.0, 1.0, 5.0)}
NB = {t: int(round((g[1] - g[0]) / g[2])) for t, g in GRID.items()}
NKEEP = 20
#: s is stored in whole steps of 1/S_PER_UNIT (uint16) unless the build asks for float32 (--float).
S_PER_UNIT = 1000
#: The text table (the format DELFIN ships): gzipped TSV with a provenance header.
TEXT_SUFFIX = ".tsv.gz"
NMIN_BACKOFF = 40
MAX_ATOMS = 400


def heavy_formula(syms: Sequence[str]) -> str:
    """The heavy-atom formula of a structure, the family key of every split ("C29 Cu1 I1 P2")."""
    c = Counter(e for e in syms if e != "H")
    return " ".join(f"{e}{c[e]}" for e in sorted(c))


def _cc_histograms(args) -> Tuple[Dict[tuple, np.ndarray], int, int]:
    """Histograms of one chunk of files: ({(typ, level, key): counts}, read, excluded)."""
    from delfin.weddell.detectors import cod_coord_likelihood as L
    files, excl = args
    H1: Dict[tuple, np.ndarray] = {}
    nread = nex = 0
    for f in files:
        try:
            s, P = L.read_cod_xyz(f)
        except Exception:  # noqa: BLE001 - an unreadable file is not part of the statistic
            continue
        if excl and heavy_formula(s) in excl:
            nex += 1
            continue
        if not any(e in L.METALS for e in s) or len(s) > MAX_ATOMS:
            continue
        nread += 1
        try:
            for typ, keys, val, _at in L.rx_coords(s, P):
                lo, hi, st, _ = GRID[typ]
                b = min(NB[typ] - 1, max(0, int((val - lo) / st)))
                for lv, k in enumerate(keys):
                    kk = (typ, lv, k)
                    a = H1.get(kk)
                    if a is None:
                        a = H1[kk] = np.zeros(NB[typ], np.int64)
                    a[b] += 1
        except Exception:  # noqa: BLE001
            continue
    return H1, nread, nex


def s_table(typ: str, h: np.ndarray) -> Tuple[int, np.ndarray]:
    """(N, stored s per bin) of one histogram."""
    lo, hi, st, bw = GRID[typ]
    n = int(h.sum())
    mode = "reflect" if typ in ("LML", "MDX", "A", "T") else "constant"
    sm = gaussian_filter1d(h.astype(float), bw / st, mode=mode)
    p = (sm + 1.0 / len(h)) / (sm.sum() + 1.0)
    order = np.argsort(p, kind="stable")
    cs = np.cumsum(p[order])
    q = cs[np.searchsorted(p[order], p, side="right") - 1]
    q = np.maximum(q, 0.5 / (n + 1)).astype(np.float32)
    return n, (-np.log(q.astype(np.float64))).astype(np.float32)


def is_lockbox_name(name: str) -> bool:
    """Whether a file name carries a COD ID of the lockbox: its leading digits (``2225561`` of
    ``2225561_sc112.xyz``) end in 0.  A name without leading digits (a CSD export) never does."""
    digits = re.match(r"\d+", os.path.basename(name))
    return bool(digits) and digits.group(0).endswith("0")


def xyz_files(dirs: Iterable[str]) -> List[str]:
    """Every .xyz file of the folders, sorted by folder then name -- without the COD lockbox:
    files whose COD ID ends in 0 are left out, with a loud count on stderr."""
    out, held = [], 0
    for d in dirs:
        d = os.path.abspath(d)
        for f in sorted(os.listdir(d)):
            if not f.endswith(".xyz"):
                continue
            if is_lockbox_name(f):
                held += 1
                continue
            out.append(os.path.join(d, f))
    if held:
        print(f"cod_coord_build: LEFT OUT {held} file(s) whose COD ID ends in 0 (the lockbox is never "
              "read into a table)", file=sys.stderr)
    return out


def build_arrays(files: Sequence[str], exclude: Optional[set] = None, workers: int = 4,
                 kind: str = "ship", source: str = "COD (Crystallography Open Database, CC0)",
                 s_format: str = "uint16") -> Dict[str, np.ndarray]:
    """The npz members of the table built from *files* (see the module doc)."""
    w = max(1, int(workers))
    excl = frozenset(exclude or ())
    chunks = [(list(files[i::w * 2]), excl) for i in range(w * 2)]
    H1: Dict[tuple, np.ndarray] = {}
    nread = nex = 0
    pool = Pool(w) if w > 1 else None
    parts = pool.imap_unordered(_cc_histograms, chunks) if pool else map(_cc_histograms, chunks)
    for h, nr, ne in parts:
        for k, v in h.items():
            if k in H1:
                H1[k] += v
            else:
                H1[k] = v
        nread += nr
        nex += ne
    if pool:
        pool.close()
        pool.join()
    rows = sorted(("|".join([t, str(lv)] + [str(x) for x in k]), (t, lv, k)) for (t, lv, k), h in H1.items()
                  if h.sum() >= NKEEP)
    keys, ns, offs, nbs, parts_s, off = [], [], [], [], [], 0
    for ks, kk in rows:
        n, s = s_table(kk[0], H1[kk])
        keys.append(ks)
        ns.append(n)
        offs.append(off)
        nbs.append(len(s))
        parts_s.append(s)
        off += len(s)
    meta = {"spec": "cod_coord_v1", "kind": kind, "source": source,
            "excluded_structures": nex, "structures_read": nread, "keys": len(keys),
            "grid": {t: list(g) for t, g in GRID.items()}, "nkeep": NKEEP, "nmin_backoff": NMIN_BACKOFF,
            "linear_deg": 179.0,
            "surprise": "s = -ln q, q = highest-density tail mass of the smoothed histogram (+1 uniform pseudo-count), "
                        "floored at 0.5/(N+1); stored at bin centres, read by linear interpolation",
            "coordinates": "ML, LML, MDX, B, A, T; key hierarchies as in cod_coord_likelihood.py"}
    s = np.concatenate(parts_s) if parts_s else np.zeros(0, np.float32)
    if s_format == "uint16":
        s = quantise_s(s)
        meta.update({"s_format": "uint16", "s_per_unit": S_PER_UNIT})
    elif s_format == "float32":
        meta["s_format"] = "float32"
    else:
        raise ValueError(f"unknown s_format {s_format!r}")
    return {"keys": np.array(keys), "n": np.array(ns, np.int64), "off": np.array(offs, np.int64),
            "nb": np.array(nbs, np.int32), "s": s, "meta": np.array(json.dumps(meta, sort_keys=True))}


def quantise_s(s: np.ndarray) -> np.ndarray:
    """s in whole steps of 1/S_PER_UNIT as uint16 (round half to even; 0 <= s <= 65.535)."""
    q = np.round(np.asarray(s, np.float64) * S_PER_UNIT)
    if q.size and (q.min() < 0 or q.max() > np.iinfo(np.uint16).max):
        raise ValueError("s outside the uint16 range of the table format")
    return q.astype(np.uint16)


def write_cod_table(arrays: Dict[str, np.ndarray], out: str, generator: str = "") -> None:
    """Write the table; ``*.tsv.gz`` as gzipped text (:data:`TEXT_SUFFIX`), anything else as npz.
    Fixed member order, zip times and gzip time: the same table gives the same bytes."""
    if out.endswith(TEXT_SUFFIX):
        write_cod_table_text(arrays, out, generator)
        return
    with zipfile.ZipFile(out, "w", compression=zipfile.ZIP_DEFLATED) as z:
        for name in sorted(arrays):
            buf = io.BytesIO()
            np.lib.format.write_array(buf, np.asarray(arrays[name]), allow_pickle=False)
            zi = zipfile.ZipInfo(name + ".npy", date_time=(1980, 1, 1, 0, 0, 0))
            zi.compress_type = zipfile.ZIP_DEFLATED
            zi.external_attr = 0o644 << 16
            z.writestr(zi, buf.getvalue(), compresslevel=6)


def write_cod_table_text(arrays: Dict[str, np.ndarray], out: str, generator: str = "") -> None:
    """The gzipped text table: provenance header (``# source:``, ``# generator:``, ``# meta:``),
    then one row per key: key, N, the s of every bin centre in whole thousandths."""
    meta = json.loads(str(arrays["meta"]))
    if meta.get("s_format") != "uint16":
        raise ValueError("the text table holds the uint16 format only (build without --float)")
    s = np.asarray(arrays["s"])
    lines = [f"# source: {meta['source']}",
             f"# generator: {generator or 'python -m delfin.crystaltables.cod_coord_build XYZ_DIR OUT_TABLE'}",
             "# meta: " + json.dumps(meta, sort_keys=True),
             "# columns: key<TAB>N<TAB>s per bin centre in units of 1/s_per_unit, space separated"]
    for k, n, o, nb in zip(arrays["keys"].tolist(), arrays["n"].tolist(), arrays["off"].tolist(),
                           arrays["nb"].tolist()):
        lines.append(f"{k}\t{int(n)}\t" + " ".join(map(str, s[int(o):int(o) + int(nb)].tolist())))
    data = ("\n".join(lines) + "\n").encode("utf-8")
    with open(out, "wb") as fh:
        with gzip.GzipFile(filename="", mode="wb", fileobj=fh, compresslevel=9, mtime=0) as gz:
            gz.write(data)


def read_formulas(path: Optional[str]) -> set:
    """The formulas of an exclude file (one per line, '#' comments)."""
    if not path:
        return set()
    with open(path, encoding="utf-8") as fh:
        return {ln.strip() for ln in fh if ln.strip() and not ln.startswith("#")}


def main(argv: Optional[Sequence[str]] = None) -> int:
    ap = argparse.ArgumentParser(prog="python -m delfin.crystaltables.cod_coord_build", description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("paths", nargs="+", help="XYZ_DIR [XYZ_DIR ...] OUT_TABLE")
    ap.add_argument("--exclude", help="heavy-atom formulas to leave out, one per line")
    ap.add_argument("--workers", type=int, default=4)
    ap.add_argument("--kind", default="ship")
    ap.add_argument("--source", default="COD (Crystallography Open Database, CC0)",
                    help="what the folders are, written into the table's meta")
    ap.add_argument("--float", action="store_true",
                    help="store s as float32 (the format before uint16; npz output only)")
    a = ap.parse_args(argv)
    if len(a.paths) < 2:
        ap.error("give at least one XYZ_DIR and the OUT_TABLE")
    *dirs, out = a.paths
    if a.float and out.endswith(TEXT_SUFFIX):
        ap.error(f"--float writes npz only; the {TEXT_SUFFIX} table is uint16")
    arrays = build_arrays(xyz_files(dirs), read_formulas(a.exclude), a.workers, a.kind, a.source,
                          s_format="float32" if a.float else "uint16")
    gen = ("python -m delfin.crystaltables.cod_coord_build XYZ_DIR" + (" XYZ_DIR" * (len(dirs) - 1))
           + " OUT_TABLE" + (" --exclude FORMULAS" if a.exclude else "") + f" --kind {a.kind}")
    write_cod_table(arrays, out, generator=gen)
    meta = json.loads(str(arrays["meta"]))
    print(f"read {meta['structures_read']}, excluded {meta['excluded_structures']}, keys {meta['keys']}, "
          f"values {int(arrays['s'].size)}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

"""WEDDELL2: the COD internal-coordinate likelihood (spec cod_coord_v1), a score, not a verdict.

Every internal coordinate of a frame is read against a statistic of the same coordinate in COD
crystals (Crystallography Open Database, CC0).  Its surprise s = -ln q, q being the share of the
COD density that is less likely than the value read; for a crystal coordinate s is about Exp(1).

Coordinates (atoms are frame indices; H atoms never carry a coordinate, they only count in n):
  ML   M-D distance             keys (M, CN, D, nD) > (M, D, nD) > (M, D) > (D,)
  LML  D-M-D' angle             (M, CN, ring, DD') > (M, CN, ring) > (CN, ring) > (ring,)
  MDX  M-D-X angle              (M, D, nD, X, ring) > (D, nD, X, ring) > (D, nD) > (D,)
  B    ligand bond (heavy)      (X, nX, Y, nY, inring) > (X, nX, Y, nY) > (X, Y)
  A    ligand angle X-Y-Z       (Y, nY, XZ, ring) > (Y, nY, ring) > (Y, nY)
  T    ligand torsion |X-Y-Z-W| (Y, nY, Z, nZ, inring) > (nY, nZ, inring) > (inring,)
  n = non-metal neighbours (H counted); ring = smallest ring through the coordinate, 0 = none or > 8.
Graph from distances only: non-metal pairs <= 1.15 (ri + rj), metal-non-metal <= 1.25 (ri + rj),
metal-metal contacts are not bonds of the ligand graph.  The first key level whose table entry has
N >= nmin is used; s is interpolated linearly between the bin centres (clamped at the ends).

A torsion X-Y-Z-W whose angle X-Y-Z or Y-Z-W is above LINEAR_DEG has no defined value (its
dihedral is rounding noise): it is left out of the table and of the score alike and counted as
ill-defined.  Every other torsion is the mean of its two reading directions, so the value does
not depend on which end the atom numbering starts from.  Every quantity is then a function of
distances, angles and |torsions| on a distance graph: invariant to rotation, translation,
reflection and atom order.

The frame score (``frame_score``) is the surprise beyond the calibrated line P999 (the 99.9th
percentile of the per-crystal largest s on a COD calibration split disjoint by formula family):
``score`` = sum over coordinates of (s - P999) where s > P999.  A crystal scores 0 in about 999 of
1000 cases.  With the switch ``WEDDELL2_COD_LIKELIHOOD=1`` (default off) the verdict carries this
score and one gated note (``cod_coord_unusual``) per coordinate beyond the line; the score sorts
SORT FRAMES and the funnel (both read it from the readings, so they follow the configuration the
judge ran with), and it never adds a hard finding.  A frame with a NaN/inf coordinate, or without a
readable table, is not judged (score None); only a table of another spec raises.  Off, nothing
here is read.

The table: DELFIN ships one built from COD (CC0) as ``delfin/weddell/calibration/<TABLE_FILENAME>``
(gzipped text, s in whole thousandths).  First hit wins: the file named by WEDDELL2_COD_COORD_TABLE
(``none`` switches the table off), ``weddell/`` of the crystal-tables folder (crystaltables slot of
the same name; a licence holder's npz table is read too), WEDDELL_CALIBRATION_DIR, the shipped
table -- one resolver with the crystal-tables register (``delfin.crystaltables.resolve_cod_coord``),
so a result's record names the table read; s stays uint16 in memory.  Built by
``python -m delfin.crystaltables.cod_coord_build`` from COD (or, for a CSD
licence holder, from a CSD export); P999 by ``delfin.weddell.tools.calibration.cod_coord_threshold``.

Stable reading functions (the WEDDELL bench readers import these names): ``get_table``,
``CodCoordTable``, ``score_frame``, ``score_frame_detail``, ``frame_score``, ``rx_graph``,
``coord_angle``; ``cached_frame_detail`` is the per-frame reading the score and the fine order
(``cod_fine``, ``WEDDELL2_FINE_ORDER``) share.
"""
from __future__ import annotations

import json
import logging
import math
import os
from collections import deque
from typing import Any, Dict, List, Optional, Sequence

import numpy as np
from scipy.spatial import cKDTree

from delfin.crystaltables import table as _ct_table

COV = {"H": 0.31, "He": 0.28, "Li": 1.28, "Be": 0.96, "B": 0.84, "C": 0.76, "N": 0.71, "O": 0.66, "F": 0.57,
       "Ne": 0.58, "Na": 1.66, "Mg": 1.41, "Al": 1.21, "Si": 1.11, "P": 1.07, "S": 1.05, "Cl": 1.02, "Ar": 1.06,
       "K": 2.03, "Ca": 1.76, "Sc": 1.70, "Ti": 1.60, "V": 1.53, "Cr": 1.39, "Mn": 1.39, "Fe": 1.32, "Co": 1.26,
       "Ni": 1.24, "Cu": 1.32, "Zn": 1.22, "Ga": 1.22, "Ge": 1.20, "As": 1.19, "Se": 1.20, "Br": 1.20, "Kr": 1.16,
       "Rb": 2.20, "Sr": 1.95, "Y": 1.90, "Zr": 1.75, "Nb": 1.64, "Mo": 1.54, "Tc": 1.47, "Ru": 1.46, "Rh": 1.42,
       "Pd": 1.39, "Ag": 1.45, "Cd": 1.44, "In": 1.42, "Sn": 1.39, "Sb": 1.39, "Te": 1.38, "I": 1.39, "Xe": 1.40,
       "Cs": 2.44, "Ba": 2.15, "La": 2.07, "Ce": 2.04, "Pr": 2.03, "Nd": 2.01, "Pm": 1.99, "Sm": 1.98, "Eu": 1.98,
       "Gd": 1.96, "Tb": 1.94, "Dy": 1.92, "Ho": 1.92, "Er": 1.89, "Tm": 1.90, "Yb": 1.87, "Lu": 1.87, "Hf": 1.75,
       "Ta": 1.70, "W": 1.62, "Re": 1.51, "Os": 1.44, "Ir": 1.41, "Pt": 1.36, "Au": 1.36, "Hg": 1.32, "Tl": 1.45,
       "Pb": 1.46, "Bi": 1.48, "Po": 1.40, "At": 1.50, "Th": 2.06, "Pa": 2.00, "U": 1.96, "Np": 1.90, "Pu": 1.87}
METALS = set("Li Be Na Mg Al K Ca Sc Ti V Cr Mn Fe Co Ni Cu Zn Ga Rb Sr Y Zr Nb Mo Tc Ru Rh Pd Ag Cd In Sn Cs Ba "
             "La Ce Pr Nd Pm Sm Eu Gd Tb Dy Ho Er Tm Yb Lu Hf Ta W Re Os Ir Pt Au Hg Tl Pb Bi Th Pa U Np Pu".split())
RMAX = 8                       # largest ring size that is still a ring
LINEAR_DEG = 179.0             # a torsion whose inner angle is above this has no defined value

SWITCH = "WEDDELL2_COD_LIKELIHOOD"
TABLE_SPEC = "cod_coord_v1"
TABLE_ENV_VAR = "WEDDELL2_COD_COORD_TABLE"
TABLE_FILENAME = "cod_coord_q.tsv.gz"   # the shipped COD table (gzipped text, CC0)
#: The names a folder may hold, first hit wins: the text table, then an npz table (a licence holder's
#: own build: cod_coord_build writes npz for any name not ending in .tsv.gz).
TABLE_FILENAMES = (TABLE_FILENAME, "cod_coord_q.npz")  # license-guard: allow -- file name read in a user folder, never shipped
CALIBRATION_DIR_ENV = "WEDDELL_CALIBRATION_DIR"
TABLE_DIRS_ENV = "DELFIN_CRYSTAL_TABLES_DIR"
#: The coordinate types a table must carry (its meta grid).
COORD_TYPES = ("ML", "LML", "MDX", "B", "A", "T")


class CodTableSpecError(ValueError):
    """A table of another spec: the one table error that stops a verdict (a wrong statistic
    must not be read silently)."""


#: The golden schema's report line (``frame_result``); no verdict reads it.
COD_SOFT_THRESHOLD = 8.0
#: Decimals of the frame score, so floating-point noise never makes an order.
SCORE_DECIMALS = 3

#: The calibrated line: the 99.9th percentile of the per-crystal largest s over a COD calibration
#: split disjoint by formula family from the table it was read with (cod_coord_threshold with its
#: defaults on the COD set of the shipped table -- COD, CC0, curated clean subset, IDs ending in 0
#: never used -- uint16 tables: 15 838 held-out families, 21 190 crystals, 22 beyond the line).  The
#: shipped table is built from the whole set; the line comes from a table without the held-out
#: families.  Regenerate it for another table (a CSD one) with the generator; an override file
#: replaces it without a code change.
P999 = _ct_table(
    "cod_coord_likelihood.P999", 10.9905,
    generator={"cod": "python -m delfin.weddell.tools.calibration.cod_coord_threshold COD_DIR --tsv-out FILE",
               "csd": "python -m delfin.weddell.tools.calibration.cod_coord_threshold CSD_EXPORT_DIR --tsv-out FILE"},
    source="COD",
    what="p99.9 of the per-crystal max surprise s on a formula-family-disjoint calibration split (cod_coord_likelihood)")


# ------------------------------------------------------------------------------------------- graph
def rx_graph(syms, P):
    """adjacency (list of sets) by the distance rule; metal-metal contacts kept in a separate list."""
    n = len(syms)
    adj = [set() for _ in range(n)]
    mm = []
    if n < 2:
        return adj, mm
    r = np.array([COV.get(e, 1.5) for e in syms])
    met = np.array([e in METALS for e in syms])
    tree = cKDTree(P)
    for i, j in tree.query_pairs(1.25 * (2 * r.max()) + 0.01):
        d = float(np.linalg.norm(P[i] - P[j]))
        if d <= 0.4:
            continue
        if met[i] and met[j]:
            if d <= 1.15 * (r[i] + r[j]):
                mm.append((min(i, j), max(i, j)))
            continue
        f = 1.25 if (met[i] or met[j]) else 1.15
        if d <= f * (r[i] + r[j]):
            if syms[i] == "H" and syms[j] == "H":
                continue
            adj[i].add(j)
            adj[j].add(i)
    return adj, mm


def _cod_path_len(adj, src, targets, banned, maxd):
    """shortest path length (edges) from src to the nearest node in targets, avoiding banned; None if > maxd."""
    if src in targets:
        return 0
    seen = {src}
    q = deque([(src, 0)])
    while q:
        a, d = q.popleft()
        if d >= maxd:
            continue
        for b in adj[a]:
            if b in seen or b in banned:
                continue
            if b in targets:
                return d + 1
            seen.add(b)
            q.append((b, d + 1))
    return None


def coord_angle(P, a, b, c):
    """The angle a-b-c in degrees (symmetric in a and c to the last bit)."""
    u, v = P[a] - P[b], P[c] - P[b]
    x = float(np.dot(u, v) / (np.linalg.norm(u) * np.linalg.norm(v) + 1e-12))
    return float(np.degrees(np.arccos(max(-1.0, min(1.0, x)))))


_ang = coord_angle             # the older private name (bench readers and tests use it)


def _cod_dihedral(P, a, b, c, d):
    b0, b1, b2 = P[a] - P[b], P[c] - P[b], P[d] - P[c]
    b1n = b1 / (np.linalg.norm(b1) + 1e-12)
    v = b0 - np.dot(b0, b1n) * b1n
    w = b2 - np.dot(b2, b1n) * b1n
    return abs(float(np.degrees(np.arctan2(float(np.dot(np.cross(b1n, v), w)), float(np.dot(v, w))))))


def _cod_torsion(P, a, b, c, d):
    """|dihedral a-b-c-d|, the mean of both reading directions (the same bits either way)."""
    return 0.5 * (_cod_dihedral(P, a, b, c, d) + _cod_dihedral(P, d, c, b, a))


def rx_coords(syms, P, adj=None, ill_defined=None):
    """[(typ, (key0, key1, ...), value, atoms)] -- the internal coordinates (module doc).

    ``ill_defined``: a list that receives the atoms of every torsion left out over a linear
    fragment (the table builder and the scorer leave out the same ones)."""
    if adj is None:
        adj, _ = rx_graph(syms, P)
    n = len(syms)
    met = [e in METALS for e in syms]
    nn = [sum(1 for b in adj[a] if not met[b]) for a in range(n)]   # non-metal neighbours, H counted
    nonmet_adj = [{b for b in adj[a] if not met[b]} for a in range(n)]
    out = []
    allmet = {i for i in range(n) if met[i]}
    for m in range(n):
        if not met[m]:
            continue
        dons = sorted(b for b in adj[m] if not met[b])
        cn = len(dons)
        M = syms[m]
        dset = set(dons)
        for d in dons:
            if syms[d] == "H":
                continue
            D = syms[d]
            r = float(np.linalg.norm(P[d] - P[m]))
            out.append(("ML", ((M, cn, D, nn[d]), (M, D, nn[d]), (M, D), (D,)), r, (m, d)))
            for x in sorted(nonmet_adj[d]):
                if syms[x] == "H":
                    continue
                L = _cod_path_len(nonmet_adj, x, dset - {d}, {d}, RMAX - 3)
                ring = (L + 3) if L is not None and L + 3 <= RMAX else 0
                X = syms[x]
                out.append(("MDX", ((M, D, nn[d], X, ring), (D, nn[d], X, ring), (D, nn[d]), (D,)),
                            coord_angle(P, m, d, x), (m, d, x)))
        hd = [d for d in dons if syms[d] != "H"]
        for i, a in enumerate(hd):
            for b in hd[i + 1:]:
                L = _cod_path_len(nonmet_adj, a, {b}, allmet, RMAX - 2)
                ring = (L + 2) if L is not None and L + 2 <= RMAX else 0
                pair = "".join(sorted((syms[a], syms[b])))
                out.append(("LML", ((M, cn, ring, pair), (M, cn, ring), (cn, ring), (ring,)),
                            coord_angle(P, a, m, b), (a, m, b)))
    heavy = [i for i in range(n) if not met[i] and syms[i] != "H"]
    hset = set(heavy)
    for y in heavy:
        nb = sorted(b for b in adj[y] if b in hset)
        Y = syms[y]
        for i, x in enumerate(nb):
            for z in nb[i + 1:]:
                L = _cod_path_len(adj, x, {z}, {y}, RMAX - 2)
                ring = (L + 2) if L is not None and L + 2 <= RMAX else 0
                xz = "".join(sorted((syms[x], syms[z])))
                out.append(("A", ((Y, nn[y], xz, ring), (Y, nn[y], ring), (Y, nn[y])),
                            coord_angle(P, x, y, z), (x, y, z)))
        for z in nb:
            if z <= y:
                continue
            # ring bond: a path y..z other than the direct edge (search without the edge)
            adj[y].discard(z)
            adj[z].discard(y)
            L = _cod_path_len(adj, y, {z}, set(), RMAX - 1)
            adj[y].add(z)
            adj[z].add(y)
            inr = 1 if L is not None else 0
            a, b = (y, z) if (syms[y], nn[y]) <= (syms[z], nn[z]) else (z, y)
            d = float(np.linalg.norm(P[y] - P[z]))
            out.append(("B", ((syms[a], nn[a], syms[b], nn[b], inr), (syms[a], nn[a], syms[b], nn[b]),
                              (syms[a], syms[b])), d, (a, b)))
            for x in sorted(b2 for b2 in adj[y] if b2 in hset and b2 != z):
                for w in sorted(b2 for b2 in adj[z] if b2 in hset and b2 != y):
                    if w == x:
                        continue
                    at = (x, y, z, w) if x < w else (w, z, y, x)
                    if coord_angle(P, x, y, z) > LINEAR_DEG or coord_angle(P, y, z, w) > LINEAR_DEG:
                        if ill_defined is not None:
                            ill_defined.append(at)
                        continue
                    out.append(("T", ((syms[a], nn[a], syms[b], nn[b], inr), (nn[a], nn[b], inr), (inr,)),
                                _cod_torsion(P, x, y, z, w), at))
    return out


# ------------------------------------------------------------------------------------------- table
#: How a table stores s (meta "s_format"): "uint16" = s in whole steps of 1/s_per_unit (the
#: default of cod_coord_build, 1/1000: about 2e4 times finer than the line); "float32" or no
#: field = s itself (tables written before the field existed, and licensee files built with
#: --float).
S_FORMATS = ("uint16", "float32", "float64")


def decode_s(raw, meta: Dict[str, Any]):
    """(array, divisor) of a table's s: the array as stored, ``s = array[i] / divisor`` (uint16 tables
    stay uint16 in memory, divisor s_per_unit; float tables divisor 1)."""
    fmt = meta.get("s_format", "float32")
    if fmt not in S_FORMATS:
        raise ValueError(f"unknown s_format {fmt!r}")
    if fmt == "uint16":
        per = float(meta["s_per_unit"])
        if not per > 0:
            raise ValueError("s_per_unit must be positive")
        return np.asarray(raw, np.uint16), per
    return np.asarray(raw), 1.0


def _is_gzip(path) -> bool:
    with open(path, "rb") as fh:
        return fh.read(2) == b"\x1f\x8b"


def read_cod_table_text(path) -> Dict[str, Any]:
    """The members of a gzipped text table (cod_coord_build, ``*.tsv.gz``): the ``# meta:`` header
    line, then key, N and the uint16 s of every bin centre per row."""
    import gzip
    meta = None
    keys, ns, nbs, bodies = [], [], [], []
    with gzip.open(path, "rt", encoding="utf-8") as fh:
        for ln in fh:
            if ln.startswith("#"):
                if ln.startswith("# meta: "):
                    meta = ln[len("# meta: "):].strip()
                continue
            k, n, body = ln.rstrip("\n").split("\t")
            keys.append(k)
            ns.append(int(n))
            bodies.append(body)
            nbs.append(body.count(" ") + 1)
    if meta is None:
        raise ValueError("text table without a '# meta:' line")
    s = (np.fromstring(" ".join(bodies), dtype=np.int64, sep=" ") if bodies else np.zeros(0, np.int64))
    if s.size and (s.min() < 0 or s.max() > np.iinfo(np.uint16).max):
        raise ValueError("text table value outside uint16")
    s = s.astype(np.uint16)
    nb = np.array(nbs, np.int32)
    off = np.concatenate([[0], np.cumsum(nb[:-1], dtype=np.int64)]) if len(nb) else np.zeros(0, np.int64)
    if int(nb.sum()) != s.size:
        raise ValueError("text table rows do not add up")
    return {"keys": np.array(keys), "n": np.array(ns, np.int64), "off": off.astype(np.int64), "nb": nb,
            "s": s, "meta": np.array(meta)}


class CodCoordTable:
    """One cod_coord_v1 table (gzipped text as shipped, or npz): the stored s per key at the bin
    centres.  A table of another spec raises :class:`CodTableSpecError`; a table without what the
    scorer needs (meta grid of every coordinate type, nmin_backoff, consistent arrays) raises
    ValueError.  A key the table lacks leaves its coordinate unjudged."""

    def __init__(self, path):
        z = read_cod_table_text(path) if _is_gzip(path) else np.load(path, allow_pickle=False)
        self.meta = json.loads(str(z["meta"]))
        if self.meta.get("spec") != TABLE_SPEC:
            raise CodTableSpecError(f"unknown table spec {self.meta.get('spec')!r} (expected {TABLE_SPEC})")
        grid = self.meta.get("grid") or {}
        missing = [t for t in COORD_TYPES if t not in grid]
        if missing or "nmin_backoff" not in self.meta:
            raise ValueError("table meta lacks " + ", ".join(missing + (["nmin_backoff"] if "nmin_backoff"
                                                                         not in self.meta else [])))
        self.grid = {t: tuple(g) for t, g in grid.items()}
        self.nmin = int(self.meta["nmin_backoff"])
        self.idx = {k: i for i, k in enumerate(z["keys"].tolist())}
        self.n, self.off, self.nb = z["n"], z["off"], z["nb"]
        self.s, self.s_div = decode_s(z["s"], self.meta)
        if len(self.n) != len(self.idx) or len(self.off) != len(self.idx) or len(self.nb) != len(self.idx):
            raise ValueError("table arrays do not match its keys")
        if len(self.nb) and int(np.max(np.asarray(self.off) + np.asarray(self.nb))) > len(self.s):
            raise ValueError("table rows point past its s values")

    def s_at(self, i: int) -> float:
        """s of stored value i."""
        return float(self.s[i]) / self.s_div

    def s_values(self, i: int, nb: int) -> np.ndarray:
        """s of stored values i .. i+nb-1 (float64)."""
        return np.asarray(self.s[i:i + nb], np.float64) / self.s_div

    def frame_result(self, path):
        return frame_result(path, self)

    def surprise(self, typ, keys, val):
        """(s, level) of one coordinate, or (None, -1) when no key level has N >= nmin."""
        lo, hi, st, _ = self.grid[typ]
        for lv, k in enumerate(keys):
            i = self.idx.get("|".join([typ, str(lv)] + [str(x) for x in k]))
            if i is None or self.n[i] < self.nmin:
                continue
            nb, o = int(self.nb[i]), int(self.off[i])
            u = (val - lo) / st - 0.5
            if u <= 0:
                return self.s_at(o), lv
            if u >= nb - 1:
                return self.s_at(o + nb - 1), lv
            j = int(math.floor(u))
            f = u - j
            return float((1.0 - f) * self.s_at(o + j) + f * self.s_at(o + j + 1)), lv
        return None, -1


def score_frame_detail(table, syms, P) -> Dict[str, Any]:
    """``{rows, unjudged, ill_defined}``: rows (typ, atoms, value, s, level) of every coordinate with
    a table entry, the number without one, the number of torsions left out over a linear fragment."""
    ill: List[tuple] = []
    rows, unjudged = [], 0
    for typ, keys, val, at in rx_coords(syms, np.asarray(P, float), ill_defined=ill):
        s, lv = table.surprise(typ, keys, val)
        if s is None:
            unjudged += 1
            continue
        rows.append((typ, tuple(int(a) for a in at), float(val), s, lv))
    return {"rows": rows, "unjudged": unjudged, "ill_defined": len(ill)}


def cod_score_rows(table, syms, P):
    """(rows, unjudged) -- :func:`score_frame_detail` without the ill-defined count."""
    rec = score_frame_detail(table, syms, P)
    return rec["rows"], rec["unjudged"]


score_frame = cod_score_rows   # the name the WEDDELL bench readers and their tests read


def read_cod_xyz(path):
    """(symbols, coordinates) of the first frame of an xyz file."""
    with open(path) as fh:
        lines = fh.read().splitlines()
    n = int(lines[0].split()[0])
    syms, P = [], []
    for ln in lines[2:2 + n]:
        t = ln.split()
        syms.append(t[0][0].upper() + t[0][1:].lower())
        P.append([float(x) for x in t[1:4]])
    return syms, np.array(P, float)


# ------------------------------------------------------------------------------- table resolution
_TABLE_CACHE: Dict[str, Optional[CodCoordTable]] = {}   # path -> table, or None: the load failed
_WARNED_NO_TABLE = False
_WARNED_BAD: set = set()


def shipped_table_path() -> str:
    """The COD table DELFIN ships (delfin/weddell/calibration, gzipped text)."""
    return os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "calibration",
                        TABLE_FILENAME)


def resolve_table() -> Dict[str, Optional[str]]:
    """``{path, source}`` of the table this process reads: the one resolver of the crystal-tables
    register (:func:`delfin.crystaltables.resolve_cod_coord`), so the provenance record names
    the table actually read.  First hit wins: the variable (``none``/``off``: no table), the
    crystal-tables folder (weddell/ area, then root; text before a licence holder's npz),
    ``WEDDELL_CALIBRATION_DIR``, the shipped COD table."""
    from delfin.crystaltables import resolve_cod_coord
    return resolve_cod_coord(os.environ)


def _resolve_table_path() -> Optional[str]:
    """The path of :func:`resolve_table` (None: no table)."""
    return resolve_table()["path"]


def _warn_no_table_once():
    """ONE warning per process: the COD table is missing (cannot judge)."""
    global _WARNED_NO_TABLE
    if not _WARNED_NO_TABLE:
        _WARNED_NO_TABLE = True
        logging.getLogger(__name__).warning(
            "cod_coord_likelihood: cannot judge -- no COD coordinate table found (set %s or place %s "
            "in the crystal-tables folder); no findings returned", TABLE_ENV_VAR, TABLE_FILENAME)


def get_table() -> Optional[CodCoordTable]:
    """CodCoordTable or None, cached per process and path.  A table of another spec raises
    :class:`CodTableSpecError`; a missing, unreadable or malformed file warns ONCE (loudly, with
    the reason) and is remembered as failed, so the next frame does not read it again: its frames
    are not judged (score None)."""
    path = _resolve_table_path()
    if not path:
        return None
    path = os.path.abspath(path)
    if path not in _TABLE_CACHE:
        try:
            _TABLE_CACHE[path] = CodCoordTable(path)
        except CodTableSpecError:
            raise
        except Exception as exc:                            # noqa: BLE001 - unreadable file: cannot judge
            _TABLE_CACHE[path] = None
            if path not in _WARNED_BAD:
                _WARNED_BAD.add(path)
                logging.getLogger(__name__).warning(
                    "cod_coord_likelihood: CANNOT JUDGE -- the COD coordinate table %s cannot be read "
                    "(%s: %s); every frame stays unjudged (cod_coord_score None)", path,
                    type(exc).__name__, exc)
    return _TABLE_CACHE[path]


def frame_result(path, table=None):
    """{n_coords, unjudged, max_s, coords_above_8, coords} for one xyz file (golden schema)."""
    syms, P = read_cod_xyz(path)
    if table is None:
        table = get_table()
        if table is None:
            _warn_no_table_once()
            return {"n_coords": 0, "unjudged": 0, "max_s": None, "coords_above_8": [], "coords": []}
    rows, unjudged = cod_score_rows(table, syms, P)
    return {"n_coords": len(rows), "unjudged": unjudged,
            "max_s": max((r[3] for r in rows), default=None),
            "coords_above_8": [[t, list(at), v, s, lv] for t, at, v, s, lv in rows if s > COD_SOFT_THRESHOLD],
            "coords": [{"type": t, "atoms": list(at), "value": v, "s": s, "level": lv}
                       for t, at, v, s, lv in rows]}


# ------------------------------------------------------------------------------- the frame score
def switch_on() -> bool:
    """Whether ``WEDDELL2_COD_LIKELIHOOD=1`` (read at call time)."""
    return os.environ.get(SWITCH, "0").strip() == "1"


def order_value(score: Any) -> float:
    """A verdict's ``cod_coord_score`` as a sort number for the two orders: lower first.

    None (cannot judge), a non-number or NaN counts as 0.0, within the line: a frame the
    likelihood did not read keeps its place, so without a table both orders are today's."""
    try:
        v = float(score)
    except (TypeError, ValueError):
        return 0.0
    return v if math.isfinite(v) else 0.0


def frame_score(syms: Sequence[str], P, table=None, threshold: Optional[float] = None,
                detail: Optional[Dict[str, Any]] = None) -> Optional[Dict[str, Any]]:
    """The score record of one frame, or None when it cannot be judged (no table, a NaN/inf coordinate).

    ``{score, n_beyond, max_s, n, unjudged, ill_defined, threshold, beyond}``: ``score`` is the
    excess surprise beyond the line (rounded to SCORE_DECIMALS; 0.0 when every coordinate lies
    within it), ``beyond`` the rows (typ, atoms, value, s, level) above the line.  *detail*: the
    frame's :func:`score_frame_detail` against the same table, when it was read already."""
    arr = np.asarray(P, float)
    if arr.ndim != 2 or not np.isfinite(arr).all():
        return None                                         # a NaN/inf coordinate: cannot judge
    tab = get_table() if table is None else table
    if tab is None:
        return None
    line = float(P999 if threshold is None else threshold)
    rec = score_frame_detail(tab, list(syms), arr) if detail is None else detail
    rows = rec["rows"]
    beyond = sorted((r for r in rows if r[3] > line), key=lambda r: (-r[3], r[0], r[2]))
    return {"score": round(math.fsum(r[3] - line for r in beyond), SCORE_DECIMALS),
            "n_beyond": len(beyond), "max_s": max((r[3] for r in rows), default=None),
            "n": len(rows), "unjudged": rec["unjudged"], "ill_defined": rec["ill_defined"],
            "threshold": line, "beyond": beyond}


_LAST: List[Any] = [None, None]          # (key, record) of the last frame scored in this process
_DETAIL: List[Any] = [None, None, None]  # (table, key, detail) of the last frame read in this process


def cached_frame_detail(table, syms, P) -> Dict[str, Any]:
    """:func:`score_frame_detail` of (syms, P) against *table*, read once per frame and table.

    The frame score and the fine order (``cod_fine``) read the same rows of the same frame: one
    :func:`rx_coords` per frame when both switches are on.  The rows are shared, never changed.
    The rows returned are always this frame's: the slot is read once into a local, so a second
    thread that fills the slot in between cannot hand over another frame's rows."""
    arr = np.ascontiguousarray(np.asarray(P, float))
    key = (tuple(syms), arr.shape, arr.tobytes())
    slot = tuple(_DETAIL)
    if slot[0] is table and slot[1] == key:
        return slot[2]
    rec = score_frame_detail(table, list(syms), arr)
    _DETAIL[:] = [table, key, rec]
    return rec


def _cached_frame_score(syms, P) -> Optional[Dict[str, Any]]:
    """frame_score of (syms, P), computed once per frame for the note adapter and the verdict field."""
    arr = np.ascontiguousarray(np.asarray(P, float))
    key = (tuple(syms), arr.tobytes())
    if _LAST[0] != key:
        _LAST[0], _LAST[1] = None, None
        if arr.ndim != 2 or not np.isfinite(arr).all():
            rec = None                                      # a NaN/inf coordinate: cannot judge
        else:
            tab = get_table()
            if tab is None and not _resolve_table_path():
                _warn_no_table_once()
            rec = None if tab is None else frame_score(syms, arr, tab,
                                                        detail=cached_frame_detail(tab, syms, arr))
        _LAST[0], _LAST[1] = key, rec
    return _LAST[1]


def verdict_score(syms, P) -> Optional[float]:
    """The ``cod_coord_score`` field of a verdict (None: cannot judge).  Only a table of another
    spec stops the verdict (:class:`CodTableSpecError`); anything else -- a NaN/inf coordinate,
    an unreadable table, a frame the coordinate code cannot read -- leaves the frame unjudged."""
    try:
        rec = _cached_frame_score(syms, P)
    except CodTableSpecError:
        raise
    except Exception:                                       # noqa: BLE001 - the score never stops a verdict
        return None
    return None if rec is None else rec["score"]


def adapt_cod_coord_unusual(syms, P, smiles=None):
    """GATED adapter: one ``cod_coord_unusual`` note per coordinate beyond the line (never n_hard)."""
    try:
        rec = _cached_frame_score(syms, P)
    except Exception:                                       # noqa: BLE001 - as every adapter
        return []
    if not rec:
        return []
    out = []
    for typ, at, val, s, lv in rec["beyond"]:
        names = "-".join(f"{syms[a]}{a}" for a in at)
        out.append({"type": "cod_coord_unusual", "where": names,
                    "detail": "%s coordinate %.4f is unusual against the COD statistic (s %.2f above "
                              "the p99.9 line %.2f, key level %d)" % (typ, val, s, rec["threshold"], lv),
                    "severity": 1.0, "atoms": list(at)})
    return out


#: The registry entry full_verdict appends when the switch is on.
REGISTRY_ENTRY = ("cod_coord_likelihood", adapt_cod_coord_unusual, "gated", "cod_coord_unusual",
                  "WEDDELL2: an internal coordinate (ML/LML/MDX/B/A/T) beyond the calibrated p99.9 line of "
                  "the COD statistic (spec cod_coord_v1); a note and a score, never n_hard. Switch "
                  "WEDDELL2_COD_LIKELIHOOD (default off)")

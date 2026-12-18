"""The crystal-frequency table of the ranking (R2): loader and order key.

R2 orders the frames of an ensemble by how often their arrangement occurs in
crystals of the same coordination pattern, then clean frames first, then the
emitted order (see :mod:`delfin.crystaltables.ranking_build` for the keys).
A pattern without a row gives every frame frequency 0, so the order of that
system is exactly the judge-only order R1 (clean first, then emitted order):
the fall-back is automatic and per system.

Which table is read (``delfin crystal-tables status`` shows it):

1. ``DELFIN_RANKING_TABLE`` when set;
2. ``<crystal-tables folder>/ranking/crystal_frequency.tsv`` when present;
3. the shipped COD table ``delfin/crystaltables/data/crystal_frequency_cod.tsv``.

Nothing in MANTA or WEDDELL reads this module; a selection stage that wants
the R2 order calls :func:`load_ranking_table` and :func:`order_key`.

Measured (dev2k, family-disjoint held-out n = 748, first frame = crystal
isomer; frozen WEDDELL labels): rxembed 44.9 % (R1) -> 55.4 % (COD table)
-> 61.7 % (the project's CSD table); MANTA2 + Molassembler 45.7 -> 56.0 ->
62.6 %. The COD table keeps about 60 % of the CSD gain; 29 % of the held-out
patterns have no COD row (CSD: 13 %).
"""
from __future__ import annotations

import os
import threading
from dataclasses import dataclass, field
from typing import Dict, Mapping, MutableMapping, Optional, Tuple

from delfin.crystaltables import SLOTS, resolve_table, table_marker

__all__ = ["RankingTable", "RANKING_SLOT", "ranking_table_path", "load_ranking_table", "order_key"]

RANKING_SLOT = next(s for s in SLOTS if s.area == "ranking")
_LOCK = threading.Lock()
_CACHE: Dict[Tuple[str, int, int], "RankingTable"] = {}


@dataclass
class RankingTable:
    """pattern -> {arrangement: number of crystals}, with where it came from."""

    rows: Dict[str, Dict[str, int]] = field(default_factory=dict)
    path: Optional[str] = None
    origin: str = "none"                 # folder | env | shipped | none | explicit
    source: Optional[str] = None         # the table's '# source:' marker
    key_version: Optional[str] = None

    def frequency(self, pattern: str, arrangement: Optional[str]) -> int:
        """Crystals of ``pattern`` with ``arrangement``; 0 when either is unknown."""
        if not arrangement:
            return 0
        return int(self.rows.get(pattern, {}).get(arrangement, 0))

    def support(self, pattern: str) -> int:
        """Crystals of ``pattern`` in the table (0 = no row: the order falls back to R1)."""
        return int(sum(self.rows.get(pattern, {}).values()))

    def arrangements(self, pattern: str) -> Mapping[str, int]:
        return dict(self.rows.get(pattern, {}))

    def __len__(self) -> int:
        return len(self.rows)


def ranking_table_path(environ: Optional[MutableMapping[str, str]] = None) -> Tuple[Optional[str], str]:
    """``(path, origin)`` of the table a run reads now (origin: folder, env, shipped or none)."""
    r = resolve_table(RANKING_SLOT, environ)
    return r["path"], str(r["source"])


def _read_ranking_tsv(path: str) -> Tuple[Dict[str, Dict[str, int]], Optional[str]]:
    rows: Dict[str, Dict[str, int]] = {}
    key_version = None
    with open(path, encoding="utf-8") as fh:
        for ln in fh:
            if ln.startswith("#"):
                if ln.lower().startswith("# key_version:"):
                    key_version = ln.split(":", 1)[1].strip()
                continue
            p = ln.rstrip("\n").split("\t")
            if len(p) < 3:
                continue
            try:
                n = int(p[2])
            except ValueError:
                continue
            d = rows.setdefault(p[0], {})
            d[p[1]] = d.get(p[1], 0) + n
    return rows, key_version


def load_ranking_table(path: Optional[str] = None,
                       environ: Optional[MutableMapping[str, str]] = None) -> RankingTable:
    """The crystal-frequency table (cached per file); an empty table when none is found.

    ``path`` given: that file. Otherwise ``DELFIN_RANKING_TABLE``, then the
    crystal-tables folder, then the shipped COD table.
    """
    origin = "explicit"
    if path is None:
        path, origin = ranking_table_path(environ)
    if not path or not os.path.isfile(path):
        return RankingTable(path=path, origin="none" if not path else origin)
    st = os.stat(path)
    key = (os.path.abspath(path), st.st_mtime_ns, st.st_size)
    with _LOCK:
        hit = _CACHE.get(key)
    if hit is not None:
        return RankingTable(rows=hit.rows, path=path, origin=origin, source=hit.source,
                            key_version=hit.key_version)
    rows, kv = _read_ranking_tsv(path)
    tab = RankingTable(rows=rows, path=path, origin=origin, source=table_marker(path), key_version=kv)
    with _LOCK:
        _CACHE[key] = tab
    return tab


def order_key(table: RankingTable, pattern: str, arrangement: Optional[str], clean: bool,
              index: int) -> Tuple[int, int, int]:
    """The R2 sort key of one frame: (-crystal frequency, not clean, emitted index).

    Sorting the frames of one system by this key gives the R2 order; with an
    empty table (or a pattern without a row) it is the R1 order.
    """
    return (-table.frequency(pattern, arrangement), 0 if clean else 1, int(index))

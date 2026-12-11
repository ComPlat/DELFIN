#!/usr/bin/env python3
"""metric_cod_fragment_lookup.py v3 — hierarchical Mogul-style fragment lookup
(User 2026-05-28: 'different fragment sizes — direct neighbours, then
direct+further neighbours — hybridisation and bond state of the fragment and
of the neighbouring atoms … the comparison matches the same topological pattern').

Cascading match against the v3 index (which stores records under their FULL
L2 key = central atom + direct nbrs with bond-state+hyb + 2nd-sphere with
bond-state+hyb):

  L2 (most specific) — direct nbrs (elem, BO, n_H, hyb) + 2nd-sphere (elem, BO, hyb)
  L1 (medium)        — drop the 2nd-sphere component, pool all L2 records with
                        same (central, hyb, direct-nbr-descriptors)
  L0 (most generic)  — pool all atoms with same (elem, hyb), regardless of nbrs

The detector tries L2; if <MIN_MATCHES, falls back to L1; if still <MIN_MATCHES,
falls back to L0.  Reports the LEVEL used so the autonomous aggregator can group
defects by topological specificity.

Per-atom continuous severity score = sum |obs - median| / MAD across all flagged
channels (bonds + angles + improper).  Localised + ready for autonomous
defect-class aggregation.

Source-agnostic: the index file is configured through ``WEDDELL_FRAGMENT_INDEX``
(``delfin.weddell._config.fragment_index()``; legacy alias ``COD_FRAGMENT_INDEX``).  The
index is not shipped: with no index configured the metric is OFF and reports
nothing.
"""
from typing import List, Dict, Sequence, Optional, Tuple
import os
import sys
import json
import math
import numpy as np

import delfin.manta._bond_decollapse as bd  # noqa: E402
from delfin.weddell import _config

# Fragment-geometry index built from an open corpus (JSON); None = feature off.
INDEX_PATH = os.environ.get("COD_FRAGMENT_INDEX") or _config.fragment_index()
# 2026-06-09 dual-source: optional second fragment index built from the user's own
# crystal corpus (~5× richer for TM).  Not shipped; None = absent.
# Set CRYSTAL_FRAGMENT_INDEX="" or FRAGMENT_INDEX_MODE=cod to disable
CCDC_INDEX_PATH = os.environ.get("CRYSTAL_FRAGMENT_INDEX") or None
FRAGMENT_INDEX_MODE = os.environ.get("FRAGMENT_INDEX_MODE", "cod")  # cod|ccdc|dual|dual_sqlite
MIN_MATCHES = 15

# --------------------------------------------------------------------------
# SQLite paths for the dual_sqlite mode (on-demand, no full RAM load).
# ``WEDDELL_FRAGMENT_SQLITE`` (legacy alias ``COD_FRAGMENT_SQLITE``) names the
# open-corpus database, ``CRYSTAL_FRAGMENT_SQLITE`` the optional crystal-corpus
# one; None = not configured (the dual_sqlite mode is then off).
# --------------------------------------------------------------------------
COD_SQLITE_PATH = (os.environ.get("COD_FRAGMENT_SQLITE")
                   or os.environ.get("WEDDELL_FRAGMENT_SQLITE") or None)
CCDC_SQLITE_PATH = os.environ.get("CRYSTAL_FRAGMENT_SQLITE") or None

# Module-level SQLite connection handles (opened once per process in dual_sqlite mode)
_SQLITE_COD_CON = None
_SQLITE_CCDC_CON = None

# Per-process caches for L1 and L0 (avoid repeated deserialization of large blobs)
_SQLITE_L1_CACHE: Dict[str, list] = {}
_SQLITE_L1_MAX_RECORDS = 15_000   # cap per key — sufficient for stable MAD statistics
BOND_DELTA_MAD = 5.0
ANGLE_DELTA_MAD = 5.0
IMPROPER_DELTA_DEG = 20.0
BOND_DELTA_CAP_ANG = 0.12
ANGLE_DELTA_CAP_DEG = 20.0
MAX_NBRS_FOR_KEY = 5
MAX_SECOND_SPHERE = 12


def _classify_bond_order(d, elem_a, elem_b):
    from delfin.manta.polyhedra import COV
    def _r(s):
        return COV.get(s, bd._COV.get(s, 0.9))
    ratio = d / max(_r(elem_a) + _r(elem_b), 1e-3)
    if ratio > 1.30:
        return 0
    if ratio < 0.82:
        return 3
    if ratio < 0.90:
        return 2
    if ratio < 0.97:
        return 4
    return 1


def _hybridization(elem, n_heavy_nbrs, avg_nbr_angle_deg):
    if n_heavy_nbrs >= 4:
        return "sp3"
    if n_heavy_nbrs == 3:
        return "sp2" if avg_nbr_angle_deg > 115 else "sp3"
    if n_heavy_nbrs == 2:
        if avg_nbr_angle_deg > 165:
            return "sp"
        if avg_nbr_angle_deg > 115:
            return "sp2"
        return "sp3"
    if n_heavy_nbrs == 1:
        return "sp3"
    return "sp3"


def _signed_dihedral(p0, p1, p2, p3):
    b1 = p1 - p0; b2 = p2 - p1; b3 = p3 - p2
    n1 = np.cross(b1, b2); n2 = np.cross(b2, b3)
    m1 = np.cross(n1, b2 / max(np.linalg.norm(b2), 1e-9))
    x = float(np.dot(n1, n2)); y = float(np.dot(m1, n2))
    return float(math.degrees(math.atan2(y, x)))


_INDEX_CACHE: Optional[Dict[str, List]] = None
_L1_CACHE: Dict[str, list] = {}
_L0_CACHE: Dict[str, list] = {}
_PARSED_KEYS_CACHE: Optional[list] = None

# --------------------------------------------------------------------------
# dual_sqlite mode: on-demand lookup helpers — NO full-RAM load
# Per-process in-memory caches for L0 (rare fallback but large blobs):
_SQLITE_L0_CACHE: Dict[str, list] = {}

# Precomputed statistics cache: key → (bonds_arr, angles_arr, improper_arr)
# Used by the dual_sqlite path to avoid re-extracting arrays from records.
_SQLITE_STATS_CACHE: Dict[str, tuple] = {}
# --------------------------------------------------------------------------

def _open_sqlite_connections():
    """Open both SQLite DBs read-only ONCE per process (dual_sqlite mode).

    Connections are opened LAZILY on first use — this function is safe to call
    from both parent and forked child processes.  Each process (worker) gets its
    own connection; no cross-process sharing.
    """
    global _SQLITE_COD_CON, _SQLITE_CCDC_CON
    import sqlite3 as _sqlite3
    if _SQLITE_COD_CON is None:
        uri = f"file:{COD_SQLITE_PATH}?mode=ro"
        con = _sqlite3.connect(uri, uri=True, check_same_thread=False)
        con.execute("PRAGMA journal_mode = WAL")
        con.execute("PRAGMA mmap_size = 2147483648")   # 2 GB mmap
        con.execute("PRAGMA cache_size = 4096")         # 4096 pages in cache
        con.execute("PRAGMA query_only = ON")
        _SQLITE_COD_CON = con
    if _SQLITE_CCDC_CON is None:
        uri = f"file:{CCDC_SQLITE_PATH}?mode=ro"
        con = _sqlite3.connect(uri, uri=True, check_same_thread=False)
        con.execute("PRAGMA journal_mode = WAL")
        con.execute("PRAGMA mmap_size = 2147483648")
        con.execute("PRAGMA cache_size = 4096")
        con.execute("PRAGMA query_only = ON")
        _SQLITE_CCDC_CON = con


def _sqlite_lookup_key(key_str: str) -> List:
    """Fetch and merge COD+CCDC records for one L2 key from SQLite (dual_sqlite mode).
    Returns merged list. Does NOT load the whole DB into RAM.
    Also pre-populates _SQLITE_STATS_CACHE for the key."""
    if key_str in _SQLITE_L1_CACHE:
        return _SQLITE_L1_CACHE[key_str]   # reuse if already fetched as L2→L1 fallback
    _open_sqlite_connections()
    records: List = []
    row = _SQLITE_COD_CON.execute(
        "SELECT val FROM frag WHERE key=?", (key_str,)).fetchone()
    if row:
        try:
            records = json.loads(row[0])
        except Exception:
            pass
    row2 = _SQLITE_CCDC_CON.execute(
        "SELECT val FROM frag WHERE key=?", (key_str,)).fetchone()
    if row2:
        try:
            records = records + json.loads(row2[0])
        except Exception:
            pass
    # Cache both the records and pre-computed stats arrays
    _SQLITE_L1_CACHE[key_str] = records
    _SQLITE_STATS_CACHE[key_str] = _extract_stats_arrays(records)
    return records


def _extract_stats_arrays(pool: List) -> tuple:
    """Pre-extract bonds/angles/impropers flat arrays from a record pool.
    Returns (bonds_list, angles_list, impropers_list).
    Stored in _SQLITE_STATS_CACHE for O(1) re-use.
    """
    bonds = []
    angles = []
    impropers = []
    for r in pool:
        bonds.extend(r.get("bonds") or [])
        angles.extend(r.get("angles") or [])
        imp = r.get("improper")
        if imp is not None:
            impropers.append(abs(imp))
    return bonds, angles, impropers


def _sqlite_l1_pool(l1_prefix) -> List:
    """Fetch pre-aggregated L1 pool from frag_l1 table (O(1) PK lookup).

    l1_prefix = [elem, hyb, nbr_desc] — same 3-element list used by in-memory L1.
    The frag_l1 table was pre-built by build_fragment_sqlite.py and already
    contains the merged records for all L2 keys that share this L1 prefix.

    Results are cached per-process (_SQLITE_L1_CACHE) to avoid repeated
    deserialization of large blobs (some L1 vals can be 13+ MB = 154k records).
    Records are capped at _SQLITE_L1_MAX_RECORDS for memory safety.
    """
    _open_sqlite_connections()
    l1_key = json.dumps(l1_prefix, separators=(",", ":"))
    if l1_key in _SQLITE_L1_CACHE:
        return _SQLITE_L1_CACHE[l1_key]
    pool: List = []
    for con in (_SQLITE_COD_CON, _SQLITE_CCDC_CON):
        if len(pool) >= _SQLITE_L1_MAX_RECORDS:
            break
        row = con.execute("SELECT val FROM frag_l1 WHERE key=?", (l1_key,)).fetchone()
        if row:
            try:
                recs = json.loads(row[0])
                remaining = _SQLITE_L1_MAX_RECORDS - len(pool)
                if len(recs) > remaining:
                    import random as _r
                    _r.seed(42)
                    pool.extend(_r.sample(recs, remaining))
                else:
                    pool.extend(recs)
            except Exception:
                pass
    _SQLITE_L1_CACHE[l1_key] = pool
    # Pre-compute stats arrays for fast repeated use
    _SQLITE_STATS_CACHE[l1_key] = _extract_stats_arrays(pool)
    return pool


_SQLITE_L0_MAX_RECORDS = 50_000   # cap L0 records per key to keep RAM sane

def _sqlite_l0_pool(elem: str, hyb: str) -> List:
    """Fetch pre-aggregated L0 pool from frag_l0 table (O(1) PK lookup).

    Results are cached in _SQLITE_L0_CACHE (per-process) because L0 vals
    can be large (up to 173 MB for C|sp2) and L0 is only ~59-88 unique keys.
    Records are capped at _SQLITE_L0_MAX_RECORDS to keep memory manageable
    (capped at 50k → sufficient for stable statistics, ~100-500 MB vs 6 GB).
    """
    _open_sqlite_connections()
    l0_key = f"{elem}|{hyb}"
    if l0_key in _SQLITE_L0_CACHE:
        return _SQLITE_L0_CACHE[l0_key]
    pool: List = []
    for con in (_SQLITE_COD_CON, _SQLITE_CCDC_CON):
        row = con.execute("SELECT val FROM frag_l0 WHERE key=?", (l0_key,)).fetchone()
        if row:
            try:
                recs = json.loads(row[0])
                # Subsample if enormous (keeps per-process RAM bounded)
                if len(recs) + len(pool) > _SQLITE_L0_MAX_RECORDS:
                    import random as _r
                    _r.seed(42)
                    remaining = _SQLITE_L0_MAX_RECORDS - len(pool)
                    if remaining > 0:
                        pool.extend(_r.sample(recs, min(remaining, len(recs))))
                    break  # already at cap
                else:
                    pool.extend(recs)
            except Exception:
                pass
    _SQLITE_L0_CACHE[l0_key] = pool
    # Pre-compute stats arrays
    _SQLITE_STATS_CACHE[l0_key] = _extract_stats_arrays(pool)
    return pool


def _load_index():
    global _INDEX_CACHE, _PARSED_KEYS_CACHE
    # dual_sqlite mode: do NOT load anything into RAM.
    # Connections are opened LAZILY per-process (safe after fork) by
    # _open_sqlite_connections(), which is called on first actual lookup.
    # Return an empty sentinel dict so callers that inspect len(idx) still work.
    if FRAGMENT_INDEX_MODE == "dual_sqlite":
        if _INDEX_CACHE is None:
            _INDEX_CACHE = {}  # sentinel — never populated in this mode
            _PARSED_KEYS_CACHE = []
            # Do NOT call _open_sqlite_connections() here — connections must be
            # opened per worker process (post-fork), not in the parent.
        return _INDEX_CACHE

    if _INDEX_CACHE is None:
        cod_idx = {}
        ccdc_idx = {}
        if FRAGMENT_INDEX_MODE in ("cod", "dual"):
            try:
                cod_idx = json.load(open(INDEX_PATH))
            except Exception:
                cod_idx = {}
        if FRAGMENT_INDEX_MODE in ("ccdc", "dual"):
            try:
                ccdc_idx = json.load(open(CCDC_INDEX_PATH))
            except Exception:
                ccdc_idx = {}
        # Merge: for each L2 key, concatenate records from both sources.
        # More records → tighter statistics. CCDC entries tagged so callers
        # can prefer TM-specific evidence where available.
        if FRAGMENT_INDEX_MODE == "cod":
            _INDEX_CACHE = cod_idx
        elif FRAGMENT_INDEX_MODE == "ccdc":
            _INDEX_CACHE = ccdc_idx
        else:  # dual
            _INDEX_CACHE = dict(cod_idx)
            for k, recs in ccdc_idx.items():
                if k in _INDEX_CACHE:
                    _INDEX_CACHE[k] = _INDEX_CACHE[k] + recs
                else:
                    _INDEX_CACHE[k] = recs
        # pre-parse all keys once (used by L1/L0 pool builders)
        _PARSED_KEYS_CACHE = []
        for k in _INDEX_CACHE:
            try:
                kk = json.loads(k)
                _PARSED_KEYS_CACHE.append((k, kk))
            except Exception:
                pass
    return _INDEX_CACHE


def _l1_pool(idx, l1_prefix):
    """Aggregate all records with the same (central, hyb, nbr_desc) prefix."""
    key = json.dumps(l1_prefix, separators=(",", ":"))
    if key in _L1_CACHE:
        return _L1_CACHE[key]
    target = (l1_prefix[0], l1_prefix[1],
              tuple(tuple(d) for d in l1_prefix[2]))
    pool = []
    for k, kk in (_PARSED_KEYS_CACHE or []):
        try:
            if (kk[0], kk[1], tuple(tuple(d) for d in kk[2])) == target:
                pool.extend(idx[k])
        except Exception:
            pass
    _L1_CACHE[key] = pool
    return pool


def _l0_pool(idx, elem, hyb):
    """Aggregate all records with same (elem, hyb)."""
    key = f"{elem}|{hyb}"
    if key in _L0_CACHE:
        return _L0_CACHE[key]
    pool = []
    for k, kk in (_PARSED_KEYS_CACHE or []):
        try:
            if kk[0] == elem and kk[1] == hyb:
                pool.extend(idx[k])
        except Exception:
            pass
    _L0_CACHE[key] = pool
    return pool


def _mad(arr):
    a = np.asarray(arr, float)
    m = float(np.median(a))
    return float(np.median(np.abs(a - m))), m


def _atom_hyb(syms, P, adj, a):
    nbrs = adj.get(a, [])
    if not nbrs:
        return 0, 109.5, "sp3"
    angles = []
    for i in range(len(nbrs)):
        for j in range(i + 1, len(nbrs)):
            v1 = P[nbrs[i][0]] - P[a]; v2 = P[nbrs[j][0]] - P[a]
            n1, n2 = np.linalg.norm(v1), np.linalg.norm(v2)
            if n1 < 1e-6 or n2 < 1e-6:
                continue
            cosv = float(np.clip(np.dot(v1, v2) / (n1 * n2), -1.0, 1.0))
            angles.append(math.degrees(math.acos(cosv)))
    avg = sum(angles) / len(angles) if angles else 109.5
    return len(nbrs), avg, _hybridization(syms[a], len(nbrs), avg)


def cod_fragment_lookup_violations(syms: Sequence[str], P) -> List[Dict]:
    P = np.asarray(P, dtype=float)
    n = len(syms)
    if n < 3:
        return []
    _use_sqlite = (FRAGMENT_INDEX_MODE == "dual_sqlite")
    if _use_sqlite:
        if not COD_SQLITE_PATH or not CCDC_SQLITE_PATH:
            return []  # no SQLite index configured -> the metric is off
        _load_index()  # sets up sentinel; SQLite connections opened lazily on first lookup
        idx = {}       # not used for lookups in this mode (on-demand via _sqlite_*)
    else:
        idx = _load_index()
        if not idx:
            return []
    from delfin.manta.polyhedra import COV
    def _r(s):
        return COV.get(s, bd._COV.get(s, 0.9))
    adj = {i: [] for i in range(n) if syms[i] != "H" and not bd._is_metal(syms[i])}
    for a in adj:
        for b in adj:
            if a < b:
                d = float(np.linalg.norm(P[a] - P[b]))
                if d < 1.30 * (_r(syms[a]) + _r(syms[b])):
                    adj[a].append((b, d)); adj[b].append((a, d))
    from collections import defaultdict
    h_count = defaultdict(int)
    for h in range(n):
        if syms[h] != "H":
            continue
        best = (1e9, -1)
        for k in range(n):
            if k == h or syms[k] == "H" or bd._is_metal(syms[k]):
                continue
            d = float(np.linalg.norm(P[h] - P[k]))
            if d < best[0]:
                best = (d, k)
        if best[1] >= 0 and best[0] < 1.30 * (_r("H") + _r(syms[best[1]])):
            h_count[best[1]] += 1
    # cache every heavy's hyb (needed for nbr-hyb and 2nd-sphere)
    hyb_cache = {}
    for a in adj:
        _, _, hy = _atom_hyb(syms, P, adj, a)
        hyb_cache[a] = hy

    recs: List[Dict] = []
    for a in adj:
        nbrs = adj[a][:MAX_NBRS_FOR_KEY * 2]
        if not nbrs:
            continue
        nbr_full = [(syms[b], _classify_bond_order(d, syms[a], syms[b]),
                     int(h_count.get(b, 0)), hyb_cache.get(b, "sp3"),
                     float(d), int(b))
                    for b, d in nbrs]
        nbr_full.sort(key=lambda t: (t[0], t[1], t[2], t[3]))
        nbr_full = nbr_full[:MAX_NBRS_FOR_KEY]
        my_bonds = [t[4] for t in nbr_full]
        # 2026-05-31 autonomous-blindspot fix: skip angle pairs whose two
        # neighbours are themselves bonded -- those triples form a 3-membered
        # ring (cyclopropane / cuban / bicyclic / 3-spiro carbocycle) where the
        # ~60 degree angle is geometrically forced and NOT a defect. The
        # generic L1 COD median is 109.88 degrees because the L1 fingerprint
        # does not encode ring-size context. Skipping the angle channel for
        # these pairs removes a ~41 % severity blindspot (697k of 1.7M total
        # on fb1ae9a sample 500), giving a cleaner ranking of TRUE defects.
        # Universal: pure geometric bonded-neighbour test, no SMILES, no
        # element-specific rules.
        nbr_bonded_set = set(adj.get(a, []))
        # adj[a] holds (b, d) tuples; convert to atom-index set
        nbr_atom_set = {b for (b, _) in adj.get(a, [])}
        # Bonded pairs of nbrs: (i, j) such that nbr_full[i] and nbr_full[j]
        # are bonded to each other -> 3-ring at atom a.
        in_3ring_pair = set()
        for i in range(len(nbr_full)):
            bi = nbr_full[i][5]
            bi_nbrs = {b for (b, _) in adj.get(bi, [])}
            for j in range(i + 1, len(nbr_full)):
                bj = nbr_full[j][5]
                if bj in bi_nbrs:
                    in_3ring_pair.add((i, j))
        angles = []
        angles_in_3ring = []  # flags per angle in 'angles'
        for i in range(len(nbr_full)):
            for j in range(i + 1, len(nbr_full)):
                v1 = P[nbr_full[i][5]] - P[a]; v2 = P[nbr_full[j][5]] - P[a]
                n1, n2 = np.linalg.norm(v1), np.linalg.norm(v2)
                if n1 < 1e-6 or n2 < 1e-6:
                    continue
                cosv = float(np.clip(np.dot(v1, v2) / (n1 * n2), -1.0, 1.0))
                angles.append(float(math.degrees(math.acos(cosv))))
                angles_in_3ring.append((i, j) in in_3ring_pair)
        avg_ang = sum(angles) / len(angles) if angles else 109.5
        hyb = _hybridization(syms[a], len(nbr_full), avg_ang)
        my_improper = None
        if len(nbr_full) >= 3:
            try:
                my_improper = _signed_dihedral(
                    P[nbr_full[0][5]], P[a], P[nbr_full[1][5]], P[nbr_full[2][5]])
            except Exception:
                my_improper = None
        nbr_desc = [[t[0], t[1], t[2], t[3]] for t in nbr_full]
        second = []
        seen = {a} | {t[5] for t in nbr_full}
        for t in nbr_full:
            b = t[5]
            for c, d_nc in adj.get(b, []):
                if c in seen:
                    continue
                bo = _classify_bond_order(d_nc, syms[b], syms[c])
                second.append((syms[c], bo, hyb_cache.get(c, "sp3")))
        second.sort()
        second_capped = second[:MAX_SECOND_SPHERE]
        # cascading lookup
        l2 = [syms[a], hyb, [list(d) for d in nbr_desc],
              [list(s2) for s2 in second_capped]]
        l2_str = json.dumps(l2, separators=(",", ":"))
        if _use_sqlite:
            # dual_sqlite: on-demand fetch — no RAM-resident index
            cod = _sqlite_lookup_key(l2_str)
            level = "L2"
            if len(cod) < MIN_MATCHES:
                l1_prefix = [syms[a], hyb, [list(d) for d in nbr_desc]]
                cod = _sqlite_l1_pool(l1_prefix); level = "L1"
            if len(cod) < MIN_MATCHES:
                cod = _sqlite_l0_pool(syms[a], hyb); level = "L0"
        else:
            cod = idx.get(l2_str, [])
            level = "L2"
            if len(cod) < MIN_MATCHES:
                l1_prefix = [syms[a], hyb, [list(d) for d in nbr_desc]]
                cod = _l1_pool(idx, l1_prefix); level = "L1"
            if len(cod) < MIN_MATCHES:
                cod = _l0_pool(idx, syms[a], hyb); level = "L0"
        if len(cod) < MIN_MATCHES:
            continue
        n_pos = min(len(my_bonds), MAX_NBRS_FOR_KEY)
        atom_severity = 0.0; atom_anomalies = []
        # bonds: only position-aware at L2 (records have aligned bond positions);
        # at L1/L0 fall back to pooled-bonds-all-positions because records have
        # different sort-orders per L2 key
        if level == "L2":
            for pi in range(n_pos):
                cod_pos = [r.get("bonds", [None]*n_pos)[pi]
                           for r in cod if r.get("bonds") and len(r["bonds"]) > pi]
                cod_pos = [v for v in cod_pos if v is not None]
                if len(cod_pos) < MIN_MATCHES:
                    continue
                mad_b, med_b = _mad(cod_pos)
                mad_b = max(mad_b, 0.01)
                obs = float(my_bonds[pi])
                if (abs(obs - med_b) > BOND_DELTA_MAD * mad_b
                        and abs(obs - med_b) > BOND_DELTA_CAP_ANG):
                    sev = abs(obs - med_b) / mad_b
                    atom_severity += sev
                    atom_anomalies.append({"channel": "bond", "pos": pi,
                                           "obs": round(obs, 3),
                                           "median": round(med_b, 3),
                                           "mad": round(mad_b, 4),
                                           "sev_mad": round(sev, 1),
                                           "level": level})
        else:
            # pooled bonds (L1/L0) — use pre-computed stats arrays if available
            _cache_key = (l2_str if level == "L2" else
                          json.dumps(l1_prefix if level == "L1" else None,
                                     separators=(",", ":")))
            if _use_sqlite and _cache_key in _SQLITE_STATS_CACHE:
                cod_bonds_pool, _cod_angles_prefetch, _ = _SQLITE_STATS_CACHE[_cache_key]
            else:
                cod_bonds_pool = []
                for r in cod:
                    cod_bonds_pool.extend(r.get("bonds", []))
                _cod_angles_prefetch = None
            if len(cod_bonds_pool) >= MIN_MATCHES:
                mad_b, med_b = _mad(cod_bonds_pool)
                mad_b = max(mad_b, 0.01)
                for d in my_bonds:
                    if (abs(d - med_b) > BOND_DELTA_MAD * mad_b
                            and abs(d - med_b) > BOND_DELTA_CAP_ANG):
                        sev = abs(d - med_b) / mad_b
                        atom_severity += sev
                        atom_anomalies.append({"channel": "bond_pooled",
                                               "obs": round(float(d), 3),
                                               "median": round(med_b, 3),
                                               "mad": round(mad_b, 4),
                                               "sev_mad": round(sev, 1),
                                               "level": level})
        # angles (always pooled). Skip pairs in a 3-ring (cyclopropane-class).
        # Use pre-fetched array if available (avoids repeated record iteration).
        if _use_sqlite and level in ("L1", "L0"):
            # Determine cache key for angles
            _akey = (json.dumps(l1_prefix, separators=(",", ":"))
                     if level == "L1" else f"{syms[a]}|{hyb}")
            if _akey in _SQLITE_STATS_CACHE:
                cod_angles_all = _SQLITE_STATS_CACHE[_akey][1]  # index 1 = angles
            else:
                cod_angles_all = []
                for r in cod:
                    cod_angles_all.extend(r.get("angles", []))
        else:
            cod_angles_all = []
            for r in cod:
                cod_angles_all.extend(r.get("angles", []))
        if len(cod_angles_all) >= MIN_MATCHES and angles:
            mad_a, med_a = _mad(cod_angles_all)
            mad_a = max(mad_a, 1.0)
            for ang, is_3ring in zip(angles, angles_in_3ring):
                if is_3ring:
                    continue                  # autonomous-blindspot fix
                if (abs(ang - med_a) > ANGLE_DELTA_MAD * mad_a
                        and abs(ang - med_a) > ANGLE_DELTA_CAP_DEG):
                    sev = abs(ang - med_a) / mad_a
                    atom_severity += sev
                    atom_anomalies.append({"channel": "angle",
                                           "obs": round(ang, 2),
                                           "median": round(med_a, 2),
                                           "mad": round(mad_a, 2),
                                           "sev_mad": round(sev, 1),
                                           "level": level})
        # improper (planarity)
        if my_improper is not None:
            cod_imp = [r.get("improper") for r in cod if r.get("improper") is not None]
            if len(cod_imp) >= MIN_MATCHES:
                cod_abs = [abs(v) for v in cod_imp]
                mad_i, med_i = _mad(cod_abs)
                mad_i = max(mad_i, 1.0)
                my_abs = abs(my_improper)
                if abs(my_abs - med_i) > max(IMPROPER_DELTA_DEG, BOND_DELTA_MAD * mad_i):
                    sev = abs(my_abs - med_i) / mad_i
                    atom_severity += sev
                    atom_anomalies.append({"channel": "improper",
                                           "obs": round(my_improper, 2),
                                           "median_abs": round(med_i, 2),
                                           "mad": round(mad_i, 2),
                                           "sev_mad": round(sev, 1),
                                           "level": level})
        if atom_anomalies:
            recs.append({"atom": int(a), "sym": syms[a], "hyb": hyb,
                         "l1_key": json.dumps(
                             [syms[a], hyb, [list(d) for d in nbr_desc]],
                             separators=(",", ":")),
                         "level": level,
                         "severity": round(atom_severity, 1),
                         "anomalies": atom_anomalies,
                         "n_cod_matches": len(cod),
                         "verdict": "FLAG"})
    return recs


if __name__ == "__main__":
    syms = ["C", "C", "H", "H", "H", "H", "H", "H"]
    P = np.array([[0, 0, 0], [1.54, 0, 0],
                  [-0.5, 0.9, 0], [-0.5, -0.9, 0], [-0.5, 0, 0.9],
                  [2.04, 0.9, 0], [2.04, -0.9, 0], [2.04, 0, 0.9]])
    v = cod_fragment_lookup_violations(syms, P)
    print(f"ethane: {len(v)} violations (expect 0)")

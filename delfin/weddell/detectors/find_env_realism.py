#!/usr/bin/env python3
"""find_env_realism.py -- TWO REFERENCE-FREE axes on the LEARNED CSD PRIOR (no crystal needed).

WHY (measured on the 2026-07-29 atom-specific bond-length survey of the private corpus):
  30.6 % of our systems have NO crystal reference at all, and there every crystal-ANCHORED axis
  (org_bond, ml_len, coord_angle, torsion, arrangement, conj_planar ...) is blind by construction.
  Two things were then never asked:

  AXIS A -- "does this local environment exist in chemistry at all?"   (env_unseen_*)
      4.42 % of OUR bonds sit in a local environment for which the whole CSD holds < 200
      counterparts (crystals: 0.83 %, factor 5.3).  NO eye axis asked this.  It is not a length or
      an angle deviation -- it is the statement that the CONSTRUCTION LEFT THE KNOWN CHEMICAL SPACE.
      Operationally: the two-sided atom signature of the bond finds no populated CSD bin at any
      specificity level 0..5 and falls through to the bare element pair (level 6) or to nothing.

  AXIS B -- "is this bond length inside the band its own environment has in the CSD?"  (sigband_*)
      7.95 % of our frame-0 heavy-atom bonds sit outside the CSD p0.1..p99.9 band of their OWN
      signature bin; held-out crystals: 0.283 % (factor 28).  Only 23.2 % of our systems are FULLY
      in band (crystals 93.4 %).  67.5 % of the systems the eye calls perfectly clean
      (broken_frac == 0) carry at least one such bond.  org_bond is silent on 37.9 % of them,
      ml_len on 83.7 %.  This is the REFERENCE-FREE branch: the learned band IS the ground truth,
      no crystal is consulted.  (The crystal-anchored M-L branch lives in find_ml_bond_length and
      is deliberately NOT touched here.)

THE SIGNATURE (length-free by construction -> binning length by it is NOT circular):
      El , CN(sigma partners, metal + H counted) , nH , HYB , smallest ring size , N_pi neighbours ,
      N_metal neighbours [ , donor element multiset -- metals only ]
  HYB is derived from ANGLES / PLANARITY only, never from a length:
      T terminal | L linear (>=155 deg) | B bent | P planar-3 (|oop|/meanlen < 0.10) | Y pyramidal-3
      | Q 4-coordinate | Mk k>=5 | Ck metal with CN k
  Bond key = sorted(sigA, sigB) | metalflag | bond_in_ring [ | bond ring size at level 0 ].
  Formal charge is NOT derivable from an XYZ and is therefore absent BY CONSTRUCTION, not dropped.

  7-step fallback ladder (level 0 = full ... level 6 = bare element pair); the MOST SPECIFIC level
  with n >= 200 CSD observations wins.  Bands are p0.1 / p99.9 (NORMALBAND, never the maximum),
  bidirectional (too-short AND too-long).

HYDROGEN IS EXCLUDED FROM THE LENGTH JUDGEMENT ON PURPOSE.
  Crystal C-H median 0.9775 A vs ours 1.1075 A -- here the CRYSTAL is the artefact (X-ray riding
  models put H too close to its heavy atom); calibrating our X-H against X-ray H would teach the
  builder a known error.  H still enters the signature through nH / CN / HYB (that is real
  topology), but no X-H bond is ever band-tested here.  A separate free-refined/neutron reference
  exists; only that may ever calibrate X-H, and this axis does not use it.

DATA HONESTY: 27 % of the out-of-band cases come from bins with 200..1000 observations, where
  p0.1/p99.9 sit near the sample edges and out-of-band is OVERestimated.  Every result therefore
  also carries the *_strong counts (bins with n >= 1000 only) so a gate can use the robust subset.

READ-ONLY, ADDITIVE, license-clean (CCDC used OFFLINE only, to bake the percentile table in
_bond_sig_bands.py -- exactly the _core_p999_bands.py pattern).  Env-gated in eye.py
(DELFIN_EYE_ENV_REALISM), default OFF -> byte-identical when unset.

The percentile table ``_bond_sig_bands`` is a calibration table: the package ships a COD-derived
one in ``delfin/weddell/calibration`` and a locally rebuilt one in ``WEDDELL_CALIBRATION_DIR``
takes precedence (see ``delfin.weddell._config``).  Without any table every entry point here is
silent: ``inspect_env`` returns zero counts and no anomalies (with ``bands_available = False``),
``manifold_env`` returns ``{}`` and the CLI reports "no bands available".
"""
from __future__ import annotations

import os
import sys
from collections import deque

from delfin.weddell import _config

_HERE = os.path.dirname(os.path.abspath(__file__))
_BANDS_MODULE = None


def _sig_bands_or_none():
    """The baked signature-band table, or ``None`` when ``_bond_sig_bands`` is not available.

    Lookup order: the calibration folders of ``delfin.weddell._config`` (a locally rebuilt
    table first, the shipped COD table second, the module folder third), then a bare
    ``_bond_sig_bands`` module on ``sys.path`` (the flat development layout)."""
    global _BANDS_MODULE
    if _BANDS_MODULE is None:
        mod = _config.load_calibration_module("_bond_sig_bands")
        if mod is None:
            try:
                import _bond_sig_bands as mod  # type: ignore
            except ImportError:
                return None
        _BANDS_MODULE = mod
    return _BANDS_MODULE.bands()

# ---------------------------------------------------------------------------------------------
# Bond perception -- BYTE-FAITHFUL port of the offline bond-signature script (bonds2.awk) that baked the table.
# The baked bins were produced with exactly this perception; any deviation would key into the
# WRONG bin, so the constants, the 3.60 A cell grid and its +-1 cell reach are reproduced 1:1.
# ---------------------------------------------------------------------------------------------
_RCOV = {
    "H": 0.31, "He": 0.28, "Li": 1.28, "Be": 0.96, "B": 0.84, "C": 0.76, "N": 0.71, "O": 0.66,
    "F": 0.57, "Ne": 0.58, "Na": 1.66, "Mg": 1.41, "Al": 1.21, "Si": 1.11, "P": 1.07, "S": 1.05,
    "Cl": 1.02, "Ar": 1.06, "K": 2.03, "Ca": 1.76, "Sc": 1.70, "Ti": 1.60, "V": 1.53, "Cr": 1.45,
    "Mn": 1.50, "Fe": 1.42, "Co": 1.38, "Ni": 1.24, "Cu": 1.32, "Zn": 1.22, "Ga": 1.22,
    "Ge": 1.20, "As": 1.19, "Se": 1.20, "Br": 1.20, "Kr": 1.16, "Rb": 2.20, "Sr": 1.95,
    "Y": 1.90, "Zr": 1.75, "Nb": 1.64, "Mo": 1.54, "Tc": 1.47, "Ru": 1.46, "Rh": 1.42,
    "Pd": 1.39, "Ag": 1.45, "Cd": 1.44, "In": 1.42, "Sn": 1.39, "Sb": 1.39, "Te": 1.38,
    "I": 1.39, "Xe": 1.40, "Cs": 2.44, "Ba": 2.15, "La": 2.07, "Ce": 2.04, "Pr": 2.03,
    "Nd": 2.01, "Pm": 1.99, "Sm": 1.98, "Eu": 1.98, "Gd": 1.96, "Tb": 1.94, "Dy": 1.92,
    "Ho": 1.92, "Er": 1.89, "Tm": 1.90, "Yb": 1.87, "Lu": 1.87, "Hf": 1.75, "Ta": 1.70,
    "W": 1.62, "Re": 1.51, "Os": 1.44, "Ir": 1.41, "Pt": 1.36, "Au": 1.36, "Hg": 1.32,
    "Tl": 1.45, "Pb": 1.46, "Bi": 1.48, "Po": 1.40, "At": 1.50, "Rn": 1.50, "Fr": 2.60,
    "Ra": 2.21, "Ac": 2.15, "Th": 2.06, "Pa": 2.00, "U": 1.96, "Np": 1.90, "Pu": 1.87,
    "Am": 1.80, "Cm": 1.69, "Bk": 1.68, "Cf": 1.68, "D": 0.31,
}
_NONMETAL = frozenset(
    "H He B C N O F Ne Si P S Cl Ar Ge As Se Br Kr Sn Sb Te I Xe Pb Bi At Rn D".split())
_HYDROGEN = frozenset(("H", "D"))

_TOL = 0.40          # bonds2.awk -v TOL
_CELL = 3.60         # cell edge of the neighbour grid
_RMAX = 8            # largest ring size resolved; 9 means "bigger than 8"
_W = 0.005           # histogram bin width the percentiles were measured on
_LINEAR = 155.0      # deg, L vs B
_PLANAR = 0.10       # |oop| / mean bond length, P vs Y

MIN_N = 200          # a bin counts as POPULATED from this many CSD observations
THIN_N = 1000        # below this the p0.1/p99.9 edges are sample-edge dominated (27 % caveat)
CRYSTAL_UNSEEN_RATE = 0.0083     # measured level>=6 fallback rate on crystals
CRYSTAL_OOB_RATE = 0.00283       # measured out-of-band rate on HELD-OUT crystals

# Routed through the crystal-tables register (cod-reg-2412/cr4-ml): swappable
# without a code change, CSD-legacy provenance; identity without an override.
from delfin.crystaltables import table as _ct_table  # noqa: E402
CRYSTAL_UNSEEN_RATE = _ct_table("find_env_realism.CRYSTAL_UNSEEN_RATE", CRYSTAL_UNSEEN_RATE,
                                generator=None, source="CSD-legacy",
                                what="measured level>=6 fallback rate on crystals")
CRYSTAL_OOB_RATE = _ct_table("find_env_realism.CRYSTAL_OOB_RATE", CRYSTAL_OOB_RATE,
                             generator=None, source="CSD-legacy",
                             what="measured out-of-band rate on held-out crystals")


def _dist2(p, q):
    dx = p[0] - q[0]; dy = p[1] - q[1]; dz = p[2] - q[2]
    return dx * dx + dy * dy + dz * dz


def _angle(pi, pc, pj):
    ax = pi[0] - pc[0]; ay = pi[1] - pc[1]; az = pi[2] - pc[2]
    bx = pj[0] - pc[0]; by = pj[1] - pc[1]; bz = pj[2] - pc[2]
    na = (ax * ax + ay * ay + az * az) ** 0.5
    nb = (bx * bx + by * by + bz * bz) ** 0.5
    if na <= 0 or nb <= 0:
        return -1.0
    c = (ax * bx + ay * by + az * bz) / (na * nb)
    c = 1.0 if c > 1 else (-1.0 if c < -1 else c)
    import math
    return math.degrees(math.acos(c))


def _oopabs(pc, p1, p2, p3):
    ux = p2[0] - p1[0]; uy = p2[1] - p1[1]; uz = p2[2] - p1[2]
    vx = p3[0] - p1[0]; vy = p3[1] - p1[1]; vz = p3[2] - p1[2]
    nx = uy * vz - uz * vy; ny = uz * vx - ux * vz; nz = ux * vy - uy * vx
    nn = (nx * nx + ny * ny + nz * nz) ** 0.5
    if nn <= 0:
        return 0.0
    d = ((pc[0] - p1[0]) * nx + (pc[1] - p1[1]) * ny + (pc[2] - p1[2]) * nz) / nn
    return -d if d < 0 else d


class _Graph:
    """Distance-perceived molecular graph + the primitive, length-free atom signatures."""

    __slots__ = ("sym", "pos", "nbr", "eid", "ea", "eb", "elen", "isbridge",
                 "sig", "hyb", "_ring_cache")

    def __init__(self, syms, pos):
        self.sym = list(syms)
        self.pos = [(float(p[0]), float(p[1]), float(p[2])) for p in pos]
        n = len(self.sym)
        self.nbr = [[] for _ in range(n)]
        self.eid = [[] for _ in range(n)]
        self.ea, self.eb, self.elen = [], [], []
        self.isbridge = set()
        self._ring_cache = {}
        self._perceive()
        self._bridges()
        self._signatures()

    # ---- 3.60 A cell grid, +-1 cell reach (identical to bonds2.awk) ----
    def _perceive(self):
        grid = {}
        for i, s in enumerate(self.sym):
            if s not in _RCOV:
                continue
            p = self.pos[i]
            grid.setdefault((int(p[0] / _CELL), int(p[1] / _CELL), int(p[2] / _CELL)), []).append(i)
        for i, s in enumerate(self.sym):
            if s not in _RCOV:
                continue
            p = self.pos[i]
            ci, cj, ck = int(p[0] / _CELL), int(p[1] / _CELL), int(p[2] / _CELL)
            ri = _RCOV[s]
            hi = s in _HYDROGEN
            for cx in (ci - 1, ci, ci + 1):
                for cy in (cj - 1, cj, cj + 1):
                    for cz in (ck - 1, ck, ck + 1):
                        for j in grid.get((cx, cy, cz), ()):
                            if j <= i:
                                continue
                            sj = self.sym[j]
                            if hi and sj in _HYDROGEN:
                                continue
                            d2 = _dist2(p, self.pos[j])
                            cut = ri + _RCOV[sj] + _TOL
                            if d2 < cut * cut and d2 > 0.16:
                                e = len(self.ea)
                                self.ea.append(i); self.eb.append(j)
                                self.elen.append(d2 ** 0.5)
                                self.nbr[i].append(j); self.eid[i].append(e)
                                self.nbr[j].append(i); self.eid[j].append(e)

    # ---- Tarjan bridges (a bond that is in no ring) ----
    def _bridges(self):
        n = len(self.sym)
        disc = [0] * n; low = [0] * n; timer = 0
        for root in range(n):
            if disc[root] or not self.nbr[root]:
                continue
            timer += 1; disc[root] = low[root] = timer
            stack = [(root, -1, 0)]
            while stack:
                u, pe, k = stack.pop()
                if k < len(self.nbr[u]):
                    stack.append((u, pe, k + 1))
                    e = self.eid[u][k]
                    if e == pe:
                        continue
                    v = self.nbr[u][k]
                    if disc[v]:
                        if disc[v] < low[u]:
                            low[u] = disc[v]
                    else:
                        timer += 1; disc[v] = low[v] = timer
                        stack.append((v, e, 0))
                else:
                    if stack:
                        p = stack[-1][0]
                        if low[u] < low[p]:
                            low[p] = low[u]
                        if low[u] > disc[p]:
                            self.isbridge.add(pe)

    # ---- smallest ring through an edge; 9 == bigger than _RMAX ----
    def minring(self, e):
        r = self._ring_cache.get(e)
        if r is not None:
            return r
        a, b = self.ea[e], self.eb[e]
        seen = {a: 0}
        q = deque((a,))
        out = 9
        while q:
            u = q.popleft(); d = seen[u]
            if d >= _RMAX - 1:
                continue
            for k, v in enumerate(self.nbr[u]):
                if self.eid[u][k] == e:
                    continue
                if v == b:
                    out = d + 2
                    q.clear()
                    break
                if v in seen:
                    continue
                seen[v] = d + 1
                q.append(v)
        self._ring_cache[e] = out
        return out

    def _signatures(self):
        n = len(self.sym)
        deg = [len(x) for x in self.nbr]
        hyb = [""] * n; nH = [0] * n; nmet = [0] * n; dset = [""] * n
        for i in range(n):
            if not deg[i]:
                continue
            s = self.sym[i]
            h = m = 0
            for v in self.nbr[i]:
                if self.sym[v] in _HYDROGEN:
                    h += 1
                if self.sym[v] not in _NONMETAL:
                    m += 1
            nH[i] = h; nmet[i] = m
            k = deg[i]
            if s not in _NONMETAL:
                hyb[i] = "C%d" % k
                cnt = {}
                for v in self.nbr[i]:
                    cnt[self.sym[v]] = cnt.get(self.sym[v], 0) + 1
                dset[i] = "".join(e + (str(cnt[e]) if cnt[e] > 1 else "") for e in sorted(cnt))
            elif k == 1:
                hyb[i] = "T"
            elif k == 2:
                a = _angle(self.pos[self.nbr[i][0]], self.pos[i], self.pos[self.nbr[i][1]])
                hyb[i] = "L" if a >= _LINEAR else "B"
            elif k == 3:
                p1, p2, p3 = (self.pos[v] for v in self.nbr[i][:3])
                ml = sum(_dist2(self.pos[i], p) ** 0.5 for p in (p1, p2, p3)) / 3.0
                r = (_oopabs(self.pos[i], p1, p2, p3) / ml) if ml > 0 else 1.0
                hyb[i] = "P" if r < _PLANAR else "Y"
            elif k == 4:
                hyb[i] = "Q"
            else:
                hyb[i] = "M%d" % k
        self.hyb = hyb
        npi = [0] * n
        for i in range(n):
            if not deg[i]:
                continue
            c = 0
            for v in self.nbr[i]:
                if self.sym[v] in _HYDROGEN:
                    continue
                if hyb[v] in ("P", "L"):
                    c += 1
            npi[i] = c
        sig = [""] * n
        for i in range(n):
            if not deg[i]:
                continue
            mrs = 0
            for k, e in enumerate(self.eid[i]):
                if e in self.isbridge:
                    continue
                a = self.minring(e)
                if a > 0 and (mrs == 0 or a < mrs):
                    mrs = a
            sig[i] = "%s,%d,%d,%s,%d,%d,%d%s" % (
                self.sym[i], deg[i], nH[i], hyb[i], mrs, npi[i], nmet[i],
                ("," + dset[i]) if dset[i] else "")
        self.sig = sig

    def bond_records(self):
        """[(sigA, sigB, metalflag, bond_in_ring, bond_ring_size, length, i, j)] -- awk field order."""
        out = []
        for e in range(len(self.ea)):
            i, j = self.ea[e], self.eb[e]
            br = e in self.isbridge
            rs = 0 if br else self.minring(e)
            sa, sb = self.sig[i], self.sig[j]
            if sa > sb:
                sa, sb = sb, sa
            mf = 0 if (self.sym[i] in _NONMETAL and self.sym[j] in _NONMETAL) else 1
            out.append((sa, sb, mf, 0 if br else 1, rs, round(self.elen[e], 4), i, j))
        return out


# ---------------------------------------------------------------------------------------------
# Fallback ladder -- port of resolve.awk degrade()/bkey().
# ---------------------------------------------------------------------------------------------
def degrade(s, lvl):
    if lvl == 0:
        return s
    f = s.split(",")
    if lvl >= 6:
        return f[0]
    if lvl >= 5:
        return "%s,%s,%s" % (f[0], f[1], f[3])
    r = "r" if int(f[4]) > 0 else "0"
    tail = ("," + f[7]) if len(f) > 7 else ""
    if lvl == 1:
        return "%s,%s,%s,%s,%s,%s,%s%s" % (f[0], f[1], f[2], f[3], r, f[5], f[6], tail)
    if lvl == 2:
        return "%s,%s,*,%s,%s,%s,%s%s" % (f[0], f[1], f[3], r, f[5], f[6], tail)
    if lvl == 3:
        return "%s,%s,*,%s,%s,*,%s" % (f[0], f[1], f[3], r, f[6])
    return "%s,%s,*,%s,%s,*,*" % (f[0], f[1], f[3], r)


def bkey(sa, sb, mf, bring, brsize, lvl):
    a = degrade(sa, lvl); b = degrade(sb, lvl)
    if a > b:
        a, b = b, a
    if lvl >= 6:
        return "%s|%s|%d" % (a, b, mf)
    if lvl == 0:
        return "%s|%s|%d|%d|%d" % (a, b, mf, bring, brsize)
    return "%s|%s|%d|%d" % (a, b, mf, bring)


def resolve(rec, bands=None, min_n=MIN_N):
    """Most specific populated bin for one bond record -> (lvl, key, n, lo, hi) or None."""
    if bands is None:
        bands = _sig_bands_or_none()
        if bands is None:
            return None
    sa, sb, mf, bring, brsize = rec[0], rec[1], rec[2], rec[3], rec[4]
    for lvl in range(7):
        k = bkey(sa, sb, mf, bring, brsize, lvl)
        v = bands.get((lvl, k))
        if v is not None and v[0] >= min_n:
            return (lvl, k, v[0], v[1], v[2])
    return None


# ---------------------------------------------------------------------------------------------
# The two axes.
# ---------------------------------------------------------------------------------------------
def inspect_env(syms, pos, include_h=False, min_n=MIN_N, bands=None):
    """Both reference-free axes for ONE frame.

    THE TWO AXES HAVE DIFFERENT, DELIBERATE DENOMINATORS:
      AXIS A (env_unseen) runs over EVERY perceived bond, X-H included.  It is a purely
        LENGTH-FREE, topological question ("does this environment occur in the CSD?"), so the
        riding-H length artefact cannot leak into it, and X-H environments are as real a part of
        the chemical space as any other.  Verified: this reproduces the measured crystal base
        rate 0.830 % (own measurement 0.847 % on 500 paired crystals).
      AXIS B (sigband) runs over HEAVY-HEAVY bonds only (include_h=False).  X-ray riding models
        put H ~0.13 A too close to its heavy atom (crystal C-H median 0.9775 A vs our 1.1075 A) --
        there the CRYSTAL is the artefact, so an X-H length must never be judged against an X-ray
        band.  include_h=True is offered for diagnosis only; it must not be used to gate.
    """
    if bands is None:
        bands = _sig_bands_or_none()
    no_bands = bands is None          # table not shipped -> silent: no bond is judged at all
    g = _Graph(syms, pos)
    recs = [] if no_bands else g.bond_records()
    n_tot = 0            # AXIS B denominator (heavy-heavy unless include_h)
    n_all = 0            # AXIS A denominator (every bond)
    unseen = []          # (n_at_resolved_level, level, where)
    oob = []             # (excess, dir, where, length, lo, hi, n, level)
    n_strong_oob = 0
    n_unres = 0
    for rec in recs:
        i, j = rec[6], rec[7]
        is_h = syms[i] in _HYDROGEN or syms[j] in _HYDROGEN
        n_all += 1
        judge_len = include_h or not is_h
        if judge_len:
            n_tot += 1
        r = resolve(rec, bands, min_n)
        where = "%s%d-%s%d" % (syms[i], i + 1, syms[j], j + 1)
        if r is None:
            unseen.append((0, 7, where)); n_unres += 1
            continue
        lvl, key, n, lo, hi = r
        if lvl >= 6:
            unseen.append((n, lvl, where))
        if not judge_len:
            continue
        ln = rec[5]
        if ln < lo:
            ex, d = lo - ln, "too-short"
        elif ln > hi:
            ex, d = ln - hi, "too-long"
        else:
            continue
        oob.append((ex, d, where, ln, lo, hi, n, lvl))
        if n >= THIN_N:
            n_strong_oob += 1
    unseen.sort(key=lambda t: t[0])
    oob.sort(key=lambda t: -t[0])
    w = unseen[0] if unseen else None
    b = oob[0] if oob else None
    res = {
        "n_bonds": n_tot,
        "n_bonds_all": n_all,
        # ---- AXIS A: is this environment chemically real at all? ----
        "env_unseen_n": len(unseen),
        "env_unseen_unresolved": n_unres,                   # not even the bare element pair exists
        "env_unseen_frac": (len(unseen) / n_all) if n_all else 0.0,
        "env_unseen_worst": (w[0] if w else None),          # rarest CSD occupancy hit (0 = nothing at all)
        "env_unseen_where": (w[2] if w else None),
        "env_unseen_excess": ((len(unseen) / n_all) / CRYSTAL_UNSEEN_RATE) if n_all else 0.0,
        # ---- AXIS B: reference-free bond-length band per signature ----
        "sigband_n_oob": len(oob),
        "sigband_n_oob_strong": n_strong_oob,               # only bins with n >= 1000 (robust subset)
        "sigband_frac": (len(oob) / n_tot) if n_tot else 0.0,
        "sigband_worst_exc": (round(b[0], 4) if b else 0.0),
        "sigband_worst_dir": (b[1] if b else None),
        "sigband_worst_where": (b[2] if b else None),
        "sigband_worst_len": (round(b[3], 4) if b else None),
        "sigband_worst_band": ("%.3f..%.3f" % (b[4], b[5]) if b else None),
        "sigband_worst_n": (b[6] if b else None),
        "sigband_worst_lvl": (b[7] if b else None),
        "env_unseen_worst_lvl": (w[1] if w else None),
        "anoms": [{"type": "env_unseen", "where": u[2], "n_csd": u[0], "level": u[1],
                   "severity": float(u[1] - 5),           # 1 = only the bare element pair, 2 = nothing at all
                   "detail": ("NO CSD evidence at all, not even the bare element pair"
                              if u[1] >= 7 else
                              "no signature bin with >=%d CSD counterparts below level 6 "
                              "(only the bare element pair, n=%d)" % (min_n, u[0]))}
                  for u in unseen[:12]]
                 + [{"type": "sigband", "where": o[2], "severity": round(o[0], 4), "dir": o[1],
                     "n_csd": o[6], "level": o[7],
                     "detail": "%.3f A outside CSD band %.3f..%.3f (n=%d, lvl%d%s)"
                               % (o[3], o[4], o[5], o[6], o[7], ", THIN" if o[6] < THIN_N else "")}
                    for o in oob[:12]],
    }
    if no_bands:
        res["bands_available"] = False
    return res


def manifold_env(frames, include_h=False, min_n=MIN_N):
    """PER-FRAME WORST over the manifold + best-of `realized` (diversity-safe).  frames is a list of
    (syms, positions) -- the same shape every other axis in eye.py receives.  Returns ``{}`` when
    the band table is not available."""
    bands = _sig_bands_or_none()
    if bands is None:
        return {}
    worst = None; best_unseen = None; best_oob = None
    for syms, pos in frames:
        r = inspect_env(syms, pos, include_h, min_n, bands)
        if best_unseen is None or r["env_unseen_n"] < best_unseen:
            best_unseen = r["env_unseen_n"]
        if best_oob is None or r["sigband_n_oob"] < best_oob:
            best_oob = r["sigband_n_oob"]
        if worst is None or (r["sigband_worst_exc"], r["env_unseen_n"]) > \
                            (worst["sigband_worst_exc"], worst["env_unseen_n"]):
            worst = r
    if worst is None:
        return {}
    out = {k: v for k, v in worst.items() if k != "anoms"}
    out["env_unseen_realized"] = (best_unseen == 0)
    out["sigband_realized"] = (best_oob == 0)
    return out


# ---------------------------------------------------------------------------------------------
# CLI
# ---------------------------------------------------------------------------------------------
def _read_xyz(path):
    L = open(path).read().splitlines()
    n = int(L[0].split()[0])
    s, P = [], []
    for ln in L[2:2 + n]:
        t = ln.split()
        if len(t) >= 4:
            s.append(t[0]); P.append((float(t[1]), float(t[2]), float(t[3])))
    return s, P


def _read_frames(path):
    """Every frame of a multi-frame xyz -> [(syms, positions)] (the shape eye.py hands us)."""
    L = open(path).read().splitlines()
    out = []; i = 0
    while i < len(L):
        t = L[i].split()
        if len(t) == 1 and t[0].isdigit():
            n = int(t[0]); s = []; P = []
            for ln in L[i + 2:i + 2 + n]:
                w = ln.split()
                if len(w) >= 4:
                    s.append(w[0]); P.append((float(w[1]), float(w[2]), float(w[3])))
            if s:
                out.append((s, P))
            i += 2 + n
        else:
            i += 1
    return out


def _arg(name, default=None):
    return sys.argv[sys.argv.index(name) + 1] if name in sys.argv else default


def main():
    if len(sys.argv) < 2:
        print("usage: find_env_realism.py {sig <xyz> [--rc R]        # bonds2.awk-compatible dump\n"
              "                          | check <xyz> [--with-h]    # one frame, both axes\n"
              "                          | manifold <multiframe.xyz> # per-frame worst + realized\n"
              "                          | verify --dir D [--rids F] [--cap N] [--with-h] [--min-n N]\n"
              "                          | census --dir D [--rids F] [--cap N]}   # class weighting")
        return
    cmd = sys.argv[1]
    if cmd == "sig":
        # bonds2.awk-compatible dump: refcode frame sigA sigB metalflag bond_in_ring ringsize length
        rc = _arg("--rc", os.path.basename(sys.argv[2]).split(".")[0])
        s, P = _read_xyz(sys.argv[2])
        for r in _Graph(s, P).bond_records():
            print("%s\t0\t%s\t%s\t%d\t%d\t%d\t%.4f" % (rc, r[0], r[1], r[2], r[3], r[4], r[5]))
    elif cmd == "check":
        s, P = _read_xyz(sys.argv[2])
        r = inspect_env(s, P, include_h="--with-h" in sys.argv)
        if not r.get("bands_available", True):
            print("no bands available (_bond_sig_bands is not shipped); nothing judged")
            return
        print("== ENV REALISM (reference-free, learned CSD prior) ==")
        print("  bonds: %d total / %d length-judged (X-H excluded from the band)"
              % (r["n_bonds_all"], r["n_bonds"]))
        print("  env_unseen_n            : %d  (%.3f %%, crystal base rate %.3f %%)"
              % (r["env_unseen_n"], 100 * r["env_unseen_frac"], 100 * CRYSTAL_UNSEEN_RATE))
        print("  env_unseen_worst        : %s  @ %s" % (r["env_unseen_worst"], r["env_unseen_where"]))
        print("  sigband_n_oob           : %d  (%.3f %%, held-out crystal base rate %.3f %%)"
              % (r["sigband_n_oob"], 100 * r["sigband_frac"], 100 * CRYSTAL_OOB_RATE))
        print("  sigband_n_oob_strong    : %d  (bins n>=%d only)" % (r["sigband_n_oob_strong"], THIN_N))
        print("  sigband_worst_exc       : %.3f A %s @ %s (%.3f in %s, n=%s lvl%s)"
              % (r["sigband_worst_exc"], r["sigband_worst_dir"], r["sigband_worst_where"],
                 r["sigband_worst_len"] or 0.0, r["sigband_worst_band"], r["sigband_worst_n"],
                 r["sigband_worst_lvl"]))
        for a in r["anoms"]:
            print("  [%-11s] %-16s %s" % (a["type"], a["where"], a["detail"]))
    elif cmd == "verify":
        # bond-level false-fire rate on real crystals: MUST land near the measured base rates
        bands = _sig_bands_or_none()
        if bands is None:
            print("no bands available (_bond_sig_bands is not shipped); nothing to verify")
            return
        d = _arg("--dir"); cap = int(_arg("--cap", "400")); min_n = int(_arg("--min-n", str(MIN_N)))
        withh = "--with-h" in sys.argv
        rids = None
        rf = _arg("--rids")
        if rf:
            rids = [x.strip() for x in open(rf) if x.strip()]
        else:
            rids = [f[:-4] for f in sorted(os.listdir(d)) if f.endswith(".xyz")]
        nb = nba = nu = nur = no = nos = nthin = 0
        nsys = nsys_u = nsys_o = 0
        lvl_hist = {}
        worst = []
        for rid in rids:
            p = os.path.join(d, rid + ".xyz")
            if not os.path.exists(p):
                continue
            try:
                s, P = _read_xyz(p)
                r = inspect_env(s, P, withh, min_n, bands)
            except Exception as e:
                print("SKIP %s (%s)" % (rid, e)); continue
            if not r["n_bonds"]:
                continue
            nsys += 1
            nba += r["n_bonds_all"]; nur += r["env_unseen_unresolved"]
            nb += r["n_bonds"]; nu += r["env_unseen_n"]; no += r["sigband_n_oob"]
            nos += r["sigband_n_oob_strong"]; nthin += r["sigband_n_oob"] - r["sigband_n_oob_strong"]
            if r["env_unseen_n"]:
                nsys_u += 1
            if r["sigband_n_oob"]:
                nsys_o += 1
                worst.append((r["sigband_worst_exc"], rid, r["sigband_worst_where"],
                              r["sigband_worst_n"], r["sigband_worst_lvl"]))
            if r["sigband_worst_lvl"] is not None:
                lvl_hist[r["sigband_worst_lvl"]] = lvl_hist.get(r["sigband_worst_lvl"], 0) + 1
            if nsys >= cap:
                break
        print("=== VERIFY on %d real crystals (%s, min_n=%d, H %s) ==="
              % (nsys, os.path.basename(d.rstrip("/")), min_n, "in" if withh else "EXCLUDED"))
        print("  bonds: %d total (AXIS A denominator) / %d length-judged (AXIS B denominator)"
              % (nba, nb))
        print("  AXIS A env_unseen  bonds     : %d = %.3f %%   (measured crystal base rate %.3f %%)"
              % (nu, 100.0 * nu / max(1, nba), 100 * CRYSTAL_UNSEEN_RATE))
        print("     of which fully unresolved : %d = %.3f %%" % (nur, 100.0 * nur / max(1, nba)))
        print("  AXIS B sigband oob bonds     : %d = %.3f %%   (held-out crystal base rate %.3f %%)"
              % (no, 100.0 * no / max(1, nb), 100 * CRYSTAL_OOB_RATE))
        print("     of which THIN bins (n<%d): %d = %.1f %% of the oob (measured caveat: 27 %%)"
              % (THIN_N, nthin, 100.0 * nthin / max(1, no)))
        print("     robust subset (n>=%d)    : %d = %.3f %%" % (THIN_N, nos, 100.0 * nos / max(1, nb)))
        print("  systems with >=1 env_unseen  : %d = %.1f %%" % (nsys_u, 100.0 * nsys_u / max(1, nsys)))
        print("  systems with >=1 oob bond    : %d = %.1f %%   (measured crystal 4.8 %%)"
              % (nsys_o, 100.0 * nsys_o / max(1, nsys)))
        print("  systems fully in band        : %.1f %% (measured held-out 93.4 %%)"
              % (100.0 * (nsys - nsys_o) / max(1, nsys)))
        worst.sort(reverse=True)
        for w in worst[:10]:
            print("  worst %-10s %.3f A @ %-14s (bin n=%s lvl%s)" % (w[1], w[0], w[2], w[3], w[4]))
    elif cmd == "manifold":
        fr = _read_frames(sys.argv[2])
        r = manifold_env(fr)
        print("frames: %d" % len(fr))
        for k in sorted(r):
            print("  %-24s %s" % (k, r[k]))
    elif cmd == "census":
        # WHERE DOES THE SPACE SIT, AND WHERE DOES OUR DEVIATION WEIGH MOST?
        # Emits per CLASS (element pair | metal | metal+CN) the bond count, the out-of-band count
        # and the unseen-environment count.  Run once on crystals (= the CCDC weighting) and once
        # on builds (= our rates); the two TSVs are then joined.
        bands = _sig_bands_or_none()
        if bands is None:
            print("no bands available (_bond_sig_bands is not shipped); nothing to count")
            return
        d = _arg("--dir"); cap = int(_arg("--cap", "2000")); min_n = int(_arg("--min-n", str(MIN_N)))
        rf = _arg("--rids")
        rids = ([x.strip() for x in open(rf) if x.strip()] if rf else
                [f[:-4] for f in sorted(os.listdir(d)) if f.endswith(".xyz")])
        C = {}
        nsys = 0
        for rid in rids:
            p = os.path.join(d, rid + ".xyz")
            if not os.path.exists(p):
                continue
            try:
                s, P = _read_xyz(p)
                g = _Graph(s, P)
            except Exception:
                continue
            nsys += 1
            for rec in g.bond_records():
                i, j = rec[6], rec[7]
                ei, ej = s[i], s[j]
                hbond = ei in _HYDROGEN or ej in _HYDROGEN
                r = resolve(rec, bands, min_n)
                unseen = 1 if (r is None or r[0] >= 6) else 0
                bad = 0
                if r is not None and not hbond:
                    if rec[5] < r[3] or rec[5] > r[4]:
                        bad = 1
                keys = [("pair", "%s-%s" % ((ei, ej) if ei <= ej else (ej, ei)))]
                for a, b in ((i, j), (j, i)):
                    if s[a] not in _NONMETAL:
                        keys.append(("metal", s[a]))
                        keys.append(("metalCN", "%s:CN%d" % (s[a], len(g.nbr[a]))))
                        keys.append(("CN", "CN%d" % len(g.nbr[a])))
                for k in keys:
                    v = C.setdefault(k, [0, 0, 0, 0])
                    v[0] += 1                       # bonds (AXIS A denominator)
                    v[1] += unseen
                    if not hbond:
                        v[2] += 1                   # heavy-heavy bonds (AXIS B denominator)
                        v[3] += bad
            if nsys >= cap:
                break
        print("#class\tkey\tn_bonds\tn_unseen\tn_heavy\tn_oob\t#systems=%d" % nsys)
        for (t, k), v in sorted(C.items(), key=lambda kv: -kv[1][0]):
            print("%s\t%s\t%d\t%d\t%d\t%d" % (t, k, v[0], v[1], v[2], v[3]))
    else:
        print("unknown command: %s" % cmd)


if __name__ == "__main__":
    main()

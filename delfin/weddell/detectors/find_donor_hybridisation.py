#!/usr/bin/env python
"""find_donor_hybridisation.py — HOW the donor coordinates to the metal.

THE GAP (2026-08-03, user on one reference crystal).  A donor whose fourth sigma partner IS
THE METAL is built trigonal-planar instead of tetrahedral.  No wired axis saw it:
  * find_pyramidalization does NOT count the metal as a sigma partner -- the donor looks
    three-connected there, and a planar build is then correct by definition;
  * find_sp3_carbon_donor_geometry covers CARBON donors only;
  * find_donor_h_toward_metal and find_amine_h_orientation need an H on the donor -- that
    crystal has no H-bearing donor at all, so all four counters stood at zero there;
  * the polyhedron and cshm metrics only see the M-D VECTOR, never the geometry AT the donor.
The same root that the construction documents: hybridisation is perceived on a METAL-FREE
graph, the donor counts one partner too few and does not get the wrong restraint but NONE
AT ALL.

SCOPE.  find_sigma_ligand_planarity measures the other half -- whether the METAL lies in the
plane of the sigma-bound aromatic.  Here it is about the geometry AT THE DONOR itself.

THE DESCRIPTOR.  For every metal-bound donor D: the MEAN angle over all pairs of its sigma
partners, the metal COUNTED IN.
    3 partners planar        120.0      3 partners pyramidal    below that
    4 partners tetrahedral   109.47     4 partners square-planar 120.0
One scalar that carries planarity and pyramidalisation in ONE number, defined for every
partner count, without an element table -- a donor nobody has classified reads like any
other.

THE BAND COMES FROM THE CRYSTALS, NOT FROM THE TEXTBOOK (user: "CCDC is ground truth here
... or bands derived from the crystal" and "of course construction has to work without a
crystal in the end").  Hence a table NEXT TO the module, derived from the reference corpus,
that judges the concrete system without a crystal.

Why not simply set 109.47 and 120: that is exactly where FOLD_DEG in
find_donor_h_toward_metal once failed.  85 degrees looked plausible and fired on the NORMAL
riding-H tail of the crystals too; only p99.9 over 25000 crystals gave 30 degrees.  A band
around an invented target value measures mostly the band.

WHY THIS FORM AND NOT calibration_framework.  Both patterns exist here.  The framework
(CalibratableDetector + CalibrationCollector + YAML thresholds) is tailored to pair_type
distributions; the ONLY band table of the project that was actually shipped --
_torsion_bands.tsv with 864 rows next to torsion_band.py -- came about in the TSV pattern,
and exactly this pattern is what the construction later reads without a crystal.  Hence the
same here.  The choice is documented, not accidental.

    python3 find_donor_hybridisation.py --calibrate [N]   -> writes _donor_hyb_bands.tsv

Return per frame: n_judged, n_bad, worst_dev, worst_kind, worst_where, source.
`source='band'` = calibrated and gate-capable; `source='rule'` = NO table present,
stopgap, explicitly informative only and NOT gate-capable.

The band table is looked up through ``delfin.weddell._config.calibration_file`` and the crystal
corpus for ``--calibrate``/``--silence`` through ``delfin.weddell._config.crystal_dir``.
"""
from __future__ import annotations

import itertools
import math
import os
import sys
from typing import Dict, List, Optional, Sequence

import numpy as np

# 05.10.2026: the bare-name import of _bond_decollapse was removed.  It never resolved in the eye (no
# directory on the eye's sys.path holds that module; it lives only inside the delfin.manta package),
# so _metal_like always took its own element test below -- removing it keeps every reading identical.
# Redirecting it to delfin.manta would change dhyb_* in 19 of 500 systems (copy identity check, 02.10.)
# and would make the eye import the constructor it judges.
from delfin.weddell import _config

_BAND_NAME = "_donor_hyb_bands.tsv"
_BAND_FILE = _config.calibration_file(_BAND_NAME) or os.path.join(_config.calibration_dir(), _BAND_NAME)

# Covalent radii ONLY for the bonding decision; no target angle lives here.
_COV = {"H": 0.31, "B": 0.84, "C": 0.76, "N": 0.71, "O": 0.66, "F": 0.57,
        "Si": 1.11, "P": 1.07, "S": 1.05, "Cl": 1.02, "As": 1.19, "Se": 1.20,
        "Br": 1.20, "Sb": 1.39, "Te": 1.38, "I": 1.39}
_PERIOD2 = {"B", "C", "N", "O", "F"}
_BOND_TOL = 1.30
_MD_TOL = 1.25
_RULE_BAND = 15.0        # ONLY without a table -- uncalibrated, not gate-capable
_MIN_BIN = 30            # below this many crystal observations no bin is formed


def _metal_like(s: str) -> bool:
    return s not in _COV and s != "H"


def _cov(s: str) -> float:
    return _COV.get(s, 1.30)


def _sigma_partners(syms: Sequence[str], P: np.ndarray, i: int) -> List[int]:
    """sigma partners of i, the METAL EXPLICITLY COUNTED IN."""
    out = []
    for j in range(len(syms)):
        if j == i:
            continue
        d = float(np.linalg.norm(P[i] - P[j]))
        if _metal_like(syms[j]) or _metal_like(syms[i]):
            lim = _MD_TOL * (_cov(syms[i]) + _cov(syms[j]) + 0.45)
        else:
            lim = _BOND_TOL * (_cov(syms[i]) + _cov(syms[j]))
        if d <= lim:
            out.append(j)
    return out


def _mean_sigma_angle(P: np.ndarray, c: int, nbrs: Sequence[int]) -> Optional[float]:
    if len(nbrs) < 2:
        return None
    vals = []
    for a, b in itertools.combinations(nbrs, 2):
        v1, v2 = P[a] - P[c], P[b] - P[c]
        n1, n2 = float(np.linalg.norm(v1)), float(np.linalg.norm(v2))
        if n1 < 1e-9 or n2 < 1e-9:
            continue
        vals.append(math.degrees(math.acos(
            float(np.clip(float(np.dot(v1, v2)) / (n1 * n2), -1.0, 1.0)))))
    return (sum(vals) / len(vals)) if vals else None


def _donors_of(syms: Sequence[str], P: np.ndarray) -> List[tuple]:
    n = len(syms)
    metals = [i for i in range(n) if _metal_like(syms[i])]
    out = []
    for m in metals:
        for d in range(n):
            if d == m or _metal_like(syms[d]) or syms[d] == "H":
                continue
            if float(np.linalg.norm(P[m] - P[d])) <= _MD_TOL * (_cov(syms[m]) + _cov(syms[d]) + 0.45):
                nb = _sigma_partners(syms, P, d)
                if len(nb) >= 3:              # below three partners there is no opinion
                    out.append((m, d, nb))
    return out


def _read_band_table() -> Dict[str, tuple]:
    """bin -> (n, p0_1, p10, p50, p90, p99_9).  Empty when no table is present."""
    out: Dict[str, tuple] = {}
    try:
        with open(_BAND_FILE) as fh:
            for line in fh:
                if not line or line[0] == "#":
                    continue
                f = line.rstrip("\n").split("\t")
                if len(f) >= 7 and f[0] != "bin":
                    try:
                        out[f[0]] = (int(f[1]), float(f[2]), float(f[3]), float(f[4]),
                                     float(f[5]), float(f[6]))
                    except ValueError:
                        pass
    except OSError:
        pass
    return out


_BANDS = _read_band_table()


# THE METAL CLASS BELONGS IN THE BIN (2026-08-03, learned from the silence test).
#
# The first version keyed only by (donor element, partner count).  The test on 24362
# HELD-OUT crystals passed (0.94 % fire, the project yardstick is ~0/48), but among the hits
# stood a pattern that is not noise:
#     a Gd-O(3sig) donor  dev 12.30      a Tb-O(3sig) donor  dev 12.42
#     a Dy-O(3sig) donor  dev 12.20
# Three lanthanoids, practically the same deviation.  Gd-O, Tb-O and Dy-O were measured
# against a band dominated by the transition-metal O donors -- longer M-O bonds, different
# geometry, the same drawer.  A band over two populations measures mostly the distance
# between the populations.
#
# Three classes, by what actually distinguishes the geometry, not by the periodic table in
# detail: lanthanoids/actinoids (large, high CN, ionic), main-group metals, and everything
# else (the transition metals).  Coarse enough that the bins stay populated, fine enough for
# the separation the test demanded.
_LANTH = {"La", "Ce", "Pr", "Nd", "Pm", "Sm", "Eu", "Gd", "Tb", "Dy", "Ho", "Er", "Tm",
          "Yb", "Lu", "Ac", "Th", "Pa", "U", "Np", "Pu", "Am", "Cm", "Sc", "Y"}
_MAIN = {"Li", "Na", "K", "Rb", "Cs", "Be", "Mg", "Ca", "Sr", "Ba", "Al", "Ga", "In", "Tl",
         "Sn", "Pb", "Bi", "Sb"}


def _metal_class(msym: str) -> str:
    if msym in _LANTH:
        return "f"
    if msym in _MAIN:
        return "m"
    return "d"


# ⚠️ MEASURED AND WITHDRAWN.  The metal class in the key sounded right and is WORSE on the
# same 24362 held-out crystals:
#
#     v1 without metal class   228 crystals = 0.94 %    903 donors = 0.326 %
#     v2 with    metal class   280 crystals = 1.15 %   1114 donors = 0.402 %
#
# And the lanthanoids, because of which the split came about in the first place, KEPT firing
# and with a LARGER deviation (Gd 12.30 -> 14.13; Tb 12.42 -> 14.25).  The hypothesis that
# they suffered from the shared drawer with the transition metals is thereby refuted.
#
# The reason is arithmetic: splitting shrinks the sample per bin, and a percentile from 9788
# points is NARROWER than one from 45907.  Narrower band, more hits.  More bins are not
# automatically a better band -- the band width depends on the sample size, not only on the
# homogeneity of the population.
#
# _metal_class stays in place because the separation is chemically real (d|O|3 p0.1=32.4
# versus f|O|3 p0.1=79.6) -- it just does not work as a bin key at this amount of data.
# Whoever wants to switch it back on needs considerably more crystals per bin, not a better
# argument.  Both tables were kept locally: _v1 without metal class (active) and _v2 with
# metal class (WORSE).
def _bin_key(sym: str, n_partner: int, msym: str = "") -> str:
    return f"{sym}|{min(n_partner, 6)}"


def _rule_target(sym: str, n_partner: int) -> Optional[float]:
    """Stopgap without a table -- explicitly uncalibrated."""
    if n_partner >= 4:
        return 109.47
    if n_partner == 3:
        return 120.0 if sym in _PERIOD2 else 100.0
    return None


def donor_hyb_frame(syms: Sequence[str], P, csd_syms=None, csd_P=None) -> Optional[Dict]:
    """Judge one frame.  Crystal band when calibrated, otherwise rule-based and informative."""
    P = np.asarray(P, dtype=float)
    dons = _donors_of(syms, P)
    if not dons:
        return None
    n_bad = n_judged = 0
    worst_dev = 0.0
    worst_kind = worst_where = None
    source = "band" if _BANDS else "rule"
    for (m, d, nb) in dons:
        ang = _mean_sigma_angle(P, d, nb)
        if ang is None:
            continue
        key = _bin_key(syms[d], len(nb), syms[m])
        if key in _BANDS:
            _n, p01, _p10, p50, _p90, p999 = _BANDS[key]
            tgt = p50
            # asymmetric: the crystals themselves say how far their own tail reaches
            bad = (ang > p999) or (ang < p01)
            dev_report = abs(ang - tgt)
        else:
            tgt = _rule_target(syms[d], len(nb))
            if tgt is None:
                continue
            dev_report = abs(ang - tgt)
            bad = dev_report > _RULE_BAND
        n_judged += 1
        if bad:
            n_bad += 1
        if dev_report > worst_dev:
            worst_dev = dev_report
            worst_where = f"{syms[m]}-{syms[d]}({len(nb)}sig)"
            if len(nb) >= 4:
                worst_kind = "tetrahedral_flattened" if ang > tgt else "tetrahedral_compressed"
            else:
                worst_kind = "planar_pyramidalised" if ang < tgt else "pyramidal_flattened"
    if not n_judged:
        return None
    return {"n_judged": n_judged, "n_bad": n_bad, "worst_dev": round(worst_dev, 2),
            "worst_kind": worst_kind, "worst_where": worst_where, "source": source}


# =================================================================================================
# THE CRYSTAL HALF (2026-08-16) -- `donor_hyb_realized`
# =================================================================================================
#
# WHY IT IS BUILT.  On 2026-08-16 a revalidation over 965 systems delivered the number:
# 381 of 8244 judged donors wrongly hybridised = 4.6 %, on 232 of 960 systems =
# 24.2 %.  And at the same time ALL 31 crystal axes of the objective stood at +0.0.  Not
# because the switch were ineffective -- in the baseline `dhyb_n_judged: null` stands on all
# 960, the detector NEVER ran there --, but because NO axis reads `dhyb_*`.
# 381 real defects for which there is no axis are 381 defects against which no construction
# improvement would ever be measured.
#
# ⚠ AND THE HALF WAS INTENDED.  `donor_hyb_frame` has always carried `csd_syms=None,
# csd_P=None` in its signature -- and does not use them in the body A SINGLE TIME; the eye
# calls it without them anyway.  Third dark mechanism of the same day: the capability
# was there, the wiring was missing.
#
# WHAT IS MEASURED ABOVE AND WHAT HERE.  `donor_hyb_frame` asks: does the build lie in the
# BAND of the crystals in general?  Absolute statement, needs no crystal.  Here: did the
# build realise the hybridisation of THIS crystal?  That is the objective-function question
# -- and only that one belongs on a `_realized` axis.
#
# WITHOUT ATOM ASSIGNMENT.  Build and crystal atoms are not index-aligned, and the
# assignment is a separate error-prone problem (`find_ml_bond_length` threads three methods
# for it).  Instead of mapping, a SORTED PROFILE is formed per side: (donor element,
# #sigma partners, bucket, angle); the comparison is bucket-wise in sorted order.
#
# ORTHOGONAL TO THE NEIGHBOURING AXES.  If build and crystal have DIFFERENT donor buckets,
# that is a coordination or topology question -- it belongs to `coord_angle`, `poly_match`
# and `smiles_ccdc`, not here.  Then the axis delivers `None` ("not applicable") and drops
# out of the DENOMINATOR.  A denominator of non-applicable systems was on 2026-08-14 exactly
# the error that produced "reaches 0".
#
# THE TOLERANCE COMES FROM THE CRYSTALS, NOT FROM ME: half the p10-p90 span of the own
# bucket -- the crystals themselves say how much scatter is normal there.  Without a table
# `_RULE_BAND` applies, then the axis is NOT gate-capable, and `dhyb_source` says so.  (Until
# 2026-08-16 the detector delivered `source` and the harvest discarded it -- of all fields the
# one that decides gate capability.)


def _donor_profile(syms: Sequence[str], P) -> Optional[List[tuple]]:
    """Per donor: (donor element, #sigma partners, bucket, mean sigma angle), sorted."""
    P = np.asarray(P, dtype=float)
    dons = _donors_of(syms, P)
    if not dons:
        return None
    out: List[tuple] = []
    for (m, d, nb) in dons:
        ang = _mean_sigma_angle(P, d, nb)
        if ang is None:
            continue
        out.append((syms[d], len(nb), _bin_key(syms[d], len(nb), syms[m]), float(ang)))
    if not out:
        return None
    return sorted(out)


def _bucket_tol(key: str) -> float:
    """Half the p10-p90 span of the bucket -- the crystals determine the tolerance."""
    b = _BANDS.get(key)
    if not b:
        return _RULE_BAND
    _n, _p01, p10, _p50, p90, _p999 = b
    # A bucket with very few crystals can deliver an absurdly narrow span; bound it from
    # below so that the axis does not report measurement noise as a defect.
    return max(0.5 * (p90 - p10), 2.0)


def donor_hyb_realized_frame(syms, P, csd_syms, csd_P) -> Optional[bool]:
    """Did THIS frame realise the donor hybridisation of the crystal?

    None = not applicable (no donors, or other donor buckets than the crystal).
    """
    b = _donor_profile(syms, P)
    c = _donor_profile(csd_syms, csd_P)
    if not b or not c:
        return None
    if [(s, n, k) for s, n, k, _a in b] != [(s, n, k) for s, n, k, _a in c]:
        return None                      # other buckets -> another axis is responsible
    for (_s, _n, key, ab), (_s2, _n2, _k2, ac) in zip(b, c):
        if abs(ab - ac) > _bucket_tol(key):
            return False
    return True


def donor_hyb_realized(frames, csd_syms, csd_P) -> Dict:
    """Manifold semantics as for the other `_realized` axes: does the manifold CONTAIN a
    frame that hits the hybridisation of the crystal?

    `dhyb_n_comparable` = how many frames were comparable at all.  An empty counter is a
    statement about the MEASUREMENT, not about the build -- that is why it is carried along.
    """
    seen = 0
    hit = False
    for syms, P in frames:
        try:
            r = donor_hyb_realized_frame(syms, P, csd_syms, csd_P)
        except Exception:
            continue
        if r is None:
            continue
        seen += 1
        if r:
            hit = True
            break
    return {"donor_hyb_realized": (hit if seen else None),
            "dhyb_n_comparable": seen,
            "dhyb_source": ("band" if _BANDS else "rule")}


# =================================================================================================
# Derive the band FROM THE CRYSTALS -- the same form in which _torsion_bands.tsv came about
# =================================================================================================
def _xyz_frame0(path):
    with open(path) as fh:
        lines = fh.read().split("\n")
    try:
        n = int(lines[0].strip())
    except Exception:
        return None, None
    syms, pts = [], []
    for ln in lines[2:2 + n]:
        f = ln.split()
        if len(f) >= 4:
            syms.append(f[0])
            pts.append([float(f[1]), float(f[2]), float(f[3])])
    if len(syms) != n:
        return None, None
    return syms, np.array(pts, float)


def _crystal_files(corpus_dir: Optional[str] = None) -> List[str]:
    """All ``<id>.xyz`` files of the configured crystal corpus (see delfin.weddell._config)."""
    import glob
    d = corpus_dir or _config.crystal_dir()
    if not d:
        print("no crystal corpus configured (WEDDELL_CRYSTAL_DIR)")
        return []
    return sorted(glob.glob(os.path.join(d, "*.xyz")))


def derive_bands(n_max: int = 40000, out_path: Optional[str] = None,
                 corpus_dir: Optional[str] = None) -> int:
    """Derive the band table from the first ``n_max`` (sorted) crystals of ``corpus_dir``
    (default: the configured crystal corpus) and write it to ``out_path`` (default: the
    calibration folder of delfin.weddell._config)."""
    out_file = out_path or os.path.join(_config.calibration_dir(), _BAND_NAME)
    files = _crystal_files(corpus_dir)[:n_max]
    buckets: Dict[str, List[float]] = {}
    n_ok = 0
    for i, p in enumerate(files):
        if i % 5000 == 0:
            print(f"  {i}/{len(files)} ... {len(buckets)} bins, {n_ok} with donors", flush=True)
        syms, P = _xyz_frame0(p)
        if syms is None:
            continue
        try:
            dons = _donors_of(syms, P)
        except Exception:
            continue
        if not dons:
            continue
        n_ok += 1
        for (_m, d, nb) in dons:
            a = _mean_sigma_angle(P, d, nb)
            if a is not None:
                buckets.setdefault(_bin_key(syms[d], len(nb), syms[_m]), []).append(a)
    rows = []
    for k, vals in sorted(buckets.items()):
        if len(vals) < _MIN_BIN:
            continue
        v = sorted(vals)

        def q(f):
            return v[min(len(v) - 1, max(0, int(round(f * (len(v) - 1)))))]
        rows.append((k, len(v), q(0.001), q(0.10), q(0.50), q(0.90), q(0.999)))
    with open(out_file, "w") as fh:
        fh.write("# donor mean sigma-angle (METAL COUNTED), derived from the reference crystal corpus\n")
        fh.write(f"# {n_ok} crystals with metal-bound donors, min {_MIN_BIN} observations per bin\n")
        fh.write("bin\tn\tp0.1\tp10\tp50\tp90\tp99.9\n")
        for r in rows:
            fh.write("%s\t%d\t%.2f\t%.2f\t%.2f\t%.2f\t%.2f\n" % r)
    print(f"{len(rows)} bins from {n_ok} crystals -> {out_file}")
    return 0


def silence(n: int = 20000, offset: int = 60000) -> int:
    """SILENCE TEST on HELD-OUT crystals.

    The discipline of the project (calibrate_full): a detector must be silent on clean
    crystals before it may count hard.  On the CALIBRATION SET that is trivially satisfied --
    the bands are derived from it -- so here the measurement starts at `offset`, beyond the
    files that went into the table.  A detector that is silent only on its own training set
    has proven nothing.
    """
    files = _crystal_files()[offset:offset + n]
    if not files:
        print("no held-out files found")
        return 2
    n_seen = n_fire = 0
    n_don = n_bad_don = 0
    worst = []
    for i, p in enumerate(files):
        if i % 5000 == 0 and i:
            print(f"  {i}/{len(files)} ... {n_fire}/{n_seen} fire", flush=True)
        syms, P = _xyz_frame0(p)
        if syms is None:
            continue
        try:
            r = donor_hyb_frame(syms, P)
        except Exception:
            continue
        if not r:
            continue
        n_seen += 1
        n_don += int(r.get("n_judged", 0))
        n_bad_don += int(r.get("n_bad", 0))
        if r.get("n_bad", 0) > 0:
            n_fire += 1
            if len(worst) < 8:
                worst.append((os.path.basename(p)[:-4], r.get("worst_where"),
                              r.get("worst_kind"), r.get("worst_dev")))
    print()
    print("================ SILENCE TEST (held out) ================")
    print(f"  crystals with donors    {n_seen}")
    print(f"  of which fire           {n_fire}   = {100.0 * n_fire / max(1, n_seen):.2f} %")
    print(f"  donors judged           {n_don}")
    print(f"  of which outside band   {n_bad_don}  = {100.0 * n_bad_don / max(1, n_don):.3f} %")
    print(f"  (band width is p0.1..p99.9, by construction therefore ~0.2 % of the donors)")
    if worst:
        print("  examples:")
        for w in worst:
            print(f"    {w[0]:10} {str(w[1]):18} {str(w[2]):22} dev {w[3]}")
    return 0


if __name__ == "__main__":
    if len(sys.argv) > 1 and sys.argv[1] == "--calibrate":
        sys.exit(derive_bands(int(sys.argv[2]) if len(sys.argv) > 2 else 40000))
    if len(sys.argv) > 1 and sys.argv[1] == "--silence":
        sys.exit(silence(int(sys.argv[2]) if len(sys.argv) > 2 else 20000,
                         int(sys.argv[3]) if len(sys.argv) > 3 else 60000))
    print(__doc__)

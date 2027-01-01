#!/usr/bin/env python3
"""WEDDELL (the DELFIN eye) — reference-free core.  License-clean (no ccdc/mogul/grip; CCDC used
only OFFLINE to calibrate the baked-in thresholds), destined to become part of DELFIN.

Whole-system anomaly + realism score (user 2026-07-02: "anomalies in the whole system
must be detected" + "the most realistic structures in the manifold emitted first
... realistically ordered even before that").

ONE license-clean, reference-FREE score over the ENTIRE molecule — not just the coordination
sphere: every heavy bond vs its ideal length, every heavy angle vs its hybridisation ideal,
every non-bonded clash, and the coordination polyhedron CShM.  Two uses, one function:

  1. ANOMALY DETECTION (the eye): `realism_score` ~0 on a clean crystal; a distorted pi-system,
     an over-long substituent bond, a sharp collapse angle, or a clash ANYWHERE raises it, and
     `worst_anomalies` names exactly where (atoms + what is wrong).
  2. MANIFOLD ORDERING (construction): sort the built isomer/conformer manifold by this score
     ASCENDING -> the most realistic structure is emitted first in the trajectory, BEFORE the
     optional xTB rank/opt.  License-clean (delfin ideals + own CShM), so it can ship.

Calibrated so clean CCDC complexes score low (the ground-truth band); validated against the
CCDC/Mogul layer (gen_vs_ref, mogul_realism) where a crystal exists.
"""
from __future__ import annotations
import os, sys, math, functools
import numpy as np

# delfin ideals (_ideal_bond, _geometric_bonds, _is_metal), license-clean.  NATIVE import — no
# hard-coded path: works as-is when Weddell lives inside delfin; in a development tree the caller
# (eye.py / tests) puts delfin on sys.path.  Keep this module path-free.
import delfin.manta._bond_decollapse as bd
from delfin.crystaltables import table

try:
    from delfin.weddell.detectors import metric_coord_shape as _MCS  # license-clean CShM (own ideal polyhedra)
except Exception:
    _MCS = None

_VDW = {"H": 1.20, "C": 1.70, "N": 1.55, "O": 1.52, "F": 1.47, "P": 1.80, "S": 1.80,
        "Cl": 1.75, "Br": 1.85, "I": 1.98, "B": 1.92, "Si": 2.10, "Se": 1.90, "As": 1.85}
_METAL_VDW = 2.0

#: COD p99 for T-4, a fixed copy of the _cshm_bands.json value — registered at
#: module level so the slot exists without the fallback branch running (the
#: task's rule: embedded tables register themselves at the call).
_T4_HI = table("t4_hi_p99", default=19.8, source="COD",
               what="COD p99 for T-4, fixed copy from _cshm_bands.json (whole_system_anomaly)")

# Comprehensive covalent radii (Cordero 2008) so heavy main-group + metal bonds get a CORRECT
# ideal.  bd._ideal_bond falls back to 0.9 for elements missing from ITS table (In, Sn, Sb,
# Bi, Ga, Tl, Ge, Te, and the metals), which false-flags e.g. In-Cl 2.45 as STRETCHED vs a
# bogus 1.92 ideal (and the CCDC crystal scores it too -> a metric bug, calibrated away here).
_COVR = {"H": 0.31, "B": 0.84, "C": 0.76, "N": 0.71, "O": 0.66, "F": 0.57, "Si": 1.11,
         "P": 1.07, "S": 1.05, "Cl": 1.02, "Ga": 1.22, "Ge": 1.20, "As": 1.19, "Se": 1.20,
         "Br": 1.20, "In": 1.42, "Sn": 1.39, "Sb": 1.39, "Te": 1.38, "I": 1.39, "Tl": 1.45,
         "Pb": 1.46, "Bi": 1.48, "Sc": 1.70, "Ti": 1.60, "V": 1.53, "Cr": 1.39, "Mn": 1.50,
         "Fe": 1.42, "Co": 1.38, "Ni": 1.24, "Cu": 1.32, "Zn": 1.22, "Y": 1.90, "Zr": 1.75,
         "Nb": 1.64, "Mo": 1.54, "Ru": 1.46, "Rh": 1.42, "Pd": 1.39, "Ag": 1.45, "Cd": 1.44,
         "Hf": 1.75, "Ta": 1.70, "W": 1.62, "Re": 1.51, "Os": 1.44, "Ir": 1.41, "Pt": 1.36,
         "Au": 1.36, "Hg": 1.32,
         # lanthanides + actinides (Cordero 2008) — DELFIN's bd._is_metal knows only La/Ce, so
         # U/Gd/Dy/Nd/Th/Eu/Yb f-block M-L bonds (U-O 2.3, Gd-Cl 2.65, Dy-O 2.3) were mis-read as
         # covalent and false-flagged "TORN" (~10% of clean CCDC).  Full f-block radii + _is_metal below.
         "La": 2.07, "Ce": 2.04, "Pr": 2.03, "Nd": 2.01, "Pm": 1.99, "Sm": 1.98, "Eu": 1.98,
         "Gd": 1.96, "Tb": 1.94, "Dy": 1.92, "Ho": 1.92, "Er": 1.89, "Tm": 1.90, "Yb": 1.87,
         "Lu": 1.87, "Ac": 2.15, "Th": 2.06, "Pa": 2.00, "U": 1.96, "Np": 1.90, "Pu": 1.87,
         "Am": 1.80, "Cm": 1.69, "Bk": 1.68, "Cf": 1.68,
         # s-block + Al (Cordero) — bd._is_metal ALSO misses every alkali/alkaline-earth; their
         # long IONIC M-L bonds (Na-O 2.4, K-O 2.7, Ca-O 2.4) were likewise mis-flagged as torn.
         "Li": 1.28, "Na": 1.66, "K": 2.03, "Rb": 2.20, "Cs": 2.44, "Be": 0.96, "Mg": 1.41,
         "Ca": 1.76, "Sr": 1.95, "Ba": 2.15, "Al": 1.21}
_FBLOCK = set("La Ce Pr Nd Pm Sm Eu Gd Tb Dy Ho Er Tm Yb Lu "
              "Ac Th Pa U Np Pu Am Cm Bk Cf Es Fm Md No Lr".split())  # complete f-block
_SBLOCK = set("Li Na K Rb Cs Fr Be Mg Ca Sr Ba Ra Al".split())        # alkali/alkaline-earth + Al
_HEAVY_METALLOID = set("B In Sn Sb Bi Ga Tl Ge As Te Pb Se".split())  # metalloid donors: M-E target unreliable
_HYPERVALENT_TERM = frozenset("As Se Br Sb Te I Bi".split())  # heavy p-block, stereo-active lone pair ->
#   see-saw / psi-TBP / pyramidal terminal groups (R-TeCl3, SeO3, IO3): NOT tetrahedral (core FP audit)


def _is_metal(sym):
    """Complete metal test for the eye: DELFIN's bd._is_metal recognises La/Ce + the d-block but
    MISSES most lanthanides, all actinides, AND the entire s-block (Na/K/Ca/Mg/Li...). A missed
    ionic centre makes its long M-L bonds look like torn covalent bonds. Union closes the hole."""
    return bd._is_metal(sym) or sym in _FBLOCK or sym in _SBLOCK
# STRONG-FIELD 4d/5d d8 only — Pd(II)/Pt(II)/Au(III)/Rh(I)/Ir(I) at CN4 are square-planar in
# essentially every crystal, never Td, so a Td build for THESE is a real anomaly.  Ni(II) is
# d8 too but LIGAND-FIELD-DEPENDENT (Td for weak-field/bulky NiCl4^2-, NiBr2(PPh3)2; SP-4 only
# for strong-field Ni(CN)4^2-, Ni(dmg)2) — so Ni is EXCLUDED: a tetrahedral Ni(II) is NOT an
# anomaly and must not be flagged.  Pd(0)/Pt(0) are d10 (tetrahedral) — the flag never fires
# on them because their build is Td and the term only compares an already-seated shape.
# Only Pd(II)/Pt(II) are RELIABLY square-planar at CN4 (strong-field 4d/5d d8) — a tetrahedral
# Pd(II)/Pt(II) build is a genuine anomaly.  Au/Rh/Ir were REMOVED: 4-coordinate Au is usually
# Au(I) d10 ([Au(PR3)4]+ is tetrahedral, correct), and Rh(I)/Ir(I) go tetrahedral with bulky/
# special ligands (boryls, bulky phosphines) — real tetrahedral crystals the flag mis-called
# "must be square-planar" (reference crystals with Au, Rh and Ir centres, all real Td ground truth).
_SP4_METALS = frozenset(("Pd", "Pt"))


@functools.lru_cache(maxsize=None)
def _ideal(a, b):                                  # pure element-pair -> ideal length; memoised
    if a in _COVR and b in _COVR:                  # (called ~700k times/measurement -> cache it)
        return _COVR[a] + _COVR[b]
    return bd._ideal_bond(a, b)

# tolerances (fractions / degrees) — calibrated so clean CCDC scores ~0
_BOND_TOL = table("whole_system_anomaly._BOND_TOL", default=0.08, source="CSD-legacy",
                  what="|d-ideal|/ideal below this = no penalty (whole_system_realism bond axis)")          # |d-ideal|/ideal below this = no penalty (thermal/crystal spread)
_BOND_FLAG = table("whole_system_anomaly._BOND_FLAG", default=0.15, source="CSD-legacy",
                   what="|d-ideal|/ideal above this = a named bond anomaly (whole_system_realism)")         # above this = a named bond anomaly
_CLASH_FRAC = table("whole_system_anomaly._CLASH_FRAC", default=0.72, source="CSD-legacy",
                    what="non-bonded heavy-atom clash: distance below this x (vdW_i + vdW_j) (whole_system_realism)")        # non-bonded heavy pair < this*(vdW_i+vdW_j)/... -> clash (see below)
_ANGLE_HARD = table("whole_system_anomaly._ANGLE_HARD", default=75.0, source="CSD-legacy",
                    what="heavy-heavy-heavy angle below this = implausible for any hybridisation (whole_system_realism)")        # heavy-heavy-heavy angle below this = implausible for any hybridisation
_SP3_VERIFY = table("whole_system_anomaly._SP3_VERIFY", default=0.92, source="CSD-legacy",
                    what="sp3 donor verify: the single heavy substituent must be a SINGLE bond (whole_system_realism)")
_SP3_DONOR_CUTS = table("whole_system_anomaly._SP3_DONOR_CUTS", default={"Si": 167.0, "default": 135.0}, source="CSD-legacy",
                        what="linear seating angle cuts for the sp3 M-C-X donor (neosilyl p99.9=167, others 135)")
# WEDDELL_COD_RECAL (family "bond"): the neosilyl M-C-Si p99.9 measured on the COD (slot
# cod_recal.neosilyl_mcsi_max), never below the cut above (a new element: never below the "default" cut).
from delfin.weddell.detectors import _cod_recal as _CR  # noqa: E402
_SP3_DONOR_CUTS = _CR.recal_dict("neosilyl_mcsi_max", "bond", _SP3_DONOR_CUTS,
                                 default=_SP3_DONOR_CUTS["default"]) or _SP3_DONOR_CUTS
_NEOSILYL_MAX = _SP3_DONOR_CUTS.get("Si")   # the sp3-carbon donor M-C-Si ceiling in use (neosilyl)

# ---- p99.9 CORE recalibration (env DELFIN_CORE_P999; default OFF -> byte-identical) -------------
# The hand-tuned constants above (_BOND_TOL / _BOND_FLAG / 0.72 collapse; _ANGLE_HARD / dev>15 /
# dev>30) are deliberately conservative -> the CORE is 0/60 clean-CCDC but MISSES the defective
# tail (bad refinement / disorder).  With DELFIN_CORE_P999=1 the bond + angle penalty AND hard-flag
# thresholds switch to DATA-derived p99.9 TAIL bands measured over the FULL clean CCDC
# (an offline calibration script writes the optional module _core_p999_bands.py, which is not part
# of the distribution): silent on ~99.9% of good crystals, FIRES
# on the defective ~0.1% tail AND on broken builds.  BIDIRECTIONAL: bonds carry a stretch (too-long)
# AND a compress (too-short) band; angle dev covers sharp AND wide.  When off, NOTHING below is
# imported or referenced -> the hand-tuned clean-CCDC calibration is byte-identical.
_CORE_P999 = os.environ.get("DELFIN_CORE_P999", "0") == "1"
_CORE_CHEM = os.environ.get("DELFIN_EYE_CORE_CHEM", "0") == "1"   # 17.09.2026: cluster vertices, SMILES flat rings


_HEAVY_SEC = set("S Se Te P As Sb Bi Br I Si Ge Sn Pb".split())


def _secondary_pair(syms, D, i, j):
    """A heavy p-block contact clearly longer than a covalent bond (> 1.12 x ideal): a secondary
    bond (Te...I networks, Se...Se), whose angles are not VSEPR angles (17.09.2026)."""
    if syms[i] not in _HEAVY_SEC and syms[j] not in _HEAVY_SEC:
        return False
    ideal = _ideal(syms[i], syms[j]) or 0.0
    return ideal > 0 and float(D[i, j]) > 1.12 * ideal
if _CORE_P999:
    try:
        # the band module is generated locally (see delfin.weddell._config); absent -> off
        from delfin.weddell import _config as _wcfg
        _p999 = _wcfg.load_calibration_module("_core_p999_bands")
        if _p999 is None:
            raise ImportError("_core_p999_bands not generated")
        _BOND_P999 = _p999.BOND_P999
        _ANGLE_P999 = _p999.ANGLE_P999
        _G_STRETCH = _p999.GLOBAL_BOND_STRETCH_P999
        _G_COMPRESS = _p999.GLOBAL_BOND_COMPRESS_P999
        _G_ANGLE = _p999.GLOBAL_ANGLE_DEV_P999
    except Exception:
        _CORE_P999 = False   # bands missing -> fall back to the hand-tuned core (byte-identical)


def _bond_bands(a, b):
    """(stretch_p999, compress_p999) signed-rel tail bands for an element pair (measured or global).
    stretch = p99.9 of (d-ideal)/ideal (too-long); compress = -(p0.1) magnitude (too-short)."""
    return _BOND_P999.get((a, b) if a <= b else (b, a), (_G_STRETCH, _G_COMPRESS))


def _angle_band(nheavy, el):
    """p99.9 angle-deviation band (deg) for a (coordination-number, element) hyb bucket, or global."""
    return _ANGLE_P999.get(f"{nheavy}|{el}", _G_ANGLE)


def _read_frame0(path):
    L = open(path).read().splitlines()
    n = int(L[0].split()[0]); s = []; P = []
    for ln in L[2:2 + n]:
        t = ln.split()
        if len(t) >= 4:
            s.append(t[0]); P.append([float(x) for x in t[1:4]])
    return s, np.array(P)


def _neighbors(syms, P):
    bonds = bd._geometric_bonds_frame(syms, P)
    nbr = [[] for _ in syms]
    for i, j in bonds:
        nbr[i].append(j); nbr[j].append(i)
    return bonds, nbr


def _expected_angle(nheavy):
    """Hybridisation-ideal heavy-X-heavy angle from the number of heavy neighbours."""
    return {1: 120.0, 2: 118.0, 3: 120.0, 4: 109.5, 5: 90.0, 6: 90.0}.get(nheavy, 109.5)


def whole_system_realism(syms, P, top=6, arom_rings=None, flat_ring_kinds=None):
    """Reference-free whole-molecule realism score (0 = ideal) + ranked anomalies."""
    n = len(syms)
    # precompute the full pairwise distance matrix ONCE (vectorised) and read D[i,j] in the loops
    # below instead of scalar np.linalg.norm calls.  Bit-identical values (sqrt of the same three
    # squared components) so the eye's numbers are unchanged (guarded: the collapsed reference
    # case scores 57.6, clean-CCDC 3/60).  NB: the real per-frame cost is _geometric_bonds + the CShM coord-shape
    # term, not these norms — see the memoised _ideal and the coord-shape caching.
    P = np.asarray(P, dtype=float)
    _diff = P[:, None, :] - P[None, :, :]
    D = np.sqrt((_diff * _diff).sum(-1))
    bonds, nbr = _neighbors(syms, P)
    # cis-ligand detection: for each atom, which metals it is COORDINATED to (within a generous
    # M-X coordination distance).  Two atoms sharing a coordinated metal are cis-ligands, NOT
    # bonded to each other (NbCl4: cis Cl-Cl 2.57 A mis-read as a stretched Cl-Cl bond).
    _metals = [k for k in range(len(syms)) if _is_metal(syms[k])]
    _coordM = [set() for _ in syms]
    if _metals:
        for a in range(len(syms)):
            if syms[a] == "H" or _is_metal(syms[a]):
                continue
            for m in _metals:
                if float(D[a, m]) < 3.0:
                    _coordM[a].add(m)
    anomalies = []
    bond_pen = 0.0; n_bond_anom = 0
    # --- every heavy-heavy bond vs its ideal length (whole system, not just M-D) ---
    # BOND-ORDER-AWARE: _ideal_bond is a SINGLE-bond length, so a double/aromatic bond is
    # legitimately SHORTER (C=C 1.34, aromatic C~C 1.39 vs 1.52).  The real defect is a
    # STRETCHED/broken bond (too long = detached) or an absurd COLLAPSE (< 0.72*ideal).
    for i, j in bonds:
        if syms[i] == "H" or syms[j] == "H":
            continue
        # metal-ligand bonds are judged ONLY by the metal-aware M-D term below (which knows
        # multiple bonds are legitimately short: uranyl U=O 1.75, Re=O 1.66, W#N 1.75).  The
        # generic single-bond covalent ideal here would false-flag those as COLLAPSED.
        if _is_metal(syms[i]) or _is_metal(syms[j]):
            continue
        d = float(D[i, j])
        # exclude 1-3 (geminal) pairs mis-detected as bonds: heavy elements (P-C 2.29, As-C
        # 2.44 cutoffs) let _geometric_bonds catch the 1-3 CLOSURE across a shared neighbour
        # (P...C at 2.34 across a common carbon) -> a false STRETCHED flag.  A pair is a 1-3
        # if a common neighbour k reaches BOTH ends via strictly SHORTER legs (a genuine
        # 3-membered ring has legs ~= the bond, so it is preserved).
        if any(float(D[i, k]) < d - 0.05
               and float(D[j, k]) < d - 0.05
               for k in (set(nbr[i]) & set(nbr[j]))):
            continue
        if (_coordM[i] & _coordM[j]) and d >= 1.3:      # cis-ligand pair at a PLAUSIBLE contact
            continue                                    # (NbCl4 cis Cl-Cl 2.57); but an OVERLAPPING
            #                                             cis pair (a built Br-Br at 0.98) is a REAL
            #                                             collapse -> keep it flagged (d < 1.3).
        ideal = _ideal(syms[i], syms[j]) or 1.5
        # p99.9 CORE recalibration (DELFIN_CORE_P999): the four locals below are the ORIGINAL
        # literals when OFF (byte-identical) and the per-pair p99.9 tail bands when ON — stretch
        # onset == flag == p99.9 upper; collapse trigger = 1-compress with offset compress (p0.1
        # lower).  So ON fires on the defective 0.1% tail in BOTH directions per element pair.
        if _CORE_P999:
            _s_on, _cb = _bond_bands(syms[i], syms[j])
            _s_flag = _s_on; _c_trig = 1.0 - _cb; _c_off = _cb
        else:
            _s_on = _BOND_TOL; _s_flag = _BOND_FLAG; _c_trig = 0.72; _c_off = 0.28
        if _CORE_CHEM and not _is_metal(syms[i]) and not _is_metal(syms[j]) and (_secondary_pair(syms, D, i, j) or \
                sum(1 for k in nbr[i] if syms[k] != "H") >= 5 or sum(1 for k in nbr[j] if syms[k] != "H") >= 5):
            continue                                    # cluster vertex (carborane / borane cage): no 2-centre ideal
        if d > ideal * (1 + _s_on):                     # over-long = stretched / breaking
            rel = (d - ideal) / ideal
            bond_pen += (rel - _s_on) ** 2
            if rel > _s_flag:
                n_bond_anom += 1
                anomalies.append((rel, "bond", f"{syms[i]}{i}-{syms[j]}{j}",
                                  f"{d:.2f}A vs ideal {ideal:.2f} (STRETCHED +{d-ideal:.2f})"))
        elif d < _c_trig * ideal:                       # absurdly short = collapsed / fused
            # A real triple bond is ~0.77*ideal (C#C 1.20/1.52); < 0.72*ideal is a genuine
            # collapse, and a CATASTROPHIC overlap (Br-Br 0.98 = 0.41*ideal, atoms inside each
            # other) must score huge — the eye was near-blind to a 4-atom core collapse in one build
            # (scored 1.6).  Steep severity so a total collapse dominates the score + ranks first.
            rel = (ideal - d) / ideal                   # 0.28 .. 0.6+
            sev = (rel - _c_off) / 0.10
            bond_pen += sev ** 2
            n_bond_anom += 1
            anomalies.append((5.0 + rel, "bond", f"{syms[i]}{i}-{syms[j]}{j}",
                              f"{d:.2f}A vs ideal {ideal:.2f} (COLLAPSED -{ideal-d:.2f})"))
    # --- every heavy angle vs its hybridisation ideal + hard implausible-angle flag ---
    angle_pen = 0.0; n_angle_anom = 0
    for c in range(n):
        # electron-deficient boron (borane/carborane, 3-center-2-electron) never follows
        # molecular angle ideals — acute ~60deg cluster angles are correct, so skip B centers.
        if syms[c] == "H" or syms[c] == "B" or _is_metal(syms[c]):
            continue
        hv = [k for k in nbr[c] if syms[k] != "H" and not _is_metal(syms[k])]
        if len(hv) < 2:
            continue
        # cluster/hypervalent vertices (>=5 heavy neighbours) likewise have non-molecular
        # geometry (judged by CShM if metal); skip the hybridisation-ideal angle check.
        if len(hv) >= 5:
            continue
        exp = _expected_angle(len(hv))
        # A 2-heavy-neighbour centre is HYBRIDISATION-AMBIGUOUS from geometry alone: it can be sp3-bent
        # (~109, e.g. ether O / amine N), sp2 (~120), OR sp-linear (~180: nitrile R-C#N, iso(thio/seleno)
        # cyanate N=C=O/S/Se, azide, allene/cumulene C=C=C).  Bond-length proxies conflate them (a short
        # C=O sp2 carbonyl vs a short C#N sp nitrile), so judge a 2-coordinate angle against the NEAREST
        # valid ideal {109.5,120,180} and flag only genuinely-off angles.  Fixes the linear-NCSe crystal
        # false-positive (an isoselenocyanate crystal: angle-pen 4.47->0) WITHOUT the aromatic/carbonyl FP a bond-order guess
        # introduced.  (Well-defined >=3-neighbour centres keep their exact _expected_angle.)
        _two_coord = (len(hv) == 2)
        # ELEMENT-AWARE VSEPR for a 2-coordinate centre (lone pairs count!): the
        # allowed ideal depends on the element, and some geometries are FORBIDDEN.
        #  * O/S/Se/Te (2 bonds + 2 lone pairs -> 4 domains): BENT ~109 ONLY --
        #    an ether/thioether -O-/-S- is NEVER linear; a build that makes it
        #    180deg is a real defect the old 'nearest of {109,120,180}' excused.
        #  * C (2 heavy nb): sp2 ~120 (ring/ene) or sp ~180 (alkyne/cumulene/
        #    nitrile/iso(thio)cyanate) -- linear allowed.
        #  * N (2 bonds, 1 lone pair): sp2 ~120 (imine/aromatic) or, rarely, sp
        #    ~180 (azide/diazo central) -- keep both; bent ~109 also ok (amine-).
        #  * P/As (2 bonds, 1 lp): bent ~95-109, not linear.
        if _two_coord:
            _ce = syms[c]
            if _ce in ("O", "S", "Se", "Te"):
                _allowed = (109.5,)
            elif _ce == "C":
                _allowed = (120.0, 180.0)
            elif _ce in ("P", "As", "Sb"):
                _allowed = (95.0, 109.5)
            elif _ce == "N":
                _allowed = (109.5, 120.0, 180.0)
            else:
                _allowed = (109.5, 120.0, 180.0)
        # p99.9 CORE recalibration (DELFIN_CORE_P999): OFF -> original literals (15 soft / 30 steep)
        # => byte-identical; ON -> the (coordination-number, element) p99.9 angle-dev band (silent
        # below it, penalise + flag above it -> fires on the defective 0.1% tail, sharp AND wide).
        if _CORE_P999:
            _a_soft = _angle_band(len(hv), syms[c]); _a_steep = _a_soft
        else:
            _a_soft = 15; _a_steep = 30
        for a in range(len(hv)):
            for b in range(a + 1, len(hv)):
                # 3-membered ring (cyclopropane/epoxide/aziridine): the two neighbours are
                # themselves bonded, so the ~60deg angle is REAL geometry, not a defect
                # (a three-membered-ring crystal scores it identically -> a metric false-positive).
                if hv[b] in nbr[hv[a]]:
                    continue
                # 4-membered CHELATE / ring bite: a,b not directly bonded but share a common ring atom
                # k!=c (amidinate N-C-N ~70deg, diphosphene C-P-P ~65deg, S,N-heterocycle).  The narrow
                # BITE is REAL ring geometry the CCDC crystal scores identically; a genuine collapse (two
                # unrelated donors rammed together) shares no ring atom and still fires -- core FP audit.
                if any(k != c and k in nbr[hv[b]] for k in nbr[hv[a]]):
                    continue
                v1 = P[hv[a]] - P[c]; v2 = P[hv[b]] - P[c]
                nn = np.linalg.norm(v1) * np.linalg.norm(v2)
                if nn < 1e-9:
                    continue
                ang = math.degrees(math.acos(max(-1, min(1, float(np.dot(v1, v2) / nn)))))
                dev = (min(abs(ang - t) for t in _allowed)
                       if _two_coord else abs(ang - exp))
                if dev > _a_soft:
                    angle_pen += ((dev - _a_soft) / 30.0) ** 2
                # SEVERE VSEPR distortion (dev > 30deg) is UNAMBIGUOUSLY broken —
                # a real crystal never bends an sp3/sp2 body that far (CF3 F-C-F
                # ~157deg, SO3 O angles, an aromatic C forced out of plane, a
                # decoordinated donor left at a nonsensical angle).  The soft term
                # above under-weighted these (47deg -> only 1.1), so add a steep
                # term that fires ONLY past 30deg (clean-CCDC sp3 dev stays <~20deg
                # -> FP-safe) so every broken VSEPR body crosses into "broken".
                if dev > _a_steep:
                    angle_pen += ((dev - _a_steep) / 12.0) ** 2
                if _CORE_P999:
                    # BIDIRECTIONAL hard flag: any dev beyond the p99.9 band (sharp OR wide) fires,
                    # replacing the sharp-only ang<75 line (which missed too-WIDE defects).
                    if dev > _a_soft:
                        n_angle_anom += 1
                        anomalies.append((1.0 + (dev - _a_soft) / 30.0, "angle",
                                          f"{syms[hv[a]]}{hv[a]}-{syms[c]}{c}-{syms[hv[b]]}{hv[b]}",
                                          f"{ang:.0f}deg (dev {dev:.0f} > p99.9 band {_a_soft:.0f})"))
                elif ang < _ANGLE_HARD and not (_CORE_CHEM and (_secondary_pair(syms, D, c, hv[a]) or _secondary_pair(syms, D, c, hv[b]))):
                    n_angle_anom += 1
                    anomalies.append((1.0 + (_ANGLE_HARD - ang) / 30.0, "angle",
                                      f"{syms[hv[a]]}{hv[a]}-{syms[c]}{c}-{syms[hv[b]]}{hv[b]}",
                                      f"{ang:.0f}deg (implausibly sharp)"))
    # --- terminal EX3-group tetrahedral integrity (CF3 / CCl3 / CH3 / SO3 ...) ---
    # A central atom carrying >=3 TERMINAL neighbours of the SAME element is a
    # rigid group that in a real crystal is ALWAYS near its VSEPR ideal (CF3
    # F-C-F ~109.5, SO3 O-S-O ~109-113).  The construction sometimes emits it
    # grossly distorted (a built CF3 with F-C-F up to 157deg) and the generic angle
    # term under-weighted it.  Any intra-group X-E-X angle > 25deg off ideal is
    # unambiguously broken (these groups do not legitimately bend that far), so
    # flag it steeply -- FP-safe.
    for c in range(n):
        if syms[c] == "H" or _is_metal(syms[c]):
            continue
        groups = {}
        for k in nbr[c]:
            if _is_metal(syms[k]):
                continue
            heavy_nb = [x for x in nbr[k] if syms[x] != "H" and not _is_metal(syms[x])]
            if len(heavy_nb) <= 1:               # terminal atom (only c as heavy nb)
                groups.setdefault(syms[k], []).append(k)
        for el, members in groups.items():
            if len(members) < 3:
                continue
            # HYPERVALENT / electron-deficient centres do NOT obey the tetrahedral ideal, so their large
            # intra-group angles are REAL, not a distorted CF3/SO3: B clusters (3c-2e, terminal H 80-104deg),
            # a heavy p-block chalcogen/pnictogen/halogen with a stereo-active lone pair (R-TeCl3 see-saw),
            # or a centre with >=5 sigma neighbours (SF6/PF6/SiF6 octahedral) -- core FP audit 2026-07-15.
            if syms[c] == "B" or syms[c] in _HYPERVALENT_TERM:
                continue
            if sum(1 for k in nbr[c] if not _is_metal(syms[k])) >= 5:
                continue
            # H terminal groups (CH3/NH3/...) ARE checked — in a construction the
            # H is placed geometrically so a distorted methyl is a real defect;
            # crystal riding-model H sit tetrahedral too so it stays FP-safe.
            worst = 0.0
            for a in range(len(members)):
                for b in range(a + 1, len(members)):
                    v1 = P[members[a]] - P[c]; v2 = P[members[b]] - P[c]
                    nn = np.linalg.norm(v1) * np.linalg.norm(v2)
                    if nn < 1e-9:
                        continue
                    ang = math.degrees(math.acos(max(-1, min(1, float(np.dot(v1, v2) / nn)))))
                    worst = max(worst, abs(ang - 109.5))
            if worst > 25:
                angle_pen += ((worst - 25) / 12.0) ** 2
                anomalies.append((worst / 30.0, "termgroup",
                                  f"{el}{len(members)}-{syms[c]}{c}",
                                  f"X-E-X {worst:.0f}deg off tetrahedral"))
    # --- non-bonded clashes ANYWHERE (whole system) ---
    # HEAVY-only (X-ray H is unreliable + construction normalises it) and excluding 1-2
    # (bonded) AND 1-3 (geminal, share a common neighbour ~2.4A) pairs, which are legitimately
    # close and would otherwise flood the count on clean crystals.
    bondset = {(min(i, j), max(i, j)) for i, j in bonds}
    geminal = set()
    for c in range(n):
        hv = nbr[c]
        for a in range(len(hv)):
            for b in range(a + 1, len(hv)):
                geminal.add((min(hv[a], hv[b]), max(hv[a], hv[b])))
    clash_pen = 0.0; n_clash = 0
    # TORN BONDS / ripped rings (cyclohexane, crown ether, any ring/chain): the bond term only
    # checks DETECTED bonds, so a bond stretched PAST the detection cutoff (a ripped ring: C-C at
    # 2.2 A vs 1.52) turns invisible.  A non-bonded, non-1-3-geminal heavy pair in the "no man's
    # land" — d/ideal in [1.2,1.5] AND absolute d < 2.7 A (too far to be a bond, too close to be a
    # real non-bonded contact) — is a torn bond.  Reference-free; clean-CCDC 0/60 false positives.
    torn_pen = 0.0
    for i in range(n):
        # metals excluded: a metal-ligand contact is a DATIVE bond (judged by the coord/CShM
        # term + M-D realism), NOT a vdW clash — vdW radii don't apply to coordinate bonds.
        if syms[i] == "H" or _is_metal(syms[i]):
            continue
        vi = _VDW.get(syms[i], 1.7)
        for j in range(i + 1, n):
            if syms[j] == "H" or _is_metal(syms[j]) or (i, j) in bondset or (i, j) in geminal:
                continue
            vj = _VDW.get(syms[j], 1.7)
            d = float(D[i, j])
            _ti = _ideal(syms[i], syms[j])
            # torn bond (ring/chain ripped open) — but NOT a cis-donor pair: two donors bound to the
            # SAME metal sit ~2.5-2.9 A apart (cis) and are legitimately non-bonded (a cis O-O and a
            # cis Cl-O pair in reference crystals were mis-flagged as tears).  Exclude when both share a coordinated metal.
            # Mild tear (ratio 1.2-1.5, a bond stretched just past the detection cutoff) — caught.
            # NOTE: gross tears (ratio 1.5-1.9) are NOT flagged here: at 2.2-2.7 A clean crystals
            # have MANY legitimate 2nd-sphere non-bonded heavy pairs, so widening the window floods
            # false positives (26.8% on the 600-CCDC audit).  A gross tear usually goes ALL the way
            # (fragment detaches, d>>3) and is caught by the decoord/topology_loss terms instead.
            if (d < 2.7 and _ti and 1.2 <= d / _ti <= 1.5
                    and not (_coordM[i] & _coordM[j])
                    and syms[i] not in _HEAVY_METALLOID and syms[j] not in _HEAVY_METALLOID):
                torn_pen += 1.0
                anomalies.append((3.0, "torn", f"{syms[i]}{i}-{syms[j]}{j}",
                                  f"ring/chain TORN: {d:.2f}A (should be bonded ~{_ti:.2f})"))
            lim = _CLASH_FRAC * (vi + vj)
            if d < lim and d > 0.3:
                sev = (lim - d) / lim
                clash_pen += sev ** 2
                if sev > 0.15:
                    n_clash += 1
                    anomalies.append((1.0 + sev, "clash", f"{syms[i]}{i}...{syms[j]}{j}",
                                      f"{d:.2f}A ({100*d/(vi+vj):.0f}% vdW)"))
    # --- coordination polyhedron distortion (CShM beyond the COD real-crystal band) ---
    # Use metric_coord_shape's COD-p99-calibrated violation, NOT a flat CShM cut — real
    # crystals are routinely distorted (Jahn-Teller, low symmetry) up to the COD band.
    coord_pen = 0.0; coord_info = None; geom_pen = 0.0
    if _MCS is not None:
        try:
            # coord_shape is the single most expensive term (CShM = Kabsch/SVD over polyhedron
            # permutations).  coord_shape_violations() re-runs coord_shape() internally, so calling
            # BOTH ran the whole CShM twice per frame.  Compute it ONCE and derive the COD-p99
            # violation inline (identical to coord_shape_violations: shape's _CSHM_BANDS upper).
            for rec in _MCS.coord_shape(syms, P):
                cs = rec.get("cshm")
                if cs is None:
                    continue
                if coord_info is None or cs > (coord_info[1] or 0):
                    coord_info = (rec.get("shape"), cs)
                band = _MCS._CSHM_BANDS.get(rec.get("shape", ""))
                if band and cs > band[1]:                # exceeds the COD p99 band = real distortion
                    p99 = band[1]; over = cs - p99
                    coord_pen += (over / 5.0) ** 2
                    anomalies.append((1.0 + over / 5.0, "coord",
                                      f"{syms[rec['metal']]}{rec['metal']}",
                                      f"CShM {cs:.1f} > COD-p99 {p99:.1f} ({rec.get('shape')})"))
                # d8 CN4 geometry.  Pd/Pt at CN4 are USUALLY square-planar, but a build seated as
                # a CLEAN tetrahedron is a REALISTIC alternative coordination polyhedron, NOT a
                # defect (governing principle 2026-07-17: DELFIN builds the COMPLETE realistic
                # space — credit ANY VSEPR-realistic geometry; the crystal's SP-4 is ONE anchor,
                # not the only correct answer; "no defect, simply Td").  So the d8→SP-4
                # preference must NEVER add a HARD realism penalty on a Td that is close to the
                # canonical tetrahedron (low CShM).  We fire ONLY when the build is near NEITHER
                # canonical CN4 form — its T-4 fit is ALSO outside the COD real-crystal band —
                # i.e. genuinely distorted (which the general coord-distortion term flags too).
                ca = rec.get("cshm_all")
                if ca and rec.get("CN") == 4 and syms[rec["metal"]] in _SP4_METALS:
                    _sp = ca.get("SP-4 square planar", 99.0); _td = ca.get("T-4 tetrahedron", 99.0)
                    if _td < _sp:
                        # ENV-GATED (default OFF, byte-identical legacy path) because this term
                        # feeds realism_score → frame ranking (gate-adjacent).  With
                        # DELFIN_EYE_D8_TD_OK=1 a CLEAN d8 Td (T-4 within the COD real-crystal
                        # band) is treated as a REALISTIC alternative polyhedron and NOT flagged
                        # (governing principle 2026-07-17: credit ANY VSEPR-realistic geometry;
                        # the crystal's SP-4 is ONE anchor — "no defect, simply Td").  Then
                        # the hard flag fires ONLY when the build is near NEITHER canonical CN4
                        # form (T-4 ALSO outside the band = genuinely distorted).  Legacy: always.
                        _fire = True
                        if os.environ.get("DELFIN_EYE_D8_TD_OK") in ("1", "true", "on"):
                            try:
                                _t4_hi = _MCS._CSHM_BANDS.get("T-4 tetrahedron")[1]
                            except Exception:
                                _t4_hi = _T4_HI
                            _fire = _td > _t4_hi
                        if _fire:
                            geom_pen += min((_sp - _td) / 5.0, 5.0)
                            anomalies.append((2.5, "geom", f"{syms[rec['metal']]}{rec['metal']}",
                                              f"d8 {syms[rec['metal']]} CN4 built TETRAHEDRAL "
                                              f"(T-4 {_td:.1f} < SP-4 {_sp:.1f}); must be square-planar"))
        except Exception:
            pass
    # --- M-D length vs the license-clean seating target ---
    # Dative M-D bonds are (correctly) excluded from the heavy-bond term above, so without
    # THIS term the realism score is blind to a collapsed/stretched M-D — and the manifold
    # frame-0 ordering would prefer a clean-ligand-but-short-M-D frame (seen on one reference case).  Penalise
    # |M-D - target|/target beyond a thermal/crystal tolerance so the ordering drives toward
    # the correct coordination distance and localizes a wrong M-D.
    md_pen = 0.0
    try:
        from delfin.smiles_converter import _get_ml_bond_length as _mdt
    except Exception:
        _mdt = None
    if _mdt is not None:
        for m in range(n):
            # only TRUE transition/f metals are coordination centres for the M-D target check;
            # a heavy metalloid (Sb/Sn/Bi/As/...) that bd counts as a "metal" is a DONOR, not a
            # centre, and its M-E target is unreliable (an Sb-C in a reference crystal fires on the crystal too).
            if not _is_metal(syms[m]) or syms[m] in _HEAVY_METALLOID:
                continue
            for j in range(n):
                # skip heavy-metalloid "donors" (In/Sn/Sb/Bi/Ga/Tl/Ge/As/Te/Pb/Se bonded to a
                # TM): these are metal-metalloid bonds whose _get_ml_bond_length target is
                # unreliable (a Ru-In crystal: target 3.33 vs real 2.66 -> false COLLAPSE on the
                # crystal too), not a normal dative M-D.
                if (j == m or syms[j] == "H" or _is_metal(syms[j])
                        or syms[j] in _HEAVY_METALLOID):
                    continue
                d = float(D[j, m])
                # metal-OXO / NITRIDO / IMIDO / DIAZENIDO / NITROSYL: a terminal O (oxo) OR an N with
                # <=1 non-metal heavy neighbour sitting SHORT (< 1.90 A) is a legitimately short
                # MULTIPLE bond (Re=O 1.66, V=O 1.56, W#N/W=N-R 1.75, W=N-N diazenido 1.76, Fe-NO
                # 1.58) -> NOT a collapse.  A dative imine N<-M (~2.0-2.2 A) is NOT short -> checked.
                if syms[j] == "O":
                    if not any(k != j and k != m and syms[k] != "H" and not _is_metal(syms[k])
                               and float(D[j, k]) < 1.9 for k in range(n)):
                        continue
                elif syms[j] == "N":
                    _hvy = sum(1 for k in range(n) if k != j and k != m and syms[k] != "H"
                               and not _is_metal(syms[k]) and float(D[j, k]) < 1.9)
                    if _hvy <= 1 and d < 1.90:
                        continue
                # target = the MOST CONSERVATIVE (shortest) of the seating table and the covalent sum:
                # DELFIN's _get_ml_bond_length can be too LONG for the f-block (U-C 3.12) while the
                # covalent sum is too long for others (Th-O 2.72 vs a real 2.35); min() avoids both
                # over-flagging.  d-block: table if present, else covalent sum.
                _t1 = None
                try:
                    _t1 = float(_mdt(syms[m], syms[j]))
                    if not _t1 or _t1 <= 0:
                        _t1 = None
                except Exception:
                    _t1 = None
                _t2 = (_COVR[syms[m]] + _COVR[syms[j]]) if (syms[m] in _COVR and syms[j] in _COVR) else None
                if syms[m] in _FBLOCK or syms[m] in _SBLOCK:
                    _c = [x for x in (_t1, _t2) if x]
                    tgt = min(_c) if _c else None
                else:
                    tgt = _t1 if _t1 else _t2
                if not tgt or tgt <= 0:
                    continue
                # COLLAPSE-ONLY: only a SHORTER-than-target M-D is a defect (the embed crush).
                # A longer contact is a non-coordinating neighbour (backbone C near the metal),
                # not a bond, so never flag "too long".  Real crystals sit near/above target,
                # so this stays silent on clean ground truth.
                if d < tgt - 0.10:
                    rel = (tgt - d) / tgt
                    md_pen += (rel - 0.04) ** 2 if rel > 0.04 else 0.0
                    # SOFT penalty (above) orders every short M-D; emit a HARD localized flag
                    # only for a GROSS collapse (>18%), beyond multiple-bond shortening (M=O,
                    # metal-carbonyl M-C ~15%) which distance alone can't distinguish.
                    if rel > 0.18:
                        anomalies.append((1.0 + rel, "md", f"{syms[m]}{m}-{syms[j]}{j}",
                                          f"{d:.2f}A vs target {tgt:.2f} (COLLAPSED -{tgt - d:.2f})"))
    # --- COORDINATED sp3-CARBON DONOR HYBRIDISATION ANGLE (user 2026-07-06, a Mn alkyl case) ---
    # A sigma-bonded sp3 carbon donor (M-CH2-R) is TETRAHEDRAL: the M-C-X angle to its single heavy
    # substituent must be ~109.5 deg.  The build can seat the metal ANTI to the substituent (M-C-X
    # ~180 deg = LINEAR) — a real coordination defect the eye MISSED because the angle term above
    # SKIPS every angle involving a metal ("judged by CShM").  Calibrated from detector
    # find_sp3_carbon_donor_geometry (clean-CCDC sp3 M-C-X p99 = 127 deg, only 1/600 fires) ->
    # threshold 140 deg is ABOVE the crystal band so clean structures stay silent; the Mn alkyl case at 179 deg
    # (Mn-CH2-C built linear, previously scored 0.00) is caught.
    sp3donor_pen = 0.0
    for m in range(n):
        if not _is_metal(syms[m]):
            continue
        for c in range(n):
            if syms[c] != "C" or c == m or float(D[c, m]) > 2.6:
                continue
            heavy = [k for k in range(n) if k != c and k != m and syms[k] != "H"
                     and not _is_metal(syms[k]) and float(D[c, k]) < 1.9]
            nH = sum(1 for k in range(n) if syms[k] == "H" and float(D[c, k]) < 1.3)
            if len(heavy) == 1 and nH >= 1:            # sigma sp3 carbon donor: one heavy sub + H(s)
                x = heavy[0]
                if nH == 1 and os.environ.get("WEDDELL2_FALSEALARM2", "0").strip() == "1" and \
                        sum(1 for k in range(n) if k != c and _is_metal(syms[k]) and float(D[c, k]) <= 2.6) == 1:
                    continue                           # M + X + H = three substituents: alkylidene / carbene, not sp3
                # VERIFY sp3: the single heavy substituent must be a SINGLE bond.  A short C-X (multiple
                # bond: a Ru-C=C vinylidene crystal, C-C 1.21A) is an sp vinylidene/alkynyl alpha-C, not sp3 -> its wide
                # M-C-X (140-180deg) is correct, not a defect -- core FP audit 2026-07-15.
                if float(D[c, x]) < _SP3_VERIFY * (_ideal(syms[c], syms[x]) or 1.5):
                    continue
                v1 = P[m] - P[c]; v2 = P[x] - P[c]
                ang = float(np.degrees(np.arccos(np.clip(
                    np.dot(v1, v2) / (np.linalg.norm(v1) * np.linalg.norm(v2) + 1e-9), -1.0, 1.0))))
                if ang > _SP3_DONOR_CUTS.get(syms[x], _SP3_DONOR_CUTS["default"]):   # neosilyl M-C-Si clean p99.9=167 (11.6% >135
                    #                                                = normal neosilyl donors); non-Si kept 135 pending re-measure
                    # steepened (user-reported case: M-CH2-X at 146deg is a real linear
                    # defect but the old ((ang-130)/25)^2 gave only 0.41 -> under-
                    # weighted).  clean-CCDC sp3 M-C-X p99 = 127deg, so firing >135
                    # with ((ang-125)/10)^2 keeps clean SILENT while 146->4.4,
                    # 180->30 (severe linear seating scores broken).
                    sp3donor_pen += ((ang - 125.0) / 10.0) ** 2
                    anomalies.append((1.0 + (ang - 125.0) / 20.0, "sp3donor",
                                      f"{syms[m]}{m}-C{c}-{syms[x]}{x}",
                                      f"M-C-X {ang:.0f} deg (sp3 donor must be ~109.5, LINEAR)"))
    # --- aromatic / conjugated RING PLANARITY (sp2 rings MUST be flat) ---
    # An aromatic/conjugated ring (5-6 members, all C/N/O, aromatic-range mean bond < 1.45 A) is
    # planar in every real crystal (clean-CCDC out-of-plane RMS: p99 = MAX = 0.028 A over 48
    # complexes); a PUCKERED one is a construction defect the bond/angle terms miss entirely (the
    # aromatic plane-snap left the rings of one build at RMS 0.22 with no single bond collapsed, so the eye
    # scored it a near-clean 0.78 while the user's eye saw "far from perfect").  Silent below 0.06
    # (> the CCDC band) so clean crystals stay unflagged; puckered aromatic rings get penalised +
    # localized.  Rings restricted to the C/N/O graph so a metal never densifies the ring search.
    planar_pen = 0.0
    # UNIVERSAL aromatic ring atoms (user 2026-07-15 "it must see EVERYTHING ... universal"): every
    # element that forms a PLANAR aromatic ring -- C/N/O + S/Se (thiophene/thiazole/selenophene are
    # planar).  P is EXCLUDED (phosphole P is genuinely PYRAMIDAL -- P-inversion, weak aromaticity), so
    # is B (borole non-aromatic); forcing them planar would false-flag real chemistry.
    _AROM_RING_EL = ("C", "N", "O", "S", "Se")
    _adjA = {i: [k for k in nbr[i] if syms[k] in _AROM_RING_EL]
             for i in range(n) if syms[i] in _AROM_RING_EL}
    _rings = set()
    for _start in _adjA:
        _stack = [(_start, (_start,))]
        while _stack:
            _node, _path = _stack.pop()
            for _nb in _adjA.get(_node, ()):
                if _nb == _start and 5 <= len(_path) <= 6:
                    _rings.add(frozenset(_path))
                elif _nb not in _path and len(_path) < 6:
                    _stack.append((_nb, _path + (_nb,)))
    if arom_rings is not None:
        # 17.09.2026 (DELFIN_EYE_CORE_CHEM): the caller knows from the SMILES which rings are
        # aromatic or fully conjugated; the degree heuristic above called every C/N/O/S/Se 5/6-ring
        # without CH2 "aromatic" and flagged a 1,4-dihydrotetrazine, chair-shaped N-aryl
        # piperazines and dihydro-azines on 15 of 1368 clean organic crystals as PUCKERED.
        _rings = set(frozenset(r) for r in arom_rings)
    for _r in _rings:
        _r = list(_r)
        _rb = [float(D[a, b]) for ai, a in enumerate(_r) for b in _r[ai + 1:] if b in nbr[a]]
        # aromatic/conjugated = EVERY ring atom is sp2 (non-metal degree <= 3): a benzene/pyridine/
        # Cp/arene carbon keeps degree 3 (2 ring + 1 H/substituent; the η-metal is excluded), while a
        # saturated CH2/CH3 is degree 4.  This is ROBUST TO PUCKERING (connectivity does not change
        # when the ring bends) — a bond-length gate is NOT: a real construction pucker stretches the
        # ring bonds to ~1.5+ A, which would then wrongly disqualify the very ring it should flag
        # (why pucker detection was only 3%).  Still excludes dihydro/chelate CH2 rings.
        if not _rb or any(len([k for k in nbr[a] if not _is_metal(syms[k])]) > 3 for a in _r):
            continue
        if any(sum(1 for k in nbr[a] if syms[k] == "H") >= 2 for a in _r):
            continue
        if flat_ring_kinds is not None and tuple(sorted(syms[a] for a in _r)) not in flat_ring_kinds:
            continue                                   # WEDDELL2_FALSEALARM2: the SMILES holds no flat ring of this kind
        _Q = P[_r]; _c = _Q.mean(0); _, _, _vv = np.linalg.svd(_Q - _c)
        _rms = float(np.sqrt(np.mean(np.dot(_Q - _c, _vv[2]) ** 2)))
        _pl_thr = 0.15 if _CORE_CHEM else 0.08   # chem mode: same 0.15 as the SMILES check (helicenes, cyclophanes)
        if _rms > _pl_thr:         # 0.06->0.08: spare marginal packing-distorted aromatics
            _sev = (_rms - _pl_thr) / 0.10  # (a packing-distorted crystal sits at 0.06); real construction pucker is 0.2+ A
            planar_pen += _sev ** 2
            anomalies.append((1.0 + _sev, "planar",
                              "-".join(f"{syms[i]}{i}" for i in _r[:3]) + "..",
                              f"aromatic ring out-of-plane RMS {_rms:.2f}A (crystal <0.03, PUCKERED)"))
    # --- H···metal clash (an X-H hydrogen BURIED in the metal) ---
    # A construction can drive an N-H/C-H/O-H hydrogen into the metal (one Co build: N-H at 1.0-1.3 A vs
    # Co); the heavy-only clash term never sees it.  Exclude genuine M-H hydrides (H bonded to the
    # metal).  clean-CCDC min X-H···metal = 1.58 A (p5 2.28) -> flag < 1.5 A, silent on crystals.
    hclash_pen = 0.0
    if _metals:
        for i in range(n):
            if syms[i] != "H":
                continue
            heavy = [k for k in nbr[i] if syms[k] != "H"]
            if not heavy or any(_is_metal(syms[k]) for k in heavy):   # skip metal hydride
                continue
            dm = min(float(D[i, m]) for m in _metals)
            if dm < 1.5:
                sev = (1.5 - dm) / 0.5
                hclash_pen += sev ** 2
                anomalies.append((1.0 + sev, "hclash", f"{syms[heavy[0]]}{heavy[0]}-H{i}",
                                  f"{syms[heavy[0]]}-H buried in metal: H-M {dm:.2f}A (crystal >2.3)"))
    # --- inter-ligand H-H clash (two protons from DIFFERENT ligands driven together) ---
    # One build's last frame had H-H 0.84-1.37 A; the heavy-only clash term never sees it.  Only flag H's
    # whose parent heavy atoms are topologically DISTANT (parent not in the other's 2-bond
    # neighbourhood) so geminal/1-3/1-4 H's on the same ligand are excluded.  clean-CCDC min
    # inter-ligand H-H = 1.84 A -> flag < 1.7 A, silent on crystals.
    hhclash_pen = 0.0
    _Hs = [i for i in range(n) if syms[i] == "H"]
    if len(_Hs) > 1:
        _par = {}
        for i in _Hs:
            ph = [k for k in nbr[i] if syms[k] != "H"]
            if ph:
                _par[i] = ph[0]
        _nb2 = {}
        for i, p in _par.items():
            r = {p} | set(nbr[p])
            for x in list(nbr[p]):
                r |= set(nbr[x])
            _nb2[i] = r
        _hl = list(_par)
        for ai in range(len(_hl)):
            i = _hl[ai]
            for bi in range(ai + 1, len(_hl)):
                j = _hl[bi]
                if _par[j] in _nb2[i]:                # same ligand region -> not an inter-lig clash
                    continue
                d = float(D[i, j])
                # X-ray places H at the electron-density max (C-H ~0.96 vs 1.09 A neutron), so two
                # real X-ray H sit ~0.2-0.3 A closer than their nuclei: a crystal inter-ligand H-H
                # of 1.6-1.7 A (two reference crystals: 1.64, 1.68) is a normal contact, not a clash.  Flag
                # only < 1.50 A (a genuine construction H-ram; the 0.84-1.37 A build is still caught).
                if d < 1.50:
                    sev = (1.50 - d) / 0.7
                    hhclash_pen += sev ** 2
                    anomalies.append((1.0 + sev, "hhclash", f"H{i}-H{j}",
                                      f"inter-ligand H-H clash {d:.2f}A "
                                      f"(on {syms[_par[i]]}{_par[i]}/{syms[_par[j]]}{_par[j]}, crystal >1.6)"))
    # --- EXPLOSION / DECOORDINATION (the 'too-far' extreme — BOTH extrema must be covered) ---
    # The eye was biased to 'too-close' (collapse/clash); a build can also FLING a fragment or
    # fully decoordinate the metal (one build: span 633 A, Pt with NO donor) and the too-close terms
    # see nothing -> the eye scored a catastrophe 0.0.  clean-CCDC: decoord-metal 0/60, coordinate
    # span max 25 A -> flag a metal with no donor within 3.0 A, or a span > 60 A.
    disperse_pen = 0.0
    # A HYDRIDE is a donor: a metal whose only ligands are H ([FeH6]4-, [ReH9]2-) is fully
    # coordinated, yet the heavy-only search below calls it DECOORDINATED.  Behind
    # WEDDELL2_HYDRIDE_DONOR=1 (default off, Paper-1 byte identity): an H within the M-H bond
    # distance (covalent radii + 0.4 A; terminal M-H 1.5-1.7 A, bridging up to ~1.9 A) counts.
    _hydride_donor = os.environ.get("WEDDELL2_HYDRIDE_DONOR", "0").strip() == "1"
    for mi in _metals:
        # metal-size-aware cutoff: this is the EXPLOSION catastrophe detector (metal flung away,
        # nearest atom >>5A).  A flat 3.0A false-flags legitimate IONIC / secondary coordination
        # of large metals (Rb-C 3.12, Cs-O ~3.3, Hg-I 3.31, aurophilic Au-Au 3.35) as
        # "decoordinated".  Scale by covalent radius so ionic contacts are spared while a truly
        # detached metal (nothing within ~cov+2.2 A) still fires.
        _dc = _COVR.get(syms[mi], 1.5) + 2.2
        _dh = _COVR.get(syms[mi], 1.5) + _COVR["H"] + 0.4
        if not any(k != mi and float(D[mi, k]) < (_dc if syms[k] != "H" else _dh)
                   for k in range(n) if syms[k] != "H" or _hydride_donor):
            disperse_pen += 5.0
            anomalies.append((6.0, "decoord", f"{syms[mi]}{mi}",
                              f"metal fully DECOORDINATED (no donor within {_dc:.1f}A) — exploded/detached"))
    if n:
        _span = float(np.max(P.max(0) - P.min(0)))
        # a genuine explosion flings a fragment hundreds of A away (the 633 A build); a large but DENSE
        # structure (polymer / multi-component crystal, e.g. 244 atoms over 62 A ~ 0.25 A/atom) is
        # NOT exploded.  Flag only a truly sparse span: > 100 A AND > 1.0 A per atom.
        if _span > 100.0 and _span > 1.0 * n:
            disperse_pen += 5.0
            anomalies.append((7.0, "explode", "structure",
                              f"coordinate span {_span:.0f}A ({_span/n:.1f}A/atom) — structure exploded"))
    # composite (weights chosen so clean CCDC ~ low single digits; anomalies dominate)
    score = round(2.0 * bond_pen + 1.0 * angle_pen + 3.0 * clash_pen + 0.5 * coord_pen
                  + 4.0 * md_pen + 1.0 * planar_pen + 2.0 * torn_pen + 3.0 * hclash_pen
                  + 2.0 * geom_pen + 2.0 * hhclash_pen + 2.0 * disperse_pen
                  + 1.0 * sp3donor_pen, 3)
    anomalies.sort(key=lambda x: -x[0])
    return {
        "realism_score": score,
        "n_bond_anomalies": n_bond_anom,
        "n_angle_anomalies": n_angle_anom,
        "n_clashes": n_clash,
        "coord_worst": coord_info,
        "worst_anomalies": [{"type": t, "where": w, "detail": dt, "severity": round(float(sv), 3)}
                            for sv, t, w, dt in anomalies[:top]],
        # score-term breakdown (transparency + FP-calibration diagnostic): which term drives the score
        "pens": {k: round(v, 3) for k, v in (
            ("bond", 2.0 * bond_pen), ("angle", 1.0 * angle_pen), ("clash", 3.0 * clash_pen),
            ("coord", 0.5 * coord_pen), ("md", 4.0 * md_pen), ("planar", 1.0 * planar_pen),
            ("torn", 2.0 * torn_pen), ("hclash", 3.0 * hclash_pen), ("geom", 2.0 * geom_pen),
            ("hhclash", 2.0 * hhclash_pen), ("disperse", 2.0 * disperse_pen),
            ("sp3donor", 1.0 * sp3donor_pen)) if v > 1e-6},
    }


def rank_manifold(paths):
    """Order a list of built-structure xyz paths by realism (ascending = most realistic first).
    Returns [(path, score, detail), ...] — the pre-xTB trajectory order."""
    scored = []
    for p in paths:
        try:
            s, P = _read_frame0(p)
            r = whole_system_realism(s, P)
            scored.append((p, r["realism_score"], r))
        except Exception as e:
            scored.append((p, 9e9, {"error": str(e)}))
    scored.sort(key=lambda x: x[1])
    return scored


if __name__ == "__main__":
    import json
    if len(sys.argv) == 2:
        s, P = _read_frame0(sys.argv[1])
        print(json.dumps(whole_system_realism(s, P), indent=2))
    else:
        for p, sc, _ in rank_manifold(sys.argv[1:]):
            print(f"{sc:8.3f}  {p}")

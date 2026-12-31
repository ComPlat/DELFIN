#!/usr/bin/env python3
"""find_ml_bond_length.py -- M-L / M=E BOND-LENGTH axis (dual ground truth, BIDIRECTIONAL).

THE biggest confirmed eye blind spot (b-list 2026-07-16, ~28 systems): the eye has NO
crystal-calibrated metal-ligand length check.  `linkage_mode_realized` PRINTS "M-N 2.05A" but
nothing flags it is 0.47 A SHORT of the crystal (a Mn-N built 2.05 vs crystal 2.52) -- because
`bond_too_short` uses an ABSOLUTE floor and `md_break` only catches FULL breakage.  Two directions,
both must fire:

  * dative / coordinate M-L built TOO SHORT ~0.4-0.8 A -- the donor is placed near the
    covalent-radii-sum, underestimating long / weak / apical / heavy-donor bonds:
        (reference crystals) Mn-N 2.05 vs 2.52 (-0.47), Fe-N 2.05 vs 2.79, Ni-O 1.96 vs 2.41,
        Os-Sn 2.21 vs 2.69 (heavy donor), Co-N 2.09 vs 2.59, ...
    (and the mirror over-stretch: an Fe-C 2.89 vs 1.96 near-decoordinated, +0.93.)
  * terminal M=E MULTIPLE bonds built TOO LONG ~0.4 A -- multiple-bond character lost, the
    oxo / nitrido / vanadyl flattened toward a single-bond length:
        (reference crystals) Tc=O 2.16 vs 1.65 (+0.51), Re#N 2.15 vs 1.73, V=O 2.00 vs 1.59,
        W#N 2.15 vs 1.73, W=O 2.05 vs 1.68, ...
    NOTE the DELFIN SMILES writes terminal oxo/nitrido as a SINGLE bond with a charged terminal
    atom ([O-][Tc], [N-][Re]) -- the multiple-bond order is NOT in the RDKit graph -- so M=E is
    identified STRUCTURALLY (a donor whose only heavy neighbour is the metal), and its short target
    comes from the crystal, never from the SMILES bond order.

THIRD, DISTINCT classification -- the SMILES donor is NOT COORDINATED in the crystal (a coordination-
TOPOLOGY / completeness signal, not a length defect): the SMILES draws an M-L bond the CRYSTAL leaves
clearly beyond bonding (> _NOT_COORD_FACTOR x the covalent-radii sum).  Calling that "M-L too short"
is WRONG language and would pollute the M-L delta -- one Sc-hydride reference SMILES draws Sc-N+ dative
bonds the crystal leaves 3.40 A away (1.41 x the 2.41 A Sc+N sum = not a bond; the crystal coordinates
Sc via hydrides instead), so the axis reports "donor not coordinated in crystal", NOT "-1.25 A too short".
The genuine too-short case (both atoms bonded, crystal length just longer -- the Mn-N 2.52 = 1.20x,
the Fe-N 2.79 = 1.25x above) is UNCHANGED: it stays below the cut and still fires as too-short.

DUAL GROUND TRUTH (CCDC authority):
  (a) the CCDC crystal's OWN M-L distance for that exact bond, mapped SMILES<->crystal (full heavy
      graph isomorphism incl. the metal; ligand-only ccdc_mapping + geometric metal/terminal
      resolution as fallback).  AUTHORITATIVE -- it captures oxo shortness + dative longness
      DIRECTLY (no chemistry assumption).  This is the workhorse: the built 2.05 above is a chemically
      NORMAL Mn-N, so ONLY this crystal's 2.52 reveals the defect.
  (b) a chemistry PRIOR keyed on (metal, donor element, order-class), calibrated on clean CCDC --
      the fallback / cross-check when NO crystal exists (constructing new space) and the
      element-aware band that keeps the eye SILENT on a real heavy-donor crystal (a Pd-Te
      2.77 A is normal -- a covalent-radii floor over-fires md_break/cyclometal there).

XRD-silent BY CONSTRUCTION (build := crystal -> delta 0).  License-clean (the SMILES is the INPUT;
CCDC only calibrates the prior + anchors the per-bond reference).  BIDIRECTIONAL: the signed delta
distinguishes too-short from too-long (a one-sided or never-firing metric is dead weight).
"""
from __future__ import annotations

import math
import os
import sys
from collections import defaultdict

import numpy as np

from delfin.weddell import _config

_HERE = os.path.dirname(os.path.abspath(__file__))

try:
    from rdkit import Chem
    from rdkit import RDLogger
    RDLogger.DisableLog("rdApp.*")
except Exception:                                                 # pragma: no cover
    Chem = None

# Covalent radii (Cordero 2008) incl. metals -- reuse the SAME table the RMSD scorer / diff detector
# use, so bond perception is byte-identical across the eye.
from delfin.weddell.detectors.csd_rmsd_best_isomer import COV_R as _COV, METALS as _MET   # noqa: E402
# ccdc_mapping (ligand-only graph iso) -- the SAME crystal<->SMILES map the local-geom axis threads.
from delfin.weddell.detectors import smiles_geometry_check as _SG  # noqa: E402
# The ONE bond question (WEDDELL2_MAP_ORDER_FREE identity check, wf-34): the same criterion the eye
# uses elsewhere, so the identity fast path is judged by the bond rule, not a second copy of it.
from delfin.weddell.detectors._bond_criterion import bond_cutoff as _bond_cutoff  # noqa: E402

# The COORDINATION CENTRE = strictly the d-block + f-block metals.  A bond is "M-L" iff EXACTLY one
# endpoint is a centre.  This is the crux for the HEAVY-DONOR case (memory: "Heavy-sigma Sb/Sn/Bi"):
# Sn/Sb/Bi/Pb/Al/Ga/In/Tl sit in the METALS set (they get the metal bond-tolerance) yet they are
# DONORS to a transition metal, not centres -- the Os-Sn reference (2.21 vs crystal 2.69) is a real M-L
# bond that a metal-vs-metal test would DROP.  A stannyl Sn's OWN Sn-C bonds (both non-centre) are
# ligand-internal, correctly NOT M-L.  Fallback: if a molecule has no d/f metal, the main-group
# "metal" is the centre (a rare pure main-group complex).
_CENTER = frozenset(
    "Sc Ti V Cr Mn Fe Co Ni Cu Zn Y Zr Nb Mo Tc Ru Rh Pd Ag Cd Hf Ta W Re Os Ir Pt Au Hg "
    "La Ce Pr Nd Pm Sm Eu Gd Tb Dy Ho Er Tm Yb Lu Ac Th Pa U Np Pu".split())

# Donor elements that form a TERMINAL M=E multiple bond (oxo / nitrido / imido / carbyne / sulfido /
# selenido).  A donor of these elements whose ONLY heavy neighbour is the metal is an M=E centre.
_ME_DONORS = frozenset({"O", "N", "C", "S", "Se"})


def _center_elems(syms):
    """The elements to treat as coordination CENTRES for THIS structure: the d/f-block metals present,
    or (fallback, no d/f metal) any metal -- so a rare main-group centre is still handled."""
    c = {s for s in syms if s in _CENTER}
    return c if c else {s for s in syms if s in _MET}

# ---- thresholds (calibrated to fire on the b-list, silent on clean CCDC crystal-vs-itself) --------
# CRYSTAL-ANCHORED: the crystal IS the exact truth for this bond, so the only tolerance is the
# LEGITIMATE build-vs-crystal difference (thermal + gas-phase-vs-packing + conformer).  A correctly
# built M-L differs from its crystal by <~0.25 A; the b-list defects are 0.35-0.93 A.
_TOL_SIGMA_CRYST = 0.30     # dative / sigma M-L: flag |build - crystal| beyond this (A)
_TOL_ME_CRYST = 0.25        # terminal M=E: stiffer multiple bond -> tighter (A)
_REPORT_CRYST = 0.20        # inspect surfaces smaller deltas too (informational)
_SEV_SCALE = 0.20           # severity = |delta| / this  (0.47 A -> 2.35, 0.93 A -> 4.65)

# ---- BIDIRECTIONAL tolerance (env-gated: WEDDELL_ML_TOL_ASYM=1) -----------------------------------
# The tolerance above is applied to abs(delta), i.e. it assumes the crystal M-L band is SYMMETRIC
# around its median.  It is not.  Measured on the clean-crystal bond-length bands (307370 crystals,
# 1263 M-L signature keys with n>=200, 859079 bonds; atom-specific bond-length survey 2026-07-29):
#     M-L       median - p0.1 = 0.128 A     p99.9 - median = 0.179 A     ratio 1.40
#     organic   median - p0.1 = 0.128 A     p99.9 - median = 0.118 A     ratio 0.93
# and 64.1 % of M-L keys are long-skewed vs 47.0 % of organic keys -- a systematic property of
# coordination bonds (thermal + weak/apical/J-T elongation stretch the long side; Pauli repulsion
# hard-walls the short side), not an artefact of a few keys.  A symmetric +-0.30 is therefore ~40 %
# too LENIENT downward: it hides exactly the collapse direction this axis exists to see.  One
# Co-porphyrin reference (broken_frac 0.0) has a frame whose worst Co-N delta is exactly -0.300 -- and
# `abs(delta) > 0.30` is False, so the eye calls the frame clean.
# The asymmetric pair keeps the LONG side unchanged and scales the SHORT side by the measured
# 0.128/0.179 = 0.715:  sigma 0.30 -> 0.215 ~ 0.22 ;  M=E 0.25 -> 0.179 ~ 0.18.
_TOL_SIGMA_SHORT = 0.22
_TOL_SIGMA_LONG = 0.30
_TOL_ME_SHORT = 0.18
_TOL_ME_LONG = 0.25

# Routed through the crystal-tables register (cod-reg-2412/cr4-ml): swappable
# without a code change, CSD-legacy provenance; identity without an override.
from delfin.crystaltables import table as _ct_table  # noqa: E402
_TOL_SIGMA_SHORT = _ct_table("find_ml_bond_length._TOL_SIGMA_SHORT", _TOL_SIGMA_SHORT,
                             generator=None, source="CSD-legacy",
                             what="sigma M-L short-side tolerance (A)")
_TOL_SIGMA_LONG = _ct_table("find_ml_bond_length._TOL_SIGMA_LONG", _TOL_SIGMA_LONG,
                            generator=None, source="CSD-legacy",
                            what="sigma M-L long-side tolerance (A)")
_TOL_ME_SHORT = _ct_table("find_ml_bond_length._TOL_ME_SHORT", _TOL_ME_SHORT,
                          generator=None, source="CSD-legacy",
                                    what="terminal M=E short-side tolerance (A)")
_TOL_ME_LONG = _ct_table("find_ml_bond_length._TOL_ME_LONG", _TOL_ME_LONG,
                         generator=None, source="CSD-legacy",
                                      what="terminal M=E long-side tolerance (A)")


def _tol_pair(kind):
    """(short_tol, long_tol) in A for this bond kind.  Default = the shipped symmetric value on both
    sides (byte-identical); `WEDDELL_ML_TOL_ASYM=1` switches to the measured asymmetric band."""
    if os.environ.get("WEDDELL_ML_TOL_ASYM", "").strip() in ("1", "true", "TRUE", "yes"):
        return (_TOL_ME_SHORT, _TOL_ME_LONG) if kind == "me" else (_TOL_SIGMA_SHORT, _TOL_SIGMA_LONG)
    t = _TOL_ME_CRYST if kind == "me" else _TOL_SIGMA_CRYST
    return t, t

# PRIOR band half-widths beyond the calibrated [lo, hi] before the prior-only path flags (A).  Wider
# than the crystal path: the prior is a coarse chemistry envelope, only meant to catch GROSS errors
# (a collapsed 1.2 A halide, a 3.2 A over-stretch) + keep the no-crystal build inside real chemistry.
_PRIOR_PAD = 0.10
_PRIOR_PAD = _ct_table("find_ml_bond_length._PRIOR_PAD", _PRIOR_PAD,
                       generator=None, source="CSD-legacy",
                       what="prior band half-width beyond the calibrated [lo, hi] (A)")

# Electronic-whitelist suppression CAP (A): the most a J-T-axial / trans-influence bond may exceed the
# already-p99.9-wide prior band and STILL be plausibly the electronic geometry rather than a defect.
# J-T / trans-influence add ~0.1-0.4 A and the band already holds most of that tail, so a whitelisted
# bond built MORE than this beyond the band is a genuine over-stretch (near-decoordination) and MUST
# still fire -- the whitelist suppresses modest legitimate elongation, never gross breakage.
_WL_MAX_BEYOND = 0.45
_WL_MAX_BEYOND = _ct_table("find_ml_bond_length._WL_MAX_BEYOND", _WL_MAX_BEYOND,
                           generator=None, source="CSD-legacy",
                           what="whitelist suppression cap beyond the prior band (A)")

# NOT-COORDINATED cut (dimensionless, x the Cordero covalent-radii sum).  When the CRYSTAL places a
# SMILES M-L donor beyond this multiple of (r_metal + r_donor), the crystal does NOT coordinate that
# donor at all -- a build-vs-crystal LENGTH delta is then meaningless and would MISLABEL the missing
# coordination as "M-L too short" (the Sc-hydride reference: the SMILES draws Sc-N+ dative bonds the crystal leaves
# 3.40 A away = 1.41 x the 2.41 A Sc+N radii sum -- NOT a 1.25 A too-short bond).  So the axis reports
# it as a coordination-topology / completeness signal instead.  CRYSTAL-ANCHORED + radii-derived, never
# element/refcode-specific.  Calibrated on clean CCDC (`verify --silent`): genuine long / weak / apical
# / heavy-donor M-L bonds top out at ratio ~1.33 (Ag-O 2.81, Zn-N 2.48, the Fe-N 2.79 = 1.25,
# the Mn-N 2.52 = 1.20) -- all real too-short cases stay BELOW; the Sc-N non-bond (1.41) is ABOVE.
# 1.40 sits in the gap: wide enough that no real dative bond is called uncoordinated, tight enough that
# the genuine decoordination is caught.  (Kept UNDER _bond_ceiling's 1.45 so a flagged bond is still
# in the crystal reference; a mapping beyond 1.45 is dropped upstream as automorphism garbage, not here.)
_NOT_COORD_FACTOR = 1.40
_NOT_COORD_FACTOR = _ct_table("find_ml_bond_length._NOT_COORD_FACTOR", _NOT_COORD_FACTOR,
                              generator=None, source="CSD-legacy",
                              what="not-coordinated cut, x the Cordero covalent-radii sum")

# SURPLUS gap (A) -- the SECOND, coordination-context condition for "not coordinated" (the ratio cut
# alone cannot tell a genuine surplus donor from a Jahn-Teller / apical WEAK bond: the Sc-N 3.40 is
# ratio 1.41 yet a Cu(II) axial Cu-O at 2.835 is ratio 1.43 -- HIGHER -- but a real elongated bond).
# A donor is reclassified ONLY IF its crystal distance also sits this far BEYOND the metal's TIGHTEST
# realised crystal bond (d_min, from crystal geometry) -- i.e. a clear OUTLIER separated from the sphere,
# NOT the merely-elongated axial member of an otherwise-complete (elongated) sphere.  Calibrated on the
# borderline set: real J-T / apical weak bonds sit <=0.85 A beyond d_min (three reference crystals at
# 0.85, 0.80, 0.60 -> stay WEAK BONDS), a genuine surplus is >=0.98 A beyond (four reference crystals at
# 1.35, 1.12, 1.08, 0.98 -> NOT coordinated).  0.90 splits the gap.  Physically grounded (J-T/apical
# elongation adds ~0.3-0.8 A; a covalent->non-bonded jump is ~1 A) and universal -- never element-specific.
_NOT_COORD_GAP = 0.90


# ---- NON-BONDED COLLAPSE (env-gated: WEDDELL_ML_COLLAPSE=1) ---------------------------------------
# SCOPE HOLE.  Every length test in this module iterates `ml_bonds_from_smiles`, i.e. only over bonds
# the SMILES DRAWS.  A collapse does not respect that set: it walks onto whatever atom is nearest.
# One Zn-carboxylate reference is the clean demonstration -- the DRAWN Zn-O donors were pulled OUT to 2.29/2.35 A (inside
# tolerance, correctly silent) while the terminal carboxylate O, which the SMILES never bonds to Zn,
# fell to 1.18 A -- 0.72 A inside the tightest Zn-O in 87609 CCDC Zn-O contacts -- and no axis looked.
# 14 of the 20 worst silent cases are of this shape (mostly M-C).  So: a SECOND pass over the
# GEOMETRIC metal<->heavy contacts that are NOT drawn as M-L, flagged when they are below the
# CCDC-calibrated per-element-pair collapse floor owned by find_metal_atom_overlap (`is_crushed`) --
# one calibrated definition of "crushed into the metal", shared by both metal axes.
# Reported as its own type + column: it is a COORDINATION defect (an atom inside the metal that has no
# business being there), NOT an M-L length delta, so it never pollutes ml_len_worst_* / _hard().
# NOTE the two flags are COUPLED by design: this pass is exactly as sharp as the floor it asks for, so
# WEDDELL_ML_COLLAPSE=1 alone measures against the blunt GLOBAL 0.60 factor and would have missed
# that Zn case (r = 0.628).  The intended combination is WEDDELL_ML_COLLAPSE=1 + WEDDELL_METAL_OVERLAP_PAIRFLOOR=1.
def _collapse_on():
    return os.environ.get("WEDDELL_ML_COLLAPSE", "").strip() in ("1", "true", "TRUE", "yes")


def _crushed_floor(metal, donor, d):
    """Is `d` below the calibrated collapse floor for this exact element pair?  Delegates to
    find_metal_atom_overlap so the two axes cannot drift apart.  False if that module is unavailable
    or has no opinion -- capability, never a crash."""
    try:
        from delfin.weddell.detectors import find_metal_atom_overlap as _MO
        return bool(_MO.is_crushed(metal, donor, d))
    except Exception:
        return False


def _nonbonded_collapses(syms, P, imap, bonds, m):
    """[(metal_idx, x_idx, metal_sym, x_sym, d)] for every metal<->heavy contact of THIS structure
    that is crushed below the pair floor and is NOT one of the SMILES-drawn M-L bonds."""
    drawn = {(imap[b["m"]], imap[b["l"]]) for b in bonds if b["m"] in imap and b["l"] in imap}
    cen = _center_elems([a.GetSymbol() for a in m.GetAtoms()])
    mets = [i for i in range(len(syms)) if syms[i] in cen]
    out = []
    for mi in mets:
        for xi in range(len(syms)):
            if xi == mi or syms[xi] == "H" or syms[xi] in cen:
                continue
            if (mi, xi) in drawn or (xi, mi) in drawn:
                continue
            d = _dist(P[mi], P[xi])
            if d > 0.05 and _crushed_floor(syms[mi], syms[xi], d):
                out.append((mi, xi, syms[mi], syms[xi], d))
    out.sort(key=lambda t: t[4])
    return out


def _cov_sum(metal, donor):
    """Cordero covalent-radii sum (A) for an M-L pair -- the radii-derived length scale the whole axis
    (prior default, bond ceiling, not-coordinated cut) is anchored on."""
    return _COV.get(metal, 1.5) + _COV.get(donor, 0.9)


def crystal_metal_dmin(ccdc_syms, ccdc_P):
    """{metal_element: shortest crystal metal-to-heavy-atom distance} -- the TIGHTEST bond the crystal
    realises for each metal element, from crystal GEOMETRY (independent of the SMILES<->crystal map, which
    for a symmetric ligand can mis-assign the short bonds: the Sc-hydride reference's build-anchored map reports Sc's
    shortest at 2.57 but the crystal Sc truly bonds at 2.05).  Anchors the SURPLUS test in check_ml_lengths:
    a candidate M-L more than _NOT_COORD_GAP beyond this is a decoordinated / surplus donor, not a weak
    J-T / apical bond continuous with the sphere.  Heavy-only reference (H is XRD-soft)."""
    ccdc_P = np.asarray(ccdc_P, float)
    hv = [i for i in range(len(ccdc_syms)) if ccdc_syms[i] != "H"]
    out = {}
    for i in range(len(ccdc_syms)):
        if ccdc_syms[i] not in _MET:
            continue
        best = min((_dist(ccdc_P[i], ccdc_P[j]) for j in hv
                    if j != i and _dist(ccdc_P[i], ccdc_P[j]) > 0.4), default=None)
        if best is not None:
            el = ccdc_syms[i]
            out[el] = best if el not in out else min(out[el], best)
    return out

# ---------------------------------------------------------------------------------------------------
# CHEMISTRY PRIOR (dual ground truth part b) -- calibrated on clean CCDC (see calibrate() CLI).
# Keyed (metal, donor, kind) with coarse fallbacks (metal_row, donor, kind) -> (donor, kind) -> radii.
# kind in {"me", "sigma"}.  Value = (mu, lo, hi, n).  lo/hi are the robust p0.5..p99.5 crystal band.
# Filled from `python find_ml_bond_length.py calibrate <ccdc_dir> --rids <file>`.
# ---------------------------------------------------------------------------------------------------
_PRIOR: dict = {}          # (metal, donor, kind) -> (mu, lo, hi, n)
_PRIOR_ROW: dict = {}      # (row, donor, kind)   -> (mu, lo, hi, n)   row = 4/5/6 transition period
_PRIOR_DK: dict = {}       # (donor, kind)        -> (mu, lo, hi, n)

# Transition-period rows (for the (metal_row, donor, kind) fallback -- a 3rd-row metal like Os/Re/W
# has systematically longer M-L than a 1st-row Fe/Mn/Ni, so period matters more than the exact metal).
_ROW = {}
for _m in "Sc Ti V Cr Mn Fe Co Ni Cu Zn".split():
    _ROW[_m] = 4
for _m in "Y Zr Nb Mo Tc Ru Rh Pd Ag Cd La".split():
    _ROW[_m] = 5
for _m in "Hf Ta W Re Os Ir Pt Au Hg".split():
    _ROW[_m] = 6
for _m in "Al Ga In Tl Sn Pb Bi Sb Mg Ca Sr Ba".split():
    _ROW[_m] = 0            # main-group / heavy s,p -- own bucket


def _load_prior():
    """Load the calibrated prior table from the locally generated JSON artifact (if present; looked
    up through delfin.weddell._config.calibration_file).  Deterministic; license-clean (the numbers are
    derived from CCDC, the SAME provenance as every calibrated threshold in this package).  Without
    the table every lookup falls through to the covalent-radii default band."""
    import json
    path = _config.calibration_file("_ml_prior.json")
    if not path:
        return
    try:
        d = json.load(open(path))
    except Exception:
        return
    for k, v in d.get("pair", {}).items():
        _PRIOR[tuple(k.split("|"))] = tuple(v)
    for k, v in d.get("row", {}).items():
        r, dn, ki = k.split("|")
        _PRIOR_ROW[(int(r), dn, ki)] = tuple(v)
    for k, v in d.get("dk", {}).items():
        _PRIOR_DK[tuple(k.split("|"))] = tuple(v)


_load_prior()


# ===================================================================================================
# geometry + bond perception
# ===================================================================================================
def _dist(a, b):
    return float(np.linalg.norm(np.asarray(a, float) - np.asarray(b, float)))


def _geom_bonds(syms, P, organic_tol=1.18, metal_tol=1.30):
    """Heavy-atom bond list (i<j) by covalent-radius sum -- metal-aware tolerance, mirrors the diff
    detector's _detect_bonds so crystal bond perception is consistent across the eye."""
    P = np.asarray(P, float)
    n = len(syms)
    adj = defaultdict(set)
    for i in range(n):
        ri = _COV.get(syms[i], 1.5)
        im = syms[i] in _MET
        for j in range(i + 1, n):
            rj = _COV.get(syms[j], 1.5)
            tol = metal_tol if (im or syms[j] in _MET) else organic_tol
            d = _dist(P[i], P[j])
            if 0.4 < d <= (ri + rj) * tol:
                adj[i].add(j)
                adj[j].add(i)
    return adj


# ===================================================================================================
# 1) M-L bonds from the SMILES (build side = identity heavy-atom map)
# ===================================================================================================
def ml_bonds_from_smiles(smi):
    """Every metal<->donor bond in the SMILES, with its structural order-class.  RDKit atom index ==
    build heavy-atom index (a DELFIN build preserves the RDKit heavy-atom order -- the identity map).

    Returns a list of dicts {m: rdkit_metal_idx, l: rdkit_donor_idx, metal, donor, kind, order} where
    kind is "me" for a terminal M=E multiple bond (oxo/nitrido/imido/carbyne/sulfido -- the donor's
    only heavy neighbour is the metal, OR an explicit >=2 bond) and "sigma" otherwise.  Empty list if
    the SMILES cannot be parsed / has no metal."""
    if Chem is None:
        return []
    m = Chem.MolFromSmiles(smi)
    if m is None:
        return []
    cen = _center_elems([a.GetSymbol() for a in m.GetAtoms()])
    out = []
    for b in m.GetBonds():
        a1, a2 = b.GetBeginAtom(), b.GetEndAtom()
        s1, s2 = a1.GetSymbol(), a2.GetSymbol()
        m1, m2 = s1 in cen, s2 in cen
        if m1 == m2:                                    # both centre or both ligand -> not an M-L bond
            continue
        met, don = (a1, a2) if m1 else (a2, a1)
        bt = b.GetBondType()
        order = {Chem.BondType.SINGLE: 1, Chem.BondType.DOUBLE: 2, Chem.BondType.TRIPLE: 3,
                 Chem.BondType.AROMATIC: 1}.get(bt, 1)
        dsym = don.GetSymbol()
        # structural M=E: the donor's only heavy neighbour is the metal (terminal oxo/nitrido/...),
        # or the SMILES itself draws a multiple bond to the metal.
        n_org_heavy = sum(1 for nb in don.GetNeighbors() if nb.GetSymbol() not in cen
                          and nb.GetSymbol() != "H")
        try:
            n_h = don.GetTotalNumHs()
        except Exception:
            n_h = 0
        is_terminal = (dsym in _ME_DONORS and n_org_heavy == 0 and n_h == 0)
        kind = "me" if (is_terminal or order >= 2) else "sigma"
        out.append({"m": met.GetIdx(), "l": don.GetIdx(),
                    "metal": met.GetSymbol(), "donor": dsym, "kind": kind, "order": order})
    return out


def _identity_heavy_map(syms, m):
    """rdkit atom idx -> xyz heavy-atom index (the k-th heavy atom), ONLY when the heavy-atom element
    sequence matches RDKit exactly.  None otherwise -- many DELFIN builds REORDER (metal-first: the Tc=O
    reference is Tc,Se,C.. with the oxo O last, NOT the RDKit O,Tc,Se..), so this is a fast-path, not a
    guarantee; the caller falls back to the graph map."""
    heavy = [i for i in range(len(syms)) if syms[i] != "H"]
    if m.GetNumAtoms() != len(heavy):
        return None
    mp = {a.GetIdx(): heavy[a.GetIdx()] for a in m.GetAtoms()}
    if any(syms[mp[a.GetIdx()]] != a.GetSymbol() for a in m.GetAtoms()):
        return None
    return mp


# WEDDELL2_MAP_ORDER_FREE (wf-34, default off).  The shared structure mapping must not depend on the
# atom order of the frame: a frame and any permutation of its atom lines have to get the same finding
# set.  Off = byte-identical to origin/main (every helper below is only reached under the switch).
def _map_order_free_on():
    return os.environ.get("WEDDELL2_MAP_ORDER_FREE", "0").strip() == "1"


def _identity_map_realises_bonds(syms, P, m, mp):
    """True when EVERY heavy SMILES bond is realised in the frame under `mp` (the bond criterion the
    eye already uses, _bond_criterion.bond_cutoff).  A frame whose heavy order happens to equal the
    RDKit order but which bonds a ligand to the wrong neighbour is NOT the identity map: this returns
    False and the caller falls through to the graph isomorphism.  A bond whose ENDPOINT is not in the
    map (an element missing from the frame) is a FAILED realisation, not a skipped one: without such a
    check a frame that lost an element would be accepted as realising bonds it cannot show."""
    P = np.asarray(P, float)
    for b in m.GetBonds():
        ai, aj = b.GetBeginAtomIdx(), b.GetEndAtomIdx()
        if ai not in mp or aj not in mp:
            return False
        ri = _COV.get(syms[mp[ai]], 1.5)
        rj = _COV.get(syms[mp[aj]], 1.5)
        if _dist(P[mp[ai]], P[mp[aj]]) > _bond_cutoff(ri, rj):
            return False
    return True


def _structure_mapping(syms, P, smi, m):
    """rdkit atom idx -> xyz index for ANY structure (build OR crystal): identity fast-path (heavy
    order == RDKit) -> full graph iso (robust to atom reordering / metal-first builds) -> ligand graph
    + metal resolution (robust to a BROKEN M-L).  The last fallback is CRUCIAL: a decoordinated /
    stretched build frame (an Fe-C 2.89, a Co-N 2.86 in reference builds) has the M-L bond ABSENT from its own
    bond graph, so full graph iso fails -- yet that broken bond is EXACTLY the length defect to
    measure.  The ligand map (metal dropped) does not depend on the M-L bonds, so the metal + donor
    are still placed and the stretch is seen instead of the frame being silently skipped.

    WEDDELL2_MAP_ORDER_FREE (wf-34, default off): the identity fast path is accepted only when every
    heavy SMILES bond is realised in the frame under it, and the graph route picks among ALL
    isomorphisms the one of smallest geometric cost (canonical ranks as the tie-break), so a frame
    and any permutation of its atom lines get the same map.  Off = the historical first-match path,
    byte-identical to origin/main."""
    if _map_order_free_on():
        return _structure_mapping_order_free(syms, P, smi, m)
    im = _identity_heavy_map(syms, m)
    if im is not None:
        return im
    fm = _full_graph_mapping(smi, syms, P)
    if fm is not None:
        return fm
    return _ligand_map_plus_metal(smi, list(syms), np.asarray(P, float), ml_bonds_from_smiles(smi))


# ---- WEDDELL2_MAP_ORDER_FREE (wf-34): the order-free route -------------------------------------
# Every helper here is reached ONLY under the switch; the off path above is untouched.

_MAP_OF_BUDGET = 3_000          # isomorphism tests one mapping may spend (as _stereo_graphmap)
_MAP_OF_WATCHDOG_S = 5.0        # load watchdog only; a count bound is the decision, never the clock


def _structure_mapping_order_free(syms, P, smi, m):
    """Identity fast path accepted only when it realises every heavy SMILES bond; otherwise the
    canonical (smallest geometric cost) isomorphism, then the ligand-map fallback with the same tie
    rule.  Returns None when the count bound is reached (undecidable), never a load-dependent pick."""
    im = _identity_heavy_map(syms, m)
    if im is not None and _identity_map_realises_bonds(syms, P, m, im):
        return im
    P = np.asarray(P, float)
    fm = _full_graph_mapping_canonical(smi, syms, P)
    if fm is not None:
        return fm
    return _ligand_map_plus_metal(smi, list(syms), P, ml_bonds_from_smiles(smi))


def _map_geom_cost(smi, syms, P, mp):
    """Geometric cost of a candidate map rdkit idx -> frame idx: sum over SMILES heavy-heavy bonds of
    |d - d_ref| (d_ref = the covalent-radius sum the eye would call a bond).  A map that realises the
    graph well has the smallest cost; it is the primary key of the canonical choice, with the canonical
    ranks as the tie-break.  (The metal-angle term of the spec is folded in by the ligand-map tie rule
    below, which already places the metal; adding it here too would double-count the same geometry.)"""
    P = np.asarray(P, float)
    mol = _mol_of(smi)
    if mol is None:
        return 0.0
    cost = 0.0
    for b in mol.GetBonds():
        ai, aj = b.GetBeginAtomIdx(), b.GetEndAtomIdx()
        if ai not in mp or aj not in mp:
            continue
        ri = _COV.get(syms[mp[ai]], 1.5)
        rj = _COV.get(syms[mp[aj]], 1.5)
        cost += abs(_dist(P[mp[ai]], P[mp[aj]]) - (ri + rj))
    return cost


def _mol_of(smi):
    try:
        return Chem.MolFromSmiles(smi) if Chem is not None else None
    except Exception:
        return None


def _canonical_ranks(mol):
    """SMILES canonical ranks of the heavy atoms (REUSE _stereo_graphmap's canonicaliser: one
    CanonicalRankAtoms call, never a second one).  {rdkit idx: rank}, ranks are order-independent."""
    if Chem is None:
        return {}
    try:
        ranks = list(Chem.CanonicalRankAtoms(mol, breakTies=True, includeChirality=False))
    except Exception:
        return {}
    return {i: r for i, r in enumerate(ranks)}


def _tie_signature(mp, P, ranks):
    """Order-independent tie-break among equal-cost isomorphisms: the sorted list of
    (SMILES canonical rank, rounded frame position) pairs.  Both entries are invariants of the
    FRAME GEOMETRY, not of the file's atom order, so two permutations of the same frame give the
    same signature and the lexicographic minimum is a canonical pick (not a file-order accident)."""
    sig = []
    for k, v in mp.items():
        p = P[v]
        sig.append((ranks.get(k, 1 << 30), round(float(p[0]), 4), round(float(p[1]), 4), round(float(p[2]), 4)))
    return tuple(sorted(sig))


def _full_graph_mapping_canonical(smi, ccdc_syms, ccdc_P):
    """WEDDELL2_MAP_ORDER_FREE graph route: among ALL heavy-graph isomorphisms (bounded by counts, as
    _stereo_graphmap: _MAP_OF_BUDGET tests, the watchdog only marks load-dependence) take the one of
    smallest geometric cost (_map_geom_cost), ties broken by the canonical-rank / frame-position
    signature (_tie_signature).  Returns None when the count bound is reached -- undecidable, never a
    load-dependent pick -- and None when the graphs are not isomorphic (the caller falls to the
    ligand-map fallback).  Reuses the SAME heavy-graph construction as _full_graph_mapping."""
    if Chem is None:
        return None
    try:
        import networkx as nx
        from networkx.algorithms import isomorphism
    except Exception:
        return None
    mol = _mol_of(smi)
    if mol is None:
        return None
    # heavy-only SMILES graph, built exactly as _full_graph_mapping does (explicit H nodes skipped)
    Gs = nx.Graph()
    for a in mol.GetAtoms():
        if a.GetSymbol() == "H":
            continue
        Gs.add_node(a.GetIdx(), el=a.GetSymbol())
    for b in mol.GetBonds():
        ab, ba = b.GetBeginAtom(), b.GetEndAtom()
        if ab.GetSymbol() == "H" or ba.GetSymbol() == "H":
            continue
        Gs.add_edge(ab.GetIdx(), ba.GetIdx())
    ccdc_P = np.asarray(ccdc_P, float)
    hv = [i for i in range(len(ccdc_syms)) if ccdc_syms[i] != "H"]
    adj = _geom_bonds([ccdc_syms[i] for i in hv], [ccdc_P[i] for i in hv])
    Gc = nx.Graph()
    for k, i in enumerate(hv):
        Gc.add_node(k, el=ccdc_syms[i])
    for i, js in adj.items():
        for j in js:
            Gc.add_edge(i, j)
    GM = isomorphism.GraphMatcher(Gc, Gs, node_match=lambda a, b: a["el"] == b["el"])
    if not GM.is_isomorphic():
        return None
    ranks = _canonical_ranks(mol)
    candidates = []
    for n_tests, sig_map in enumerate(GM.isomorphisms_iter(), 1):   # {frame-heavy-k: rdkit idx}
        if n_tests > _MAP_OF_BUDGET:
            return None                                   # count bound reached: undecidable, not load-dependent
        mp = {sidx: hv[ck] for ck, sidx in sig_map.items()}   # rdkit idx -> frame idx
        cost = _map_geom_cost(smi, ccdc_syms, ccdc_P, mp)
        candidates.append(((round(cost, 6), _tie_signature(mp, ccdc_P, ranks)), mp))
    # The canonical pick is the smallest (cost, signature) key.  Written as min() over the candidate
    # keys, NOT as a running best-key comparison: the iteration yields each isomorphism once, so the
    # two forms select the SAME map, and min() puts the choice in one decision instead of a loop body.
    return min(candidates, key=lambda item: item[0])[1] if candidates else None


# ===================================================================================================
# 2) crystal M-L reference (dual ground truth part a) -- precomputed ONCE per crystal
# ===================================================================================================
def _full_graph_mapping(smi, ccdc_syms, ccdc_P):
    """rdkit atom idx -> crystal xyz idx for ALL heavy atoms INCLUDING the metal, via graph
    isomorphism on the full heavy-atom bond graph (metal-aware tolerance).  This keeps a terminal
    oxo/nitrido CONNECTED to the metal (ligand-only ccdc_mapping would leave it an isolated,
    unmappable node), and maps the metal itself.  None if RDKit/networkx unavailable or the graphs
    are not isomorphic (crystal connectivity != SMILES -- fall back to the ligand map).

    The SMILES graph is built HEAVY-ONLY (explicit [H]/[H+] atoms skipped) so it matches the heavy-only
    crystal graph node-for-node.  A DELFIN SMILES that draws a bridging hydride / borohydride writes the
    bridging H EXPLICITLY (a Ni-borohydride reference [Ni-3]([H+][BH2-][H+]) has two explicit H nodes), which the crystal
    heavy graph does not carry -- including them made the node COUNTS differ (30 vs 28) and the iso ALWAYS
    failed, silently dropping the whole coordination sphere.  For a normal SMILES (no explicit H node) this
    is a no-op, so the map is byte-identical for every system that already mapped."""
    if Chem is None:
        return None
    try:
        import networkx as nx
        from networkx.algorithms import isomorphism
    except Exception:
        return None
    m = Chem.MolFromSmiles(smi)
    if m is None:
        return None
    Gs = nx.Graph()
    for a in m.GetAtoms():
        if a.GetSymbol() == "H":                                  # explicit bridging-H / borohydride node
            continue                                              #   -- absent from the heavy-only crystal
        Gs.add_node(a.GetIdx(), el=a.GetSymbol())
    for b in m.GetBonds():
        ai, aj = b.GetBeginAtom(), b.GetEndAtom()
        if ai.GetSymbol() == "H" or aj.GetSymbol() == "H":
            continue
        Gs.add_edge(ai.GetIdx(), aj.GetIdx())
    hv = [i for i in range(len(ccdc_syms)) if ccdc_syms[i] != "H"]
    adj = _geom_bonds([ccdc_syms[i] for i in hv], [ccdc_P[i] for i in hv])
    Gc = nx.Graph()
    for k, i in enumerate(hv):
        Gc.add_node(k, el=ccdc_syms[i])
    for i, js in adj.items():
        for j in js:
            Gc.add_edge(i, j)
    # DELFIN_EYE_ISO_BUDGET (12.10.2026): WL pre-check + deterministic VF2 budget + VF2++ fallback (iso_guard);
    # off = the plain VF2 below, byte-identical.  A Ni porphyrinoid hung here (isomorphic, VF2 > 400 s per frame).
    if os.environ.get("DELFIN_EYE_ISO_BUDGET", "0") == "1":
        from delfin.weddell.detectors.iso_guard import iso_mapping
        _gm = iso_mapping(Gc, Gs, "el")
        return None if _gm is None else {sidx: hv[ck] for ck, sidx in _gm.items()}
    GM = isomorphism.GraphMatcher(Gc, Gs, node_match=lambda a, b: a["el"] == b["el"])
    if not GM.is_isomorphic():
        return None
    # GM.mapping : crystal-heavy-k -> rdkit_idx ; invert + lift crystal-heavy-k back to xyz index
    return {sidx: hv[ck] for ck, sidx in GM.mapping.items()}


def _ligand_map_plus_metal(smi, ccdc_syms, ccdc_P, bonds):
    """Fallback map when the full graph is not isomorphic: use the ligand-only ccdc_mapping for
    donors, then resolve each SMILES metal to the crystal metal of the same element that sits closest
    to that metal's mapped donors, and resolve terminal M=E donors (isolated in the ligand graph) to
    the crystal metal's unclaimed degree-1 neighbours of the matching element."""
    try:
        cmap = _SG.ccdc_mapping(ccdc_syms, ccdc_P, smi)          # rdkit_idx -> crystal_idx (ligand)
    except Exception:
        cmap = None
    if not cmap:
        return None
    ccdc_P = np.asarray(ccdc_P, float)
    cmet_by_el = defaultdict(list)
    for i, s in enumerate(ccdc_syms):
        if s in _MET:
            cmet_by_el[s].append(i)
    full = dict(cmap)
    # map each SMILES metal -> nearest crystal metal (same element) to its mapped donors
    metal_rdkit = sorted({b["m"] for b in bonds})
    used_metal = set()
    for mk in metal_rdkit:
        el = next((b["metal"] for b in bonds if b["m"] == mk), None)
        cands = [c for c in cmet_by_el.get(el, []) if c not in used_metal]
        if not cands:
            continue
        dons = [cmap[b["l"]] for b in bonds if b["m"] == mk and b["l"] in cmap]
        if dons:
            ctr = np.mean([ccdc_P[d] for d in dons], axis=0)
            best = min(cands, key=lambda c: _dist(ccdc_P[c], ctr))
        else:
            best = cands[0]
        full[mk] = best
        used_metal.add(best)
    # resolve terminal M=E donors (not in the ligand map) to the crystal metal's degree-1 neighbours
    cadj = _geom_bonds(list(ccdc_syms), ccdc_P)
    claimed = set(full.values())
    for b in bonds:
        if b["l"] in full or b["m"] not in full:
            continue
        cm = full[b["m"]]
        cand = [j for j in cadj.get(cm, ()) if ccdc_syms[j] == b["donor"] and j not in claimed]
        if cand:
            pick = min(cand, key=lambda j: _dist(ccdc_P[j], ccdc_P[cm]))
            full[b["l"]] = pick
            claimed.add(pick)
    return full


def _bond_ceiling(metal, donor):
    """The longest a mapped crystal M-L may be and still be a real bond (drops symmetry-ambiguous
    mapping garbage: a graph iso can map a donor to a chemically-equivalent atom several A away).
    Generous enough to keep genuine long / weak / apical / heavy-donor bonds (Mn-N 2.52, Os-Sn 2.69,
    Pd-Te 2.77, Hg-I) yet reject the 3.5-4.5 A garbage a wrong automorphism produces."""
    return max(3.1, 1.45 * (_COV.get(metal, 1.5) + _COV.get(donor, 0.9)))


def _build_anchored_mapping(bonds, ccdc_syms, ccdc_P, build_heavy_syms, build_heavy_P, smi=None):
    """rdkit idx -> crystal xyz idx via the BUILD as a geometric anchor -- the proven, symmetry-robust
    method (find_csd_vs_delfin_diff): element-aware Hungarian-Kabsch aligns the crystal onto the build,
    which fixes the correspondence unambiguously (the build's M-L may be 0.5 A off but its TOPOLOGY /
    shape is right, so the donor is still its nearest crystal atom of that element).  rdkit atom k ==
    build heavy atom k (identity), so build->crystal composes to rdkit->crystal.  None on failure.

    WEDDELL2_ML_ANCHOR_VIA_STRUCTURE_MAP=1 (WEDDELL2 K1d) with a SMILES: that identity is not assumed.
    A build that orders its atoms differently from the SMILES (metal first, say) had its reference
    distances measured between the wrong atoms.  The map is composed instead, as
    find_coord_angle._consistent_cmap does: rdkit -> build heavy index via _structure_mapping, then
    build -> crystal via the correspondence.  If _structure_mapping fails, the identity stays."""
    try:
        from delfin.weddell.detectors.find_csd_vs_delfin_diff import _atom_correspondence
    except Exception:
        return None
    csd = [(s, np.asarray(p, float)) for s, p in zip(ccdc_syms, ccdc_P)]
    bh = [(s, np.asarray(p, float)) for s, p in zip(build_heavy_syms, build_heavy_P)]
    if len(bh) < 3 or len(csd) < 3:
        return None
    try:
        corr = _atom_correspondence(csd, bh)
    except Exception:
        corr = None
    if not corr:
        return None
    b2c = {di: ci for ci, di in corr["pairs"]}           # build_heavy_idx -> crystal idx
    if smi and Chem is not None and os.environ.get("WEDDELL2_ML_ANCHOR_VIA_STRUCTURE_MAP", "0").strip() == "1":
        try:
            m = Chem.MolFromSmiles(smi)
            imap = _structure_mapping(list(build_heavy_syms), np.asarray(build_heavy_P, float), smi, m) if m else None
        except Exception:
            imap = None
        if imap:
            return {r: b2c[bi] for r, bi in imap.items() if bi in b2c}   # rdkit idx -> crystal idx
    return b2c                                           # historical: build_heavy_idx taken as the rdkit idx


def _ref_from_mapping(bonds, mp, ccdc_P):
    """{(m,l): crystal_distance} for each M-L bond whose BOTH ends are mapped AND whose crystal
    distance is a plausible bond (<= _bond_ceiling -- rejects a wrong automorphism's phantom M-L)."""
    ref = {}
    if not mp:
        return ref
    for b in bonds:
        mk, lk = b["m"], b["l"]
        if mk in mp and lk in mp:
            d = _dist(ccdc_P[mp[mk]], ccdc_P[mp[lk]])
            if d <= _bond_ceiling(b["metal"], b["donor"]):
                ref[(mk, lk)] = d
    return ref


def crystal_ml_reference(smi, ccdc_syms, ccdc_P, build_heavy_syms=None, build_heavy_P=None):
    """Precompute {(m_rdkit, l_rdkit): crystal_distance} ONCE per crystal (reused across all build
    frames -- the crystal is constant).  PRIMARY = the reused graph isomorphism (ccdc_mapping's full
    heavy graph incl. the metal -> ligand-only fallback), which is EDGE-PRESERVING so every mapped
    M-L is a genuine crystal bond.  Its one weakness is ligand SYMMETRY (a valid but geometrically
    wrong automorphism, e.g. the W#N and Fe-N references): detected because it then leaves a bond UNMAPPED or maps
    it beyond the covalent ceiling -> the BUILD-anchored geometric correspondence (symmetry-robust)
    disambiguates.  Empty dict when neither yields a reliable map (the check falls back to the prior)."""
    if Chem is None or not ccdc_syms:
        return {}
    bonds = ml_bonds_from_smiles(smi)
    if not bonds:
        return {}
    ccdc_P = np.asarray(ccdc_P, float)
    gmp = _full_graph_mapping(smi, ccdc_syms, ccdc_P) or _ligand_map_plus_metal(smi, ccdc_syms, ccdc_P, bonds)
    gref = _ref_from_mapping(bonds, gmp, ccdc_P)
    if len(gref) == len(bonds):                          # graph iso mapped EVERY bond plausibly -> trust it
        return gref
    if build_heavy_syms is not None and build_heavy_P is not None:
        bmp = _build_anchored_mapping(bonds, ccdc_syms, ccdc_P, build_heavy_syms, build_heavy_P, smi=smi)
        bref = _ref_from_mapping(bonds, bmp, ccdc_P)
        if len(bref) >= len(gref):                       # the anchor recovered >= as many real bonds
            return bref
    return gref


# ===================================================================================================
# 3) chemistry prior band
# ===================================================================================================
def prior_band(metal, donor, kind):
    """(mu, lo, hi, source) for (metal, donor, kind), coarsest-sufficient fallback:
    exact pair -> (period-row, donor, kind) -> (donor, kind) -> covalent-radii default.  A wide band
    (only GROSS errors flag) that stays inside real chemistry -- silent on clean crystals incl. the
    heavy-donor Pd-Te reference."""
    key = (metal, donor, kind)
    if key in _PRIOR:
        mu, lo, hi, n = _PRIOR[key]
        return mu, lo, hi, "pair"
    rk = (_ROW.get(metal, 0), donor, kind)
    if rk in _PRIOR_ROW:
        mu, lo, hi, n = _PRIOR_ROW[rk]
        return mu, lo, hi, "row"
    dk = (donor, kind)
    if dk in _PRIOR_DK:
        mu, lo, hi, n = _PRIOR_DK[dk]
        return mu, lo, hi, "dk"
    # covalent-radii default -- last resort (no calibration data for this pair)
    rs = _COV.get(metal, 1.5) + _COV.get(donor, 0.9)
    if kind == "me":
        mu = rs * 0.82                                  # a multiple bond is ~0.8x the single-bond sum
        return mu, mu - 0.35, mu + 0.35, "radii"
    return rs, rs - 0.55, rs + 0.55, "radii"


# ===================================================================================================
# 4) THE CHECK -- per structure (one frame)
# ===================================================================================================
def check_ml_lengths(syms, P, smi, crystal_ref=None, report_cryst=_REPORT_CRYST, whitelist=None,
                     metal_dmin=None):
    """Per M-L / M=E bond: build length vs EXPECTED (the crystal's own length when available, else
    the chemistry prior).  Flag |build - expected| beyond the calibrated band.  BIDIRECTIONAL: the
    signed delta labels too-short (dative underestimate) vs too-long (M=E flattened / decoordinated).

    `metal_dmin` (optional, from crystal_metal_dmin): {metal_element: tightest crystal bond} -- gates the
    NOT-COORDINATED reclassification with the SURPLUS test (a donor beyond the ratio cut is only "not
    coordinated" if it is ALSO >_NOT_COORD_GAP past the metal's tightest realised bond; otherwise it is a
    weak J-T / apical bond continuous with the sphere and keeps its length label).  None => surplus test
    off (the ratio cut alone decides, the pre-context behaviour).

    `whitelist` (optional, from find_electronic_geometry.electronic_whitelist): a set of (m_rdkit,
    l_rdkit) bonds that are ELECTRONICALLY-EXPECTED LONG (Jahn-Teller axial elongation in a d9/d4-HS
    ion, or a bond trans to a strong sigma-donor).  A "too-long" flag on such a bond is NOT a defect --
    it is the electronic geometry -- so it is suppressed here (the ELECTRONIC axis owns those bonds; the
    two axes never double-report).  None => byte-identical to the pre-whitelist behaviour.  ONLY the
    too-long direction is whitelisted; a too-SHORT axial (the build ignored the J-T distortion) still
    fires -- that is the real defect the ELECTRONIC axis fires on too.

    Returns a severity-sorted anomaly list (schema shared with the SMILES-exact axis):
    {type, where, detail, severity, delta, direction, source, kind, m, l, build, expected}.  None
    only when the SMILES cannot map to this structure (not a DELFIN build & no crystal frame)."""
    if Chem is None:
        return []
    m = Chem.MolFromSmiles(smi)
    if m is None:
        return []
    bonds = ml_bonds_from_smiles(smi)
    if not bonds:
        return []
    P = np.asarray(P, float)
    imap = _structure_mapping(list(syms), P, smi, m)
    if imap is None:
        return None                                     # cannot place the SMILES on this structure
    anoms = []
    for b in bonds:
        mk, lk = b["m"], b["l"]
        if mk not in imap or lk not in imap:
            continue
        build = _dist(P[imap[mk]], P[imap[lk]])
        me = (b["kind"] == "me")
        if crystal_ref and (mk, lk) in crystal_ref:
            expected = crystal_ref[(mk, lk)]
            csum = _cov_sum(b["metal"], b["donor"])
            _dm = (metal_dmin or {}).get(b["metal"])
            _surplus = (_dm is None) or (expected - _dm > _NOT_COORD_GAP)
            if b["donor"] != "H" and expected > _NOT_COORD_FACTOR * csum and _surplus:
                # The crystal leaves this SMILES donor clearly beyond bonding -> it is NOT coordinated
                # in the crystal.  A build-vs-crystal length delta is meaningless here (it would call
                # the missing coordination "M-L too short"); report the coordination-topology mismatch
                # instead.  Crystal-anchored + radii-derived (see _NOT_COORD_FACTOR); excluded from the
                # too-short/too-long length aggregation by _hard() so it never pollutes the M-L delta.
                # TWO conditions: (1) ratio > _NOT_COORD_FACTOR (long for its element pair) AND (2) SURPLUS
                # -- >_NOT_COORD_GAP beyond the metal's TIGHTEST realised crystal bond (crystal_metal_dmin),
                # i.e. a clear outlier separated from the sphere, NOT a weak J-T / apical bond continuous
                # with an (elongated) sphere.  Without (2) a Cu/Zn axial (2.67-2.835 A, ratio ~1.4) would be
                # mislabelled; with it, only a genuine surplus donor (the Sc-N 3.40, 1.35 A past Sc's
                # 2.05 sphere) is reclassified.  A weak bond falls through to the normal length delta.
                # HEAVY donors only: an XRD-soft crystal H is unreliable to declare "not coordinated"
                # (a real but XRD-misplaced hydride would be mislabelled), and metal-hydride coordination
                # is owned by the dedicated hydride axis -- so an M-H beyond the cut keeps its existing
                # length label rather than a false not-coordinated claim.
                anoms.append({
                    "type": "ml-donor-uncoordinated",
                    "where": f"{b['metal']}{imap[mk]}-{b['donor']}{imap[lk]}",
                    "detail": (f"{b['metal']}-{b['donor']} {b['kind']}: SMILES donor sits {expected:.2f}A "
                               f"from the metal in the crystal (> {_NOT_COORD_FACTOR:.2f}x covalent sum "
                               f"{csum:.2f}A = not a bond) -- crystal does NOT coordinate this donor "
                               f"(build places it at {build:.2f}A); coordination-topology / completeness "
                               f"signal, NOT an M-L length defect"),
                    "severity": round((expected - csum) / _SEV_SCALE, 2), "delta": None,
                    "direction": "not-coordinated", "source": "crystal", "kind": b["kind"],
                    "m": imap[mk], "l": imap[lk], "build": round(build, 3), "expected": round(expected, 3)})
                continue
            delta = build - expected
            _ts, _tl = _tol_pair(b["kind"])
            tol = _tl if delta > 0 else _ts          # bidirectional: the crystal band is long-skewed
            source = "crystal"
            band_lo = expected - _ts
            band_hi = expected + _tl
            beyond = abs(delta) - tol
            report = abs(delta) > report_cryst
        else:
            mu, lo, hi, source = prior_band(b["metal"], b["donor"], b["kind"])
            expected = mu
            delta = build - mu
            band_lo, band_hi = lo, hi
            if build < lo - _PRIOR_PAD:
                beyond = (lo - _PRIOR_PAD) - build
            elif build > hi + _PRIOR_PAD:
                beyond = build - (hi + _PRIOR_PAD)
            else:
                beyond = -1.0
            report = beyond > 0.0
        if not report:
            continue
        if (whitelist and delta > 0 and source != "crystal" and (mk, lk) in whitelist
                and beyond <= _WL_MAX_BEYOND):
            continue          # PRIOR-path only, MODEST elongation only: an electronically-expected long
            #                   bond (J-T axial / trans-influence) exceeds the AVERAGED prior band by a
            #                   PLAUSIBLE electronic amount -- correct chemistry the ELECTRONIC axis owns,
            #                   so not double-reported as "too-long".  A GROSS over-stretch (> _WL_MAX_BEYOND
            #                   past the band = near-decoordination) still fires even on a whitelisted bond.
            #                   The crystal path is authoritative (holds the distortion) -> never suppressed.
        direction = "too-long" if delta > 0 else "too-short"
        # a terminal M=E built too long = lost multiple-bond character; a sigma built too short =
        # donor at the covalent-radii floor; a sigma built too long = (near-)decoordination.
        if me and delta > 0:
            what = "M=E multiple bond flattened (built too long)"
        elif me:
            what = "M=E multiple bond built too short"
        elif delta > 0:
            what = "M-L donor built too long (near-decoordinated)"
        else:
            what = "M-L dative donor built too short (covalent-radii floor)"
        sev = abs(delta) / _SEV_SCALE
        anoms.append({
            "type": "ml-too-long" if delta > 0 else "ml-too-short",
            "where": f"{b['metal']}{imap[mk]}-{b['donor']}{imap[lk]}",
            "detail": (f"{b['metal']}-{b['donor']} {b['kind']} bond {build:.2f}A vs "
                       f"{'crystal' if source == 'crystal' else 'prior'} {expected:.2f}A "
                       f"(delta {delta:+.2f}A, {source}) -- {what}"),
            "severity": round(sev, 2), "delta": round(delta, 3), "direction": direction,
            "source": source, "kind": b["kind"], "m": imap[mk], "l": imap[lk],
            "build": round(build, 3), "expected": round(expected, 3),
            "band_lo": round(band_lo, 3), "band_hi": round(band_hi, 3)})
    if _collapse_on():
        for mi, xi, ms, xs, d in _nonbonded_collapses(list(syms), P, imap, bonds, m):
            anoms.append({
                "type": "ml-nonbonded-collapse",
                "where": f"{ms}{mi}-{xs}{xi}",
                "detail": (f"{ms}-{xs} {d:.2f}A: this atom is NOT drawn as a donor in the SMILES yet "
                           f"sits inside the CCDC collapse floor for the {ms}-{xs} pair -- a heavy "
                           f"atom crushed into the metal (coordination defect, not an M-L length "
                           f"delta); the drawn donors can be perfectly in-band while this happens"),
                "severity": round((_cov_sum(ms, xs) - d) / _SEV_SCALE, 2), "delta": None,
                "direction": "collapsed-onto-metal", "source": "pair-floor", "kind": "nonbonded",
                "m": mi, "l": xi, "build": round(d, 3), "expected": None})
    anoms.sort(key=lambda a: -a["severity"])
    return anoms


def _hard(anoms, me_tol=None, sigma_tol=None):
    """Subset of anomalies past the HARD flag threshold (crystal-anchored: kind- AND direction-
    dependent tol, see _tol_pair; prior-anchored: any reported deviation is already past the padded
    band).  A not-coordinated donor is a coordination-TOPOLOGY signal, not a LENGTH violation -> never
    a hard length flag (so it stays out of ml_len_worst_* and never marks a frame unrealized); a
    non-bonded collapse is a COORDINATION defect with its own column, likewise not a length flag.
    Explicit me_tol/sigma_tol override both directions (kept for callers that pin a tolerance)."""
    out = []
    for a in anoms:
        if a["type"] in ("ml-donor-uncoordinated", "ml-nonbonded-collapse"):
            continue
        if a["source"] == "crystal":
            if me_tol is not None or sigma_tol is not None:
                tol = (me_tol if a["kind"] == "me" else sigma_tol) or 0.0
            else:
                _ts, _tl = _tol_pair(a["kind"])
                tol = _tl if a["delta"] > 0 else _ts
            if abs(a["delta"]) > tol:
                out.append(a)
        else:
            out.append(a)
    return out


# ===================================================================================================
# 5) manifold aggregation (for the validate() row)
# ===================================================================================================
def manifold_worst_ml(frames, smi, ccdc_syms=None, ccdc_P=None, whitelist=None):
    """Per-frame worst M-L / M=E length violation over the WHOLE build manifold (not best_valid) --
    the loop must see a frame-0 length defect the best-of would hide.  Returns the validate columns.

    frames: list of (syms, P) heavy+H per build frame.  ccdc_*: the crystal (anchors the reference).
    whitelist: optional (m_rdkit,l_rdkit) set of electronically-expected-long bonds -> their too-long
    flag is suppressed (see check_ml_lengths).  None => byte-identical to the pre-whitelist behaviour.
    """
    ref = {}
    dmin = None
    if ccdc_syms is not None and ccdc_P is not None and frames:
        try:
            bs, bP = frames[0]
            bh = [(bs[i], bP[i]) for i in range(len(bs)) if bs[i] != "H"]   # frame-0 anchor (heavy)
            ref = crystal_ml_reference(smi, list(ccdc_syms), np.asarray(ccdc_P, float),
                                       [s for s, _ in bh], [p for _, p in bh])
            dmin = crystal_metal_dmin(list(ccdc_syms), np.asarray(ccdc_P, float))   # surplus-test anchor
        except Exception:
            ref = {}
    worst_sev = 0.0
    worst_n = 0
    worst_ex = None
    worst_delta = None
    worst_dir = None
    best_clean = None                                   # best-of: min hard-count over frames
    n_anchored = len(ref)
    uncoord = []                                        # SMILES donors the CRYSTAL does not coordinate
    collapse_n = 0 if _collapse_on() else None          # PER-FRAME worst count of crushed non-donors
    collapse_where = None
    for syms, P in frames:
        an = check_ml_lengths(list(syms), np.asarray(P, float), smi, crystal_ref=ref, whitelist=whitelist,
                              metal_dmin=dmin)
        if an is None:
            continue
        _col = [a for a in an if a["type"] == "ml-nonbonded-collapse"]
        if collapse_n is not None and len(_col) > collapse_n:
            collapse_n = len(_col)
            collapse_where = ";".join(a["where"] for a in _col[:4])
        hard = _hard(an)
        best_clean = len(hard) if best_clean is None else min(best_clean, len(hard))
        if hard and hard[0]["severity"] > worst_sev:
            worst_sev = hard[0]["severity"]
            worst_n = len(hard)
            worst_ex = hard[0]["where"]
            worst_delta = hard[0]["delta"]
            worst_dir = hard[0]["direction"]
        if not uncoord:                                 # crystal-anchored -> frame-invariant, capture once
            uncoord = [a["where"] for a in an if a["type"] == "ml-donor-uncoordinated"]
    return {
        "ml_len_worst_sev": round(worst_sev, 2),        # PER-FRAME worst hard M-L violation severity
        "ml_len_worst_n": worst_n,                      # how many M-L bonds violate on that frame
        "ml_len_worst_delta": worst_delta,              # signed A (direction-carrying)
        "ml_len_worst_dir": worst_dir,                  # too-short / too-long
        "ml_len_worst_where": worst_ex,                 # which M-L bond (diagnosis)
        "ml_len_realized": (best_clean == 0) if best_clean is not None else None,  # some frame clean?
        "ml_len_n_anchored": n_anchored,                # #bonds anchored to the crystal (else prior)
        "ml_len_uncoord_n": len(uncoord),               # #SMILES donors the CRYSTAL does not coordinate
        "ml_len_uncoord_where": ";".join(uncoord) or None,  # which donor(s) -- coordination-topology signal
        "ml_len_collapse_n": collapse_n,                # #UNDRAWN heavy atoms crushed into a metal (worst frame)
        "ml_len_collapse_where": collapse_where,        # which atom(s) -- coordination defect, not a length delta
    }


def extract_crystal_fragment(ccdc_syms, ccdc_P, build_syms):
    """Crystal heavy fragment matched to the build's heavy formula (drops counter-ions / solvent /
    lattice) -- the SAME extraction validate() uses, so inspect + validate see the same crystal.
    Returns (frag_syms, frag_P) or (None, None) when no formula-matched fragment exists."""
    try:
        from delfin.weddell.detectors.csd_rmsd_best_isomer import extract_metal_fragment, heavy_only
        from collections import Counter
    except Exception:
        return None, None
    atoms = [(s, np.asarray(p, float)) for s, p in zip(ccdc_syms, ccdc_P)]
    bh = Counter(s for s in build_syms if s != "H")
    frag = heavy_only(extract_metal_fragment(atoms, bh))
    if not frag:
        return None, None
    return [s for s, _ in frag], [np.asarray(p, float) for _, p in frag]


def inspect_ml(build_syms, build_P, smi, ccdc_full_syms=None, ccdc_full_P=None, whitelist=None):
    """The M-L LENGTH verdict for inspect (frame 0): biggest-first anomaly list + a header summary.
    Anchors to the crystal when one is supplied (extracts the metal fragment first); otherwise the
    chemistry prior.  `whitelist` (optional) suppresses too-long flags on electronically-expected-long
    bonds (see check_ml_lengths); None => byte-identical.  Returns {anoms, n_bonds, n_anchored, source}."""
    bonds = ml_bonds_from_smiles(smi)
    ref = {}
    dmin = None
    if ccdc_full_syms is not None and ccdc_full_P is not None:
        fs, fp = extract_crystal_fragment(ccdc_full_syms, ccdc_full_P, build_syms)
        if fs is not None:
            try:
                bh = [(build_syms[i], np.asarray(build_P[i], float))
                      for i in range(len(build_syms)) if build_syms[i] != "H"]   # frame-0 anchor
                ref = crystal_ml_reference(smi, fs, fp, [s for s, _ in bh], [p for _, p in bh])
                dmin = crystal_metal_dmin(list(fs), np.asarray(fp, float))        # surplus-test anchor
            except Exception:
                ref = {}
    an = check_ml_lengths(list(build_syms), np.asarray(build_P, float), smi, crystal_ref=ref,
                          whitelist=whitelist, metal_dmin=dmin)
    return {"anoms": an or [], "n_bonds": len(bonds), "n_anchored": len(ref),
            "source": "crystal" if ref else "prior",
            "n_uncoord": sum(1 for a in (an or []) if a["type"] == "ml-donor-uncoordinated"),
            "n_collapse": sum(1 for a in (an or []) if a["type"] == "ml-nonbonded-collapse")}


# ===================================================================================================
# CLI -- calibration + two-sided verification (dev / evidence; the eye verdict travels via eye.py)
# ===================================================================================================
def _read_xyz_single(path):
    from delfin.weddell.detectors.csd_rmsd_best_isomer import parse_xyz_single
    from pathlib import Path
    at = parse_xyz_single(Path(path))
    return [s for s, _ in at], [p for _, p in at]


def _read_frames(path):
    from delfin.weddell.detectors.csd_rmsd_best_isomer import parse_xyz_multiframe
    out = []
    for _lbl, at in parse_xyz_multiframe(path):
        out.append(([s for s, _ in at], np.array([p for _, p in at])))
    return out


def _crystal_fragment(ccdc_path, build_syms):
    """Crystal heavy fragment matched to the build's heavy formula (drops counter-ions/solvent) --
    the SAME extraction validate() / the diff detector use."""
    from delfin.weddell.detectors.csd_rmsd_best_isomer import parse_xyz_single, extract_metal_fragment, heavy_only
    from collections import Counter
    from pathlib import Path
    csd = parse_xyz_single(Path(ccdc_path))
    bh = [s for s in build_syms if s != "H"]
    frag = heavy_only(extract_metal_fragment(csd, Counter(bh)))
    return [s for s, _ in frag], [p for _, p in frag]


def _cli_calibrate(ccdc_dir, rids, out_json, cap=100000):
    """Build the (metal,donor,kind) prior from clean CCDC crystals: geometric M-L bonds, kind by the
    donor's non-metal heavy degree (0 => terminal M=E), robust p0.5..p99.5 band per key."""
    import json
    from delfin.weddell.detectors.csd_rmsd_best_isomer import parse_xyz_single
    from pathlib import Path
    buckets = defaultdict(list)
    n_ok = 0
    for i, rc in enumerate(rids[:cap]):
        p = os.path.join(ccdc_dir, rc + ".xyz")
        if not os.path.exists(p):
            continue
        at = parse_xyz_single(Path(p))
        if not at:
            continue
        syms = [s for s, _ in at]
        P = np.array([q for _, q in at])
        hv = [k for k in range(len(syms)) if syms[k] != "H"]
        cen = _center_elems([syms[k] for k in hv])
        if not cen:
            continue
        adj = _geom_bonds([syms[k] for k in hv], [P[k] for k in hv])
        for a, nbrs in adj.items():
            sa = syms[hv[a]]
            if sa not in cen:
                continue
            for bb in nbrs:
                sb = syms[hv[bb]]
                if sb in cen:
                    continue
                # kind: terminal M=E if the donor has NO non-centre heavy neighbour
                n_org = sum(1 for c in adj.get(bb, ()) if syms[hv[c]] not in cen)
                kind = "me" if (sb in _ME_DONORS and n_org == 0) else "sigma"
                d = _dist(P[hv[a]], P[hv[bb]])
                if 0.9 < d < 4.0:
                    buckets[(sa, sb, kind)].append(d)
        n_ok += 1

    def _band(vals):
        # p0.1..p99.9 robust NORMAL band (user: "calibrate on the NORMAL band p99.9, not MAX") --
        # wide enough to stay SILENT on the real long/short crystal tails (a genuine 2.48 Zn-N,
        # 2.72 Ni-Br, 2.81 Ag-O must not fire the prior), the prior is only a gross-error safety net.
        v = sorted(vals)
        n = len(v)
        mu = float(np.median(v))
        lo = v[max(0, int(0.001 * n))]
        hi = v[min(n - 1, int(round(0.999 * n)) - 1)]
        return round(mu, 3), round(lo, 3), round(hi, 3), n

    pair, row, dk = {}, {}, {}
    row_acc = defaultdict(list)
    dk_acc = defaultdict(list)
    for (mm, dn, ki), vals in buckets.items():
        row_acc[(_ROW.get(mm, 0), dn, ki)].extend(vals)
        dk_acc[(dn, ki)].extend(vals)
        if len(vals) >= 8:
            pair["|".join((mm, dn, ki))] = _band(vals)
    for (r, dn, ki), vals in row_acc.items():
        if len(vals) >= 12:
            row["|".join((str(r), dn, ki))] = _band(vals)
    for (dn, ki), vals in dk_acc.items():
        if len(vals) >= 12:
            dk["|".join((dn, ki))] = _band(vals)
    json.dump({"pair": pair, "row": row, "dk": dk, "n_crystals": n_ok},
              open(out_json, "w"), indent=0)
    print(f"[calibrate] crystals={n_ok}  pair_keys={len(pair)}  row_keys={len(row)}  dk_keys={len(dk)}")
    print(f"[calibrate] wrote {out_json}")
    # show the b-list-relevant pairs
    for k in ("Mn|N|sigma", "Fe|N|sigma", "Ni|O|sigma", "Os|Sn|sigma", "Pd|Te|sigma",
              "Tc|O|me", "Re|N|me", "V|O|me", "W|N|me", "W|O|me", "Re|O|me"):
        if k in pair:
            print(f"    {k:16} mu={pair[k][0]}  band=[{pair[k][1]},{pair[k][2]}]  n={pair[k][3]}")


def _smiles_of(rid):
    """SMILES of a reference id: the configured pool file (delfin.weddell._config.smiles_for) first, then
    the optional private harness_smiles helper when it is importable."""
    smi = _config.smiles_for(rid)
    if smi:
        return smi
    try:
        from harness_smiles import smiles_of  # type: ignore
    except ImportError:
        return None
    return smiles_of(rid)


def _cli_crystal(rid, ccdc_dir):
    smi = _smiles_of(rid)
    csyms, cP = _read_xyz_single(os.path.join(ccdc_dir, rid + ".xyz"))
    ref = crystal_ml_reference(smi, csyms, cP)
    bonds = ml_bonds_from_smiles(smi)
    print(f"{rid}  n_ml_bonds={len(bonds)}  n_crystal_anchored={len(ref)}")
    for b in bonds:
        d = ref.get((b["m"], b["l"]))
        print(f"  {b['metal']}{b['m']}-{b['donor']}{b['l']}  kind={b['kind']}  "
              f"crystal={('%.3f' % d) if d else 'unmapped'}")


def _cli_check(build_xyz, rid, ccdc_dir):
    smi = _smiles_of(rid)
    frames = _read_frames(build_xyz)
    csyms = cP = None
    cpath = os.path.join(ccdc_dir, rid + ".xyz")
    if os.path.exists(cpath):
        bsyms = frames[0][0]
        csyms, cP = _crystal_fragment(cpath, bsyms)
    res = manifold_worst_ml(frames, smi, csyms, cP)
    print(f"{rid}: {res}")
    # frame-0 detail (same build-anchored crystal reference)
    bh = [(frames[0][0][i], frames[0][1][i]) for i in range(len(frames[0][0])) if frames[0][0][i] != "H"]
    ref = crystal_ml_reference(smi, csyms, cP, [s for s, _ in bh], [p for _, p in bh]) if csyms else {}
    if "--dump" in sys.argv:
        imap = _structure_mapping(frames[0][0], frames[0][1], smi, Chem.MolFromSmiles(smi))
        for b in ml_bonds_from_smiles(smi):
            cd = ref.get((b["m"], b["l"]))
            bd = _dist(frames[0][1][imap[b["m"]]], frames[0][1][imap[b["l"]]]) if imap else None
            print(f"    {b['metal']}{b['m']}-{b['donor']}{b['l']} kind={b['kind']} "
                  f"crystal={('%.3f' % cd) if cd else 'None'} build={('%.3f' % bd) if bd else '?'}")
    _dmin = crystal_metal_dmin(list(csyms), np.asarray(cP, float)) if csyms else None
    an = check_ml_lengths(frames[0][0], frames[0][1], smi, crystal_ref=ref, metal_dmin=_dmin) or []
    for a in _hard(an):
        print(f"  [{a['type']:12}] {a['where']:16} sev {a['severity']:.2f}  {a['detail']}")
    for a in an:                                          # coordination-topology signals (excluded from _hard)
        if a["type"] == "ml-donor-uncoordinated":
            print(f"  [NOT-COORD    ] {a['where']:16} {a['detail']}")
        elif a["type"] == "ml-nonbonded-collapse":
            print(f"  [COLLAPSE     ] {a['where']:16} sev {a['severity']:.2f}  {a['detail']}")


if __name__ == "__main__":
    # SMILES lookup: the configured pool file (WEDDELL_SMILES_POOL, see delfin.weddell._config) so the
    # CLI has zero eye.py coupling.

    cmd = sys.argv[1] if len(sys.argv) > 1 else "help"
    if cmd == "calibrate":
        ccdc_dir = sys.argv[2]
        rids = [l.strip() for l in open(sys.argv[sys.argv.index("--rids") + 1])] \
            if "--rids" in sys.argv else \
            sorted(os.path.splitext(f)[0] for f in os.listdir(ccdc_dir) if f.endswith(".xyz"))
        cap = int(sys.argv[sys.argv.index("--cap") + 1]) if "--cap" in sys.argv else 100000
        out = sys.argv[sys.argv.index("--out") + 1] if "--out" in sys.argv \
            else os.path.join(_config.calibration_dir(), "_ml_prior.json")
        _cli_calibrate(ccdc_dir, rids, out, cap)
    elif cmd == "crystal":
        _cli_crystal(sys.argv[2], sys.argv[3])
    elif cmd == "check":
        _cli_check(sys.argv[2], sys.argv[3], sys.argv[4])
    elif cmd == "verify":
        # TWO-SIDED evidence harness.
        #   --fire  <rids>  builds/<rid>.xyz vs crystal  -> systems that FIRE (M-L length, biggest-first)
        #                   + the NOT-COORDINATED reclassifications (SMILES donor beyond bonding in crystal)
        #   --silent <rids> the crystal's OWN M-L vs the PRIOR band -> FALSE fires (target 0) + the
        #                   NOT-COORDINATED ratio calibration (real long/dative bonds must stay < factor)
        builds = sys.argv[sys.argv.index("--builds") + 1]
        ccdc = sys.argv[sys.argv.index("--ccdc") + 1]

        def _S(rid):
            return _smiles_of(rid)
        if "--fire" in sys.argv:
            rids = [l.strip() for l in open(sys.argv[sys.argv.index("--fire") + 1]) if l.strip()]
            fires = []
            uncoords = []
            collapses = []
            n_seen = 0
            for rid in rids:
                smi = _S(rid)
                bx = os.path.join(builds, rid + ".xyz")
                cx = os.path.join(ccdc, rid + ".xyz")
                if not (smi and os.path.exists(bx) and os.path.exists(cx)):
                    continue
                frames = _read_frames(bx)
                csyms, cP = _crystal_fragment(cx, frames[0][0])
                res = manifold_worst_ml(frames, smi, csyms, cP)
                n_seen += 1
                if res["ml_len_worst_sev"] > 0:
                    fires.append((abs(res["ml_len_worst_delta"] or 0), rid, res))
                if res.get("ml_len_uncoord_n"):
                    uncoords.append((rid, res["ml_len_uncoord_n"], res["ml_len_uncoord_where"]))
                if res.get("ml_len_collapse_n"):
                    collapses.append((rid, res["ml_len_collapse_n"], res["ml_len_collapse_where"]))
            print(f"### evaluated {n_seen}/{len(rids)} rids (rest: no SMILES / no build / no crystal)")
            print(f"### NON-BONDED COLLAPSE: {len(collapses)}/{n_seen} systems carry an undrawn heavy "
                  f"atom crushed into a metal")
            for rid, n, where in collapses[:40]:
                print(f"  COLLAPSE {rid:9} n={n}  {where}")
            fires.sort(reverse=True)
            print(f"=== FIRE side (M-L LENGTH too-short/too-long): {len(fires)}/{len(rids)} fire "
                  f"(biggest-first) ===")
            for ad, rid, r in fires:
                print(f"  {rid:9} {r['ml_len_worst_where']:16} delta={r['ml_len_worst_delta']:+.2f}A "
                      f"({r['ml_len_worst_dir']:9}) sev={r['ml_len_worst_sev']:.2f} "
                      f"anchored={r['ml_len_n_anchored']}")
            print(f"=== NOT-COORDINATED (SMILES donor beyond bonding in crystal): "
                  f"{len(uncoords)}/{len(rids)} systems ===")
            for rid, n, where in uncoords:
                print(f"  {rid:9} {where}  (n={n}) -- topology signal, NOT counted as M-L length defect")
        if "--silent" in sys.argv:
            rids = [l.strip() for l in open(sys.argv[sys.argv.index("--silent") + 1]) if l.strip()]
            n_ok = n_fire = 0
            offenders = []
            ratios = []                 # (ratio, dist, metal, donor, kind, rid) for EVERY mapped crystal M-L
            n_uncoord_sys = 0
            uncoord_ex = []
            for rid in rids:
                smi = _S(rid)
                cx = os.path.join(ccdc, rid + ".xyz")
                if not (smi and os.path.exists(cx)):
                    continue
                csyms, cP = _read_xyz_single(cx)
                fs, fp = extract_crystal_fragment(csyms, cP, csyms)
                if fs is None:
                    continue
                ref = crystal_ml_reference(smi, fs, fp)
                if not ref:
                    continue
                dmin = crystal_metal_dmin(list(fs), np.asarray(fp, float))
                n_ok += 1
                bad = []
                sys_uncoord = []
                for b in ml_bonds_from_smiles(smi):
                    d = ref.get((b["m"], b["l"]))
                    if d is None:
                        continue
                    mu, lo, hi, src = prior_band(b["metal"], b["donor"], b["kind"])
                    if d < lo - _PRIOR_PAD or d > hi + _PRIOR_PAD:
                        bad.append(f"{b['metal']}-{b['donor']}({b['kind']}) {d:.2f} outside [{lo},{hi}]({src})")
                    csum = _cov_sum(b["metal"], b["donor"])
                    _dm = dmin.get(b["metal"])
                    # reclassify: heavy donor, long for the pair AND a surplus outlier (mirrors check_ml_lengths)
                    reclass = (b["donor"] != "H" and d > _NOT_COORD_FACTOR * csum
                               and (_dm is None or d - _dm > _NOT_COORD_GAP))
                    ratios.append((d / csum, d, b["metal"], b["donor"], b["kind"], rid, reclass))
                    if reclass:
                        gap = "" if _dm is None else f" gap={d - _dm:.2f}"
                        sys_uncoord.append(f"{b['metal']}-{b['donor']}({b['kind']}) {d:.2f}={d/csum:.2f}x{gap}")
                if bad:
                    n_fire += 1
                    offenders.append((rid, bad))
                if sys_uncoord:
                    n_uncoord_sys += 1
                    uncoord_ex.append((rid, sys_uncoord))
            print(f"=== SILENT side (prior vs real crystal M-L): {n_fire}/{n_ok} crystals false-fire "
                  f"(target 0) ===")
            for rid, bad in offenders[:25]:
                print(f"  FALSE-FIRE {rid}: {'; '.join(bad)}")
            # NOT-COORDINATED calibration: the ratio distribution of clean-crystal mapped M-L bonds --
            # real long/dative bonds sit in the bulk; only genuine SMILES-over-coordination reaches the tail.
            ratios.sort(reverse=True)
            rr = np.array([r for r, *_ in ratios]) if ratios else np.array([0.0])
            n_reclass = sum(1 for t in ratios if t[6])
            print(f"\n=== NOT-COORDINATED calibration ({len(ratios)} clean mapped M-L bonds, "
                  f"factor={_NOT_COORD_FACTOR}, surplus-gap={_NOT_COORD_GAP}A) ===")
            print("  ratio d/(r_m+r_l) pctiles: " + "  ".join(
                f"p{p}={np.percentile(rr, p):.3f}" for p in (50, 95, 99, 99.5, 99.9)))
            for thr in (1.30, 1.35, 1.40, 1.45, 1.50):
                n = int((rr > thr).sum())
                print(f"    ratio > {thr:.2f}: {n:5d} bonds ({100.0*n/len(rr):.3f}%)")
            print(f"  bonds ratio>factor AND surplus (RECLASSIFIED not-coord): {n_reclass} "
                  f"(ratio-only would be {int((rr > _NOT_COORD_FACTOR).sum())} -- the surplus test spares "
                  f"the J-T/apical weak-bond tail)")
            print(f"  clean crystals with >=1 NOT-COORD reclassification: {n_uncoord_sys}/{n_ok} "
                  f"(each MUST be a genuine SMILES-over-coordination, NOT a real bond)")
            print("  top-30 highest-ratio mapped crystal M-L (RECLASSIFIED=surplus; unmarked=weak bond kept):")
            for r, d, m, dn, k, rid, rc in ratios[:30]:
                print(f"    ratio={r:.3f}  {m}-{dn}({k}) {d:.2f}A  {rid}{' <-RECLASSIFIED' if rc else ''}")
            for rid, ex in uncoord_ex[:40]:
                print(f"  NOT-COORD {rid}: {'; '.join(ex)}")
    else:
        print("usage: find_ml_bond_length.py {calibrate <ccdc_dir> [--rids f] [--cap N] [--out j]"
              " | crystal <rid> <ccdc_dir> | check <build_xyz> <rid> <ccdc_dir>}")

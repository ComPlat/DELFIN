#!/usr/bin/env python3
"""find_graph_geometry.py -- GRAPH-ENVIRONMENT per-atom geometry axis (Axis 7, the UNIVERSALITY backbone).

PRINCIPLE (user 2026-07-16, translated): "The theoretical geometry of an atom is derived from the TOPOLOGY
OF ITS GRAPH ENVIRONMENT -- its neighbours, their bonds, the local graph pattern -- NOT
from element+hybridisation alone; the graph context IS the theory."

So for EVERY heavy atom, of ANY element, the expected LOCAL geometry (coordination number, planarity,
ideal angle set) is derived from its LOCAL GRAPH NEIGHBOURHOOD -- degree, neighbour elements, bond
orders (perceived from bond LENGTH, whole periodic table), ring/aromatic membership -- and compared to
the build (and to the crystal), per atom, every frame.  This GENERALISES the existing per-atom
geometry detectors, which read hybridisation from RDKit per element and can MISLABEL:

  * `smiles_geometry_check.check_vs_smiles` maps RDKit GetHybridization -> a FIXED angle
    (SP->180 / SP2->120 / SP3->109.5).  The RDKit label comes from the DELFIN SMILES's drawn bond
    orders, which can disagree with the real molecule.  Concrete calibration case, an acenaphthene-bridged ligand: the DELFIN
    SMILES draws the acenaphthene bridge as an sp3 C-C single bond, so RDKit calls those carbons SP3
    and expects 109.5 -- but the crystal holds a C=C (sp2, planar ~120) there.  A graph-environment
    derivation reads the SHORT C-C bond in the geometry as pi-character -> sp2/planar -> the CORRECT
    expectation, where the raw hybridisation label is wrong.  AND it needs NO crystal to do so
    (bond-order from length is intrinsic), so it also fixes the label when CONSTRUCTING new space.

WHY UNIVERSAL (no per-element geometry hardcode): the expected geometry is derived from
  (1) COVALENT RADII per element (`_COV_R`, H->Bi + metals) -> bond perception + bond-order class,
  (2) VALENCE ELECTRONS per periodic GROUP (`_VE`) -> VSEPR lone-pair count -> electron-domain
      geometry, first-principles (nothing says "N -> pyramidal"; it is DERIVED from group+graph),
  (3) the 307k-CCDC per-ENVIRONMENT-SIGNATURE Walsh ceiling landscape (`PYRAMID_ENV_CEILING`, the SAME
      signature this axis computes) as the empirical planarity band.
A Sb, a Te, an actinide, a hypervalent centre, a pi-bonded / bridging donor all slot into the SAME
graph-derived rule -- there is no element/motif special-case.

DUAL GROUND TRUTH (crystal wins), the SAME stack the M-L length + torsion axes use:
  (a) the CRYSTAL's OWN local geometry for that SAME atom (build<->crystal via the element-aware
      Hungarian-Kabsch correspondence, `find_csd_vs_delfin_diff._atom_correspondence`).  AUTHORITATIVE:
      it captures the LEGITIMATE distortion the crystal actually has (Jahn-Teller, ring strain, a real
      bent metallocene) so those never false-fire, and its bond orders resolve the sp2/sp3 label.
  (b) the GRAPH-derived theory ideal (VSEPR from the local coordination) + the CCDC signature ceiling,
      the fallback when no crystal exists (constructing new space) and the cross-check.

READ-ONLY eye instrument.  XRD-silent by construction (build := crystal -> deviation 0).  BIDIRECTIONAL
(the signed deviation distinguishes over-pyramidalised from over-flattened, too-open from too-closed).
License-clean (geometry is the input; CCDC only calibrates the per-signature band).

OVERLAP / de-dup (honest): this SUBSUMES the ideal-derivation of the RDKit-hyb angle detectors
(`smiles_geometry_check` hyb-angle, sp-not-linear; `find_sp3_geometry`'s hardcoded tetrahedron) by
deriving the ideal from the graph instead of an RDKit label / element table.  It COMPLEMENTS
`find_pyramidalization` (which is Walsh-OOP-only and trigonal-only) by generalising to every CN and
adding the angle + sp3-flattened directions, and it keys its planarity into the SAME `env_sig` /
`PYRAMID_ENV_CEILING`, so it does not double-fire the same OOP DOF -- an atom flagged here is de-duped
by its label at the eye level.  d/f-block METAL centres are deferred to the coordination axes
(`metric_coord_geom` / `find_arrangement`); this axis judges the LIGAND atoms' own local geometry
(incl. the heavy metalloid donors Sb/Sn/Te/As/Se the eye was blind to).
"""
from __future__ import annotations

import math
import os
import sys

import numpy as np

_HERE = os.path.dirname(os.path.abspath(__file__))

# REUSE the pyramidalization axis's proven, whole-periodic-table primitives so the env-signature this
# axis computes matches the 307k-CCDC ceiling table byte-for-byte (no drift, no duplication -- one
# toolchain).  `_env_signature`/`_bond_class`/`_conj_cutoff` fall back to covalent radii for EVERY
# element pair, so no atom is uncovered.
from delfin.weddell.detectors.find_pyramidalization import (          # noqa: E402
    _COV_R, _conj_cutoff, _bond_class, _env_signature, _build_heavy_adj,
)
from delfin.weddell.detectors._pyramid_table import PYRAMID_ENV_CEILING   # noqa: E402  (DELFIN_EYE_PYRAMID_TABLE_REBUILT selects)
from delfin.crystaltables import table                                    # noqa: E402

# ---------------------------------------------------------------------------------------------------
# FIRST-PRINCIPLES atomic data -- valence electrons by periodic GROUP (like covalent radii, a universal
# per-element FALLBACK, NOT a per-element geometry table: nothing here maps an element to a shape; the
# shape is DERIVED via VSEPR from this count + the graph).  Absent element (d/f-block metal) -> no
# theory ideal (the atom is judged crystal-anchored only, and metal COORDINATION geometry is deferred
# to the dedicated coordination axes).
# ---------------------------------------------------------------------------------------------------
_VE = {
    "H": 1, "Li": 1, "Na": 1, "K": 1, "Rb": 1, "Cs": 1,
    "Be": 2, "Mg": 2, "Ca": 2, "Sr": 2, "Ba": 2,
    "B": 3, "Al": 3, "Ga": 3, "In": 3, "Tl": 3,
    "C": 4, "Si": 4, "Ge": 4, "Sn": 4, "Pb": 4,
    "N": 5, "P": 5, "As": 5, "Sb": 5, "Bi": 5,
    "O": 6, "S": 6, "Se": 6, "Te": 6, "Po": 6,
    "F": 7, "Cl": 7, "Br": 7, "I": 7, "At": 7,
    "Ne": 8, "Ar": 8, "Kr": 8, "Xe": 8, "Rn": 8,
}

# d/f-block coordination CENTRES (the SAME set the M-L axis treats as centres) -- their OWN local
# geometry (planarity/angles of a 3- or 4-coordinate metal) is COORDINATION geometry / isomerism,
# judged by metric_coord_geom / find_arrangement, so this per-atom LIGAND axis defers them.  A metal
# is still a full NEIGHBOUR of the ligand atoms it binds (the M-donor vector is part of the donor's
# local geometry), which is why bond perception below keeps it.
_DF_METAL = frozenset(
    "Sc Ti V Cr Mn Fe Co Ni Cu Zn Y Zr Nb Mo Tc Ru Rh Pd Ag Cd Hf Ta W Re Os Ir Pt Au Hg "
    "La Ce Pr Nd Pm Sm Eu Gd Tb Dy Ho Er Tm Yb Lu Ac Th Pa U Np Pu".split())

# Period-2 non-metals cannot expand the octet -> a HARD maximum sigma-coordination (the octet rule,
# first-principles from the period, NOT a per-element geometry table).  A build carbon with 5-9
# neighbours (a collapsed / crushed region -- the acenaphthene blob of that case) is an IMPOSSIBLE valence the
# graph exposes with no crystal needed.  Period-3+ main-group is hypervalent (PF6/SF6/IO4/Sb/Te) so it
# is NOT capped here (its coordination is judged crystal-anchored).  BORON is EXCLUDED: it is
# electron-deficient and forms multi-centre bonds (closo-boranes / carborane cages are legitimately
# CN5-6), so an octet cap would false-fire on every cluster.  Generous (clean crystals sit at
# C<=4/N<=4/O<=2 with the 1.30 covalent tol), so it stays XRD-silent.
_MAXCN = {"C": 4, "N": 4, "O": 4, "F": 2}

# Period-2 elements delocalise a lone pair into an adjacent pi-system, so a 3-coordinate CONJUGATED
# N / O / C is trigonal-PLANAR (amide N, furan-type O, enolate C).  Period-3+ p-block (P, S, Se, As,
# Sb, Te, Bi, I) keeps a STEREOCHEMICALLY-ACTIVE lone pair -> a 3-coordinate phosphine / thioether /
# stibine is PYRAMIDAL even when a neighbour bond looks conjugated (a dative bond to a metal is not a
# planarising pi-bond).  This is the physical basis for treating conjugation-implies-planar as
# PERIOD-2-only (first-principles from the period, no per-element geometry table).
_PERIOD2 = frozenset("Li Be B C N O F".split())

# ---- thresholds (calibrated to fire on real defects, silent on clean CCDC crystal-vs-itself) --------
# PLANARITY (sp2/sp3) -- reuse the smiles_geometry_check p99.9 band so the two axes agree.
_PYR_BUILD_MIN = table("find_graph_geometry._PYR_BUILD_MIN", default=12.0,
            generator={"cod": "delfin.weddell.detectors.find_graph_geometry", "csd": None},
            source="CSD-legacy",
            what="min Walsh bend on a build centre before it is judged pyramidal (deg)")     # only judge a build centre actually bent past this Walsh (deg)
_PYR_OVER = table("find_graph_geometry._PYR_OVER", default=12.0,
            generator={"cod": "delfin.weddell.detectors.find_graph_geometry", "csd": None},
            source="CSD-legacy",
            what="Walsh excess over the crystal reference that fires over-pyramidal (deg)")          # build Walsh exceeds the reference by more than this -> over-pyramidalised (sp2 built pyramidal)
_PYR_CEIL_FLOOR = table("find_graph_geometry._PYR_CEIL_FLOOR", default=17.0,
            generator={"cod": "delfin.weddell.detectors.find_graph_geometry", "csd": None},
            source="CSD-legacy",
            what="planar-expected ceiling for the NO-crystal theory path (deg; hair above the p99.9 clean band)")    # planar-expected ceiling for the NO-crystal theory path (deg; a hair above the p99.9 clean band)
_PYR_REF_PYR = table("find_graph_geometry._PYR_REF_PYR", default=22.0,
            generator={"cod": "delfin.weddell.detectors.find_graph_geometry", "csd": None},
            source="CSD-legacy",
            what="crystal Walsh above which the crystal holds the centre pyramidal (deg)")       # crystal Walsh above this -> the crystal holds the centre PYRAMIDAL (sp3)
_FLAT_MAX = table("find_graph_geometry._FLAT_MAX", default=6.0,
            generator={"cod": "delfin.weddell.detectors.find_graph_geometry", "csd": None},
            source="CSD-legacy",
            what="build Walsh below which a pyramidal reference reads over-planarised (deg)")           # build Walsh below this while the reference is pyramidal -> over-planarised (sp3 flattened)
_PYR_SEV = 12.0           # severity scale for Walsh excess (deg)
# ANGLE -- crystal-anchored worst matched-angle deviation, and theory-fallback ideals.
_ANG_CRYST = table("find_graph_geometry._ANG_CRYST", default=28.0,
            generator={"cod": "delfin.weddell.detectors.find_graph_geometry", "csd": None},
            source="CSD-legacy",
            what="crystal-anchored angle deviation that fires (deg)")         # crystal-anchored: |build angle - matched crystal angle| beyond this fires (deg)
_ANG_LINEAR = table("find_graph_geometry._ANG_LINEAR", default=25.0,
            generator={"cod": "delfin.weddell.detectors.find_graph_geometry", "csd": None},
            source="CSD-legacy",
            what="sp-linear theory fallback bend from 180 that fires (deg)")        # sp-linear theory fallback: bend from 180 beyond this (no crystal)
_ANG_TET = table("find_graph_geometry._ANG_TET", default=30.0,
            generator={"cod": "delfin.weddell.detectors.find_graph_geometry", "csd": None},
            source="CSD-legacy",
            what="tetrahedral/trigonal-planar theory fallback worst deviation that fires (deg)")           # tetrahedral / trigonal-planar theory fallback: worst dev from ideal (no crystal)
_ANG_SEV = 12.0           # severity scale for angle deviation (deg)
_REPORT_MIN = 8.0         # inspect surfaces smaller deviations too (informational, deg)
# LINEAR CENTRE (sp / cumulated-double or triple: azide N=N=N central N, allene/cumulene =C=,
# isocyanate/thiocyanate/carbodiimide central atom, INTERNAL alkyne/nitrile C) -- a 2-heavy-neighbour,
# 0-H, non-metal centre VSEPR forces to ~180.  Its dedicated crystal-anchored axis (below) reuses the
# calibrated _ANG_CRYST (crystal-anchored) and _ANG_LINEAR (180 theory) bands so it agrees with the
# sibling angle axes; the two thresholds here are the crystal RECOGNITION bands (which crystal signature
# counts as "held linear"), calibrated to the clean-CCDC linear tail (real sp centres sit 170-180deg;
# packing/strain bends the softest to ~165deg, so 165 admits them and 150 vetoes a genuinely-bent sig).
_LIN_BAND = table("find_graph_geometry._LIN_BAND", default=165.0,
            generator={"cod": "delfin.weddell.detectors.find_graph_geometry", "csd": None},
            source="CSD-legacy",
            what="crystal 2-heavy angle at/above which the signature is held linear (deg)")         # a crystal 2-heavy centre at/above this angle is held LINEAR (its signature is linear)
_LIN_BENT_MAX = table("find_graph_geometry._LIN_BENT_MAX", default=150.0,
            generator={"cod": "delfin.weddell.detectors.find_graph_geometry", "csd": None},
            source="CSD-legacy",
            what="crystal exemplar angle below which the signature is not unambiguously linear (deg)")     # any crystal exemplar of a signature below this -> the signature is NOT unambiguously linear (drop it)


# ===================================================================================================
# geometry helpers
# ===================================================================================================
def _angle(c, a, b):
    """Angle a-c-b in degrees (c is the vertex).  None if a vector is degenerate."""
    va = np.asarray(a, float) - np.asarray(c, float)
    vb = np.asarray(b, float) - np.asarray(c, float)
    na = float(np.linalg.norm(va))
    nb = float(np.linalg.norm(vb))
    if na < 1e-6 or nb < 1e-6:
        return None
    cs = max(-1.0, min(1.0, float(np.dot(va, vb)) / (na * nb)))
    return math.degrees(math.acos(cs))


def _walsh(ci, nb3, P):
    """Walsh pyramidalization angle (deg) of a 3-substituent centre ci: atan(oop / mean-bond).  0 =
    planar (sp2); ~31.6 = ideal tetrahedral (sp3).  None unless exactly 3 substituents are given."""
    if len(nb3) != 3:
        return None
    P = np.asarray(P, float)
    c = P[ci]
    a, b, d = P[nb3[0]], P[nb3[1]], P[nb3[2]]
    nrm = np.cross(a - b, a - d)
    nl = float(np.linalg.norm(nrm))
    if nl < 1e-9:
        return None
    oop = abs(float(np.dot(c - a, nrm)) / nl)
    rmean = (float(np.linalg.norm(c - a)) + float(np.linalg.norm(c - b)) + float(np.linalg.norm(c - d))) / 3.0
    if rmean < 1e-6:
        return None
    return math.degrees(math.atan2(oop, rmean))


def _local_angles(ci, nbrs, P):
    """All pairwise substituent angles at centre ci (list of (angle_deg, j, k))."""
    out = []
    for u in range(len(nbrs)):
        for v in range(u + 1, len(nbrs)):
            ang = _angle(P[ci], P[nbrs[u]], P[nbrs[v]])
            if ang is not None:
                out.append((ang, nbrs[u], nbrs[v]))
    return out


# ===================================================================================================
# per-atom GRAPH DESCRIPTOR + the graph-derived EXPECTED geometry
# ===================================================================================================
def _descriptors(syms, P):
    """Per heavy atom, the local GRAPH descriptor from the geometry alone (universal, no SMILES):
    coordination number, neighbour indices, env-signature (matches the CCDC ceiling keys), pi-evidence,
    the pairwise angle set, and the Walsh angle (when 3-substituent).  Returns {full_idx: dict}.

    Bond perception REUSES `_build_heavy_adj` (the SAME covalent-radii graph the pyramidalization /
    ceiling table use), with H attached to its nearest heavy atom -- so a trigonal C-H (aromatic /
    imine / vinyl) is a true 3-substituent centre, not a 2-neighbour one."""
    n = len(syms)
    atoms = [(syms[i], float(P[i][0]), float(P[i][1]), float(P[i][2])) for i in range(n)]
    heavy, hadj = _build_heavy_adj(atoms)                 # heavy = full idxs; hadj[k] = heavy-array idxs
    nh = len(heavy)
    # attach each H to its single nearest heavy atom (covalent range) -> heavy-array index
    h_nbrs = [[] for _ in range(nh)]
    for hi in range(n):
        if syms[hi] != "H":
            continue
        best, bd = None, 1e9
        for k in range(nh):
            ai = atoms[heavy[k]]
            cutoff = (_COV_R.get(ai[0], 1.5) + _COV_R.get("H", 0.31)) * 1.30
            d = math.dist((atoms[hi][1], atoms[hi][2], atoms[hi][3]), (ai[1], ai[2], ai[3]))
            if d <= cutoff and d < bd:
                bd, best = d, k
        if best is not None:
            h_nbrs[best].append(hi)

    desc = {}
    for k in range(nh):
        ci = heavy[k]
        sym = syms[ci]
        heavy_nb = [heavy[j] for j in hadj[k]]
        h_list = h_nbrs[k]
        nbrs = heavy_nb + h_list
        cn = len(nbrs)
        # bond-order classes to heavy neighbours (d/c/s from bond LENGTH, whole periodic table)
        classes = [_bond_class(sym, syms[j], math.dist(P[ci], P[j])) for j in heavy_nb]
        n_multi = sum(1 for c in classes if c == "d")     # double/triple domains
        # pi-evidence: any heavy-neighbour bond with multiple/conjugated character (universal), incl.
        # the electron-deficient B (empty p, trigonal by electron count with no pi bond needed).
        pi = (n_multi >= 1) or any(c == "c" for c in classes) or (sym == "B")
        env = _env_signature(sym, atoms[ci], heavy_nb, len(h_list), atoms)
        walsh = _walsh(ci, nbrs, P) if cn == 3 else None
        angles = _local_angles(ci, nbrs, P) if 2 <= cn <= 8 else []
        # LIGAND-scoped view (d/f-block metal EXCLUDED as a sigma substituent) -- the SAME convention
        # smiles_geometry_check / sp2_pyramidalization use.  A ligand atom's OWN VSEPR geometry excludes
        # its coordinate bond to the metal: an eta5-Cp carbon or a carboxylate C bound to a lanthanide is
        # NOT tetrahedral just because the metal sits within covalent-radii range.  Used for the OCTET
        # over-coordination cap + the VSEPR class + the angle set (the metal side is the coordination
        # axes' job).  The Walsh planarity + env_sig keep the metal (find_pyramidalization convention +
        # the 307k ceiling table is metal-inclusive), so a genuine sigma-carbene C-M planarity still fires.
        heavy_nb_lig = [j for j in heavy_nb if syms[j] not in _DF_METAL]
        nbrs_lig = heavy_nb_lig + h_list
        cls_lig = [_bond_class(sym, syms[j], math.dist(P[ci], P[j])) for j in heavy_nb_lig]
        n_multi_lig = sum(1 for c in cls_lig if c == "d")
        pi_lig = (n_multi_lig >= 1) or any(c == "c" for c in cls_lig) or (sym == "B")
        desc[ci] = {
            "sym": sym, "cn": cn, "nbrs": nbrs, "heavy_nb": heavy_nb, "n_h": len(h_list),
            "classes": classes, "n_multi": n_multi, "pi": pi, "env": env,
            "walsh": walsh, "angles": angles,
            "cn_lig": len(nbrs_lig), "heavy_nb_lig": heavy_nb_lig, "n_multi_lig": n_multi_lig,
            "pi_lig": pi_lig, "angles_lig": _local_angles(ci, nbrs_lig, P) if 2 <= len(nbrs_lig) <= 8 else [],
        }
    return desc


def _expected(d):
    """The GRAPH-derived expected local geometry for one atom descriptor d (VSEPR from the local
    coordination + bond orders).  Returns {class, planar, ideal, lp, metal}:
      planar  True/False/None  -- for a 3-coordinate centre: expected trigonal-planar (sp2) vs pyramidal
      ideal   float/None       -- the ideal substituent angle (deg) for the electron-domain geometry
      class   str              -- linear/trigonal_planar/trigonal_pyramidal/tetrahedral/bent/hypervalent/metal
    Universal: keyed on (valence electrons by GROUP, coordination number, pi-evidence) -- no element is
    special-cased; a d/f metal (absent from `_VE`) returns class 'metal' (deferred).

    The VSEPR class (linear/tetrahedral/bent/hypervalent) is derived from the LIGAND coordination
    (cn_lig, d/f-metal excluded) so an eta-Cp / metal-carboxylate C is judged by its OWN sigma frame,
    not inflated by the coordinate bond.  The `planar` flag (the 3-coordinate sp2/sp3 decision) uses the
    FULL coordination so a genuine sigma-carbene / imido C-M (metal as a real substituent) still gets a
    planarity verdict."""
    sym = d["sym"]
    if sym in _DF_METAL:
        return {"class": "metal", "planar": None, "ideal": None, "lp": None, "metal": True}
    ve = _VE.get(sym)
    if ve is None:
        return {"class": "unknown", "planar": None, "ideal": None, "lp": None, "metal": False}
    cn, pi, n_multi = d["cn_lig"], d["pi_lig"], d["n_multi_lig"]          # LIGAND frame for the class
    lp = max(0, (ve - cn - n_multi) // 2)                 # VSEPR lone-pair count (neutral approximation)
    out = {"planar": None, "ideal": None, "lp": lp, "metal": False, "class": "other"}
    # 3-coordinate sp2/sp3 planarity decision on the FULL coordination (metal-inclusive).  Planar iff
    # NO stereochemically-active lone pair remains: lp==0 (genuine sp2 C / N+ / borate), OR a real
    # DOUBLE bond consumes it (imine/carbonyl), OR B (electron-deficient), OR the atom is PERIOD-2 and
    # conjugated (its lone pair delocalises -> planar amide/aromatic).  A period-3+ phosphine/thioether/
    # stibine with a lone pair stays PYRAMIDAL even when a bond looks conjugated -- so NOT `or pi` blindly.
    if d["cn"] == 3:
        lp_full = max(0, (ve - d["cn"] - d["n_multi"]) // 2)
        out["planar"] = (lp_full == 0) or (d["n_multi"] >= 1) or (sym == "B") or (sym in _PERIOD2 and d["pi"])
    if cn == 2:
        # sp linear iff no lone pair AND pi-conjugated (nitrile/alkyne/allene/isocyanate C); else the
        # lone pair(s) bend it (ether O, imine N, sulfide S).  Fire only the LINEAR direction in theory
        # (a bent-expected centre's angle is wide -> crystal-anchored handles it).
        if lp == 0 and pi:
            out["class"] = "linear"
            out["ideal"] = 180.0
        else:
            out["class"] = "bent"                         # lone-pair-bent (ether O, imine N) -> crystal-anchored
    elif cn == 3:
        planar = (lp == 0) or pi or (sym == "B")          # ligand-frame class label (planar decision uses FULL coord, above)
        out["class"] = "trigonal_planar" if planar else "trigonal_pyramidal"
        out["ideal"] = 120.0 if planar else None          # pyramidal angle is context-wide -> Walsh, not a fixed angle
    elif cn == 4:
        if lp == 0:
            out["class"] = "tetrahedral"
            out["ideal"] = 109.5
        else:
            out["class"] = "hypervalent"                  # seesaw (AX4E) etc. -> crystal-anchored only
    elif cn >= 5:
        out["class"] = "hypervalent"                      # TBP/oct/pentagonal -> crystal-anchored only
    return out


# ===================================================================================================
# THE CHECK -- one build structure vs the crystal reference (dual ground truth, crystal wins)
# ===================================================================================================
def _match_angle_dev(build_angles, cryst_angles):
    """Worst |build_angle - nearest crystal_angle| over the two (sorted) angle multisets.  Universal
    (any CN): the build's realised angles vs the crystal's realised angles for the SAME atom.  Returns
    (worst_dev, build_val, cryst_val) or (None, ..) when either set is empty."""
    if not build_angles or not cryst_angles:
        return None, None, None
    ca = sorted(a for a, _, _ in cryst_angles)
    worst = -1.0
    bv = cv = None
    for a, _, _ in build_angles:
        near = min(ca, key=lambda x: abs(x - a))
        if abs(a - near) > worst:
            worst = abs(a - near)
            bv, cv = a, near
    return worst, bv, cv


def check_graph_geometry(build_syms, build_P, xmap=None, cdesc=None, cexp=None):
    """Per heavy atom: the build's local geometry vs its GRAPH-derived expectation, crystal-anchored
    when the atom maps (crystal wins).  `xmap` = {build_full_idx -> crystal_full_idx}; `cdesc`/`cexp` =
    the crystal's descriptors/expectations (from `_descriptors`/`_expected`, precomputed once).

    Returns a severity-sorted anomaly list {type, where, detail, severity, signed, idx, source}."""
    P = np.asarray(build_P, float)
    bdesc = _descriptors(build_syms, P)
    anoms = []
    for ci, d in bdesc.items():
        exp = _expected(d)
        if exp["class"] in ("metal", "unknown"):
            continue                                      # d/f metal (coordination axes) / no VE data
        cj = xmap.get(ci) if xmap else None
        cd = cdesc.get(cj) if (cdesc and cj is not None) else None
        ce = cexp.get(cj) if (cexp and cj is not None) else None
        crystal = cd is not None
        # CRYSTAL WINS on the sp2/sp3 label: the crystal's bond orders are authoritative (the acenaphthene
        # fix -- the crystal's short C=C proves sp2 even when the SMILES/RDKit drew sp3).  Fall back to
        # the build's own graph label only when the atom is not crystal-anchored.
        planar_expected = (ce["planar"] if (crystal and ce and ce["planar"] is not None) else exp["planar"])
        # ---------- (0a) IMPOSSIBLE COORDINATION (pure graph theory, no crystal needed) ----------
        # A period-2 non-metal beyond its octet-limited maximum COVALENT coordination = a collapsed/
        # crushed local graph (the acenaphthene case: a carbon perceived with 6 neighbours).  Derived from the
        # period + valence, universal, fires with NO crystal (constructing new space).  Uses the LIGAND
        # count (d/f-metal excluded) -- a methyl coordinating a lanthanide (CH3-Yb) is NOT over-bonded.
        mx = _MAXCN.get(d["sym"])
        _n_boron = sum(1 for j in d["heavy_nb"] if build_syms[j] == "B")
        if mx is not None and d["cn_lig"] > mx and _n_boron < 3:   # >=3 B neighbours = carborane cluster (multi-centre), not a crush
            anoms.append({
                "type": "graph-overcoord", "where": f"{d['sym']}{ci}", "idx": ci,
                "severity": round(4.0 + (d["cn_lig"] - mx), 2), "signed": d["cn_lig"] - mx, "source": "graph",
                "detail": (f"{d['sym']}{ci} built with {d['cn_lig']} covalent neighbours (env {d['env']}) -- "
                           f"impossible valence, max {mx} for a period-2 {d['sym']} (collapsed/crushed local graph)")})
            continue
        # NOTE: the crystal-anchored COORDINATION-NUMBER-mismatch direction (build heavy-CN != crystal
        # heavy-CN) is DELIBERATELY NOT flagged here -- an under-bonded/torn donor is the M-L length /
        # torn-ligand / md-break axes' job (COMPLEMENT, no duplicate-fire), and a crystal-anchored CN
        # count is only as reliable as the build-anchored correspondence (one Kabsch mismap on a poor
        # build would false-fire).  The coordination-number-from-graph principle is kept ROBUSTLY by
        # (0a) above -- the octet-rule impossible-valence, which needs NO correspondence.
        # ---------- (1) PLANARITY: 3-coordinate sp2/sp3 ----------
        # Skip when >=2 of the 3 substituents are d/f-metals: that is a mu-bridging / coordination site
        # whose geometry is the coordination axes' job (a bridging mu-oxo across 2 metals is not a ligand
        # sp2 defect).  A genuine sigma-carbene / imido with ONE metal substituent is still judged.
        _n_metal_sub = len(d["heavy_nb"]) - len(d["heavy_nb_lig"])
        if d["cn"] == 3 and _n_metal_sub <= 1 and d["walsh"] is not None and planar_expected is not None:
            wb = d["walsh"]
            if planar_expected:
                # reference = the crystal's OWN Walsh (crystal wins) else the CCDC env ceiling / floor
                if crystal and cd["walsh"] is not None:
                    ref = cd["walsh"]
                    ceil = ref + _PYR_OVER
                    src = "crystal"
                else:
                    # no-crystal theory path: the CCDC env ceiling, FLOORED at _PYR_CEIL_FLOOR so a
                    # borderline (14deg) clean sp2 does not trip a tight (9deg) ceiling (XRD-silent).
                    _tc = PYRAMID_ENV_CEILING.get(d["env"])
                    ceil = max(_tc, _PYR_CEIL_FLOOR) if _tc is not None else _PYR_CEIL_FLOOR
                    ref = 0.0
                    src = "graph"
                excess = wb - (ref if src == "crystal" else 0.0)
                # the NO-crystal THEORY path fires only for PERIOD-2 centres (C/N/O/B), where "conjugated
                # -> planar" is reliable; a period-3+ heavy centre (inert-pair Tl, hypervalent I) is only
                # judged when the CRYSTAL confirms planar (crystal wins).
                if wb > _PYR_BUILD_MIN and wb > ceil and (src == "crystal" or d["sym"] in _PERIOD2):
                    anoms.append({
                        "type": "graph-sp2-pyramidal", "where": f"{d['sym']}{ci}", "idx": ci,
                        "severity": round(max(3.0, 3.0 + (wb - ceil) / _PYR_SEV), 2),
                        "signed": round(excess, 1), "source": src,
                        "detail": (f"graph says sp2/planar (env {d['env']}; "
                                   f"{'crystal C=C/pi' if (crystal and cd['pi']) else 'pi-evidence'}) "
                                   f"but build Walsh {wb:.0f}deg vs {'crystal ' + format(ref, '.0f') if src == 'crystal' else 'ceiling ' + format(ceil, '.0f')}deg "
                                   f"-> over-pyramidalised (RDKit-hyb-label-independent)")})
                    continue
            else:
                # pyramidal expected: fire only if the CRYSTAL confirms pyramidal and the build flattened
                if crystal and cd["walsh"] is not None and cd["walsh"] > _PYR_REF_PYR and wb < _FLAT_MAX:
                    anoms.append({
                        "type": "graph-sp3-flat", "where": f"{d['sym']}{ci}", "idx": ci,
                        "severity": round(3.0 + (cd["walsh"] - wb) / _PYR_SEV, 2),
                        "signed": round(wb - cd["walsh"], 1), "source": "crystal",
                        "detail": (f"graph says sp3/pyramidal (env {d['env']}, lone pair) and crystal is "
                                   f"pyramidal (Walsh {cd['walsh']:.0f}deg) but build flattened to {wb:.0f}deg")})
                    continue
        # ---------- (2) LINEAR (sp centre) — CRYSTAL-ANCHORED ----------
        # A graph-sp-linear centre (cumulated/triple, no lone pair) bent well below the crystal's own
        # angle.  Crystal-anchored (crystal wins) — the theory ideal (180) is NOT fired standalone
        # because a genuine sp-N / bridging / metal-bent centre legitimately deviates.
        if exp["class"] == "linear" and d["angles_lig"] and crystal and cd["angles_lig"]:
            wide = max(a for a, _, _ in d["angles_lig"])
            cwide = max(a for a, _, _ in cd["angles_lig"])
            if cwide - wide > _ANG_CRYST:
                anoms.append({
                    "type": "graph-linear-bent", "where": f"{d['sym']}{ci}", "idx": ci,
                    "severity": round(3.0 + (cwide - wide) / _ANG_SEV, 2), "signed": round(wide - cwide, 1),
                    "source": "crystal",
                    "detail": (f"graph says sp/linear (env {d['env']}, cumulated/triple) build bent to "
                               f"{wide:.0f}deg vs crystal {cwide:.0f}deg")})
                continue
        # ---------- (3) ANGLE — CRYSTAL-ANCHORED (dual ground truth, crystal wins) ----------
        # The build's realised LIGAND angle set vs the crystal's OWN for that SAME atom (metal excluded,
        # same on both sides).  Universal (any element/CN) and XRD-silent BY CONSTRUCTION (build:=crystal
        # -> dev 0).  Same LIGAND coordination on both sides required.  NO theory-only angle ideal is
        # fired (a fixed 109.5/120 false-fires on metal-coordinated / bridging / strained ligands without
        # a per-signature CCDC ANGLE landscape — that landscape is the clean future extension; until then
        # the crystal is the authority, as the M-L length axis does for lengths).
        if crystal and cd is not None and d["cn_lig"] == cd["cn_lig"] and d["cn_lig"] >= 2:
            dev, bv, cv = _match_angle_dev(d["angles_lig"], cd["angles_lig"])
            if dev is not None and dev > _ANG_CRYST:
                anoms.append({
                    "type": "graph-angle", "where": f"{d['sym']}{ci}", "idx": ci,
                    "severity": round(3.0 + dev / _ANG_SEV, 2), "signed": round(bv - cv, 1),
                    "source": "crystal",
                    "detail": (f"{exp['class']} {d['sym']}{ci} (env {d['env']}) local angle {bv:.0f}deg "
                               f"vs crystal {cv:.0f}deg (dev {dev:.0f}deg)")})
                continue
    anoms.sort(key=lambda a: -a["severity"])
    return anoms


# ===================================================================================================
# crystal reference (build<->crystal correspondence) -- precomputed ONCE per crystal
# ===================================================================================================
def build_crystal_map(build_heavy, cfrag):
    """{build_full_idx -> crystal_full_idx} via the element-aware Hungarian-Kabsch correspondence (the
    SAME symmetry-robust build-anchored map the M-L axis threads).  build_heavy = [(full_idx, sym,
    pos)]; cfrag = [(sym, pos)] the crystal heavy fragment.  {} on failure."""
    try:
        from delfin.weddell.detectors.find_csd_vs_delfin_diff import _atom_correspondence
    except Exception:
        return {}
    if len(build_heavy) < 3 or len(cfrag) < 3:
        return {}
    bh = [(s, np.asarray(p, float)) for _, s, p in build_heavy]
    csd = [(s, np.asarray(p, float)) for s, p in cfrag]
    try:
        corr = _atom_correspondence(csd, bh)
    except Exception:
        corr = None
    if not corr:
        return {}
    order = [fi for fi, _, _ in build_heavy]              # build heavy-array k -> build full idx
    return {order[di]: ci for ci, di in corr["pairs"]}    # build full idx -> crystal frag idx


def _crystal_descriptors(cfrag_syms, cfrag_P):
    """Descriptors + expectations for the crystal fragment (indexed by fragment idx), computed once."""
    cd = _descriptors(cfrag_syms, np.asarray(cfrag_P, float))
    ce = {i: _expected(d) for i, d in cd.items()}
    return cd, ce


# ===================================================================================================
# manifold aggregation (validate row) + inspect verdict (frame 0)
# ===================================================================================================
def manifold_worst_graph_geom(frames, smi=None, ccdc_syms=None, ccdc_P=None):
    """Per-frame worst graph-geometry violation over the WHOLE build manifold (not best_valid) -- the
    loop must see a frame-0 per-atom defect the best-of would hide.  Returns the validate columns.

    frames: list of (syms, P) heavy+H per build frame.  ccdc_*: the crystal HEAVY fragment (anchors the
    per-atom reference; SMILES not required -- the graph derivation is intrinsic)."""
    xmap = {}
    cd = ce = None
    if ccdc_syms is not None and ccdc_P is not None and frames:
        try:
            bs, bP = frames[0]
            bh = [(i, bs[i], np.asarray(bP[i], float)) for i in range(len(bs)) if bs[i] != "H"]
            xmap = build_crystal_map(bh, list(zip(ccdc_syms, [np.asarray(p, float) for p in ccdc_P])))
            cd, ce = _crystal_descriptors(list(ccdc_syms), np.asarray(ccdc_P, float))
        except Exception:
            xmap, cd, ce = {}, None, None
    worst_sev = 0.0
    worst_signed = worst_where = worst_type = None
    worst_n = 0
    best_clean = None                                     # best-of: min hard-count over frames
    n_anchored = len(xmap)
    for syms, P in frames:
        an = check_graph_geometry(list(syms), np.asarray(P, float), xmap=xmap, cdesc=cd, cexp=ce)
        best_clean = len(an) if best_clean is None else min(best_clean, len(an))
        if an and an[0]["severity"] > worst_sev:
            worst_sev = an[0]["severity"]
            worst_n = len(an)
            worst_signed = an[0]["signed"]
            worst_where = an[0]["where"]
            worst_type = an[0]["type"]
    return {
        "graph_geom_worst_sev": round(worst_sev, 2),      # PER-FRAME worst graph-geometry violation severity
        "graph_geom_worst_signed": worst_signed,          # signed deg: WHICH WAY (over-pyramidal / over-flat / too-open)
        "graph_geom_worst_where": worst_where,            # which atom (diagnosis)
        "graph_geom_worst_type": worst_type,              # sp2-pyramidal / sp3-flat / angle / linear-bent
        "graph_geom_worst_n": worst_n,                    # how many atoms violate on that worst frame
        "graph_geom_realized": (best_clean == 0) if best_clean is not None else None,  # some frame clean?
        "graph_geom_n_anchored": n_anchored,              # #atoms anchored to the crystal (else graph theory)
    }


def inspect_graph_geom(build_syms, build_P, smi=None, ccdc_full_syms=None, ccdc_full_P=None):
    """The GRAPH-GEOMETRY verdict for inspect (frame 0): biggest-first per-atom anomaly list + a header
    summary.  Anchors to the crystal when supplied (extracts the metal/heavy fragment first, the SAME
    extraction validate() uses); otherwise the pure graph-derived theory ideal.  Returns
    {anoms, n_atoms, n_anchored, source}."""
    P = np.asarray(build_P, float)
    bdesc = _descriptors(list(build_syms), P)
    n_atoms = sum(1 for d in bdesc.values() if _expected(d)["class"] not in ("metal", "unknown"))
    xmap = {}
    cd = ce = None
    if ccdc_full_syms is not None and ccdc_full_P is not None:
        try:
            from delfin.weddell.detectors.find_ml_bond_length import extract_crystal_fragment
            fs, fp = extract_crystal_fragment(ccdc_full_syms, ccdc_full_P, list(build_syms))
            if fs is not None:
                bh = [(i, build_syms[i], np.asarray(build_P[i], float))
                      for i in range(len(build_syms)) if build_syms[i] != "H"]
                xmap = build_crystal_map(bh, list(zip(fs, [np.asarray(p, float) for p in fp])))
                cd, ce = _crystal_descriptors(list(fs), np.asarray(fp, float))
        except Exception:
            xmap, cd, ce = {}, None, None
    an = check_graph_geometry(list(build_syms), P, xmap=xmap, cdesc=cd, cexp=ce)
    return {"anoms": an, "n_atoms": n_atoms, "n_anchored": len(xmap),
            "source": "crystal" if xmap else "graph"}


# ===================================================================================================
# LINEAR-CENTRE (sp / cumulated) — a DEDICATED crystal-anchored axis, robust where section (2) is not
# ===================================================================================================
# Section (2) of check_graph_geometry gates its linear verdict on the BUILD's OWN graph class, which a
# distorted build defeats: one build's azide N=N=N is built bent to ~120deg AND its N-N stretches to
# ~1.37A, so the build reads ONE cumulated double as single/conjugated -> lp 1 -> the centre self-labels
# "bent" (env N|Nc,Nd) and the linear check never runs.  The clean crystal reads N|Nd,Nd -> lp 0 ->
# linear.  So the linear verdict must come from the CRYSTAL, keyed by a bond-order-INDEPENDENT signature
# (element + heavy-neighbour ELEMENTS + H-count) so it REACHES the build atom the build's own bond orders
# mislabel, AND WITHOUT the per-atom Hungarian-Kabsch correspondence (a single global rigid fit scrambles
# N chemically-equivalent azides onto one another, so the multiset-angle axis only catches 1 of 4).  180
# theory band is the no-crystal fallback (constructing new space).  UNIVERSAL: any element/pattern the
# crystal holds linear (azide, allene/cumulene, isocyanate/carbodiimide, nitrile, internal alkyne) is
# caught by the SAME rule — nothing azide- or element-specific.  Read-only; XRD-silent by construction
# (a bent-in-crystal centre never fires; crystal-as-build -> bend 0).  Honest overlap: this SUBSUMES
# section (2)'s crystal-anchored graph-linear-bent (robustly) and the linear slice of section (3)'s
# graph-angle; all three are read-only and NOT in _mgate, so there is no gate double-count.

def _relaxed_sig(sym, nb_syms, n_h):
    """Bond-order-INDEPENDENT local signature: centre element + sorted heavy-neighbour ELEMENTS + H
    count (no d/c/s bond class).  A distorted build that mis-reads a cumulated double as single still
    shares this signature with the clean crystal centre, so the crystal's linear verdict reaches it."""
    return sym + "|" + ",".join(sorted(nb_syms)) + (f"|h{n_h}" if n_h else "")


def _linear_candidate(d, syms):
    """(is-candidate, [nb_i, nb_j]) — an INTERNAL sp slot: a 2-HEAVY-neighbour, 0-H, non-metal centre
    whose BOTH neighbours are non-metal.  A metal neighbour disqualifies it (a coordinated donor's
    M-E-X angle is the coordination / donor-angle axes' job, not an internal-ligand sp linearity)."""
    if d["sym"] in _DF_METAL or d["n_h"] != 0:
        return False, None
    hn = d["heavy_nb"]
    if len(hn) != 2 or any(syms[j] in _DF_METAL for j in hn):
        return False, None
    return True, hn


def crystal_linear_sigs(cdesc, cP, csyms):
    """From the CRYSTAL descriptors, the relaxed-signatures the crystal ITSELF holds LINEAR -> the
    crystal's OWN reference angle (crystal wins).  A signature is accepted iff the crystal has an
    exemplar >= _LIN_BAND (held linear) AND none clearly bent (< _LIN_BENT_MAX) — a mixed/ambiguous
    signature is dropped, so a genuinely-bent crystal centre can never seed a false linear expectation.
    ref = the MIN linear-exemplar angle (most conservative -> crystal-as-build stays silent)."""
    by_sig = {}
    for ci, d in cdesc.items():
        ok, hn = _linear_candidate(d, csyms)
        if not ok:
            continue
        ang = _angle(cP[ci], cP[hn[0]], cP[hn[1]])
        if ang is not None:
            by_sig.setdefault(_relaxed_sig(d["sym"], [csyms[j] for j in hn], d["n_h"]), []).append(ang)
    out = {}
    for sig, angs in by_sig.items():
        if min(angs) >= _LIN_BENT_MAX and max(angs) >= _LIN_BAND:
            out[sig] = round(min(angs), 1)
    return out


def check_linear_centres(build_syms, build_P, clin=None):
    """Per build sp/cumulated centre: is it built bent?  CRYSTAL WINS — when a crystal is supplied
    (`clin` from crystal_linear_sigs) the crystal is the SOLE authority: a centre fires ONLY if the
    crystal holds its signature linear, and only against the crystal's OWN reference angle (a
    bent-in-crystal centre never fires).  With NO crystal, the build's own graph label (lp 0 + pi -> sp)
    vs the 180deg theory band is the fallback.  Returns a severity-sorted anomaly list."""
    P = np.asarray(build_P, float)
    bdesc = _descriptors(build_syms, P)
    anoms = []
    for ci, d in bdesc.items():
        ok, hn = _linear_candidate(d, build_syms)
        if not ok:
            continue
        ang = _angle(P[ci], P[hn[0]], P[hn[1]])
        if ang is None:
            continue
        if clin is not None:
            sig = _relaxed_sig(d["sym"], [build_syms[j] for j in hn], d["n_h"])
            if sig not in clin:
                continue                                  # crystal exists & does NOT hold this linear -> silent
            ref, tol, src = clin[sig], _ANG_CRYST, "crystal"
        else:
            if _expected(d)["class"] != "linear":         # no crystal -> pure graph theory (build's own sp label)
                continue
            ref, tol, src = 180.0, _ANG_LINEAR, "graph"
        bend = ref - ang
        if bend > tol:
            anoms.append({
                "type": "linear-centre-bent", "where": f"{d['sym']}{ci}", "idx": ci,
                "severity": round(3.0 + bend / _ANG_SEV, 2), "signed": round(ang - ref, 1), "source": src,
                "build_ang": round(ang, 1), "ref_ang": round(ref, 1), "delta": round(bend, 1),
                "detail": (f"sp/linear centre {d['sym']}{ci} (env {d['env']}, {src}) built bent to {ang:.0f}deg "
                           f"vs {'crystal' if src == 'crystal' else 'ideal'} {ref:.0f}deg (bend {bend:.0f}deg)")})
    anoms.sort(key=lambda a: -a["severity"])
    return anoms


def manifold_worst_linear_centre(frames, ccdc_syms=None, ccdc_P=None):
    """Per-frame worst sp-centre bend over the WHOLE build manifold (not best_valid -> the loop must see
    a frame-0 defect the best-of hides).  ccdc_* = the crystal HEAVY fragment (anchors the linear
    signatures; crystal wins).  Returns the validate columns."""
    clin = None
    if ccdc_syms is not None and ccdc_P is not None:
        try:
            cd, _ce = _crystal_descriptors(list(ccdc_syms), np.asarray(ccdc_P, float))
            clin = crystal_linear_sigs(cd, np.asarray(ccdc_P, float), list(ccdc_syms))
        except Exception:
            clin = None
    worst_sev = 0.0
    worst_signed = worst_where = worst_build = worst_ref = worst_delta = None
    worst_n = 0
    best_clean = None
    for syms, P in frames:
        an = check_linear_centres(list(syms), np.asarray(P, float), clin=clin)
        best_clean = len(an) if best_clean is None else min(best_clean, len(an))
        if an and an[0]["severity"] > worst_sev:
            a0 = an[0]
            worst_sev = a0["severity"]; worst_n = len(an); worst_signed = a0["signed"]
            worst_where = a0["where"]; worst_build = a0["build_ang"]
            worst_ref = a0["ref_ang"]; worst_delta = a0["delta"]
    return {
        "linear_centre_worst_sev": round(worst_sev, 2),   # PER-FRAME worst sp-centre bend severity
        "linear_centre_worst_signed": worst_signed,       # signed deg (build - ref; negative = bent short of linear)
        "linear_centre_worst_where": worst_where,         # which centre (diagnosis)
        "linear_centre_build_ang": worst_build,           # the build's angle at that centre (deg)
        "linear_centre_ref_ang": worst_ref,               # the crystal's OWN angle (crystal wins) else 180
        "linear_centre_delta": worst_delta,               # bend below the reference (deg)
        "linear_centre_worst_n": worst_n,                 # #sp centres bent on that worst frame
        "linear_centre_realized": (best_clean == 0) if best_clean is not None else None,  # some frame builds every sp centre linear?
        "linear_centre_n_sigs": (len(clin) if clin is not None else 0),  # #crystal-linear signatures anchored (else pure theory)
    }


def inspect_linear_centre(build_syms, build_P, ccdc_full_syms=None, ccdc_full_P=None):
    """LINEAR-CENTRE verdict for inspect (frame 0): the bent-sp-centre list + a header.  Extracts the
    crystal metal/heavy fragment (the SAME extraction inspect_graph_geom uses) to anchor the signatures;
    else the pure 180deg theory ideal."""
    P = np.asarray(build_P, float)
    clin = None
    if ccdc_full_syms is not None and ccdc_full_P is not None:
        try:
            from delfin.weddell.detectors.find_ml_bond_length import extract_crystal_fragment
            fs, fp = extract_crystal_fragment(ccdc_full_syms, ccdc_full_P, list(build_syms))
            if fs is not None:
                cd, _ce = _crystal_descriptors(list(fs), np.asarray(fp, float))
                clin = crystal_linear_sigs(cd, np.asarray(fp, float), list(fs))
        except Exception:
            clin = None
    an = check_linear_centres(list(build_syms), P, clin=clin)
    return {"anoms": an, "n_sigs": (len(clin) if clin is not None else 0),
            "source": "crystal" if clin else "graph"}


# ===================================================================================================
# CLI -- two-sided verification + per-atom introspection (dev / evidence; the eye verdict via eye.py)
# ===================================================================================================
def _read_frames(path):
    from delfin.weddell.detectors.csd_rmsd_best_isomer import parse_xyz_multiframe
    out = []
    for _lbl, at in parse_xyz_multiframe(path):
        out.append(([s for s, _ in at], np.array([p for _, p in at])))
    return out


def _read_single(path):
    from delfin.weddell.detectors.csd_rmsd_best_isomer import parse_xyz_single
    from pathlib import Path
    at = parse_xyz_single(Path(path))
    return [s for s, _ in at], [np.asarray(p, float) for _, p in at]


def _crystal_fragment(ccdc_path, build_syms):
    from delfin.weddell.detectors.csd_rmsd_best_isomer import parse_xyz_single, extract_metal_fragment, heavy_only
    from collections import Counter
    from pathlib import Path
    csd = parse_xyz_single(Path(ccdc_path))
    frag = heavy_only(extract_metal_fragment(csd, Counter(s for s in build_syms if s != "H")))
    if not frag:
        return None, None
    return [s for s, _ in frag], [np.asarray(p, float) for _, p in frag]


def _cli_atom(build_xyz, rid, ccdc_dir):
    """Dump the per-atom graph descriptor + expected geometry + build/crystal verdict (introspection)."""
    frames = _read_frames(build_xyz)
    bsyms, bP = frames[0]
    cpath = os.path.join(ccdc_dir, rid + ".xyz")
    fs = fp = None
    if os.path.exists(cpath):
        fs, fp = _crystal_fragment(cpath, bsyms)
    xmap = {}
    cd = ce = None
    if fs is not None:
        bh = [(i, bsyms[i], np.asarray(bP[i], float)) for i in range(len(bsyms)) if bsyms[i] != "H"]
        xmap = build_crystal_map(bh, list(zip(fs, [np.asarray(p, float) for p in fp])))
        cd, ce = _crystal_descriptors(list(fs), np.asarray(fp, float))
    bdesc = _descriptors(list(bsyms), np.asarray(bP, float))
    # RDKit per-atom hybridisation label (identity map: build heavy idx k == RDKit idx k) -- the label
    # the existing hyb-angle axis trusts; printed to expose the SP3-vs-graph-sp2 mislabel of the acenaphthene case.
    rdhyb = {}
    smi = _smiles_of(rid) if "_smiles_of" in dir() else None
    try:
        from rdkit import Chem
        from rdkit import RDLogger
        RDLogger.DisableLog("rdApp.*")
        mm = Chem.MolFromSmiles(smi) if smi else None
        if mm is not None:
            heavy_full = [i for i in range(len(bsyms)) if bsyms[i] != "H"]
            if mm.GetNumAtoms() == len(heavy_full):
                for a in mm.GetAtoms():
                    rdhyb[heavy_full[a.GetIdx()]] = str(a.GetHybridization()).split(".")[-1]
    except Exception:
        pass
    want = None
    if "--atoms" in sys.argv:
        want = {int(x) for x in sys.argv[sys.argv.index("--atoms") + 1].split(",")}
    print(f"{rid}: {len(bdesc)} heavy atoms, {len(xmap)} crystal-anchored (RDKit-map={'yes' if rdhyb else 'no'})")
    for ci in sorted(bdesc):
        if want is not None and ci not in want:
            continue
        d = bdesc[ci]
        exp = _expected(d)
        cj = xmap.get(ci)
        cw = cd[cj]["walsh"] if (cd and cj in (cd or {})) else None
        cpi = cd[cj]["pi"] if (cd and cj in (cd or {})) else None
        cls = exp["class"]
        wb = f"{d['walsh']:.0f}" if d["walsh"] is not None else "-"
        cws = f"{cw:.0f}" if cw is not None else "-"
        print(f"  {d['sym']}{ci:<3} CN{d['cn']} RDKit={rdhyb.get(ci, '?'):<4} env={d['env']:<24} pi={int(d['pi'])} "
              f"graph_class={cls:<18} graph_planar={exp['planar']} lp={exp['lp']} "
              f"walsh(build={wb} crystal={cws}) crystal_pi={cpi}")
    an = check_graph_geometry(list(bsyms), np.asarray(bP, float), xmap=xmap, cdesc=cd, cexp=ce)
    print(f"  --- {len(an)} anomalies (frame 0) ---")
    for a in an:
        print(f"    [{a['type']:20}] {a['where']:8} sev {a['severity']:.2f} signed {a['signed']:+.0f}  {a['detail']}")
    res = manifold_worst_graph_geom(frames, None, fs, fp)
    print(f"  manifold: {res}")


if __name__ == "__main__":
    from delfin.weddell import _config
    _BATCH = _config.smiles_pool()          # <id>|<SMILES> (or <id>;<SMILES>) pool file, may be None

    def _smiles_of(rid):
        if not _BATCH:
            sys.exit("no SMILES pool configured: set WEDDELL_SMILES_POOL to an <id>|<SMILES> file")
        return _config.smiles_for(rid, _BATCH)

    cmd = sys.argv[1] if len(sys.argv) > 1 else "help"
    if cmd == "hyb":
        # RDKit-hybridisation vs GRAPH-derived class, per SMILES atom, on the CLEAN crystal (maps
        # SMILES->crystal via ccdc_mapping).  Exposes the acenaphthene-bridge mislabel: RDKit=SP3 (from the
        # DELFIN SMILES's drawn single bond) but the crystal geometry is planar sp2 -> graph=sp2/planar.
        from rdkit import Chem
        from rdkit import RDLogger
        RDLogger.DisableLog("rdApp.*")
        from delfin.weddell.detectors import smiles_geometry_check as _SG
        rid = sys.argv[2]
        ccdc_dir = sys.argv[3]
        smi = _smiles_of(rid)
        csyms, cP = _read_single(os.path.join(ccdc_dir, rid + ".xyz"))
        cmap = _SG.ccdc_mapping(csyms, cP, smi)            # rdkit_idx -> crystal_full_idx
        cd, ce = _crystal_descriptors(csyms, np.asarray(cP, float))
        mm = Chem.MolFromSmiles(smi)
        want = ({int(x) for x in sys.argv[sys.argv.index("--atoms") + 1].split(",")}
                if "--atoms" in sys.argv else None)
        print(f"{rid}: SMILES atoms={mm.GetNumAtoms()}  crystal-mapped={len(cmap or {})}")
        for a in mm.GetAtoms():
            k = a.GetIdx()
            if want is not None and k not in want:
                continue
            if a.GetSymbol() == "H":
                continue
            cj = (cmap or {}).get(k)
            d = cd.get(cj) if cj is not None else None
            exp = _expected(d) if d else None
            rdh = str(a.GetHybridization()).split(".")[-1]
            gc = exp["class"] if exp else "?"
            gp = exp["planar"] if exp else "?"
            cw = f"{d['walsh']:.0f}" if (d and d["walsh"] is not None) else "-"
            print(f"  smiles[{k:2}]={a.GetSymbol():2} RDKit_hyb={rdh:<4} arom={int(a.GetIsAromatic())} "
                  f"->crystal[{cj}]  GRAPH_class={gc:<16} graph_planar={gp} crystal_walsh={cw} "
                  f"pi={int(d['pi']) if d else '?'} env={d['env'] if d else '-'}")
    elif cmd == "atom":
        _cli_atom(sys.argv[2], sys.argv[3], sys.argv[4])
    elif cmd == "check":
        frames = _read_frames(sys.argv[2])
        fs = fp = None
        cpath = os.path.join(sys.argv[4], sys.argv[3] + ".xyz")
        if os.path.exists(cpath):
            fs, fp = _crystal_fragment(cpath, frames[0][0])
        print(f"{sys.argv[3]}: {manifold_worst_graph_geom(frames, None, fs, fp)}")
    elif cmd == "verify":
        # TWO-SIDED evidence harness.
        #   --fire  <rids>   builds/<rid>.xyz vs crystal -> count systems that FIRE (biggest-first)
        #   --silent <rids>  the crystal's OWN geometry vs itself -> count FALSE fires (target 0)
        builds = sys.argv[sys.argv.index("--builds") + 1] if "--builds" in sys.argv else None
        ccdc = sys.argv[sys.argv.index("--ccdc") + 1]
        if "--fire" in sys.argv:
            rids = [l.strip() for l in open(sys.argv[sys.argv.index("--fire") + 1]) if l.strip()]
            fires = []
            for rid in rids:
                bx = os.path.join(builds, rid + ".xyz")
                cx = os.path.join(ccdc, rid + ".xyz")
                if not (os.path.exists(bx) and os.path.exists(cx)):
                    continue
                frames = _read_frames(bx)
                fs, fp = _crystal_fragment(cx, frames[0][0])
                res = manifold_worst_graph_geom(frames, None, fs, fp)
                if res["graph_geom_worst_sev"] > 0:
                    fires.append((res["graph_geom_worst_sev"], rid, res))
            fires.sort(reverse=True)
            print(f"=== FIRE side: {len(fires)}/{len(rids)} systems fire (biggest-first) ===")
            for sv, rid, r in fires:
                print(f"  {rid:9} {str(r['graph_geom_worst_where']):8} {str(r['graph_geom_worst_type']):20} "
                      f"signed={r['graph_geom_worst_signed']} sev={sv:.2f} "
                      f"n={r['graph_geom_worst_n']} anchored={r['graph_geom_n_anchored']} realized={r['graph_geom_realized']}")
        if "--silent" in sys.argv:
            rids = [l.strip() for l in open(sys.argv[sys.argv.index("--silent") + 1]) if l.strip()]
            n_ok = n_fire = 0
            offenders = []
            for rid in rids:
                cx = os.path.join(ccdc, rid + ".xyz")
                if not os.path.exists(cx):
                    continue
                csyms, cP = _read_single(cx)
                # SILENT test: the crystal's OWN geometry judged against the PURE GRAPH theory ideal
                # (no crystal reference) -- a correctly-built (real) crystal atom must not fire.
                an = check_graph_geometry(csyms, cP, xmap={}, cdesc=None, cexp=None)
                n_ok += 1
                if an:
                    n_fire += 1
                    offenders.append((rid, an[0]))
            print(f"=== SILENT side (pure graph theory vs real crystal): {n_fire}/{n_ok} crystals fire "
                  f"(target ~0; a genuine strained/JT site may fire the theory ideal -- crystal-anchored silences it) ===")
            for rid, a in offenders[:30]:
                print(f"  FIRE {rid}: [{a['type']}] {a['where']} sev {a['severity']:.2f}  {a['detail']}")
    elif cmd == "linear":
        # TWO-SIDED evidence harness for the LINEAR-CENTRE (sp/cumulated) axis.
        #   --fire   <rids>  builds/<rid>.xyz vs crystal -> systems whose sp centre is built bent
        #   --silent <rids>  crystal-as-build (build := crystal) -> false fires (target 0, silent by construction)
        builds = sys.argv[sys.argv.index("--builds") + 1] if "--builds" in sys.argv else None
        ccdc = sys.argv[sys.argv.index("--ccdc") + 1]
        if "--fire" in sys.argv:
            rids = [l.strip() for l in open(sys.argv[sys.argv.index("--fire") + 1]) if l.strip()]
            fires = []
            for rid in rids:
                bx = os.path.join(builds, rid + ".xyz")
                cx = os.path.join(ccdc, rid + ".xyz")
                if not (os.path.exists(bx) and os.path.exists(cx)):
                    continue
                frames = _read_frames(bx)
                fs, fp = _crystal_fragment(cx, frames[0][0])
                res = manifold_worst_linear_centre(frames, fs, fp)
                if res["linear_centre_worst_sev"] > 0:
                    fires.append((res["linear_centre_worst_sev"], rid, res))
            fires.sort(reverse=True)
            print(f"=== LINEAR-CENTRE FIRE: {len(fires)}/{len(rids)} systems fire (biggest-first) ===")
            for sv, rid, r in fires:
                print(f"  {rid:9} {str(r['linear_centre_worst_where']):8} build={r['linear_centre_build_ang']} "
                      f"crystal={r['linear_centre_ref_ang']} delta={r['linear_centre_delta']} sev={sv:.2f} "
                      f"n={r['linear_centre_worst_n']} sigs={r['linear_centre_n_sigs']} realized={r['linear_centre_realized']}")
        if "--silent" in sys.argv:
            rids = [l.strip() for l in open(sys.argv[sys.argv.index("--silent") + 1]) if l.strip()]
            n_ok = n_fire = 0
            offenders = []
            for rid in rids:
                cx = os.path.join(ccdc, rid + ".xyz")
                if not os.path.exists(cx):
                    continue
                csyms, cP = _read_single(cx)
                cP = [np.asarray(p, float) for p in cP]
                # crystal-as-build: the crystal's OWN geometry, anchored to its OWN signatures -> must be silent.
                res = manifold_worst_linear_centre([(csyms, np.array(cP))], csyms, cP)
                n_ok += 1
                if res["linear_centre_worst_sev"] > 0:
                    n_fire += 1
                    offenders.append((rid, res))
            print(f"=== LINEAR-CENTRE SILENT (crystal-as-build): {n_fire}/{n_ok} crystals fire (target 0) ===")
            for rid, r in offenders[:40]:
                print(f"  FIRE {rid}: {r['linear_centre_worst_where']} build={r['linear_centre_build_ang']} "
                      f"crystal={r['linear_centre_ref_ang']} delta={r['linear_centre_delta']} n={r['linear_centre_worst_n']}")
    else:
        print("usage: find_graph_geometry.py {atom <build_xyz> <rid> <ccdc_dir> [--atoms i,j] "
              "| check <build_xyz> <rid> <ccdc_dir> "
              "| verify --builds <dir> --ccdc <dir> [--fire <rids>] [--silent <rids>] "
              "| linear --builds <dir> --ccdc <dir> [--fire <rids>] [--silent <rids>]}")

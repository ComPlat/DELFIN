#!/usr/bin/env python3
"""find_torsion.py -- PROPER-TORSION / backbone-conformer axis (dual ground truth, SIGN-carrying).

AXIS 4 of the eye-omniscience roadmap.  Structurally the M-L-length axis (find_ml_bond_length.py)
but for the FOLD instead of the bond LENGTH: it reuses that axis's ENTIRE build<->crystal mapping
stack, and asks the analogous question about a DIHEDRAL.

THE GAP IT CLOSES (b-list 2026-07-16, ~6 systems):
  There is NO proper-torsion term anywhere in the eye.  A build can place a rotatable bond at the
  WRONG torsion -- anti where the crystal is gauche, a peptide/ester omega flipped, a backbone chain
  folded the other way -- and every existing check stays SILENT: bond LENGTHS all match, bond ANGLES
  all match, yet the molecule is folded wrong (large RMSD vs crystal) and the eye reports 0 findings.
  A proper dihedral A-B-C-D is invisible to a length-and-angle battery by construction (you can hold
  every distance and every angle fixed and still rotate a whole substituent about a single bond).

WHY THIS IS NOT ANY EXISTING DETECTOR (no overlap, complementary):
  * conjugated_torsion.py  -- reference-FREE planar window for CONJUGATED sp2-sp2 bonds only (is the
    amide/biaryl coplanar in the abstract).  It never compares to the crystal's OWN dihedral and is
    blind to every sp3-sp3 gauche/anti fold.
  * dihedral_realism.py    -- theory-ONLY sp3 eclipsed check (is this dihedral near 0/120).  No
    crystal, no per-bond biggest-first signed delta, no fold-vs-crystal verdict.
  * find_conformer_coverage / backbone-coverage -- COMPLETENESS of the rotamer SET (did the manifold
    build all the crystal's rotamer bins).  A set-cardinality measure, not a per-bond wrong-fold.
  NONE of them compare the build's ACTUAL proper dihedral for a given rotatable bond to the CRYSTAL's
  ACTUAL dihedral for that SAME bond -- which is precisely the length-axis-analog DEFECT measure that
  catches "lengths + angles match, the fold is wrong".

DUAL GROUND TRUTH (CCDC authority) -- exactly the M-L axis's two sources:
  (a) the CRYSTAL's OWN dihedral for that exact rotatable bond, mapped SMILES<->crystal by the SAME
      build-anchored correspondence the length axis uses (full heavy graph iso incl. the metal ->
      build-anchored Hungarian-Kabsch fallback -> ligand map).  AUTHORITATIVE and assumption-free:
      it captures a gauche/anti flip or an omega inversion DIRECTLY (a chemically normal anti build
      is a defect ONLY because THIS crystal is gauche).  XRD-silent BY CONSTRUCTION (build := crystal
      -> delta 0).  This is the workhorse for the b-list.
  (b) a THEORY landscape keyed on the rotatable-bond TYPE, for CONSTRUCTING NEW SPACE where no crystal
      exists: sp3-sp3 wants a STAGGERED minimum (anti ~180 / gauche ~+-60) and a build sitting in the
      high-energy ECLIPSED region (~0 / +-120) is flagged; amide/ester omega wants PLANAR (~0/180)
      and a build twisted toward perpendicular is flagged.  The "normal" bands are the CCDC torsion
      distribution per bond-type (the empirical, Mogul-style landscape; `calibrate` CLI) so a REAL
      crystal torsion is SILENT -- the theory path only fires on a genuinely high-energy conformer.

SIGN-carrying / BIDIRECTIONAL: the signed delta (build - crystal, folded to [-180,180]) says WHICH
WAY the fold is wrong (a one-sided or never-firing metric is dead weight).  A wrong FOLD (NO frame
reproduces the crystal torsion) is distinguished from a legitimate different ROTAMER (SOME frame
does) by the manifold best-of (`torsion_realized`); the PER-FRAME worst is reported too, so the loop
sees a frame-0 fold defect the best-of would hide.  License-clean (the SMILES is the INPUT; CCDC only
calibrates the type landscape + anchors the per-bond reference).
"""
from __future__ import annotations

import math
import os
import sys

import numpy as np

from delfin.weddell import _config

_HERE = os.path.dirname(os.path.abspath(__file__))

try:
    from rdkit import Chem
    from rdkit import RDLogger
    from rdkit.Chem import HybridizationType as _HYB
    RDLogger.DisableLog("rdApp.*")
except Exception:                                                 # pragma: no cover
    Chem = None
    _HYB = None

# Reuse the M-L axis's ENTIRE build<->crystal mapping stack -- single source of truth for the dual
# ground truth (identity fast-path -> full heavy graph iso incl. metal -> build-anchored Kabsch ->
# ligand map).  The length axis and the torsion axis MUST agree on which build atom is which crystal
# atom, or their verdicts would diverge on the same structure.
from delfin.weddell.detectors import find_ml_bond_length as _MLX  # noqa: E402
from delfin.weddell.detectors.csd_rmsd_best_isomer import COV_R as _COV    # noqa: E402  (shared covalent radii)
from delfin.crystaltables import table  # noqa: E402  (the register: crystal-derived constants, swappable)

# ---- thresholds (calibrated to fire on a wrong fold, silent on a correctly-built conformer) --------
# CRYSTAL-ANCHORED: the crystal IS the exact torsion truth for this bond, so the tolerance is the
# LEGITIMATE build-vs-crystal difference (thermal libration + gas-phase-vs-crystal-packing + soft
# torsion drift).  A correctly-folded build differs from its crystal by <~30-40 deg; a wrong fold is
# >=90 deg (gauche->anti ~120, omega flip ~180).  Per-type, mirroring the length axis's me-vs-sigma
# split: a STIFF omega tolerates less drift, a biaryl legitimately twists a lot with packing.
_TOL_CRYST = table("find_torsion._TOL_CRYST", default={
    "amide": 30.0,       # peptide/amide omega -- stiff, ~planar; a flip is ~180
    "ester": 30.0,       # ester/carbamate omega -- stiff
    "sp3_sp3": 40.0,     # backbone C-C -- gauche/anti positions drift with packing; a flip is >=120
    "hetero_sp3": 40.0,  # X-Y sp3 with a lone-pair heteroatom -- crystal-anchored only (broad theory landscape)
    "conj": 55.0,        # biaryl / vinyl / enone -- legitimately twists 20-45 with packing; only a gross flip fires
    "sp2_sp3": 55.0,     # allylic / benzylic -- nearly free rotation
}, source="CSD-legacy", what="crystal-anchored build-vs-crystal torsion tolerance per type (find_torsion calibrate)")
_TOL_DEFAULT = table("find_torsion._TOL_DEFAULT", default=45.0, source="CSD-legacy",
                     what="torsion tolerance for a type the table lacks (find_torsion)")
_REPORT_CRYST = table("find_torsion._REPORT_CRYST", default=20.0, source="CSD-legacy",
                      what="informational report surface below the hard flag (find_torsion)")
_SEV_SCALE = table("find_torsion._SEV_SCALE", default=30.0, source="CSD-legacy",
                   what="severity = |delta_deg| / this (find_torsion)")

# THEORY (no-crystal) bands -- deliberately CONSERVATIVE so the theory path stays silent on clean
# crystals and only fires on an unambiguous high-energy conformer (the subtle planar-window work is
# conjugated_torsion.py's job; this path is the coarse gross-error net for constructing new space).
# CALIBRATED 2026-07-20 to the clean-CCDC p99.9 of the per-type reference-free deviation (find_torsion.py
# `calibrate-reffree`, 4000 clean crystals): sp3_sp3 p99.9=60.0 (clean acyclic C-C populates the FULL
# staggered->eclipsed range, p95=39!, so the fallback is honestly ~silent), amide p99.9=82.1 (stiff:
# p50=3.2, but a real tail of strained near-perpendicular lactams), ester p99.9=89.5 (esters are barely
# planar-constrained: p95=68.9, ~0.1% sit near-perpendicular).  At these bands the fallback false-fires on
# 0.075% of clean structures (~0.1% target).  Prior heuristic values were 35.0 / 55.0, which would have
# false-fired ~7-8% in the fallback.  *** DORMANT in production: the committed _torsion_landscape.json
# supplies allowed centres for all THREE theory-judged types, so _theory_eval takes the landscape branch
# and never reaches these analytic bands -- they are the no-landscape FALLBACK only (so this change is
# byte-identical for both the reference-free and the crystal-anchored paths while the landscape is loaded).
_STAG_TOL = table("find_torsion._STAG_TOL", default=60.0, source="CSD-legacy",
                  what="sp3-sp3 fallback: flag beyond this from nearest staggered (find_torsion calibrate-reffree)")
_PLANAR_TOL = table("find_torsion._PLANAR_TOL", default=89.0, source="CSD-legacy",
                    what="amide/ester fallback: flag beyond this from planar, the p99.9 band (find_torsion calibrate-reffree)")


# ===================================================================================================
# geometry
# ===================================================================================================
def _dihedral(p0, p1, p2, p3):
    """Signed proper dihedral A-B-C-D in degrees, folded to [-180, 180] (Praxeolitic / atan2 form)."""
    p0, p1, p2, p3 = (np.asarray(x, float) for x in (p0, p1, p2, p3))
    b0 = p0 - p1
    b1 = p2 - p1
    b2 = p3 - p2
    n1 = np.linalg.norm(b1)
    if n1 < 1e-9:
        return 0.0
    b1n = b1 / n1
    v = b0 - np.dot(b0, b1n) * b1n
    w = b2 - np.dot(b2, b1n) * b1n
    x = float(np.dot(v, w))
    y = float(np.dot(np.cross(b1n, v), w))
    if abs(x) < 1e-12 and abs(y) < 1e-12:
        return 0.0
    return float(math.degrees(math.atan2(y, x)))


def _ang_diff(a, b):
    """Signed angular difference a-b folded to (-180, 180]."""
    return (a - b + 180.0) % 360.0 - 180.0


def _rotamer_label(angle):
    """Coarse conformer label for a dihedral (diagnosis / direction)."""
    a = _ang_diff(angle, 0.0)
    for centre, name in ((0.0, "syn/cis"), (60.0, "gauche+"), (-60.0, "gauche-"),
                         (180.0, "anti/trans"), (120.0, "eclipsed+"), (-120.0, "eclipsed-")):
        if abs(_ang_diff(a, centre)) <= 30.0:
            return name
    return f"{a:+.0f}deg"


# ===================================================================================================
# 1) rotatable bonds from the SMILES (build side = identity heavy-atom map, via _MLX._structure_mapping)
# ===================================================================================================
def _bond_type(a1, a2, m):
    """Rotatable-bond TYPE for the theory landscape, read from the LOCAL graph (universal, no SMILES/
    element hardcodes): amide (O=C-N), ester (O=C-O), conj (sp2-sp2: biaryl/vinyl/enone), sp3_sp3
    (staggered), sp2_sp3 (allylic / benzylic -- near-free rotation)."""
    def is_carbonyl_C(a):
        if a.GetSymbol() != "C":
            return False
        for nb in a.GetNeighbors():
            if nb.GetSymbol() == "O":
                bb = m.GetBondBetweenAtoms(a.GetIdx(), nb.GetIdx())
                if bb is not None and bb.GetBondType() == Chem.BondType.DOUBLE:
                    return True
        return False
    c1, c2 = is_carbonyl_C(a1), is_carbonyl_C(a2)
    if c1 or c2:
        other = a2 if c1 else a1
        if other.GetSymbol() == "N":
            return "amide"
        if other.GetSymbol() == "O":
            return "ester"
        return "conj"                                    # C(=O)-C enone-type conjugation
    if _HYB is not None:
        sp2_1 = a1.GetIsAromatic() or a1.GetHybridization() == _HYB.SP2
        sp2_2 = a2.GetIsAromatic() or a2.GetHybridization() == _HYB.SP2
        sp3_1 = a1.GetHybridization() == _HYB.SP3
        sp3_2 = a2.GetHybridization() == _HYB.SP3
    else:                                                # pragma: no cover
        sp2_1 = a1.GetIsAromatic(); sp2_2 = a2.GetIsAromatic(); sp3_1 = sp3_2 = False
    if sp2_1 and sp2_2:
        return "conj"
    if sp3_1 and sp3_2:
        # The staggered/eclipsed (ethane) barrier is a reliable CARBON-chain preference; a lone-pair
        # heteroatom (N/O/P/S ...) has a broad, element-specific landscape the analytic rule gets
        # WRONG (a phosphine P-C, a sulfonate O-S, an amine N-C legitimately sit near "eclipsed").
        # So only C-C is theory-judgeable; hetero-sp3 is crystal-anchored-ONLY (silent without a crystal).
        return "sp3_sp3" if (a1.GetSymbol() == "C" and a2.GetSymbol() == "C") else "hetero_sp3"
    return "sp2_sp3"


def rotatable_bonds_from_smiles(smi):
    """Every SMILES rotatable bond B-C -- a NON-RING single bond between two NON-METAL heavy atoms,
    each carrying >=1 OTHER heavy neighbour -- with a CANONICAL proper-dihedral quad A-B-C-D and its
    torsion TYPE.  RDKit atom index == build heavy-atom index (a DELFIN build preserves RDKit heavy
    order); the crystal side is mapped by _MLX's build-anchored correspondence.

    Metal COORDINATION bonds are excluded (B,C both non-metal): a rotation about an M-L bond is the
    coordination-arrangement / helicity axes' domain, not a backbone fold.  The anchors A (on B) and
    D (on C) MAY be a metal (a chelate-arm fold is anchored to the well-placed metal) but are chosen
    to prefer the non-metal backbone continuation.  `equivA`/`equivD` carry the topologically
    equivalent anchor candidates so a SYMMETRIC terminal (nitro's two O, a tert-butyl, a phenyl ortho
    pair) is symmetry-folded at compare time and does NOT read a spurious 120/180 deg 'flip'.

    Returns a list of dicts {b, c, quad=(a,b,c,d), equivA, equivD, type, b_sym, c_sym} (rdkit idx)."""
    if Chem is None:
        return []
    m = Chem.MolFromSmiles(smi)
    if m is None:
        return []
    cen = _MLX._center_elems([a.GetSymbol() for a in m.GetAtoms()])

    def heavy_nbrs(atom):
        return [nb for nb in atom.GetNeighbors() if nb.GetSymbol() != "H"]

    out = []
    for b in m.GetBonds():
        if b.GetBondType() != Chem.BondType.SINGLE or b.IsInRing():
            continue
        a1, a2 = b.GetBeginAtom(), b.GetEndAtom()
        s1, s2 = a1.GetSymbol(), a2.GetSymbol()
        if s1 == "H" or s2 == "H" or s1 in cen or s2 in cen:
            continue                                     # heavy, non-metal endpoints only
        n1 = [nb for nb in heavy_nbrs(a1) if nb.GetIdx() != a2.GetIdx()]
        n2 = [nb for nb in heavy_nbrs(a2) if nb.GetIdx() != a1.GetIdx()]
        if not n1 or not n2:                             # need an anchor on each side (>=1 other heavy nbr)
            continue

        def rank(nb):
            # prefer NON-metal, then higher heavy connectivity (the backbone continuation), then lowest idx
            return (nb.GetSymbol() in cen, -len(heavy_nbrs(nb)), nb.GetIdx())

        A = sorted(n1, key=rank)[0]
        D = sorted(n2, key=rank)[0]

        def equiv(cands, ref):
            key = (ref.GetSymbol(), len(heavy_nbrs(ref)), ref.GetIsAromatic(), ref.IsInRing())
            return [c.GetIdx() for c in cands
                    if (c.GetSymbol(), len(heavy_nbrs(c)), c.GetIsAromatic(), c.IsInRing()) == key]

        out.append({
            "b": a1.GetIdx(), "c": a2.GetIdx(),
            "quad": (A.GetIdx(), a1.GetIdx(), a2.GetIdx(), D.GetIdx()),
            "equivA": equiv(n1, A), "equivD": equiv(n2, D),
            "type": _bond_type(a1, a2, m), "b_sym": s1, "c_sym": s2})
    return out


# ===================================================================================================
# 2) crystal torsion reference (dual ground truth part a) -- precomputed ONCE per crystal
# ===================================================================================================
def crystal_torsion_reference(smi, ccdc_syms, ccdc_P, build_heavy_syms=None, build_heavy_P=None):
    """Precompute {(b, c): {"dih", "equiv", "type", "quad"}} for every rotatable bond -- the crystal's
    OWN proper dihedral (+ the equivalent-anchor dihedrals for symmetry folding).  Mirrors
    crystal_ml_reference: PRIMARY = the reused full heavy graph isomorphism (edge-preserving, so the
    quad's atoms are genuinely corresponding), with the BUILD-anchored geometric correspondence as the
    symmetry-robust fallback when the graph map is incomplete (a ligand automorphism, or a broken bond
    that drops the graph iso).  Empty dict when neither yields a map (the check falls back to theory)."""
    if Chem is None or not ccdc_syms:
        return {}
    rb = rotatable_bonds_from_smiles(smi)
    if not rb:
        return {}
    ccdc_P = np.asarray(ccdc_P, float)

    def _ref_from(mp):
        out = {}
        if not mp:
            return out
        for r in rb:
            a, b, c, d = r["quad"]
            if not all(x in mp for x in (a, b, c, d)):
                continue
            dih = _dihedral(ccdc_P[mp[a]], ccdc_P[mp[b]], ccdc_P[mp[c]], ccdc_P[mp[d]])
            equiv = []
            for a2 in (r["equivA"] or [a]):
                for d2 in (r["equivD"] or [d]):
                    if a2 in mp and d2 in mp:
                        equiv.append(_dihedral(ccdc_P[mp[a2]], ccdc_P[mp[b]],
                                               ccdc_P[mp[c]], ccdc_P[mp[d2]]))
            out[(b, c)] = {"dih": dih, "equiv": equiv or [dih], "type": r["type"], "quad": (a, b, c, d)}
        return out

    gmp = (_MLX._full_graph_mapping(smi, list(ccdc_syms), ccdc_P)
           or _MLX._ligand_map_plus_metal(smi, list(ccdc_syms), ccdc_P, _MLX.ml_bonds_from_smiles(smi)))
    gref = _ref_from(gmp)
    if len(gref) == len(rb):                             # graph iso placed every quad -> trust it
        return gref
    if build_heavy_syms is not None and build_heavy_P is not None:
        # `bonds` arg is unused by _build_anchored_mapping (it maps ALL heavy atoms geometrically) -> [] is fine
        bmp = _MLX._build_anchored_mapping([], list(ccdc_syms), ccdc_P,
                                           list(build_heavy_syms), list(build_heavy_P))
        bref = _ref_from(bmp)
        if len(bref) >= len(gref):
            return bref
    return gref


# ===================================================================================================
# 3) theory landscape (dual ground truth part b) -- CCDC-calibrated per bond-type, analytic fallback
# ===================================================================================================
_LAND: dict = {}          # type -> sorted list of populated (allowed) torsion centres (deg), from CCDC


def _load_landscape():
    """Load the calibrated per-type torsion landscape (populated regions) if the committed artifact
    exists.  Deterministic, license-clean (CCDC-derived, same provenance as every calibrated band)."""
    import json
    path = _config.calibration_file("_torsion_landscape.json")
    if path is None or not os.path.exists(path):
        return
    try:
        d = json.load(open(path))
    except Exception:
        return
    for k, v in d.get("allowed", {}).items():
        _LAND[k] = sorted(float(x) for x in v)


_load_landscape()


def _theory_eval(build, typ):
    """(delta, expected, forbidden, sev_excess) for the no-crystal path.  CONSERVATIVE: only sp3-sp3
    eclipsed and amide/ester near-perpendicular fire; conj / sp2_sp3 rotate too freely to judge without
    a crystal.  If a calibrated CCDC landscape exists for the type it defines the allowed centres
    (empirical, Mogul-style); otherwise the analytic staggered/planar rule is used."""
    centres = _LAND.get(typ)
    if centres:
        d = min(abs(_ang_diff(build, ctr)) for ctr in centres)
        nearest = min(centres, key=lambda ctr: abs(_ang_diff(build, ctr)))
        forbidden = d > 40.0                             # >40 deg from EVERY populated CCDC region
        return _ang_diff(build, nearest), nearest, forbidden, (d - 40.0)
    if typ == "sp3_sp3":
        cand = [60.0, -60.0, 180.0]
        d = min(abs(_ang_diff(build, ctr)) for ctr in cand)   # 0 (staggered) .. 60 (eclipsed)
        nearest = min(cand, key=lambda ctr: abs(_ang_diff(build, ctr)))
        return _ang_diff(build, nearest), nearest, (d > _STAG_TOL), (d - _STAG_TOL)
    if typ in ("amide", "ester"):
        dev = min(abs(_ang_diff(build, 0.0)), abs(_ang_diff(build, 180.0)))   # 0 (planar) .. 90 (perp)
        nearest = 0.0 if abs(_ang_diff(build, 0.0)) < abs(_ang_diff(build, 180.0)) else 180.0
        return _ang_diff(build, nearest), nearest, (dev > _PLANAR_TOL), (dev - _PLANAR_TOL)
    return 0.0, build, False, -1.0                       # conj / sp2_sp3 -> free rotation, no theory flag


# ===================================================================================================
# 4) THE CHECK -- per structure (one frame)
# ===================================================================================================
def check_torsion(syms, P, smi, crystal_ref=None, report=_REPORT_CRYST):
    """Per rotatable bond: the build's proper dihedral vs EXPECTED (the crystal's OWN dihedral when
    available, else the type landscape).  Flag |build - expected| beyond the calibrated per-type band.
    SIGN-carrying: the signed delta labels which way the fold is wrong (gauche<->anti, omega flip).

    Returns a severity-sorted anomaly list {type, where, detail, severity, delta, direction, source,
    bondtype, quad, build, expected}.  None only when the SMILES cannot map to this structure."""
    if Chem is None:
        return []
    m = Chem.MolFromSmiles(smi)
    if m is None:
        return []
    rb = rotatable_bonds_from_smiles(smi)
    if not rb:
        return []
    P = np.asarray(P, float)
    imap = _MLX._structure_mapping(list(syms), P, smi, m)
    if imap is None:
        return None                                      # cannot place the SMILES on this structure
    anoms = []
    for r in rb:
        a, b, c, d = r["quad"]
        if not all(x in imap for x in (a, b, c, d)):
            continue
        build = _dihedral(P[imap[a]], P[imap[b]], P[imap[c]], P[imap[d]])
        typ = r["type"]
        if crystal_ref and (b, c) in crystal_ref:
            cr = crystal_ref[(b, c)]
            # symmetry-fold: pick the crystal equivalent-anchor dihedral CLOSEST to the build (a nitro
            # flipped by its own 180 deg symmetry then reads delta~0, a genuine backbone flip does not)
            delta, expected = min(((_ang_diff(build, e), e) for e in cr["equiv"]), key=lambda t: abs(t[0]))
            tol = _TOL_CRYST.get(typ, _TOL_DEFAULT)
            source = "crystal"
            rep = abs(delta) > report
            hard = abs(delta) > tol
        else:
            delta, expected, forbidden, _ = _theory_eval(build, typ)
            source = "theory"
            rep = forbidden
            hard = forbidden
        if not rep:
            continue
        direction = "more-positive" if delta > 0 else "more-negative"
        sev = abs(delta) / _SEV_SCALE
        if source == "crystal":
            what = (f"fold differs from crystal: build {_rotamer_label(build)} ({build:+.0f}deg) vs "
                    f"crystal {_rotamer_label(expected)} ({expected:+.0f}deg)")
        elif typ == "sp3_sp3":
            what = f"sp3-sp3 dihedral in the high-energy ECLIPSED region ({build:+.0f}deg; nearest staggered {expected:+.0f})"
        else:
            what = f"{typ} omega non-planar ({build:+.0f}deg; planar {expected:+.0f})"
        anoms.append({
            "type": "torsion-wrong-fold" if source == "crystal" else "torsion-high-energy",
            "where": f"{r['b_sym']}{imap[b]}-{r['c_sym']}{imap[c]}",       # the rotatable bond (element+idx, _idx-parseable)
            "detail": (f"{r['b_sym']}-{r['c_sym']} ({typ}) torsion {build:+.0f}deg vs "
                       f"{source} {expected:+.0f}deg (delta {delta:+.0f}deg) -- {what}"),
            "severity": round(sev, 2), "delta": round(delta, 1), "direction": direction,
            "source": source, "bondtype": typ, "hard": hard,
            "quad": [imap[a], imap[b], imap[c], imap[d]],
            "build": round(build, 1), "expected": round(expected, 1)})
    anoms.sort(key=lambda z: -z["severity"])
    return anoms


def _hard(anoms):
    """Subset past the HARD flag threshold (crystal: |delta| > per-type tol; theory: any reported)."""
    return [a for a in (anoms or []) if a.get("hard")]


# ===================================================================================================
# 5) manifold aggregation (for the validate() row) -- best-of AND per-frame worst
# ===================================================================================================
def manifold_worst_torsion(frames, smi, ccdc_syms=None, ccdc_P=None):
    """Per-frame worst torsion deviation over the WHOLE build manifold (frame-0-visible, NOT best-of)
    AND the best-of realised flag.  Returns the validate columns.

    frames: list of (syms, P) heavy+H per build frame.  ccdc_*: the crystal (anchors the reference).
    `torsion_realized` (best-of: is there a frame whose FULL torsion profile matches the crystal, i.e.
    NO hard torsion violation) is the LEGIT-ROTAMER-SAFE measure -- a manifold that explores rotamers
    but contains the crystal fold reads realized=True.  `torsion_worst_dev` (per-frame worst) is
    diagnostic: it surfaces a frame-0 wrong-fold the best-of would hide, but it OVER-penalises a
    manifold that legitimately holds non-crystal rotamers, so it is a SEE-it column, not a floor."""
    ref = {}
    if ccdc_syms is not None and ccdc_P is not None and frames:
        try:
            bs, bP = frames[0]
            bh = [(bs[i], bP[i]) for i in range(len(bs)) if bs[i] != "H"]    # frame-0 heavy anchor
            ref = crystal_torsion_reference(smi, list(ccdc_syms), np.asarray(ccdc_P, float),
                                            [s for s, _ in bh], [p for _, p in bh])
        except Exception:
            ref = {}
    worst_dev = 0.0
    worst_signed = None
    worst_where = None
    worst_type = None
    worst_n = 0
    best_clean = None                                    # best-of: min hard-count over frames
    n_anchored = len(ref)
    for syms, P in frames:
        an = check_torsion(list(syms), np.asarray(P, float), smi, crystal_ref=ref)
        if an is None:
            continue
        hard = _hard(an)
        best_clean = len(hard) if best_clean is None else min(best_clean, len(hard))
        if hard and abs(hard[0]["delta"]) > worst_dev:
            worst_dev = abs(hard[0]["delta"])
            worst_signed = hard[0]["delta"]
            worst_where = hard[0]["where"]
            worst_type = hard[0]["bondtype"]
            worst_n = len(hard)
    return {
        "torsion_worst_dev": round(worst_dev, 1) if worst_dev else worst_dev,  # PER-FRAME worst |delta-torsion| (deg)
        "torsion_worst_signed": worst_signed,           # signed deg (direction: which way the fold is wrong)
        "torsion_worst_where": worst_where,             # which rotatable bond (diagnosis)
        "torsion_worst_type": worst_type,               # amide/ester/sp3_sp3/conj (diagnosis)
        "torsion_worst_n": worst_n,                     # how many bonds violate on that worst frame
        "torsion_realized": (best_clean == 0) if best_clean is not None else None,  # best-of: some frame's fold matches
        "torsion_n_anchored": n_anchored,               # #bonds anchored to the crystal (else theory)
    }


# ---- REFERENCE-FREE manifold (no crystal, no energy) -----------------------------------------------
# The all-empty/dormant row (identical KEYS to the live row) so the column set is byte-stable whether
# the gate is on or off -- a downstream schema never sees a missing/extra key.
_REFFREE_KEYS_EMPTY = {
    "reffree_torsion_worst_sev": 0.0,      # worst deg-past-the-per-type-band over all frames (0 = clean)
    "reffree_torsion_worst_signed": None,  # signed delta of that worst bond (which way the fold is off)
    "reffree_torsion_worst_where": None,   # the offending rotatable bond (element+idx)
    "reffree_torsion_worst_type": None,    # amide | ester | sp3_sp3 (which stiff type fired)
    "reffree_torsion_n_flagged": 0,        # #bonds flagged on that worst frame
}


def manifold_reffree_torsion(frames, smi):
    """REFERENCE-FREE torsion verdict over the whole build manifold -- NO crystal, NO energy.

    THREE MUTUALLY EXCLUSIVE PATHS, in order:

    (a) DELFIN_EYE_TORSION_BAND=1 -> the MEASURED band (torsion_band): every heavy-heavy non-metal
        bond against the CCDC normal band of its own bond situation (element pair, ring situation,
        bond shortening, coordination class of both ends), 9,854,931 torsions from 307,370 clean reference
        structures.  Universal over the periodic table, no SMILES needed, no group names.

    (b) DELFIN_EYE_TORSION_REFFREE=1 -> the ORIGINAL theory path below.  KEPT for exact
        reproducibility, but it is DISPROVEN as an instrument and must not be mistaken for one:
          * _theory_eval returns forbidden=False unconditionally for conj / sp2_sp3;
          * the shipped _torsion_landscape.json marks the ENTIRE circle allowed for sp3_sp3
            (-175..175 in 10 deg steps), so `d > 40` can never be true -> sp3-sp3 never fires;
          * for amide the allowed set leaves only a +-5 deg window around exact perpendicularity,
            for ester a +-15 deg window.
        So the path can only fire on an amide/ester built within a few degrees of 90 -- which is why
        the column reads exactly 0.0 in all 15260 non-NA rows.  That is not a dormant gate, it is a
        near-empty criterion; it also measures against FIXED minima rather than a measured band.

    (c) neither flag -> the dormant row.  NOTE the gate asymmetry that made this column look alive:
        eye.py calls _bvsev("DELFIN_EYE_TORSION_REFFREE", ...) with default "1", so the COLUMN is
        always written, while the real switch is HERE and defaults to "0".  The module owns the gate
        on purpose (one source of truth); the column is byte-stable either way.

    The (b) path is the mirror of manifold_worst_torsion, judged by the theory path ONLY
    (check_torsion(..., crystal_ref=None)): a dihedral sitting at an ALLOWED minimum (staggered
    +-60/180 for sp3, planar 0/180 for amide/ester -- or, when the CCDC landscape is loaded, any
    populated region) reads CLEAN -> a legit rotamer stays silent; a STIFF bond twisted into the
    genuinely-empty high-energy region (sp3-sp3 eclipsed, amide/ester near-perpendicular) fires ->
    a wrong fold.  Because NO crystal mapping is used there is NO symmetric-ligand artifact (the very
    thing that made the crystal-anchored torsion_bv_sev unreliable on symmetric ligands, e.g. a bis-chelate crystal).
    Deliberately CONSERVATIVE by _theory_eval's design: conj / sp2_sp3 rotate too freely -> never fire.

    frames: list of (syms, P) heavy+H per build frame (same convention as manifold_worst_torsion).
    Gated behind DELFIN_EYE_TORSION_REFFREE=1 -> returns the all-None/0 dormant row when off (the
    KEYS are identical either way, so the row is byte-stable).  The per-bond severity is the exact
    'deg past the per-type band' _theory_eval already computes (its 4th return value)."""
    if os.environ.get("DELFIN_EYE_TORSION_BAND", "0") == "1":
        if not frames:
            return dict(_REFFREE_KEYS_EMPTY)
        try:
            from delfin.weddell.detectors import torsion_band as _TB
            r = _TB.manifold_band_torsion(frames)
        except Exception:
            return dict(_REFFREE_KEYS_EMPTY)
        return {"reffree_torsion_worst_sev": r["band_torsion_worst_sev"],
                "reffree_torsion_worst_signed": r["band_torsion_worst_signed"],
                "reffree_torsion_worst_where": r["band_torsion_worst_where"],
                "reffree_torsion_worst_type": r["band_torsion_worst_type"],
                "reffree_torsion_n_flagged": r["band_torsion_n_flagged"]}
    if os.environ.get("DELFIN_EYE_TORSION_REFFREE", "0") != "1" or not frames or Chem is None:
        return dict(_REFFREE_KEYS_EMPTY)
    worst_sev = 0.0
    worst_signed = worst_where = worst_type = None
    worst_n = 0
    for syms, P in frames:
        an = check_torsion(list(syms), np.asarray(P, float), smi, crystal_ref=None)
        if not an:                                       # None (SMILES unmappable) or [] (all silent)
            continue
        frame_worst = 0.0
        fb = None
        for a in an:                                     # theory-mode check_torsion returns ONLY forbidden bonds
            exc = _theory_eval(a["build"], a["bondtype"])[3]    # deg past the per-type band (sev excess)
            if exc > frame_worst:
                frame_worst = exc
                fb = a
        if fb is not None and frame_worst > worst_sev:
            worst_sev = frame_worst
            worst_signed = fb["delta"]
            worst_where = fb["where"]
            worst_type = fb["bondtype"]
            worst_n = len(an)                            # #flagged bonds on this (worst) frame
    return {
        "reffree_torsion_worst_sev": round(worst_sev, 1),
        "reffree_torsion_worst_signed": worst_signed,
        "reffree_torsion_worst_where": worst_where,
        "reffree_torsion_worst_type": worst_type,
        "reffree_torsion_n_flagged": worst_n,
    }


def inspect_torsion(build_syms, build_P, smi, ccdc_full_syms=None, ccdc_full_P=None):
    """The proper-torsion verdict for inspect (frame 0): biggest-first anomaly list + a header summary.
    Anchors to the crystal when one is supplied (extracts the metal/formula fragment first, the SAME
    extraction validate() uses); otherwise the theory landscape.  {anoms, n_bonds, n_anchored, source}."""
    rb = rotatable_bonds_from_smiles(smi)
    ref = {}
    if ccdc_full_syms is not None and ccdc_full_P is not None:
        fs, fp = _MLX.extract_crystal_fragment(ccdc_full_syms, ccdc_full_P, build_syms)
        if fs is not None:
            try:
                bh = [(build_syms[i], np.asarray(build_P[i], float))
                      for i in range(len(build_syms)) if build_syms[i] != "H"]     # frame-0 heavy anchor
                ref = crystal_torsion_reference(smi, fs, fp, [s for s, _ in bh], [p for _, p in bh])
            except Exception:
                ref = {}
    an = check_torsion(list(build_syms), np.asarray(build_P, float), smi, crystal_ref=ref)
    return {"anoms": an or [], "n_bonds": len(rb), "n_anchored": len(ref),
            "source": "crystal" if ref else "theory"}


# ===================================================================================================
# CLI -- calibration + two-sided verification (dev / evidence; the eye verdict travels via eye.py)
# ===================================================================================================
def _read_frames(path):
    from delfin.weddell.detectors.csd_rmsd_best_isomer import parse_xyz_multiframe
    out = []
    for _lbl, at in parse_xyz_multiframe(path):
        out.append(([s for s, _ in at], np.array([p for _, p in at])))
    return out


def _read_xyz_single(path):
    from delfin.weddell.detectors.csd_rmsd_best_isomer import parse_xyz_single
    from pathlib import Path
    at = parse_xyz_single(Path(path))
    return [s for s, _ in at], [p for _, p in at]


def _crystal_fragment(ccdc_path, build_syms):
    from delfin.weddell.detectors.csd_rmsd_best_isomer import parse_xyz_single, extract_metal_fragment, heavy_only
    from collections import Counter
    from pathlib import Path
    csd = parse_xyz_single(Path(ccdc_path))
    bh = [s for s in build_syms if s != "H"]
    frag = heavy_only(extract_metal_fragment(csd, Counter(bh)))
    return [s for s, _ in frag], [p for _, p in frag]


def _cli_calibrate(ccdc_dir, rids, out_json, cap=100000, floor=0.004):
    """Build the per-type CCDC torsion LANDSCAPE (populated regions = the empirical, Mogul-style band).
    For each clean crystal, perceive heavy bonds, find NON-RING rotatable bonds of the SAME theory
    types the detector judges (C-C => sp3_sp3, carbonyl-C-N => amide, carbonyl-C-O => ester), bin the
    dihedral; the allowed centres = the 10-deg bins with >= `floor` density.  A build sitting >40 deg
    from EVERY populated bin fires the theory path -- so a real (even rare) crystal torsion is SILENT
    while a genuinely-empty high-energy region still fires.  Symmetric under the +-180 fold for the
    planar amide/ester types (their two lobes are equivalent)."""
    import json
    from collections import defaultdict
    from delfin.weddell.detectors.csd_rmsd_best_isomer import parse_xyz_single
    from pathlib import Path
    try:
        import networkx as nx
    except Exception:
        nx = None
    hist = defaultdict(lambda: np.zeros(36))             # type -> 36 x 10-deg bins over [-180,180)
    n_ok = 0
    for rc in rids[:cap]:
        p = os.path.join(ccdc_dir, rc + ".xyz")
        if not os.path.exists(p):
            continue
        at = parse_xyz_single(Path(p))
        if not at:
            continue
        syms = [s for s, _ in at]
        P = np.array([q for _, q in at])
        hv = [k for k in range(len(syms)) if syms[k] != "H"]
        adj = _MLX._geom_bonds([syms[k] for k in hv], [P[k] for k in hv])
        cen = _MLX._center_elems([syms[k] for k in hv])
        G = None
        if nx is not None:
            G = nx.Graph()
            for i, js in adj.items():
                for j in js:
                    G.add_edge(i, j)

        def carbonyl_partner(i):                         # the double-bonded O of a carbonyl carbon i
            if syms[hv[i]] != "C":
                return False
            for k in adj.get(i, ()):
                if syms[hv[k]] == "O" and _MLX._dist(P[hv[i]], P[hv[k]]) < 1.30:
                    return True
            return False

        for i, js in adj.items():
            for j in js:
                if j <= i:
                    continue
                si, sj = syms[hv[i]], syms[hv[j]]
                if si in cen or sj in cen:
                    continue
                ni = [k for k in adj.get(i, ()) if k != j]
                nj = [k for k in adj.get(j, ()) if k != i]
                if not ni or not nj:
                    continue
                if G is not None:                        # NON-RING only (the detector excludes ring bonds)
                    G.remove_edge(i, j)
                    ring = nx.has_path(G, i, j)
                    G.add_edge(i, j)
                    if ring:
                        continue
                # theory type -- must match _bond_type's theory-judged buckets
                if carbonyl_partner(i) or carbonyl_partner(j):
                    other = sj if carbonyl_partner(i) else si
                    typ = "amide" if other == "N" else ("ester" if other == "O" else None)
                elif si == "C" and sj == "C":
                    typ = "sp3_sp3"
                else:
                    typ = None
                if typ is None:
                    continue
                a = min(ni, key=lambda k: -len([q for q in adj.get(k, ()) if q != i]))
                dd = min(nj, key=lambda k: -len([q for q in adj.get(k, ()) if q != j]))
                dih = _dihedral(P[hv[a]], P[hv[i]], P[hv[j]], P[hv[dd]])
                hist[typ][(int((dih + 180.0) // 10.0)) % 36] += 1.0
        n_ok += 1
    allowed = {}
    for typ, h in hist.items():
        if typ in ("amide", "ester"):                    # planar lobes are +-180-equivalent -> fold
            h = h + h[list(range(18, 36)) + list(range(0, 18))]
        tot = h.sum()
        if tot < 100:
            continue
        centres = [(-180.0 + (k + 0.5) * 10.0) for k in range(36) if h[k] / tot >= floor]
        if centres:
            allowed[typ] = centres
    json.dump({"allowed": allowed, "n_crystals": n_ok, "floor": floor}, open(out_json, "w"), indent=0)
    print(f"[calibrate] crystals={n_ok}  floor={floor}  types={list(allowed)}  wrote {out_json}")
    for typ, c in allowed.items():
        print(f"    {typ:10} allowed centres (deg): {sorted(round(x) for x in c)}")


def _cli_crystal(rid, ccdc_dir):
    smi = _smiles_of(rid)
    csyms, cP = _read_xyz_single(os.path.join(ccdc_dir, rid + ".xyz"))
    ref = crystal_torsion_reference(smi, csyms, cP)
    rb = rotatable_bonds_from_smiles(smi)
    print(f"{rid}  n_rotatable={len(rb)}  n_crystal_anchored={len(ref)}")
    for r in rb:
        cr = ref.get((r["b"], r["c"]))
        dih = cr["dih"] if cr else None
        print(f"  {r['b_sym']}{r['b']}-{r['c_sym']}{r['c']}  type={r['type']:8}  "
              f"crystal={('%+.0f' % dih) if dih is not None else 'unmapped'}deg")


def _cli_check(build_xyz, rid, ccdc_dir):
    smi = _smiles_of(rid)
    frames = _read_frames(build_xyz)
    csyms = cP = None
    cpath = os.path.join(ccdc_dir, rid + ".xyz")
    if os.path.exists(cpath):
        csyms, cP = _crystal_fragment(cpath, frames[0][0])
    res = manifold_worst_torsion(frames, smi, csyms, cP)
    print(f"{rid}: {res}")
    bh = [(frames[0][0][i], frames[0][1][i]) for i in range(len(frames[0][0])) if frames[0][0][i] != "H"]
    ref = crystal_torsion_reference(smi, csyms, cP, [s for s, _ in bh], [p for _, p in bh]) if csyms else {}
    an = check_torsion(frames[0][0], frames[0][1], smi, crystal_ref=ref) or []
    for a in _hard(an):
        print(f"  [{a['type']:18}] {a['where']:14} sev {a['severity']:.2f}  {a['detail']}")


def _dev_reffree(dih, typ):
    """The REFERENCE-FREE per-type deviation the analytic band gates: distance (deg) of a dihedral from
    its nearest ALLOWED minimum.  sp3_sp3 -> nearest staggered {+-60,180} (0..60); amide/ester ->
    nearest planar {0,180} (0..90).  This is exactly the quantity _theory_eval compares to _STAG_TOL /
    _PLANAR_TOL in the no-landscape fallback, so its clean-CCDC p99.9 IS the calibrated band."""
    if typ == "sp3_sp3":
        return min(abs(_ang_diff(dih, c)) for c in (60.0, -60.0, 180.0))
    return min(abs(_ang_diff(dih, 0.0)), abs(_ang_diff(dih, 180.0)))


def _scan_clean_torsions(clean_dir, cap):
    """Yield [(typ, dih), ...] per sampled clean-CCDC frame-0 crystal, for the THREE theory-judged
    types (sp3_sp3, amide, ester) the reference-free path can fire on.  Geometry-perceived (no SMILES,
    same provenance as _cli_calibrate) with two refinements over the loose landscape scan: (a) NON-RING
    only (networkx), (b) sp3_sp3 requires BOTH carbons to be genuinely sp3 -- no neighbour bond shorter
    than 1.41 A (which would flag aromatic/vinyl/carbonyl sp2 character) -- so biaryl/enone C-C do NOT
    pollute the sp3-sp3 staggered distribution (they are 'conj', reference-free-silent, in the detector)."""
    from pathlib import Path
    from delfin.weddell.detectors.csd_rmsd_best_isomer import parse_xyz_multiframe
    try:
        import networkx as nx
    except Exception:                                    # pragma: no cover
        nx = None
    files = sorted(Path(clean_dir).glob("*.xyz"))
    if not files:
        return
    stride = max(1, len(files) // cap)
    sampled = files[::stride][:cap]
    for fp in sampled:
        try:
            first = next(iter(parse_xyz_multiframe(fp)), None)
        except Exception:
            continue
        if not first or not first[1]:
            continue
        atoms = first[1]
        syms = [s for s, _ in atoms]
        P = np.array([p for _, p in atoms])
        hv = [k for k in range(len(syms)) if syms[k] != "H"]
        if len(hv) < 4:
            continue
        hs = [syms[k] for k in hv]
        hP = [P[k] for k in hv]
        adj = _MLX._geom_bonds(hs, hP)
        cen = _MLX._center_elems(hs)
        G = None
        if nx is not None:
            G = nx.Graph()
            for i, js in adj.items():
                for j in js:
                    G.add_edge(i, j)

        def has_short_nbr(i, skip):                      # sp2/aromatic/multiple-bond character on atom i
            for k in adj.get(i, ()):
                if k != skip and _MLX._dist(hP[i], hP[k]) < 1.41:
                    return True
            return False

        def carbonyl_partner(i):
            if hs[i] != "C":
                return False
            for k in adj.get(i, ()):
                if hs[k] == "O" and _MLX._dist(hP[i], hP[k]) < 1.30:
                    return True
            return False

        bonds = []
        for i, js in adj.items():
            for j in js:
                if j <= i:
                    continue
                si, sj = hs[i], hs[j]
                if si in cen or sj in cen:
                    continue
                ni = [k for k in adj.get(i, ()) if k != j]
                nj = [k for k in adj.get(j, ()) if k != i]
                if not ni or not nj:
                    continue
                if G is not None:                        # NON-RING only (the detector excludes ring bonds)
                    G.remove_edge(i, j)
                    ring = nx.has_path(G, i, j)
                    G.add_edge(i, j)
                    if ring:
                        continue
                if carbonyl_partner(i) or carbonyl_partner(j):
                    other = sj if carbonyl_partner(i) else si
                    typ = "amide" if other == "N" else ("ester" if other == "O" else None)
                elif si == "C" and sj == "C" and not has_short_nbr(i, j) and not has_short_nbr(j, i):
                    typ = "sp3_sp3"                       # genuine sp3-sp3 (no sp2 neighbour) -> staggered pref
                else:
                    typ = None
                if typ is None:
                    continue
                a = min(ni, key=lambda k: -len([q for q in adj.get(k, ()) if q != i]))
                dd = min(nj, key=lambda k: -len([q for q in adj.get(k, ()) if q != j]))
                dih = _dihedral(hP[a], hP[i], hP[j], hP[dd])
                bonds.append((typ, dih))
        yield bonds


def _cli_calibrate_reffree(clean_dir, cap=4000):
    """Calibrate the reference-free per-type bands on clean CCDC.  PER TYPE (sp3_sp3, amide, ester),
    collect the reference-free deviation (dist from nearest allowed minimum) of every rotatable bond
    over a few thousand clean crystals; report p50/p95/p99/p99.9/max; choose each band ~ p99.9 (silent
    on ~99.9% of clean = legit rotamers, fires on the anomalous wrong-fold tail).  Then report the
    fraction of clean STRUCTURES that would false-fire at the chosen analytic bands (target ~0.1%) AND
    at the loaded CCDC landscape (the path production actually runs)."""
    from collections import defaultdict
    devs = defaultdict(list)
    structs = []                                         # per structure: [(typ, dih, dev)]
    for bonds in _scan_clean_torsions(clean_dir, cap):
        row = []
        for typ, dih in bonds:
            dev = _dev_reffree(dih, typ)
            devs[typ].append(dev)
            row.append((typ, dih, dev))
        structs.append(row)
    n_struct = len(structs)
    _land_path = _config.calibration_file("_torsion_landscape.json") or os.path.join(_config.calibration_dir(), "_torsion_landscape.json")
    print(f"[calibrate-reffree] clean_dir={clean_dir}")
    print(f"[calibrate-reffree] landscape file={_land_path}  exists={os.path.exists(_land_path)}  "
          f"loaded={bool(_LAND)} (types={sorted(_LAND)})")
    print(f"[calibrate-reffree] structures scanned={n_struct}")
    print(f"  _STAG_TOL (current, sp3_sp3 fallback) = {_STAG_TOL}   "
          f"_PLANAR_TOL (current, amide/ester fallback) = {_PLANAR_TOL}")
    print(f"  {'type':9} {'n_bonds':>8} {'p50':>7} {'p95':>7} {'p99':>7} {'p99.9':>7} {'max':>7}  chosen_band")
    chosen = {}
    for typ in ("sp3_sp3", "amide", "ester"):
        arr = np.asarray(devs.get(typ, []), float)
        if arr.size == 0:
            print(f"  {typ:9} {'0':>8}  (no bonds of this type sampled)")
            continue
        p50, p95, p99, p999 = (float(x) for x in np.percentile(arr, [50, 95, 99, 99.9]))
        mx = float(arr.max())
        band = round(p999)
        chosen[typ] = band
        print(f"  {typ:9} {arr.size:>8d} {p50:>7.1f} {p95:>7.1f} {p99:>7.1f} {p999:>7.1f} {mx:>7.1f}  {band:>3d} (~p99.9)")
    # one shared _PLANAR_TOL for amide+ester -> take the looser p99.9 so BOTH stay silent on >=99.9%
    stag_band = chosen.get("sp3_sp3")
    planar_band = max([chosen[t] for t in ("amide", "ester") if t in chosen], default=None)
    print(f"  --> proposed _STAG_TOL = {stag_band}   proposed _PLANAR_TOL = {planar_band} "
          f"(= max(amide,ester) p99.9; amide alone is tighter -- see per-type row)")
    # per-bond false-fire at chosen bands (should be ~0.1% = the p99.9 tail by construction)
    for typ in ("sp3_sp3", "amide", "ester"):
        arr = np.asarray(devs.get(typ, []), float)
        b = stag_band if typ == "sp3_sp3" else planar_band
        if arr.size and b is not None:
            fr = float((arr > b).mean())
            print(f"  per-bond false-fire {typ:9} at band {b}: {fr*100:.3f}%  ({int((arr>b).sum())}/{arr.size})")
    # per-STRUCTURE false-fire: chosen analytic bands vs the ACTUAL loaded landscape path
    def _band_of(typ):
        return stag_band if typ == "sp3_sp3" else planar_band
    n_fire_analytic = n_fire_land = 0
    for row in structs:
        if any(_band_of(typ) is not None and dev > _band_of(typ) for typ, _dih, dev in row):
            n_fire_analytic += 1
        if any(_theory_eval(dih, typ)[2] for typ, dih, _dev in row):   # [2] = forbidden (landscape path)
            n_fire_land += 1
    if n_struct:
        print(f"  STRUCTURE false-fire @ chosen analytic bands : {n_fire_analytic/n_struct*100:.3f}%  "
              f"({n_fire_analytic}/{n_struct})   [fallback path -- landscape absent]")
        print(f"  STRUCTURE false-fire @ loaded CCDC landscape  : {n_fire_land/n_struct*100:.3f}%  "
              f"({n_fire_land}/{n_struct})   [<-- what production reference-free actually fires]")


def _cli_reffree(build_xyz, smi):
    """Run manifold_reffree_torsion on a build XYZ (multi-frame) + its SMILES; print the row and, when
    the gate is ON, the frame-0 anomalies + rotatable-bond type census (verification harness)."""
    frames = _read_frames(build_xyz)
    on = os.environ.get("DELFIN_EYE_TORSION_REFFREE", "0") == "1"
    res = manifold_reffree_torsion(frames, smi)
    print(f"gate DELFIN_EYE_TORSION_REFFREE={'1 (ON)' if on else '0 (OFF -> dormant row)'}  frames={len(frames)}")
    print(f"  smi={smi}")
    print(f"  reffree_row={res}")
    if on and frames:
        from collections import Counter
        rb = rotatable_bonds_from_smiles(smi)
        print(f"  rotatable bonds={len(rb)}  types={dict(Counter(r['type'] for r in rb))}")
        an = check_torsion(frames[0][0], frames[0][1], smi, crystal_ref=None)
        if an is None:
            print("  frame-0: SMILES could not be mapped to the structure (row falls back to None/0)")
            return
        print(f"  frame-0 reference-free anomalies: {len(an)}")
        for a in an[:8]:
            exc = _theory_eval(a["build"], a["bondtype"])[3]
            print(f"    {a['where']:14} {a['bondtype']:9} build={a['build']:+7.1f}deg  deg-past-band={exc:+6.1f}  {a['detail']}")


_BATCH = _config.smiles_pool()      # the `<id>;<SMILES>` pool file (WEDDELL_SMILES_POOL); None = not configured


def _require_pool():
    """The configured SMILES pool file, or a clear exit when none is configured."""
    if not _BATCH or not os.path.isfile(_BATCH):
        sys.exit("no SMILES pool file configured: set WEDDELL_SMILES_POOL to a <id>;<SMILES> file")
    return _BATCH


def _smiles_of(rid):
    for l in open(_require_pool()):
        if l.startswith(rid + ";"):
            return l.rstrip().split(";", 1)[1]
    return None


if __name__ == "__main__":
    cmd = sys.argv[1] if len(sys.argv) > 1 else "help"
    if cmd == "calibrate":
        ccdc_dir = sys.argv[2]
        rids = [l.strip() for l in open(sys.argv[sys.argv.index("--rids") + 1])] \
            if "--rids" in sys.argv else \
            sorted(os.path.splitext(f)[0] for f in os.listdir(ccdc_dir) if f.endswith(".xyz"))
        cap = int(sys.argv[sys.argv.index("--cap") + 1]) if "--cap" in sys.argv else 100000
        out = sys.argv[sys.argv.index("--out") + 1] if "--out" in sys.argv \
            else os.path.join(_config.calibration_dir(), "_torsion_landscape.json")
        _cli_calibrate(ccdc_dir, rids, out, cap)
    elif cmd == "calibrate-reffree":
        clean_dir = sys.argv[2]
        cap = int(sys.argv[sys.argv.index("--cap") + 1]) if "--cap" in sys.argv else 4000
        _cli_calibrate_reffree(clean_dir, cap)
    elif cmd == "reffree":
        _cli_reffree(sys.argv[2], sys.argv[3])
    elif cmd == "crystal":
        _cli_crystal(sys.argv[2], sys.argv[3])
    elif cmd == "check":
        _cli_check(sys.argv[2], sys.argv[3], sys.argv[4])
    elif cmd == "verify":
        # TWO-SIDED evidence harness.
        #   --fire   <rids>  builds/<rid>.xyz vs crystal -> systems whose FOLD is wrong (biggest-first)
        #   --silent <rids>  the crystal's OWN torsions vs the THEORY landscape -> FALSE fires (target 0)
        builds = sys.argv[sys.argv.index("--builds") + 1] if "--builds" in sys.argv else None
        ccdc = sys.argv[sys.argv.index("--ccdc") + 1]
        if "--fire" in sys.argv:
            rids = [l.strip() for l in open(sys.argv[sys.argv.index("--fire") + 1]) if l.strip()]
            fires = []
            for rid in rids:
                smi = _smiles_of(rid)
                bx = os.path.join(builds, rid + ".xyz")
                cx = os.path.join(ccdc, rid + ".xyz")
                if not (smi and os.path.exists(bx) and os.path.exists(cx)):
                    continue
                frames = _read_frames(bx)
                csyms, cP = _crystal_fragment(cx, frames[0][0])
                res = manifold_worst_torsion(frames, smi, csyms, cP)
                if res["torsion_worst_dev"] and res["torsion_worst_dev"] > 0:
                    fires.append((res["torsion_worst_dev"], rid, res))
            fires.sort(reverse=True)
            print(f"=== FIRE side: {len(fires)}/{len(rids)} systems fire (biggest fold-error first) ===")
            for dv, rid, r in fires:
                print(f"  {rid:9} {str(r['torsion_worst_where']):16} dev={r['torsion_worst_dev']:.0f}deg "
                      f"signed={r['torsion_worst_signed']:+.0f} type={r['torsion_worst_type']} "
                      f"realized={r['torsion_realized']} anchored={r['torsion_n_anchored']}")
        if "--silent" in sys.argv:
            rids = [l.strip() for l in open(sys.argv[sys.argv.index("--silent") + 1]) if l.strip()]
            n_ok = n_fire = 0
            offenders = []
            for rid in rids:
                smi = _smiles_of(rid)
                cx = os.path.join(ccdc, rid + ".xyz")
                if not (smi and os.path.exists(cx)):
                    continue
                csyms, cP = _read_xyz_single(cx)
                fs, fp = _MLX.extract_crystal_fragment(csyms, cP, csyms)
                if fs is None:
                    continue
                # THEORY path on the REAL crystal: a real gauche/anti/planar torsion must NOT fire
                an = check_torsion(fs, np.asarray(fp, float), smi, crystal_ref=None)
                if an is None:
                    continue
                n_ok += 1
                bad = [a for a in an if a.get("hard")]
                if bad:
                    n_fire += 1
                    offenders.append((rid, bad))
            print(f"=== SILENT side (theory landscape vs real crystal torsions): {n_fire}/{n_ok} "
                  f"crystals false-fire (target ~0) ===")
            for rid, bad in offenders[:25]:
                print(f"  FALSE-FIRE {rid}: " + "; ".join(f"{a['where']}({a['bondtype']}) {a['build']:+.0f}deg"
                                                          for a in bad[:4]))
    else:
        print("usage: find_torsion.py {calibrate <ccdc_dir> [--rids f] [--cap N] [--out j]"
              " | calibrate-reffree <clean_dir> [--cap N] | reffree <build_xyz> <smiles>"
              " | crystal <rid> <ccdc_dir> | check <build_xyz> <rid> <ccdc_dir>"
              " | verify --ccdc <dir> [--builds <dir> --fire <rids>] [--silent <rids>]}")

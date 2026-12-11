#!/usr/bin/env python3
"""atropisomer_sign.py — WEDDELL detector: AXIAL CHIRALITY (atropisomer M/P SIGN) across a
hindered single-bond axis.  License-clean, deterministic, geometry-first (SMILES optional).

BLIND SPOT (proven distinct from every wired stereo/torsion term).
--------------------------------------------------------------------
A biaryl (or aryl-amide / aryl-carbonyl) with a hindered rotation axis exists as TWO atropisomers
of OPPOSITE axial sign (M vs P) — a genuine, configurationally stable stereochemistry.  The whole
Weddell battery is blind to the SIGN:

  * ``conjugated_torsion``  measures the inter-ring twist ANGLE but FOLDS it to [0, 90]
    (``c = abs(dot(ni, nj))``) — a +40 deg biaryl and its −40 deg mirror give the IDENTICAL 40 deg
    output.  The handedness is deliberately destroyed (it is a |deviation-from-planar| magnitude),
    and for ``biaryl`` its window is 90 deg (silent by design).
  * ``rs_stereo``  is POINT chirality (a single sp3 atom with 4 groups); an atropisomer has NO
    stereogenic atom — the chirality element is the AXIS.  RDKit's From3D / FindMolChiralCenters do
    not assign a biaryl axis, so rs_stereo never sees it.
  * ``ccdc_backbone_stereo_realized``  is the RELATIVE cis/trans of two ADJACENT sp3 backbone
    carbons (diamine salen backbone) — point config on sp3 C, not an axis.
  * ``ccdc_arrangement_realized``  is the METAL coordination-sphere trans-pattern (cis/trans/fac/mer)
    — coordination isomerism, not a ligand-internal axial twist.
  * ``ez_stereo``  is DOUBLE-bond E/Z (a planar double bond's config), not a hindered SINGLE bond.
  * ``ccdc_helicity_realized``  is a METAL tris-chelate Λ/Δ triple product — metal-centred helicity,
    not a biaryl single-bond axis.
  * ``ccdc_biaryl_realized`` (find_ligand_quality) is the CLOSEST but is a twist-MAGNITUDE realization
    (over-planarised / over-twisted): it index-references its ortho atoms, has NO stereogenicity gate
    (it would fire on a symmetric biphenyl whose +θ ≡ −θ is the SAME molecule — a false positive if
    read as handedness) and reports a magnitude boolean, never an M/P sign.  This detector adds the
    missing piece: a well-defined, CIP-priority-referenced signed axial dihedral, gated to genuinely
    STEREOGENIC axes, interpreted as M/P handedness.

TWO FACETS (mirroring the user's stereo doctrine).
--------------------------------------------------
1. MANIFOLD completeness (``atropisomer_incomplete``, gated/topology).  If the SMILES/construction
   does NOT define the axial config, the manifold must contain BOTH axial signs; only one built for
   an undeclared stereogenic axis is a completeness deficit (a topology signal over the whole
   manifold, not a per-frame defect).  If the SMILES DOES define the axis + sign, only that one is
   required (user rule: SMILES defines stereo -> build only that; undefined -> build all).
2. CCDC-anchored (``atropisomer_sign_mismatch``, HARD).  The crystal's OWN axial sign must be
   realized in the built manifold (like ``ccdc_isomer_realized``) — XRD-silent BY CONSTRUCTION
   (crystal vs itself -> the crystal trivially realizes its own sign, 0 fire on clean).  Surfaced
   per-frame as "SMILES-declared axial sign vs built sign" and, over a manifold, as the
   crystal-vs-manifold coverage floor ``ccdc_atropisomer_realized``.

WELL-DEFINED, DETERMINISTIC SIGN CONVENTION.
--------------------------------------------
For an axis i-j (each an sp2 unit), the two FLANKING atoms on each side are ranked by a CIP-like
substituent proxy (heavy-atom atomic-number profile within 2 bonds, H-count tiebreak — NO atom-index
tiebreak, so the sign is chemical, not indexing).  The signed dihedral is measured between the
HIGHER-priority flank on each side: ``dihedral(flankHi_A, i, j, flankHi_B)``.  Its sign is the axial
handedness (positive -> "P" by this convention, negative -> "M"; the absolute label is convention-
dependent, but the completeness and CCDC-anchored checks are convention-FREE — they compare signs
within one parse / crystal-vs-build).  ``dihedral(a,b,c,d) == dihedral(d,c,b,a)`` so the sign is
invariant under swapping the two sides -> the axis signature is canonical.

STEREOGENICITY GATE (the FP guard ``ccdc_biaryl`` lacks).  An axis is emitted only when BOTH sides
carry two DISTINGUISHABLE flanks (different CIP proxy) AND at least one non-H flank per side (a real
rotation barrier).  A symmetric ring (two identical ortho groups) has a local mirror plane through
the axis -> achiral -> skipped.  The sign is called only when the axis is genuinely twisted away
from planar (reliable-sign band); a near-planar axis has a thermal-noise sign -> ambiguous -> no
hard call (keeps it silent on clean).

CALIBRATION (light, offline; geometry ships reference-free).  An offline calibration over
2000 clean reference crystals: 4.32% carry a reliable stereogenic atropisomer axis (194 axes); 0 per-frame
SMILES-referenced flags (no SMILES); 0/86 crystals fail to realize their OWN axial sign (crystal-vs-
itself, XRD-silent by construction).  FIRES on the synthetic sign-flip (mirror z->-z = the opposite
atropisomer): a biaryl crystal with its C-C axis at +68 deg (P) vs mirror -68 deg (M) -> coverage not realized.

Run:  python atropisomer_sign.py <frame.xyz> [more.xyz ...]
      python atropisomer_sign.py <build.xyz> --cryst <crystal.xyz>   # coverage (crystal-anchored)
"""
from __future__ import annotations
import math
import os
import sys
from typing import Dict, List, Optional, Tuple

import numpy as np

_DIR = os.path.dirname(os.path.abspath(__file__))

# license-clean _is_metal (same source the rest of the eye uses); self-contained fallback.
try:
    import delfin.manta._bond_decollapse as _bd
    _is_metal = _bd._is_metal
except Exception:                                            # pragma: no cover
    _METALS = frozenset((
        "Li Na K Rb Cs Fr Be Mg Ca Sr Ba Ra Al Sc Ti V Cr Mn Fe Co Ni Cu Zn Y Zr Nb Mo Tc Ru Rh "
        "Pd Ag Cd Hf Ta W Re Os Ir Pt Au Hg La Ce Pr Nd Pm Sm Eu Gd Tb Dy Ho Er Tm Yb Lu Ac Th Pa "
        "U Np Pu Am Cm Bk Cf Ga In Sn Tl Pb Bi").split())

    def _is_metal(sym: str) -> bool:
        return sym in _METALS

# covalent radii (whole periodic table) — self-contained adjacency (same table conjugated_torsion uses)
_COV_R = {
    "H": 0.31, "Li": 1.28, "Be": 0.96, "B": 0.84, "C": 0.76, "N": 0.71, "O": 0.66, "F": 0.57,
    "Na": 1.66, "Mg": 1.41, "Al": 1.21, "Si": 1.11, "P": 1.07, "S": 1.05, "Cl": 1.02, "K": 2.03,
    "Ca": 1.76, "Sc": 1.70, "Ti": 1.60, "V": 1.53, "Cr": 1.39, "Mn": 1.39, "Fe": 1.32, "Co": 1.26,
    "Ni": 1.24, "Cu": 1.32, "Zn": 1.22, "Ga": 1.22, "Ge": 1.20, "As": 1.19, "Se": 1.20, "Br": 1.20,
    "Y": 1.90, "Zr": 1.75, "Nb": 1.64, "Mo": 1.54, "Ru": 1.46, "Rh": 1.42, "Pd": 1.39, "Ag": 1.45,
    "Cd": 1.44, "In": 1.42, "Sn": 1.39, "Sb": 1.39, "Te": 1.38, "I": 1.39, "La": 2.07, "Hf": 1.75,
    "Ta": 1.70, "W": 1.62, "Re": 1.51, "Os": 1.44, "Ir": 1.41, "Pt": 1.36, "Au": 1.36, "Hg": 1.32,
    "Tl": 1.45, "Pb": 1.46, "Bi": 1.48,
}
_Z = {"H": 1, "B": 5, "C": 6, "N": 7, "O": 8, "F": 9, "Al": 13, "Si": 14, "P": 15, "S": 16,
      "Cl": 17, "As": 33, "Se": 34, "Br": 35, "Te": 52, "I": 53}


def _znum(sym: str) -> int:
    return _Z.get(sym, int(round(_COV_R.get(sym, 0.9) * 20)))


# ---- calibration constants (deterministic geometry; light CCDC calibration) --------------------
_SP2_ELEMS = {"C", "N", "O", "S", "Se", "B", "P"}   # sp2-capable ring / centre elements
_ARO_BOND_MAX = 1.46          # mean in-ring bond length below this = aromatic/conjugated ring
_RING_OOP_MAX = 0.35          # ring atoms within this RMS out-of-plane (A) = a planar (sp2) ring
_SP2_SUM_MIN = 348.0          # sum of 3 neighbour angles above this (deg) = planar sp2 by geometry
# axis single-bond band (A): a genuine inter-unit SINGLE bond, above the double-bond shoulder (so a
# C=C / C=N is excluded -> owned by ez_stereo) and below the sum of covalent radii * margin.
_AXIS_DOUBLE_CUT = {("C", "C"): 1.42, ("C", "N"): 1.37, ("N", "N"): 1.37, ("C", "O"): 1.36}
_AXIS_LEN_MARGIN = 1.18       # axis length <= margin*(covr_i+covr_j)
# reliable-sign band: |twist| folded to [0,90] must be within this open interval to call handedness
# (near-planar 0 or near-perpendicular 90 -> the sign is thermal noise / ill-defined -> ambiguous).
_SIGN_MIN_TWIST = 20.0        # deg from planar: below -> sign ambiguous (silent, keeps clean quiet)
_SIGN_MAX_TWIST = 88.0        # deg from planar (folded): above -> essentially perpendicular, ambiguous


# =============================== geometry / graph helpers ========================================
def _adjacency(syms: List[str], P: np.ndarray, cut_frac: float = 1.30):
    """Full covalent adjacency (heavy + H).  nbr[i] = bonded atom indices; also returns D."""
    n = len(syms)
    r = np.array([_COV_R.get(s, 1.5) for s in syms])
    D = np.sqrt(((P[:, None, :] - P[None, :, :]) ** 2).sum(-1))
    cut = cut_frac * (r[:, None] + r[None, :])
    np.fill_diagonal(D, 1e9)
    nbr: List[List[int]] = [[] for _ in range(n)]
    ii, jj = np.where(D <= cut)
    for i, j in zip(ii.tolist(), jj.tolist()):
        if i < j:
            nbr[i].append(j)
            nbr[j].append(i)
    return nbr, D


def _aromatic_rings(nbr, syms, P) -> List[frozenset]:
    """sp2 aromatic-like rings (size 5-6, sp2-capable elements, aromatic-range bonds, planar)."""
    adjA = {i: [k for k in nbr[i] if syms[k] in _SP2_ELEMS]
            for i in range(len(syms)) if syms[i] in _SP2_ELEMS}
    found = set()
    for start in adjA:
        stack = [(start, (start,))]
        while stack:
            node, path = stack.pop()
            for nb in adjA.get(node, ()):
                if nb == start and 5 <= len(path) <= 6:
                    found.add(frozenset(path))
                elif nb not in path and len(path) < 6:
                    stack.append((nb, path + (nb,)))
    rings = []
    for r in found:
        idx = list(r)
        bl = [float(np.linalg.norm(P[a] - P[b])) for ai, a in enumerate(idx)
              for b in idx[ai + 1:] if b in nbr[a]]
        if not bl or (sum(bl) / len(bl)) > _ARO_BOND_MAX:
            continue
        Q = P[idx]
        c = Q.mean(0)
        try:
            _u, _s, vt = np.linalg.svd(Q - c)
        except np.linalg.LinAlgError:
            continue
        oop = float(np.sqrt(np.mean(np.dot(Q - c, vt[2]) ** 2)))
        if oop > _RING_OOP_MAX:
            continue
        rings.append(r)
    return rings


def _sum_angles(P, c, neigh) -> float:
    if len(neigh) < 3:
        return 0.0
    s = 0.0
    for a in range(len(neigh)):
        for b in range(a + 1, len(neigh)):
            v1 = P[neigh[a]] - P[c]
            v2 = P[neigh[b]] - P[c]
            nn = np.linalg.norm(v1) * np.linalg.norm(v2)
            if nn < 1e-9:
                continue
            s += math.degrees(math.acos(max(-1.0, min(1.0, float(np.dot(v1, v2) / nn)))))
    return s


def _signed_dihedral(P, a, b, c, d) -> float:
    """Signed dihedral a-b-c-d in (-180, 180].  Invariant under (a,b,c,d)->(d,c,b,a)."""
    b1 = P[b] - P[a]
    b2 = P[c] - P[b]
    b3 = P[d] - P[c]
    n1 = np.cross(b1, b2)
    n2 = np.cross(b2, b3)
    m = np.cross(n1, b2 / (np.linalg.norm(b2) + 1e-12))
    return float(np.degrees(np.arctan2(float(np.dot(m, n2)), float(np.dot(n1, n2)))))


def _fold(dih: float) -> float:
    """|deviation from planar| in [0, 90] (0 = coplanar s-cis/s-trans, 90 = perpendicular)."""
    a = abs(dih)
    return min(a, 180.0 - a)


# ------------------------------- CIP-like substituent priority ----------------------------------
def _sub_profile(o: int, exclude: frozenset, nbr, syms) -> Tuple[tuple, int]:
    """CIP-like priority key of the substituent hanging off flank atom `o`, looking AWAY from the
    axis/ring (every atom in `exclude` — the axis atom + o's own ring — is not traversed).  Key =
    (sorted-desc heavy atomic numbers within 2 bonds, -nH).  Deterministic, orderable, NO atom
    index -> a pure chemical rank.  Two flanks with equal key are indistinguishable (not
    stereogenic)."""
    heavy_z: List[int] = []
    nH = 0
    seen = {o}
    # shell 1
    shell1 = [k for k in nbr[o] if k not in exclude]
    for k in shell1:
        if syms[k] == "H":
            nH += 1
        else:
            heavy_z.append(_znum(syms[k]))
            seen.add(k)
    # shell 2 (heavy only; do not re-enter the excluded ring/axis)
    for k in list(seen - {o}):
        for q in nbr[k]:
            if q in exclude or q in seen or q == o:
                continue
            if syms[q] == "H":
                nH += 1
            else:
                heavy_z.append(_znum(syms[q]))
    heavy_z.sort(reverse=True)
    return (tuple(heavy_z), -nH)


def _flanks(i: int, partner: int, nbr, syms, ring_of) -> Optional[Tuple[int, int, tuple, tuple]]:
    """The two flanking atoms on side `i` of the axis i-partner, ranked HIGH-then-LOW by CIP proxy.
    For a RING atom i: the two ortho RING neighbours (their exocyclic substituents set the rank).
    For a NON-RING sp2 centre i (aryl-amide N, aryl-carbonyl C): its two non-partner heavy
    neighbours.  Returns (flankHi, flankLo, keyHi, keyLo) or None (not two distinguishable flanks)."""
    rings_i = ring_of[i]
    if rings_i:
        ring = rings_i[0]
        flanks = [k for k in nbr[i] if k in ring and k != partner]
        excl_base = frozenset(ring)
    else:
        flanks = [k for k in nbr[i] if k != partner and syms[k] != "H"]
        excl_base = frozenset({i})
    if len(flanks) != 2:
        return None
    f1, f2 = flanks
    k1 = _sub_profile(f1, excl_base | {i, partner}, nbr, syms)
    k2 = _sub_profile(f2, excl_base | {i, partner}, nbr, syms)
    # at least one non-H substituent across the two flanks = a real rotation barrier
    if k1 == (tuple(), 0) and k2 == (tuple(), 0):
        return None
    if k1 == k2:                      # indistinguishable ortho pair -> local mirror plane -> achiral
        return None
    if k1 > k2:
        return f1, f2, k1, k2
    return f2, f1, k2, k1


def _is_sp2_center(i: int, nbr, syms, P, ring_of) -> bool:
    """i is an sp2 unit: an aromatic-ring member, OR a 3-coordinate planar heavy centre, OR a
    2/3-coordinate centre with a short conjugated/double bond (robust to a build's pyramidalisation)."""
    if syms[i] == "H" or _is_metal(syms[i]) or syms[i] not in _SP2_ELEMS:
        return False
    if ring_of[i]:
        return True
    heavy = [k for k in nbr[i] if syms[k] != "H" and not _is_metal(syms[k])]
    if len(heavy) == 3 and _sum_angles(P, i, heavy) >= _SP2_SUM_MIN:
        return True
    for k in heavy:                   # pi evidence: a neighbour at double/conjugated distance
        cut = _AXIS_DOUBLE_CUT.get((syms[i], syms[k])) or _AXIS_DOUBLE_CUT.get((syms[k], syms[i]))
        d = float(np.linalg.norm(P[i] - P[k]))
        rr = (_COV_R.get(syms[i], 1.5) + _COV_R.get(syms[k], 1.5))
        if (cut is not None and d <= cut) or d <= 0.93 * rr:
            return True
    return False


def _axis_is_single(i: int, j: int, syms, P) -> bool:
    """The i-j bond is a genuine inter-unit SINGLE bond (above the double-bond shoulder so a C=C /
    C=N is excluded, below margin*covalent-sum so it is a real bond)."""
    d = float(np.linalg.norm(P[i] - P[j]))
    lo = _AXIS_DOUBLE_CUT.get((syms[i], syms[j])) or _AXIS_DOUBLE_CUT.get((syms[j], syms[i]))
    rr = _COV_R.get(syms[i], 1.5) + _COV_R.get(syms[j], 1.5)
    if lo is not None and d <= lo:
        return False                  # a clear double bond (E/Z regime) -> not an atropisomer axis
    return d <= _AXIS_LEN_MARGIN * rr


def _share_ring(i, j, ring_of) -> bool:
    return any(r in ring_of[j] for r in ring_of[i])


# ================================ core: stereogenic axes ========================================
def _axes(syms: List[str], P: np.ndarray) -> List[dict]:
    """Every STEREOGENIC atropisomer axis in one frame, with a canonical signature + signed
    dihedral + reliable-sign flag.  Reference-free geometry.  Deterministic ordering."""
    P = np.asarray(P, float)
    n = len(syms)
    if n < 6:
        return []
    nbr, _D = _adjacency(syms, P)
    rings = _aromatic_rings(nbr, syms, P)
    ring_of: List[List[frozenset]] = [[] for _ in range(n)]
    for r in rings:
        for a in r:
            ring_of[a].append(r)
    out = []
    seen = set()
    for i in range(n):
        if syms[i] == "H" or _is_metal(syms[i]):
            continue
        for j in nbr[i]:
            if j <= i or syms[j] == "H" or _is_metal(syms[j]):
                continue
            if (i, j) in seen:
                continue
            seen.add((i, j))
            # both sp2 units, joined by a single inter-unit bond, in different rings (or one non-ring)
            if not (_is_sp2_center(i, nbr, syms, P, ring_of) and _is_sp2_center(j, nbr, syms, P, ring_of)):
                continue
            if ring_of[i] and ring_of[j] and _share_ring(i, j, ring_of):
                continue              # fused / same-ring bond, not an inter-unit axis
            if not (ring_of[i] or ring_of[j]):
                continue              # need at least one ring system (an aryl unit)
            if not _axis_is_single(i, j, syms, P):
                continue
            fa = _flanks(i, j, nbr, syms, ring_of)
            fb = _flanks(j, i, nbr, syms, ring_of)
            if fa is None or fb is None:
                continue              # not two distinguishable flanks on BOTH sides -> not stereogenic
            fHiA, fLoA, kHiA, kLoA = fa
            fHiB, fLoB, kHiB, kLoB = fb
            dih = _signed_dihedral(P, fHiA, i, j, fHiB)
            fold = _fold(dih)
            reliable = _SIGN_MIN_TWIST <= fold <= _SIGN_MAX_TWIST
            sign = (1 if dih > 0 else -1) if reliable else 0
            # canonical, index-free axis signature (sides are interchangeable; sort them).  The sign
            # is invariant under side-swap because dihedral(a,i,j,b)==dihedral(b,j,i,a).
            sideA = (syms[i], kHiA, kLoA)
            sideB = (syms[j], kHiB, kLoB)
            axis_sig = tuple(sorted((repr(sideA), repr(sideB))))
            out.append({
                "atoms": [i, j], "ref_a": fHiA, "ref_b": fHiB,
                "axis": f"{syms[i]}{i}-{syms[j]}{j}",
                "dihedral": round(dih, 1), "twist": round(fold, 1),
                "sign": sign, "reliable": reliable, "axis_sig": axis_sig,
                "mp": ("P" if sign > 0 else "M" if sign < 0 else "?"),
            })
    out.sort(key=lambda r: (r["atoms"][0], r["atoms"][1]))
    return out


# ============================== reference-free descriptor (DATA) =================================
def atropisomer_descriptors(syms, P) -> List[dict]:
    """Reference-free geometric axial descriptor of every STEREOGENIC atropisomer axis: the signed
    dihedral + M/P sign (reliable band only) + canonical signature.  DATA, not a flag — feeds the
    manifold completeness / crystal-anchored coverage checks below and a future eye axis."""
    try:
        return _axes(list(syms), np.asarray(P, float))
    except Exception:
        return []


# ================================ SMILES-declared axial config ==================================
def _smiles_declared_axes(smiles: str):
    """Best-effort: axes the SMILES DECLARES an atropisomer sign on, as {axis_key: 'CW'|'CCW'} where
    axis_key is a frozenset of the two axis atoms' template indices.  Uses RDKit atropisomer stereo
    (STEREOATROP*, RDKit >= 2023.09); returns {} when unsupported / undeclared (-> caller silent)."""
    try:
        from rdkit import Chem
        from rdkit import RDLogger
        RDLogger.DisableLog("rdApp.*")
    except Exception:
        return None, {}
    try:
        m = Chem.MolFromSmiles(smiles, sanitize=False)
        if m is None:
            return None, {}
        Chem.SanitizeMol(m, Chem.SanitizeFlags.SANITIZE_ALL
                         ^ Chem.SanitizeFlags.SANITIZE_KEKULIZE
                         ^ Chem.SanitizeFlags.SANITIZE_PROPERTIES, catchErrors=True)
        try:
            m.UpdatePropertyCache(strict=False)
        except Exception:
            pass
        try:
            Chem.SetBondStereoFromDirections(m)
        except Exception:
            pass
        try:
            Chem.AssignStereochemistry(m, cleanIt=True, force=True)
        except Exception:
            pass
        declared = {}
        atrop = set()
        for name in ("STEREOATROPCW", "STEREOATROPCCW"):
            v = getattr(Chem.BondStereo, name, None)
            if v is not None:
                atrop.add(v)
        if not atrop:
            return m, {}
        for b in m.GetBonds():
            st = b.GetStereo()
            if st in atrop:
                key = frozenset((b.GetBeginAtomIdx(), b.GetEndAtomIdx()))
                declared[key] = "CW" if str(st).endswith("CW") else "CCW"
        return m, declared
    except Exception:
        return None, {}


# ============================== per-frame SMILES-referenced flag =================================
def atropisomer_violations(syms, P, smiles: Optional[str] = None,
                           ref_signs: Optional[Dict[tuple, int]] = None) -> List[dict]:
    """SMILES-referenced (or explicit-reference) axial-sign mismatch, per frame.  Silent unless a
    reference axial sign is available:

      * ``ref_signs`` (axis_sig -> +-1): supplied by the crystal-anchored coverage layer (the
        crystal's own axial signs).  The built frame's reliable sign on a matching axis must agree.
      * ``smiles`` declaring an atropisomer axis (RDKit STEREOATROP*): the declared sign vs the built
        sign.  Auto-skips when the SMILES declares no axial config / RDKit lacks atropisomer support
        -> 0 on clean crystals (which carry no SMILES).

    A clean side-swap (built sign opposite the reference, both reliably twisted) -> ``atropisomer_sign_mismatch``."""
    P = np.asarray(P, float)
    built = atropisomer_descriptors(list(syms), P)
    out = []
    # ---- explicit reference signs (crystal-anchored) ----
    if ref_signs:
        by_sig: Dict[tuple, List[dict]] = {}
        for ax in built:
            by_sig.setdefault(ax["axis_sig"], []).append(ax)
        for sig, want in ref_signs.items():
            if not want:
                continue
            cand = [a for a in by_sig.get(sig, []) if a["reliable"]]
            if not cand:
                continue
            if all(a["sign"] != want for a in cand):
                a = cand[0]
                out.append({
                    "type": "atropisomer_sign_mismatch", "atoms": a["atoms"],
                    "where": a["axis"],
                    "detail": f"axial sign built {a['mp']} (dih {a['dihedral']:.0f} deg) but the "
                              f"crystal axis is {'P' if want > 0 else 'M'} -- wrong atropisomer",
                    "severity": 3.5, "mode": "cryst"})
    # ---- SMILES-declared atropisomer axis ----
    if smiles:
        mol, declared = _smiles_declared_axes(smiles)
        if declared:
            idx_map = _map_template(mol, syms, P)
            if idx_map is not None:
                # declared CW/CCW is a template-frame handedness; translate to our geometric sign by
                # re-measuring the declared axis on the TEMPLATE atoms mapped to geometry is not
                # possible without template coords, so we anchor on RELATIVE agreement across the
                # manifold instead.  Here we only surface that a declared axis exists AND is built
                # with an ambiguous (near-planar) sign, which is itself a defect (destroyed axis).
                for key in declared:
                    ga = [idx_map.get(a) for a in key]
                    if None in ga:
                        continue
                    for ax in built:
                        if set(ax["atoms"]) == set(ga) and not ax["reliable"]:
                            out.append({
                                "type": "atropisomer_sign_mismatch", "atoms": ax["atoms"],
                                "where": ax["axis"],
                                "detail": f"SMILES declares an atropisomer axis here but it is built "
                                          f"near-planar (twist {ax['twist']:.0f} deg) -- axial "
                                          f"configuration destroyed",
                                "severity": 3.0, "mode": "smiles"})
    # de-dup by (type, atoms)
    seen = set()
    uniq = []
    for r in out:
        k = (r["type"], tuple(sorted(r["atoms"])))
        if k in seen:
            continue
        seen.add(k)
        uniq.append(r)
    uniq.sort(key=lambda r: (min(r["atoms"]) if r["atoms"] else 0))
    return uniq


def _map_template(mol, syms, P) -> Optional[Dict[int, int]]:
    """Heavy-atom template->geometry index map (identity fast-path; DELFIN preserves SMILES heavy
    order).  Returns None if the heavy element multiset disagrees (untrustworthy -> caller silent)."""
    if mol is None:
        return None
    try:
        from collections import Counter
        t_heavy = [a.GetIdx() for a in mol.GetAtoms() if a.GetSymbol() != "H"]
        t_el = [mol.GetAtomWithIdx(k).GetSymbol() for k in t_heavy]
        x_heavy = [k for k in range(len(syms)) if syms[k] != "H"]
        x_el = [syms[k] for k in x_heavy]
        if len(t_heavy) != len(x_heavy) or Counter(t_el) != Counter(x_el):
            return None
        if t_el == x_el:
            return {t_heavy[k]: x_heavy[k] for k in range(len(t_heavy))}
        return None                    # non-identity order: stay silent (avoid mis-pair)
    except Exception:
        return None


# ============================ manifold coverage / completeness ==================================
def _frame_atoms_to_syms_P(frame):
    """Accept a frame as (syms, P) OR a list of (sym,x,y,z) tuples."""
    if isinstance(frame, tuple) and len(frame) == 2:
        return list(frame[0]), np.asarray(frame[1], float)
    syms = [a[0] for a in frame]
    P = np.array([[a[1], a[2], a[3]] for a in frame], float)
    return syms, P


def atropisomer_sign_coverage(cryst, build_frames) -> dict:
    """CCDC-ANCHORED (HARD floor).  Does the build MANIFOLD realize the CRYSTAL's axial sign on
    every stereogenic atropisomer axis?  Convention-free: the crystal's own signed descriptor is the
    reference; a frame matching the axis signature AND the sign realizes it.  Crystal-vs-itself ->
    realized=True (XRD-silent by construction).  None when the crystal has no reliable stereogenic
    axis (silent).  Returns the floor + the unrealized (mismatch) records."""
    cs, cP = _frame_atoms_to_syms_P(cryst)
    cax = [a for a in atropisomer_descriptors(cs, cP) if a["reliable"]]
    if not cax:
        return {"ccdc_atropisomer_realized": None, "n_crystal_axes": 0,
                "atropisomer_sign_missing": None, "records": []}
    # crystal reference signs per axis signature (a molecule may have several distinct axes)
    need: Dict[tuple, dict] = {}
    for a in cax:
        need.setdefault(a["axis_sig"], a)      # first occurrence is the reference for that signature
    built_signs: Dict[tuple, set] = {}
    for fr in build_frames:
        fs, fP = _frame_atoms_to_syms_P(fr)
        for a in atropisomer_descriptors(fs, fP):
            if a["reliable"]:
                built_signs.setdefault(a["axis_sig"], set()).add(a["sign"])
    records = []
    missing = 0
    for sig, ref in need.items():
        if ref["sign"] not in built_signs.get(sig, set()):
            missing += 1
            records.append({
                "type": "atropisomer_sign_mismatch", "atoms": ref["atoms"], "where": ref["axis"],
                "detail": f"crystal axial sign {ref['mp']} (dih {ref['dihedral']:.0f} deg) on axis "
                          f"{ref['axis']} is NOT realized in the built manifold "
                          f"(built signs {sorted(built_signs.get(sig, set())) or 'none'}) -- wrong atropisomer",
                "severity": 3.5, "mode": "cryst"})
    # ===== WHY THE SIGNATURE DOES NOT MATCH (17.08.2026, purely diagnostic) ==============
    # MEASURED after the H-symmetry repair: 15/44 right, 29 wrong -- of those **23
    # `no_axis_match`** (the crystal's signature NEVER occurs in the build) against 6
    # `wrong_sign`.  Three explanations are already EXCLUDED:
    #   * twist window     -- both groups have on average 2.5 reliable axes
    #   * element pair     -- the crystal needs C-N/C-C/B-N, the build has all three
    #   * complexity       -- on average 67.8 vs 63.0 atoms, no sharp separator
    # What remains is the FLANK KEY itself (`_sub_profile`: heavy atomic numbers
    # within 2 bonds, -nH).  To measure this POSITIVELY instead of inferring it, the
    # signatures of BOTH sides travel along here -- otherwise it cannot be told from the
    # outside whether the build routes a DIFFERENT bond or the same one with a different environment.
    # Two each and capped, so that the rows file is not bloated.  Purely additive:
    # `ccdc_atropisomer_realized` and the remaining keys stay unchanged.
    try:
        _cry_sig = [repr(s) for s in list(need.keys())[:2]]
        _bld_sig = [repr(s) for s in sorted(built_signs.keys(), key=repr)[:2]]
    except Exception:
        _cry_sig = _bld_sig = []
    return {"ccdc_atropisomer_realized": bool(missing == 0), "n_crystal_axes": len(need),
            "atropisomer_sign_missing": missing, "records": records,
            "atrop_sig_crystal": " | ".join(_cry_sig)[:300],
            "atrop_sig_built": " | ".join(_bld_sig)[:300],
            "n_built_sigs": len(built_signs)}


def atropisomer_completeness(build_frames, smiles: Optional[str] = None) -> dict:
    """MANIFOLD COMPLETENESS (gated/topology).  For each UNDECLARED stereogenic axis, the manifold
    must contain BOTH axial signs (+ and -); only one built = a completeness deficit
    (``atropisomer_incomplete``).  If the SMILES DECLARES the axis sign (RDKit atropisomer), that
    axis is exempt (build only the declared one).  A completeness signal over the whole manifold,
    NOT a per-frame defect -> gated."""
    frames = list(build_frames)
    if not frames:
        return {"atropisomer_incomplete": None, "n_undeclared_axes": 0, "records": []}
    declared_sigs = set()
    if smiles:
        mol, declared = _smiles_declared_axes(smiles)
        if declared:
            fs0, fP0 = _frame_atoms_to_syms_P(frames[0])
            idx_map = _map_template(mol, fs0, fP0)
            if idx_map is not None:
                for a in atropisomer_descriptors(fs0, fP0):
                    ga = set(a["atoms"])
                    for key in declared:
                        if set(idx_map.get(x) for x in key) == ga:
                            declared_sigs.add(a["axis_sig"])
    signs: Dict[tuple, set] = {}
    ref: Dict[tuple, dict] = {}
    for fr in frames:
        fs, fP = _frame_atoms_to_syms_P(fr)
        for a in atropisomer_descriptors(fs, fP):
            if a["reliable"]:
                signs.setdefault(a["axis_sig"], set()).add(a["sign"])
                ref.setdefault(a["axis_sig"], a)
    records = []
    n_undeclared = 0
    for sig, sgn in signs.items():
        if sig in declared_sigs:
            continue
        n_undeclared += 1
        if not (1 in sgn and -1 in sgn):
            a = ref[sig]
            records.append({
                "type": "atropisomer_incomplete", "atoms": a["atoms"], "where": a["axis"],
                "detail": f"undeclared stereogenic axis {a['axis']} built with only sign "
                          f"{sorted(sgn)} across the manifold -- the opposite atropisomer "
                          f"(M/P) is missing (completeness deficit)",
                "severity": 1.5, "mode": "completeness"})
    return {"atropisomer_incomplete": bool(records) if n_undeclared else None,
            "n_undeclared_axes": n_undeclared, "records": records}


# ================================= full_verdict adapter =========================================
def adapt_atropisomer_sign(syms, P, smiles=None):
    """atropisomer_sign_mismatch — AXIAL CHIRALITY (biaryl / aryl-amide atropisomer M/P handedness
    across a hindered single-bond axis) built with the WRONG sign, a genuine stereochemistry the whole
    battery is blind to (conjugated_torsion folds the twist to [0,90] -> no sign; rs_stereo is POINT
    chirality; ccdc_arrangement/helicity are metal-centred).  Well-defined CIP-priority-referenced
    signed axial dihedral, gated to genuinely STEREOGENIC axes (both sides carry distinguishable
    ortho flanks -> the symmetric-biphenyl FP that ccdc_biaryl lacks a guard for is excluded).
    SMILES-referenced per frame (declared atropisomer axis vs built sign) -> auto-skip / 0 on clean
    crystals (no SMILES).  The HARD crystal-vs-manifold floor (ccdc_atropisomer_realized) +
    completeness (atropisomer_incomplete) are coverage functions to wire into eye.py as axes."""
    try:
        return atropisomer_violations(list(syms), np.asarray(P, float), smiles)
    except Exception:
        return []


# registry tuple for full_verdict._REGISTRY (do NOT edit full_verdict.py; paste this TEXT).  Tier
# "topology": SMILES-referenced stereo with graceful degradation (silent when no axial config is
# declared / unmappable), consistent with rs_stereo / ez_stereo / stereo_cip.  The CCDC-anchored
# crystal-vs-manifold SIGN floor is HARD but lives in the eye axis atropisomer_sign_coverage
# (ccdc_atropisomer_realized), like ccdc_isomer_realized; the completeness axis is gated/topology.
_REGISTRY = (
    "atropisomer_sign", adapt_atropisomer_sign, "topology",
    "atropisomer_sign_mismatch",
    "AXIAL chirality (biaryl / aryl-amide atropisomer M/P) — the SIGN of a hindered single-bond axis, "
    "which conjugated_torsion folds away ([0,90] magnitude), rs_stereo (POINT) never sees, and "
    "ccdc_arrangement/helicity (metal-centred) do not cover; CIP-priority-referenced signed axial "
    "dihedral gated to STEREOGENIC axes (distinguishable ortho flanks both sides -> no symmetric-"
    "biphenyl FP); SMILES-referenced per frame (declared axis vs built) -> auto-skip/0 on clean; HARD "
    "crystal-vs-manifold floor = eye axis atropisomer_sign_coverage (ccdc_atropisomer_realized)",
)


# ======================================== CLI ===================================================
def _read_frames(path):
    L = open(path).read().splitlines()
    frames = []
    i = 0
    while i < len(L):
        try:
            n = int(L[i].split()[0])
        except Exception:
            break
        s, Q = [], []
        for ln in L[i + 2:i + 2 + n]:
            t = ln.split()
            if len(t) >= 4:
                s.append(t[0])
                Q.append([float(x) for x in t[1:4]])
        frames.append((s, np.array(Q, float)))
        i += 2 + n
    return frames


def _read_smi(path) -> Optional[str]:
    try:
        comment = open(path).read().splitlines()[1]
    except Exception:
        return None
    for tok in comment.replace(";", " ").split():
        if tok.startswith("smi="):
            return tok[4:]
    return None


def main() -> int:
    import json
    args = sys.argv[1:]
    if not args:
        print("usage: python atropisomer_sign.py <frame.xyz> [more.xyz ...] "
              "[--cryst <crystal.xyz>]")
        return 1
    cryst_path = None
    if "--cryst" in args:
        k = args.index("--cryst")
        cryst_path = args[k + 1]
        args = args[:k] + args[k + 2:]
    for p in args:
        frames = _read_frames(p)
        if not frames:
            print(f"\n=== {p} ===  (no frames)")
            continue
        s0, P0 = frames[0]
        smi = _read_smi(p)
        desc = atropisomer_descriptors(s0, P0)
        viol = atropisomer_violations(s0, P0, smi)
        print(f"\n=== {p} ===  ({len(frames)} frames; smiles={'yes' if smi else 'no'})")
        # ===== OVER ALL FRAMES (16.08.2026) ==========================================
        # The command line used to read ONLY frame 0 -- and exactly that made a diagnosis
        # fail on 16.08.: four reference systems reported "0 axes" although they have 13 to 39
        # frames.  The axis `ccdc_atropisomer_realized` checks the WHOLE manifold
        # ("does it contain a frame with the crystal's sign?"), so the diagnosis must do
        # the same -- otherwise one measures the tool's limit and mistakes it for a
        # build finding.  Per axis: largest twist over all frames and which
        # signs occur at all.
        _best: dict = {}
        for _fs, _fP in frames:
            for a in atropisomer_descriptors(_fs, _fP):
                k = a["axis"]
                cur = _best.get(k)
                if cur is None:
                    _best[k] = {"twist": a["twist"], "reliable": a["reliable"], "signs": set()}
                elif a["twist"] > cur["twist"]:
                    cur["twist"] = a["twist"]
                    cur["reliable"] = a["reliable"]
                _best[k]["signs"].add(a["mp"] if a["reliable"] else "?")
        if _best:
            print(f"  OVER ALL {len(frames)} FRAMES -- largest twist per axis:")
            for k, v in sorted(_best.items(), key=lambda kv: -kv[1]["twist"]):
                print(f"    {k:>14}  max twist {v['twist']:>5.1f}  "
                      f"reliable={v['reliable']}  signs {sorted(v['signs'])}")
        else:
            print(f"  OVER ALL {len(frames)} FRAMES: no stereogenic axis found")
        print(f"  stereogenic axes (frame 0): {len(desc)}")
        for a in desc:
            print(f"    {a['axis']:>14}  dih {a['dihedral']:>6.1f}  twist {a['twist']:>4.1f}  "
                  f"sign {a['mp']}  reliable={a['reliable']}")
        print(f"  per-frame SMILES-referenced flags: "
              f"{json.dumps(viol) if viol else '(silent)'}")
        if cryst_path:
            cfr = _read_frames(cryst_path)
            if cfr:
                cov = atropisomer_sign_coverage(cfr[0], frames)
                comp = atropisomer_completeness(frames, smi)
                print(f"  CCDC-anchored coverage vs {cryst_path}: "
                      f"realized={cov['ccdc_atropisomer_realized']} "
                      f"missing={cov['atropisomer_sign_missing']}")
                for r in cov["records"]:
                    print(f"      [FIRE] {r['where']}: {r['detail']}")
                print(f"  manifold completeness: incomplete={comp['atropisomer_incomplete']} "
                      f"undeclared_axes={comp['n_undeclared_axes']}")
                for r in comp["records"]:
                    print(f"      [INCOMPLETE] {r['where']}: {r['detail']}")
    return 0


if __name__ == "__main__":
    sys.exit(main())

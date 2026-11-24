#!/usr/bin/env python3
"""_stereo_ref.py — robust SMILES<->geometry STEREO reference layer (license-clean, RDKit).

Shared machinery for the two SMILES-referenced stereo detectors
``ez_stereo.py`` (E/Z double-bond swap) and ``rs_stereo.py`` (R/S inversion).

WHY THIS EXISTS.  The wired ``stereo_cip`` (``stereo_consistency.py``) is FRAGILE
on the organometallic mols DELFIN builds:

  * it parses the SMILES with the DEFAULT RDKit sanitiser, which returns ``None``
    for the ubiquitous "Explicit valence for atom X is greater than permitted"
    organometallic SMILES -> the whole check silently becomes UNDECIDABLE and any
    declared @ / E-Z tag riding on that molecule is never verified; and
  * it maps XYZ atoms onto the SMILES template by a per-element greedy order that
    can silently MIS-PAIR atoms (wrong stereo perception) with no guard.

This layer hardens both, and — crucially — every failure mode degrades to
``None`` / undecidable (SILENT) rather than to a speculative flag:

  defensive_mol(smiles)
      sanitize=False  ->  a PARTIAL SanitizeMol (aromaticity / conjugation /
      hybridisation / rings, but NOT the valence & kekulisation checks that
      organometallic SMILES violate)  ->  UpdatePropertyCache(strict=False)  ->
      AssignStereochemistry.  Builds the SMILES the default parser rejects while
      KEEPING the declared @ / directional-bond stereo.

  map_template_to_geometry(tmpl, syms, P)
      template-atom-idx -> xyz-atom-idx (heavy atoms).  Tries INDEX-IDENTITY
      first (DELFIN builds preserve the SMILES heavy-atom order 1:1 — verified on
      the built pool), falls back to per-element greedy, and GATES every
      candidate on a bond-consistency score (fraction of ORGANIC template bonds
      whose mapped distance is a plausible covalent bond).  Below floor -> None
      (untrustworthy map -> caller stays silent).

License-clean: RDKit + numpy + DELFIN's own covalent table only.
"""
from __future__ import annotations

import sys
from collections import Counter, defaultdict
from typing import Dict, Optional, Tuple

import numpy as np

import delfin.manta._bond_decollapse as bd  # _is_metal, _ideal_bond, _COV

try:
    from rdkit import Chem
    from rdkit import RDLogger
    from rdkit.Geometry import Point3D
    RDLogger.DisableLog("rdApp.*")
    _HAVE_RDKIT = True
except Exception:                                   # pragma: no cover
    _HAVE_RDKIT = False

# bond-consistency: a mapped organic template bond counts as "reproduced" when
# its geometric length sits in a plausible covalent band around Sum(cov radii).
_BOND_LO = 0.55       # * ideal  (collapsed below this)
_BOND_HI = 1.45       # * ideal  (broken above this; covers double/aromatic short + margin)
_MAP_QUALITY_FLOOR = 0.75   # >= this fraction of organic bonds reproduced -> trust the map


def have_rdkit() -> bool:
    return _HAVE_RDKIT


def is_metal(sym: str) -> bool:
    return bd._is_metal(sym)


# ----------------------------------------------------------------------------
# defensive organometallic SMILES build (keeps declared stereo)
# ----------------------------------------------------------------------------
def defensive_mol(smiles: str):
    """Build an RDKit mol from a possibly-organometallic SMILES WITHOUT letting a
    valence/kekulisation rejection throw away the declared stereo.  Returns the
    mol, or None if the SMILES cannot be parsed at all."""
    if not _HAVE_RDKIT or not smiles:
        return None
    m = Chem.MolFromSmiles(smiles, sanitize=False)
    if m is None:
        return None
    # partial sanitise: everything EXCEPT the valence-model & kekulisation checks
    # that organometallic dative/hypervalent SMILES legitimately violate.
    flags = (
        Chem.SanitizeFlags.SANITIZE_FINDRADICALS
        | Chem.SanitizeFlags.SANITIZE_SETAROMATICITY
        | Chem.SanitizeFlags.SANITIZE_SETCONJUGATION
        | Chem.SanitizeFlags.SANITIZE_SETHYBRIDIZATION
        | Chem.SanitizeFlags.SANITIZE_SYMMRINGS
        | Chem.SanitizeFlags.SANITIZE_CLEANUPCHIRALITY
    )
    try:
        Chem.SanitizeMol(m, flags, catchErrors=True)
    except Exception:
        pass
    try:
        m.UpdatePropertyCache(strict=False)
    except Exception:
        pass
    # (re)perceive stereo from the parsed SMILES markers
    try:
        Chem.AssignStereochemistry(m, cleanIt=True, force=True)
    except Exception:
        pass
    try:
        Chem.DetectBondStereochemistry(m)
        Chem.AssignStereochemistry(m, cleanIt=True, force=True)
    except Exception:
        pass
    return m


# ----------------------------------------------------------------------------
# robust heavy-atom mapping (template <-> geometry) with a bond-consistency gate
# ----------------------------------------------------------------------------
def _template_heavy(tmpl):
    return [a.GetIdx() for a in tmpl.GetAtoms() if a.GetSymbol() != "H"]


def _bond_consistency(tmpl, idx_map: Dict[int, int], P) -> float:
    """Fraction of ORGANIC (non-metal, both-heavy) template bonds whose mapped
    geometric length is a plausible covalent bond.  1.0 when there are none to
    judge (identity is then trusted on the element-sequence match alone)."""
    good = tot = 0
    for b in tmpl.GetBonds():
        a1 = b.GetBeginAtom()
        a2 = b.GetEndAtom()
        s1, s2 = a1.GetSymbol(), a2.GetSymbol()
        if s1 == "H" or s2 == "H" or bd._is_metal(s1) or bd._is_metal(s2):
            continue
        i, j = a1.GetIdx(), a2.GetIdx()
        if i not in idx_map or j not in idx_map:
            continue
        d = float(np.linalg.norm(P[idx_map[i]] - P[idx_map[j]]))
        ideal = bd._ideal_bond(s1, s2)
        tot += 1
        if _BOND_LO * ideal < d < _BOND_HI * ideal:
            good += 1
    return 1.0 if tot == 0 else good / tot


def map_template_to_geometry(tmpl, syms, P,
                             quality_floor: float = _MAP_QUALITY_FLOOR
                             ) -> Tuple[Optional[Dict[int, int]], object]:
    """Return (idx_map, info) mapping template-atom-idx -> xyz-atom-idx over heavy
    atoms, or (None, reason) if no trustworthy map exists.

    Strategy: identity (element-sequence equal) first, then per-element greedy;
    each candidate is scored by _bond_consistency and the best >= floor wins."""
    P = np.asarray(P, dtype=float)
    t_heavy = _template_heavy(tmpl)
    t_el = [tmpl.GetAtomWithIdx(i).GetSymbol() for i in t_heavy]
    x_heavy = [i for i in range(len(syms)) if syms[i] != "H"]
    x_el = [syms[i] for i in x_heavy]

    if len(t_heavy) != len(x_heavy):
        return None, "heavy_count_mismatch"
    if Counter(t_el) != Counter(x_el):
        return None, "element_multiset_mismatch"

    candidates = []
    # 1. index identity (DELFIN builds preserve SMILES heavy order 1:1)
    if t_el == x_el:
        idmap = {t_heavy[k]: x_heavy[k] for k in range(len(t_heavy))}
        candidates.append(("identity", idmap))
    # 2. per-element greedy (template order <-> xyz order, per element)
    t_by = defaultdict(list)
    for ti, el in zip(t_heavy, t_el):
        t_by[el].append(ti)
    x_by = defaultdict(list)
    for xi, el in zip(x_heavy, x_el):
        x_by[el].append(xi)
    greedy = {}
    for el, tis in t_by.items():
        for ti, xi in zip(tis, x_by[el]):
            greedy[ti] = xi
    candidates.append(("greedy", greedy))

    best = None
    for tag, idmap in candidates:
        q = _bond_consistency(tmpl, idmap, P)
        if best is None or q > best[2]:
            best = (tag, idmap, q)
        if q >= 0.999:          # perfect -> take it immediately (identity fast-path)
            break
    if best is None:
        return None, "no_candidate"
    tag, idmap, q = best
    if q < quality_floor:
        return None, {"reason": "low_map_quality", "quality": round(q, 3), "how": tag}
    return idmap, {"how": tag, "quality": round(q, 3)}


def inject_conformer(tmpl, idx_map: Dict[int, int], P):
    """Return a copy of ``tmpl`` carrying a conformer whose atom positions come
    from ``P`` via ``idx_map`` (heavy atoms).  Returns None if any heavy template
    atom is unmapped (e.g. explicit-H template atoms we cannot place)."""
    P = np.asarray(P, dtype=float)
    rw = Chem.RWMol(tmpl)
    conf = Chem.Conformer(rw.GetNumAtoms())
    for atom in rw.GetAtoms():
        ai = atom.GetIdx()
        if atom.GetSymbol() == "H":
            # explicit-H template atom with no coordinate -> cannot build safely
            if ai not in idx_map:
                return None
        if ai not in idx_map:
            return None
        p = P[idx_map[ai]]
        conf.SetAtomPosition(ai, Point3D(float(p[0]), float(p[1]), float(p[2])))
    rw.AddConformer(conf, assignId=True)
    return rw.GetMol()

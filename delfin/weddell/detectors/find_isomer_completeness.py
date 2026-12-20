#!/usr/bin/env python3
"""find_isomer_completeness.py — WEDDELL group-theoretic (SECOND) axis.

The geometric axis (whole_system_anomaly + full_verdict) asks "is THIS structure
physically real?".  This axis asks the orthogonal question DELFIN exists to answer
and DFT/xTB cannot: "are ALL the coordination isomers there?" (the user's
standing question).  It fuses two license-clean pieces:

  * MolBar  (molbar_helper.barcode) — a configuration-sensitive, conformer-INVARIANT
    identifier.  Deduping a manifold's frames by MolBar barcode gives the number of
    DISTINCT coordination isomers DELFIN actually BUILT (conformers collapse to one).
  * Polya / Cauchy-Frobenius (_polya_theory) — the THEORETICAL number of distinct
    isomers for the coordination number + donor multiset + chelate (cis) constraint,
    from pure group theory over DELFIN's idealised polyhedra.

The gap  N_theory - n_built_distinct  is the completeness deficit: how many expected
coordination isomers the manifold is missing.

Everything is import-path-free: `delfin` (via _polya_theory) and `molbar` are taken
from the caller's environment; every heavy import is lazy + guarded so a missing
dependency degrades to a graceful fallback instead of crashing the eye.

CALIBRATION / SILENCE CONTRACT
------------------------------
A single crystal is ONE isomer, not a manifold — the completeness gate NEVER fires on
a single-frame input (verdict `single-structure`, gap suppressed).  The INCOMPLETE
verdict is emitted only for a genuine manifold (n_frames > 1) with a reliable
theoretical count and n_built_distinct < N_theory.
"""
from __future__ import annotations

import os
import sys
from typing import Dict, List, Optional, Sequence, Tuple

_DET = os.path.dirname(os.path.abspath(__file__))

import warnings  # noqa: E402

warnings.filterwarnings("ignore")


# ---------------------------------------------------------------------------
# manifold dedup -> distinct isomers actually BUILT
# ---------------------------------------------------------------------------
def distinct_built(frames: Sequence[Tuple[List[str], "object"]],
                   max_frames: int = 60) -> Dict:
    """Number of DISTINCT coordination isomers in a manifold.

    Primary: MolBar barcode dedup (configuration-sensitive, conformer-invariant).
    Fallback (molbar unavailable / all-None): heavy-atom Kabsch clustering from
    find_isomer_dedup (conformer-level; an UPPER bound on isomer count, flagged as
    such via `method`).
    """
    frames = list(frames)[:max_frames]
    n_frames = len(frames)
    # --- primary: MolBar -------------------------------------------------
    try:
        from delfin.weddell.detectors import molbar_helper as MB
        n_distinct, barcodes = MB.distinct_barcodes(frames)
        n_ok = sum(1 for b in barcodes if b is not None)
        if n_ok > 0:
            return {"n_frames": n_frames, "n_built_distinct": n_distinct,
                    "method": "molbar", "n_barcoded": n_ok,
                    "barcodes": barcodes}
    except Exception:
        pass
    # --- fallback: Kabsch conformer clustering ---------------------------
    try:
        import numpy as np
        from delfin.weddell.detectors.find_isomer_dedup import kabsch_rmsd, _cluster, DUP_RMSD_THR_A

        def _heavy(syms, P):
            idx = [i for i in range(len(syms)) if syms[i] not in ("H", "D")]
            return tuple(syms[i] for i in idx), np.asarray([P[i] for i in idx], float)

        heavy = [_heavy(s, P) for s, P in frames]
        dup = []
        for i in range(n_frames):
            for j in range(i + 1, n_frames):
                ei, ci = heavy[i]; ej, cj = heavy[j]
                if ei != ej or ci.shape != cj.shape or ci.size == 0:
                    continue
                if kabsch_rmsd(ci, cj) <= DUP_RMSD_THR_A:
                    dup.append((i, j))
        n_distinct = len(_cluster(n_frames, dup))
        return {"n_frames": n_frames, "n_built_distinct": n_distinct,
                "method": "kabsch_fallback", "n_barcoded": 0, "barcodes": []}
    except Exception:
        return {"n_frames": n_frames, "n_built_distinct": n_frames,
                "method": "none", "n_barcoded": 0, "barcodes": []}


# ---------------------------------------------------------------------------
# SMILES -> coordination spec (CN, donor multiset, chelate cis-pairs)
# ---------------------------------------------------------------------------
def _is_metal(sym: str) -> bool:
    try:
        import delfin.manta._bond_decollapse as bd
        return bool(bd._is_metal(sym))
    except Exception:
        # minimal fallback metal set (never reached when delfin is on path)
        return sym in {"Sc", "Ti", "V", "Cr", "Mn", "Fe", "Co", "Ni", "Cu", "Zn",
                       "Y", "Zr", "Nb", "Mo", "Tc", "Ru", "Rh", "Pd", "Ag", "Cd",
                       "Hf", "Ta", "W", "Re", "Os", "Ir", "Pt", "Au", "Hg",
                       "La", "Ce", "Pr", "Nd", "Sm", "Eu", "Gd", "Tb", "Dy", "Ho",
                       "Er", "Tm", "Yb", "Lu", "Th", "U"}


def _metal_donors(mol, mi) -> List[int]:
    """Heavy (non-H) non-metal neighbours of metal atom ``mi`` — its donor set.
    Identical to the historical inner ``_donors`` closure."""
    return [n.GetIdx() for n in mol.GetAtomWithIdx(mi).GetNeighbors()
            if n.GetAtomicNum() > 1 and not _is_metal(n.GetSymbol())]


def _spec_for_metal(mol, metal_idx: int, metal_set) -> Optional[Dict]:
    """Coordination spec for ONE metal centre.

    Returns {metal, cn, donor_labels, chelate_pairs (list of frozenset[int])} or
    None when the centre carries < 2 donors.  chelate_pairs are donor list-index
    pairs that must stay cis: two donors chelate iff they lie in the SAME ligand
    (same connected component after deleting ALL metal atoms).  For the richest
    centre this body is byte-identical to the historical single-metal parser.

    SHARED / BRIDGING donors: a donor bonded to two metals is a neighbour of BOTH,
    so it appears in BOTH centres' donor sets (attributed to each).  This is the
    conservative, SAFE over-count direction (see :func:`theoretical_count`); we do
    NOT divide it out."""
    donor_idx = _metal_donors(mol, metal_idx)
    if len(donor_idx) < 2:
        return None
    donor_labels = [mol.GetAtomWithIdx(i).GetSymbol() for i in donor_idx]

    # connected-component id per donor after removing metals (chelate grouping)
    comp = {}
    seen = set()
    cid = 0
    for start in donor_idx:
        if start in seen:
            continue
        stack = [start]; seen.add(start)
        while stack:
            a = stack.pop()
            comp[a] = cid
            for nb in mol.GetAtomWithIdx(a).GetNeighbors():
                j = nb.GetIdx()
                if j in metal_set or j in seen:
                    continue
                seen.add(j); stack.append(j)
        cid += 1
    listidx = {ai: li for li, ai in enumerate(donor_idx)}
    from collections import defaultdict
    groups = defaultdict(list)
    for ai in donor_idx:
        groups[comp.get(ai)].append(listidx[ai])
    chelate_pairs = []
    for members in groups.values():
        if len(members) >= 2:
            for a in range(len(members)):
                for b in range(a + 1, len(members)):
                    chelate_pairs.append(frozenset((members[a], members[b])))
    return {"metal": mol.GetAtomWithIdx(metal_idx).GetSymbol(),
            "cn": len(donor_idx), "donor_labels": donor_labels,
            "chelate_pairs": chelate_pairs}


def coord_specs_from_smiles(smiles: str) -> Optional[Dict]:
    """Parse SMILES -> coordination specs for ALL metal centres (multi-metal).

    Returns ``{"specs": [spec, ...], "n_metals": int}`` where ``specs`` is ordered
    RICHEST-centre-FIRST (most donors first; ties broken by ascending atom index —
    exactly the centre the historical ``max(..., key=len(donors))`` selected) and
    each ``spec`` is the per-centre dict from :func:`_spec_for_metal`.  ``n_metals``
    is the TOTAL number of metal atoms (whether or not each is a scorable centre).
    Returns None when there is no metal, or no centre carries >= 2 donors.

    ``specs[0]`` is the PRIMARY (richest) centre and is byte-identical to the value
    the old single-metal parser returned."""
    try:
        from rdkit import Chem
    except Exception:
        return None
    mol = Chem.MolFromSmiles(smiles, sanitize=False)
    if mol is None:
        return None
    metals = [a.GetIdx() for a in mol.GetAtoms() if _is_metal(a.GetSymbol())]
    if not metals:
        return None
    metal_set = set(metals)
    # Richest-first, ties by ascending atom index == old max() primary choice.
    ordered = sorted(metals, key=lambda mi: (-len(_metal_donors(mol, mi)), mi))
    specs: List[Dict] = []
    for mi in ordered:
        spec = _spec_for_metal(mol, mi, metal_set)
        if spec is not None:
            specs.append(spec)
    if not specs:
        return None
    return {"specs": specs, "n_metals": len(metals)}


def coord_spec_from_smiles(smiles: str) -> Optional[Dict]:
    """Primary (richest) metal coordination spec.

    Back-compat convenience wrapper: byte-identical to the historical single-metal
    parser (returns the richest centre's spec, or None).  The multi-metal product
    lives in :func:`coord_specs_from_smiles` / :func:`theoretical_count`."""
    parsed = coord_specs_from_smiles(smiles)
    if not parsed or not parsed["specs"]:
        return None
    return parsed["specs"][0]


def theoretical_count(smiles: str, achiral: bool = True) -> Optional[Dict]:
    """Theoretical distinct-isomer count for a SMILES via _polya_theory (group
    theory over DELFIN's idealised polyhedra for the CN).  None when no metal /
    unsupported CN / delfin unavailable.

    MULTI-METAL (2026-07-15).  The distinct-isomer count of a POLY-nuclear complex
    is, to FIRST ORDER, the PRODUCT of the per-centre counts — each metal's
    coordination sphere arranges independently, so the whole-complex count
    factorises over centres:

        n_theory = Π_metals count_combined(centre CN + donor multiset + chelate)

    Scoring only the richest centre under-counted multi-metal theory and reported a
    FALSE "complete" (e.g. an Ir-dimer whose true isomer space is ~n_centre^2 was
    scored as one centre's ~n_centre).  This is the SAME first-order convention the
    sibling ``find_polya_completeness.compute_completeness_for_record`` uses.

    OVER-COUNT CAVEAT (accepted + documented): the raw product does NOT quotient
    out metal-EXCHANGE symmetry when two centres are identical (same element, donor
    multiset, chelation) — for a homodimer the exact group is the wreath product,
    not the direct product, so the product over-counts (≈2× for a symmetric dimer,
    ≈k! for k identical centres).  Likewise a BRIDGING donor is attributed to BOTH
    centres (:func:`_spec_for_metal`).  Both are the SAFE direction: they can only
    INFLATE n_theory, i.e. convert a false "complete" into a measured DEFICIT and
    hand the builder a target — they NEVER mask a real deficit.  An exact treatment
    would quotient by the centre-permutation group; deferred.

    MONO-METAL GUARD: with one centre the product is a single term, so ``n_theory``
    and every descriptive key are BYTE-IDENTICAL to the previous richest-centre
    scoring — the primary centre is computed by the identical code path below,
    including its ``n_theory=None`` early-returns for an unsupported CN / polya
    error."""
    parsed = coord_specs_from_smiles(smiles)
    if parsed is None:
        return None
    try:
        from delfin.weddell.detectors import _polya_theory as PT
    except Exception:
        return None
    specs = parsed["specs"]
    n_metals = parsed["n_metals"]
    spec = specs[0]                       # PRIMARY (richest) centre — unchanged

    # ── PRIMARY centre: computed EXACTLY as before (byte-identical) ──────────
    cn = spec["cn"]
    geoms = PT.default_geoms_for_cn(cn)
    if not geoms:
        return {"cn": cn, "metal": spec["metal"], "donor_labels": spec["donor_labels"],
                "n_theory": None, "per_geom": {}, "geoms": [],
                "note": f"CN{cn} outside supported polyhedron registry (2..12)"}
    try:
        n_theory, per_geom = PT.count_combined(spec["donor_labels"], geoms,
                                               spec["chelate_pairs"], achiral=achiral)
    except Exception as e:
        return {"cn": cn, "metal": spec["metal"], "donor_labels": spec["donor_labels"],
                "n_theory": None, "per_geom": {}, "geoms": geoms,
                "note": f"polya error: {type(e).__name__}"}

    # ── MULTI-METAL: multiply the remaining centres into n_theory ────────────
    # (empty for mono-metal → product is the single primary term → byte-identical).
    # An unsupported-CN or erroring secondary centre contributes factor 1 (skip);
    # this is a mild UNDER-count of the secondary, still the honest direction (the
    # eye never claims completeness on a centre it could not enumerate).
    per_metal_theory: List[int] = [n_theory]
    for other in specs[1:]:
        geoms_i = PT.default_geoms_for_cn(other["cn"])
        if not geoms_i:
            continue
        try:
            n_i, _ = PT.count_combined(other["donor_labels"], geoms_i,
                                       other["chelate_pairs"], achiral=achiral)
        except Exception:
            continue
        if n_i <= 0:
            continue
        per_metal_theory.append(n_i)
        n_theory *= n_i

    return {"cn": cn, "metal": spec["metal"],
            "donor_multiset": "".join(sorted(spec["donor_labels"])),
            "donor_labels": spec["donor_labels"],
            "n_chelate_pairs": len(spec["chelate_pairs"]),
            "geoms": geoms, "per_geom": per_geom, "n_theory": n_theory,
            "achiral": achiral,
            # ── MULTI-METAL additive keys (2026-07-15) ──────────────────────
            # n_theory is the PRODUCT over centres; ``per_geom`` / geoms describe
            # the PRIMARY centre only.  n_theory_first_metal preserves the OLD
            # single-centre value (== n_theory for a mono-metal record).
            "n_metals": n_metals,
            "n_theory_per_metal": per_metal_theory,
            "n_theory_first_metal": per_metal_theory[0],
            "multi_metal": n_metals > 1}


# ---------------------------------------------------------------------------
# the fused verdict
# ---------------------------------------------------------------------------
def completeness(frames: Sequence[Tuple[List[str], "object"]],
                 smiles: Optional[str] = None,
                 achiral: bool = True) -> Dict:
    """Group-theoretic completeness verdict for a manifold.

    Returns {n_frames, n_built_distinct, dedup_method, n_theory, per_geom, gap,
    verdict, ...}.  A SINGLE-frame input (crystal) is never flagged incomplete."""
    built = distinct_built(frames)
    n_frames = built["n_frames"]
    out = {
        "n_frames": n_frames,
        "n_built_distinct": built["n_built_distinct"],
        "dedup_method": built["method"],
        "n_barcoded_frames": built.get("n_barcoded", 0),
        "n_theory": None,
        "gap": None,
        "verdict": None,
    }
    # duplicate-frame padding surfaced by MolBar (isomers over-counted as frames)
    if built["method"] == "molbar" and n_frames > 0:
        out["n_duplicate_frames_molbar"] = n_frames - built["n_built_distinct"]

    theo = theoretical_count(smiles, achiral=achiral) if smiles else None
    if theo is not None:
        out["metal"] = theo.get("metal")
        out["cn"] = theo.get("cn")
        out["donor_multiset"] = theo.get("donor_multiset")
        out["n_chelate_pairs"] = theo.get("n_chelate_pairs")
        out["geoms_considered"] = theo.get("geoms")
        out["n_theory_per_geom"] = theo.get("per_geom")
        out["n_theory"] = theo.get("n_theory")
        # MULTI-METAL additive keys (2026-07-15) — expose the product / per-centre
        # breakdown to the eye.  None-safe: the unsupported-CN / polya-error theory
        # dicts omit these, so mono-metal completeness stays byte-identical in
        # n_theory while multi-metal now surfaces the true (larger) product.
        out["n_metals"] = theo.get("n_metals")
        out["n_theory_per_metal"] = theo.get("n_theory_per_metal")
        out["multi_metal"] = theo.get("multi_metal")
        if theo.get("note"):
            out["theory_note"] = theo["note"]

    if n_frames <= 1:
        # a single crystal / single build is ONE isomer -> completeness N/A, no flag
        out["verdict"] = "single-structure"
        return out

    nt = out["n_theory"]
    if nt is None:
        out["verdict"] = "no-theory"      # no SMILES / unsupported CN -> descriptive only
        return out
    gap = max(0, nt - out["n_built_distinct"])
    out["gap"] = gap
    out["verdict"] = "INCOMPLETE-MANIFOLD" if gap > 0 else "complete"
    if out["n_built_distinct"] > nt:
        # built MORE distinct configs than the point-group predicts: usually
        # conformers MolBar could not collapse, or an extra polyhedron -> informational
        out["over_built"] = out["n_built_distinct"] - nt
    return out


if __name__ == "__main__":
    import json
    import numpy as np

    def _read_all(path):
        L = open(path).read().splitlines(); i = 0; fr = []
        while i < len(L):
            try:
                n = int(L[i].split()[0])
            except Exception:
                break
            s = []; P = []
            for ln in L[i + 2:i + 2 + n]:
                t = ln.split()
                if len(t) >= 4:
                    s.append(t[0]); P.append([float(x) for x in t[1:4]])
            fr.append((s, np.array(P, float))); i += 2 + n
        return fr

    xyz = sys.argv[1]
    smi = sys.argv[2] if len(sys.argv) > 2 else None
    print(json.dumps(completeness(_read_all(xyz), smi), indent=2))

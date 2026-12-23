#!/usr/bin/env python3
"""rs_stereo.py — R/S STEREOCENTRE INVERSION (tetrahedral, NON-collapsed).

GAP this closes.  ``metric_stereo`` flags only the DESTROYED stereocentre
(``flat_stereocenter``: signed volume ~0).  An INVERTED-but-perfectly-tetrahedral
centre has the SAME |signed volume|, only the opposite SIGN — it is a different
molecule that passes every distance / clash / flatness detector.  Detecting it
needs a reference handedness.

  * SMILES-REFERENCED (the flag).  The SMILES-declared R/S at every ORGANIC
    stereocentre is compared to the CIP R/S read back from the built 3D geometry
    (RDKit ``AssignStereochemistryFrom3D`` on a defensively-built, robustly-mapped
    template — see ``_stereo_ref``).  A disagreement -> ``rs_inverted``.  Verified:
    heavy-atom-only From3D recovers R/S for centres carrying one implicit H
    (DACH / DPEN / prolinate / alanine).  Robust to organometallics: the defensive
    build recovers the ligand @-centres the DEFAULT parser drops on "explicit
    valence too great", and metals are excluded from the comparison.  Silent when
    the SMILES declares no centre (crystallographic pool SMILES) or cannot be
    mapped -> silent on clean crystals (which carry no SMILES at all).

  * REFERENCE-FREE.  ``chirality_descriptors`` reports the signed tetrahedral
    volume of every 4-coordinate sp3 centre (index-ordered neighbours -> a sign
    that is consistent across a molecule's atom indexing), as DATA for a future
    enumerated-stereoisomer axis to compare against.  Unlike metric_stereo this
    includes centres with an implicit-H (4th) neighbour (the common CH centre).

Public API:
    chirality_descriptors(syms, P) -> list[dict]               # ref-free DATA
    rs_violations(syms, P, smiles=None) -> list[dict]          # flags
CLI:  python rs_stereo.py <frame.xyz | dir>   (reads optional `smi=...` header)

License-clean: RDKit + numpy + DELFIN covalent table.  Deterministic.
"""
from __future__ import annotations

import os
import sys
from typing import List, Optional

import numpy as np

import delfin.manta._bond_decollapse as bd
from delfin.weddell.detectors import _stereo_ref as sref

# elements that can be genuine sp3 tetrahedral stereocentres (4 sigma bonds)
STEREOCENTER_ELEMENTS = {"C", "N", "Si", "P", "Ge", "Sn", "S", "B", "As"}
FLAT_TOL = 0.12                  # |signed_vol_norm| below -> flat/destroyed (data tag)


# ---- geometry helpers ------------------------------------------------------
def _all_adj(syms, P, bonds):
    adj = [[] for _ in range(len(syms))]
    for i, j in bonds:
        adj[i].append(j)
        adj[j].append(i)
    return adj


def _signed_vol_norm(c, neigh, P) -> float:
    """Normalised signed tetrahedral volume of 4 neighbour directions about c
    (scale-free; sign = handedness, |v|~0 = coplanar)."""
    v = []
    for k in neigh:
        d = P[k] - P[c]
        nrm = np.linalg.norm(d)
        if nrm < 1e-6:
            return 0.0
        v.append(d / nrm)
    a, b, cc, dd = v
    return float(np.dot(np.cross(b - a, cc - a), dd - a) / 6.0)


# ---- reference-free descriptors -------------------------------------------
def chirality_descriptors(syms, P) -> List[dict]:
    """Signed chirality volume of every 4-coordinate sp3 non-metal centre
    (index-ordered neighbours).  DATA for an enumerated-isomer comparison."""
    P = np.asarray(P, dtype=float)
    bonds = bd._geometric_bonds_frame(syms, P)
    adj = _all_adj(syms, P, bonds)
    out = []
    for c in range(len(syms)):
        if bd._is_metal(syms[c]) or syms[c] not in STEREOCENTER_ELEMENTS:
            continue
        nb = sorted(adj[c])                     # deterministic, index-ordered
        if len(nb) != 4:
            continue
        sv = _signed_vol_norm(c, nb, P)
        # 2-shell substituent signature: a stereocentre needs 4 DISTINCT groups.
        # (element, sorted neighbour-elements) separates the two CH ring arms while
        # collapsing the two identical H of a CH2 -> CH2 is NOT called stereogenic.
        sig = []
        for k in nb:
            sig.append((syms[k], tuple(sorted(syms[q] for q in adj[k] if q != c))))
        stereogenic = len(set(sig)) == 4
        out.append({"idx": int(c), "sym": syms[c], "neighbours": [int(x) for x in nb],
                    "signed_vol": round(sv, 4),
                    "handedness": "flat" if abs(sv) < FLAT_TOL else ("R" if sv > 0 else "L"),
                    "stereogenic_proxy": bool(stereogenic)})
    out.sort(key=lambda r: r["idx"])
    return out


# ---- SMILES-referenced R/S inversion --------------------------------------
def _chiral_centers(mol):
    """CIP R/S centres (new implementation, legacy fallback), metals excluded."""
    from rdkit import Chem
    try:
        cs = Chem.FindMolChiralCenters(mol, includeUnassigned=False,
                                       useLegacyImplementation=False)
    except Exception:
        cs = Chem.FindMolChiralCenters(mol, includeUnassigned=False)
    return {i: t for i, t in cs
            if not sref.is_metal(mol.GetAtomWithIdx(i).GetSymbol())}


def rs_violations(syms, P, smiles: Optional[str] = None) -> List[dict]:
    """Flag ORGANIC stereocentres whose built-geometry CIP R/S disagrees with the
    SMILES-declared R/S.  Silent (—[]) when undecidable.  Deterministic."""
    if not smiles or not sref.have_rdkit():
        return []
    from rdkit import Chem
    mol = sref.defensive_mol(smiles)
    if mol is None:
        return []
    declared = _chiral_centers(mol)
    if not declared:
        return []                                   # nothing declared -> silent
    idx_map, info = sref.map_template_to_geometry(mol, syms, P)
    if idx_map is None:
        return []                                   # untrustworthy map -> silent
    mol3d = sref.inject_conformer(mol, idx_map, P)
    if mol3d is None:
        return []
    try:
        Chem.AssignStereochemistryFrom3D(mol3d)
    except Exception:
        return []
    realized = _chiral_centers(mol3d)
    out = []
    for aidx, decl in sorted(declared.items()):
        got = realized.get(aidx, "unassigned")
        # Only a DEFINITE opposite handedness is an inversion.  A centre From3D
        # cannot resolve (e.g. a 3-coordinate phosphine whose lone-pair vertex is
        # absent from the coordinates) comes back "unassigned" -> UNDECIDABLE,
        # stay silent rather than emit a false inversion.
        if got in ("R", "S") and got != decl:
            xi = idx_map.get(aidx)
            out.append({"type": "rs_inverted",
                        "atoms": [int(xi)] if xi is not None else [],
                        "center": f"{mol.GetAtomWithIdx(aidx).GetSymbol()}"
                                  f"{xi if xi is not None else aidx}",
                        "declared": decl, "built": got,
                        "detail": f"CIP stereocentre inverted: declared {decl} "
                                  f"vs built {got}"})
    out.sort(key=lambda r: (r["atoms"][0] if r["atoms"] else 0))
    return out


# ---- CLI -------------------------------------------------------------------
def _load_xyz(path):
    L = open(path).read().splitlines()
    n = int(L[0].split()[0])
    comment = L[1] if len(L) > 1 else ""
    syms, P = [], []
    for ln in L[2:2 + n]:
        p = ln.split()
        if len(p) >= 4:
            syms.append(p[0])
            P.append([float(p[1]), float(p[2]), float(p[3])])
    smi = None
    for tok in comment.replace(";", " ").split():
        if tok.startswith("smi="):
            smi = tok[4:]
    return syms, np.asarray(P, float), smi


def main() -> int:
    import glob
    args = sys.argv[1:]
    target = args[0] if args else "."
    smi_cli = args[1] if len(args) > 1 else None
    files = ([target] if target.endswith(".xyz")
             else sorted(glob.glob(os.path.join(target, "*.xyz"))))
    total = 0
    for f in files:
        try:
            syms, P, smi = _load_xyz(f)
        except Exception as e:
            print(f"{os.path.basename(f)}: PARSE-ERR {e}")
            continue
        smi = smi_cli or smi
        v = rs_violations(syms, P, smi)
        total += len(v)
        desc = chirality_descriptors(syms, P)
        ngen = sum(1 for d in desc if d["stereogenic_proxy"])
        tag = f"{len(v)} flags" if v else "clean"
        print(f"{os.path.basename(f)}: {tag}  ({ngen} stereogenic centres; "
              f"smiles={'yes' if smi else 'no'})")
        for r in v:
            print(f"    [{r['type']}] {r['center']} {r['detail']}")
    print(f"TOTAL rs flags over {len(files)} files: {total}")
    return 0


if __name__ == "__main__":
    sys.exit(main())

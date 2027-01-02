"""W2 — d-electron count vs coordination-polyhedron CLASS detector.

WHY THIS EXISTS (the hole it closes)
------------------------------------
WEDDELL does not test the polyhedron against the d-electron count.  Every wired
angle/shape gate judges a build against the BEST-FIT polyhedron, so a
geometrically perfect TETRAHEDRON built where a d8 metal demands SQUARE-PLANAR
PASSES, and the clean share of four-coordinate d8 / d10 molecules is overstated
(paper 1, weakness W2).  The same blindspot was measured and left UNWIRED in
``run_all_detectors.detector_polyhedron_class`` (built T-4, tau4>0.5 -> counted,
then DISCARDED), at the ELEMENT level, where it cannot tell Au(I) d10 (correct
Td) from Au(III) d8 (must be SP) or Cu(I) d10 from Cu(II) d9.  That distinction
"cannot be decided at the ELEMENT, only at the STATE" (see
``_oxidation_state_eye``) — which is exactly what this detector does.

WHAT IT DOES
------------
For every FOUR-coordinate center in the frame (shape + tau4 from
``metric_coord_shape.coord_shape``, reused so it agrees with the rest of the
eye):

  * read the d-electron count of the corresponding SMILES metal via the
    oxidation-state eye (``_oxidation_state_eye.oxidation_state``): the classical
    ionic balance  OS = charge(complex) - sum(ligand charges),  d = group - OS.
    The eye returns ``None`` on ANY ambiguity (an unknown donor, several metals,
    an unphysical balance) -- "when in doubt, nothing" -- and this detector
    then stays silent for that center, never guessing a state.

  * HYDRIDES COUNT.  A hydride is an X-type ligand (H-, charge -1) like a
    halide.  The SMILES writes it as an H count on the metal (``[RhH2]``), which
    the shared oxidation-state eye does not read (it sums the heavy donors only),
    so a dihydride Rh(III) d6 came out Rh(I) d8.  Here each metal-bound H raises
    the oxidation state by one and lowers the d count by one (the shared eye
    itself is left as it is: other checks of the paper read it).  The geometry
    does not count an H as a donor, so a dihydride with four heavy donors reads
    CN4 -- its d count must still be the true one.

  * flag a SQUARE-PLANAR-EXPECTED center (d8 of Pd(II), Pt(II), Au(III), Rh(I),
    Ir(I)) BUILT TETRAHEDRAL  -> best-fit shape T-4 with tau4 >= TAU4_TD_MIN;

  * flag a TETRAHEDRAL-EXPECTED d10 center (Zn(II), Cd(II), Hg(II), Cu(I), Ag(I))
    BUILT SQUARE PLANAR -> best-fit shape SP-4 with tau4 <= TAU4_SP_MAX --
    UNLESS THE LIGANDS IMPOSE THE PLANE (below).

  * FIRST-ROW Ni(II) d8 and EVERYTHING AMBIGUOUS are NOT flagged: Ni(II) is
    ligand-field-dependent (Td for weak-field / bulky, SP for strong-field) so a
    tetrahedral Ni(II) is not an anomaly, and an undeterminable d-count, an
    unmapped metal, or any metal outside the two named sets is left alone.

LIGAND-IMPOSED PLANE AT d10 (the exemption)
-------------------------------------------
A d10 center has no ligand-field preference: tetrahedral is what the d count
expects only while the ligands leave the choice open.  Two ligand sets take it
away, and crystals of both are square planar:

  * ONE TETRADENTATE LIGAND that is not tripodal holds all four donors (a
    salen- or porphyrin-type chain or ring): its backbone sets the donor
    arrangement.  A tripodal tetradentate (one branch atom carrying three donor
    arms) enforces the opposite, so it stays judged.
  * AN N2O2 SET OF CHELATED DONORS (every donor in a chelate ring, two N and two
    O: salen and bis(salicylaldiminato) type): square planar and tetrahedral
    both occur in crystals.

Both read the SMILES graph of the metal only.  A d10 center with any
monodentate donor -- the cases where the measured builder findings are
confirmed by the crystal -- is never exempted.

The shape-class AND tau4 together are the discriminator (tau4 alone is
ambiguous under real crystal distortion: a distorted-but-square-planar d8 at
tau4~0.57 must not read as tetrahedral -- the very case ``run_all_detectors``
measured and guarded against).  The thresholds are named parameters, measured
on crystal structures with the WEDDELL2 calibration script (archived with the
data, not shipped).

SWITCH
------
``WEDDELL2_DCOUNT_POLY=1`` (WEDDELL2 W2).  Default off: ``full_verdict`` does
not even register the detector, so an off run is byte-identical to the
pre-change verdict.  Reference-free, no crystal, no CSD licence; the SMILES is
the only non-geometric input.
"""
from __future__ import annotations

from typing import Dict, List, Optional, Tuple

import numpy as np
from rdkit import Chem

from delfin.weddell.detectors import metric_coord_shape as MCS
from delfin.weddell.detectors import _oxidation_state_eye as OX
from delfin.common.constructor_inputs import mol_keeping_hydride_charge


# --- named thresholds (measured on crystal structures, see the module docstring) ---
# tau4 (Houser): ideal T-4 = 1.0, ideal SP-4 = 0.0.  "built tetrahedral" needs a
# clearly-tetrahedral tau4, "built square planar" a clearly-planar one, so a
# distorted intermediate (the tau4~0.5 distorted-but-SP d8 measured in
# run_all_detectors) is NOT mis-read as the wrong class.
_TAU4_TD_MIN = 0.60      # d8 flag: best-fit shape T-4 AND tau4 >= this
_TAU4_SP_MAX = 0.40      # d10 flag: best-fit shape SP-4 AND tau4 <= this

# d8 -> square-planar-expected at CN4 (strong-field 4d/5d d8 / d8 low-spin).
# Ni (3d) is deliberately ABSENT: its d8 geometry is ligand-field-dependent.
_D8_EXPECT_SP4 = frozenset(("Pd", "Pt", "Au", "Rh", "Ir"))
# d10 -> tetrahedral-expected at CN4.
_D10_EXPECT_TD = frozenset(("Zn", "Cd", "Hg", "Cu", "Ag"))
_TARGET = _D8_EXPECT_SP4 | _D10_EXPECT_TD
# first-row d8, explicitly excluded from any flag (ligand-field-dependent).
_EXCLUDED = frozenset(("Ni",))
assert not (_EXCLUDED & _TARGET), "an excluded metal must never be a target"

# The chelated donor set of the d10 exemption's second arm (salen / bis(salicylaldiminato) type).
_D10_PLANAR_CHELATE_DONORS = ("N", "N", "O", "O")


def _pair_metals(syms, mol) -> Dict[int, int]:
    """Map each XYZ metal index (symbol in the target sets) to its SMILES metal
    index, per symbol, in atom order (the same convention the other per-metal
    shape detectors use).  A metal with no SMILES counterpart of the same symbol
    is simply absent from the map -> treated as ambiguous -> not flagged."""
    smi_by: Dict[str, List[int]] = {}
    for idx in range(mol.GetNumAtoms()):
        s = mol.GetAtomWithIdx(idx).GetSymbol()
        if s in _TARGET:
            smi_by.setdefault(s, []).append(idx)
    out: Dict[int, int] = {}
    for i, s in enumerate(syms):
        if s in _TARGET:
            lst = smi_by.get(s)
            if lst:
                out[i] = lst.pop(0)
    return out


def _donor_idxs(syms, P, m: int) -> List[int]:
    """The donor atom indices of a 4-coordinate center (recomputed with the same
    rule coord_shape used, so the flagged atoms are exactly its donor set)."""
    try:
        return list(MCS._donors(list(syms), np.asarray(P, float), m))
    except Exception:
        return []


def _n_hydrides(mol, s_idx: int) -> int:
    """The H atoms bound to the SMILES metal: its H count (``[RhH2]``) plus any
    H written as an atom of its own (``[Rh]([H])``)."""
    a = mol.GetAtomWithIdx(int(s_idx))
    return int(a.GetTotalNumHs()) + sum(1 for n in a.GetNeighbors() if n.GetSymbol() == "H")


def dcount_state(mol, s_idx: int) -> Optional[Tuple[int, int]]:
    """(oxidation state, d count) of the SMILES metal *s_idx*, hydrides counted.

    The shared oxidation-state eye balances the heavy donors; each metal-bound H
    is an X-type ligand (H-) on top of that, so it raises the oxidation state by
    one and lowers the d count by one.  ``None`` whenever the eye returns None
    or the corrected state leaves the physical range (OS 0..8, d 0..10)."""
    od = OX.oxidation_state(mol, s_idx)
    if od is None:
        return None
    os_, d = od
    nh = _n_hydrides(mol, s_idx)
    if nh:
        os_, d = os_ + nh, d - nh
        if os_ < 0 or os_ > 8 or d < 0 or d > 10:
            return None
    return os_, d


def _ligand_pieces(mol, s_idx: int, donors: List[int], removed=()) -> List[set]:
    """The ligand pieces (connected without the metal and without *removed*)
    that carry at least one of *donors*."""
    skip = set(removed) | {int(s_idx)}
    seen, pieces = set(skip), []
    for d in donors:
        if d in seen:
            continue
        stack, comp = [d], set()
        while stack:
            x = stack.pop()
            if x in seen:
                continue
            seen.add(x)
            comp.add(x)
            stack.extend(n.GetIdx() for n in mol.GetAtomWithIdx(x).GetNeighbors())
        pieces.append(comp)
    return pieces


def d10_plane_imposed(mol, s_idx: int) -> Optional[str]:
    """Why the ligands of a d10 SMILES metal impose its square plane, or None.

    'tetradentate_nontripodal': four donors in ONE ligand that is not tripodal --
    no single ligand atom whose removal leaves the other donors in three or more
    separate pieces.  'chelated_N2O2': every donor in a chelate (its ligand
    carries at least two of the donors) and the donor set is two N and two O.
    Only the SMILES graph is read."""
    m = mol.GetAtomWithIdx(int(s_idx))
    donors = sorted(n.GetIdx() for n in m.GetNeighbors() if n.GetSymbol() != "H")
    if len(donors) != 4:
        return None
    pieces = _ligand_pieces(mol, s_idx, donors)
    if len(pieces) == 1:
        tripodal = False
        for x in sorted(pieces[0]):
            rest = [d for d in donors if d != x]
            if len(_ligand_pieces(mol, s_idx, rest, removed=(x,))) >= 3:
                tripodal = True
                break
        if not tripodal:
            return "tetradentate_nontripodal"
    chelated = all(sum(1 for d in donors if d in p) >= 2 for p in pieces)
    elems = tuple(sorted(mol.GetAtomWithIdx(d).GetSymbol() for d in donors))
    if chelated and elems == _D10_PLANAR_CHELATE_DONORS:
        return "chelated_N2O2"
    return None


def analyze_dcount_poly(syms, P, smiles: Optional[str],
                        tau4_td_min: float = _TAU4_TD_MIN,
                        tau4_sp_max: float = _TAU4_SP_MAX) -> Dict:
    """Return ``{"flags": [...], "n_centers", "n_flagged", "n_exempt", "note"}``.

    ``flags`` is a list of ``{metal_idx, metal_sym, os, d, expected, built,
    tau4, cn, atoms}`` -- one per four-coordinate center whose d-electron count
    demands the opposite CN4 polyhedron class from the one it was built as.  The
    detector is silent (no flags) on a missing/unparseable SMILES, an
    undeterminable d-count, an unmapped metal, or any metal outside the two
    named sets -- it never guesses a state.  A d10 center built square planar
    whose ligands impose the plane (:func:`d10_plane_imposed`) is counted in
    ``n_exempt``, not flagged."""
    result: Dict = {"flags": [], "n_centers": 0, "n_flagged": 0, "n_exempt": 0, "note": ""}
    syms = list(syms)
    P = np.asarray(P, float)

    if not smiles:
        result["note"] = "no SMILES -> d-count undeterminable, silent"
        return result
    try:
        # a hydride written as an atom ([H-]->[Pt+2]) keeps its charge: the default
        # parse drops it and the centre read one oxidation state too high (d8 -> d7)
        mol = mol_keeping_hydride_charge(smiles)
    except Exception:
        mol = None
    if mol is None:
        result["note"] = "SMILES unparseable -> silent"
        return result

    try:
        recs = MCS.coord_shape(syms, P)
    except Exception as exc:                     # pragma: no cover - defensive
        result["note"] = f"coord_shape failed ({exc}) -> silent"
        return result

    cn4 = {r["metal"]: r for r in recs if r.get("CN") == 4}
    if not cn4:
        result["note"] = "no four-coordinate centers -> silent"
        return result

    pair = _pair_metals(syms, mol)
    for m in sorted(cn4):
        rec = cn4[m]
        sym = syms[m]
        if sym not in _TARGET:
            continue                              # Ni(II) / any other metal: never flagged
        s_idx = pair.get(m)
        if s_idx is None:
            continue                              # unmapped -> ambiguous -> silent
        od = dcount_state(mol, s_idx)
        if od is None:
            continue                              # d-count undeterminable -> silent
        os_, d = od
        shape = str(rec.get("shape", ""))
        tau = rec.get("tau")
        if tau is None:
            continue
        result["n_centers"] += 1
        if sym in _D8_EXPECT_SP4 and d == 8:
            if shape.startswith("T-4") and tau >= tau4_td_min:
                result["flags"].append({
                    "metal_idx": m, "metal_sym": sym, "os": os_, "d": d,
                    "expected": "square_planar", "built": shape,
                    "tau4": round(float(tau), 3), "cn": 4,
                    "atoms": [m] + _donor_idxs(syms, P, m),
                })
        elif sym in _D10_EXPECT_TD and d == 10:
            if shape.startswith("SP-4") and tau <= tau4_sp_max:
                if d10_plane_imposed(mol, s_idx):
                    result["n_exempt"] += 1       # the ligands impose the plane: not a defect
                    continue
                result["flags"].append({
                    "metal_idx": m, "metal_sym": sym, "os": os_, "d": d,
                    "expected": "tetrahedral", "built": shape,
                    "tau4": round(float(tau), 3), "cn": 4,
                    "atoms": [m] + _donor_idxs(syms, P, m),
                })
        # Ni / other states / other metals: never flagged
    result["n_flagged"] = len(result["flags"])
    return result


def _dcp_read_first_frame(path: str):
    lines = open(path).read().splitlines()
    n = int(lines[0].split()[0])
    syms, P = [], []
    for ln in lines[2:2 + n]:
        t = ln.split()
        if len(t) >= 4:
            syms.append(t[0])
            P.append([float(t[1]), float(t[2]), float(t[3])])
    return syms, np.array(P, float)


if __name__ == "__main__":            # pragma: no cover -- debug: <xyz> [smiles]
    import json
    import sys
    xyz = sys.argv[1]
    smi = sys.argv[2] if len(sys.argv) > 2 else None
    s, P = _dcp_read_first_frame(xyz)
    print(json.dumps(analyze_dcount_poly(s, P, smi), indent=2))

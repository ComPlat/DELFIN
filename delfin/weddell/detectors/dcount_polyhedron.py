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

  * flag a SQUARE-PLANAR-EXPECTED center (d8 of Pd(II), Pt(II), Au(III), Rh(I),
    Ir(I)) BUILT TETRAHEDRAL  -> best-fit shape T-4 with tau4 >= TAU4_TD_MIN;

  * flag a TETRAHEDRAL-EXPECTED d10 center (Zn(II), Cd(II), Hg(II), Cu(I), Ag(I))
    BUILT SQUARE PLANAR -> best-fit shape SP-4 with tau4 <= TAU4_SP_MAX.

  * FIRST-ROW Ni(II) d8 and EVERYTHING AMBIGUOUS are NOT flagged: Ni(II) is
    ligand-field-dependent (Td for weak-field / bulky, SP for strong-field) so a
    tetrahedral Ni(II) is not an anomaly, and an undeterminable d-count, an
    unmapped metal, or any metal outside the two named sets is left alone.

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

from typing import Dict, List, Optional

import numpy as np
from rdkit import Chem

from delfin.weddell.detectors import metric_coord_shape as MCS
from delfin.weddell.detectors import _oxidation_state_eye as OX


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


def analyze_dcount_poly(syms, P, smiles: Optional[str],
                        tau4_td_min: float = _TAU4_TD_MIN,
                        tau4_sp_max: float = _TAU4_SP_MAX) -> Dict:
    """Return ``{"flags": [...], "n_centers", "n_flagged", "note"}``.

    ``flags`` is a list of ``{metal_idx, metal_sym, os, d, expected, built,
    tau4, cn, atoms}`` -- one per four-coordinate center whose d-electron count
    demands the opposite CN4 polyhedron class from the one it was built as.  The
    detector is silent (no flags) on a missing/unparseable SMILES, an
    undeterminable d-count, an unmapped metal, or any metal outside the two
    named sets -- it never guesses a state."""
    result: Dict = {"flags": [], "n_centers": 0, "n_flagged": 0, "note": ""}
    syms = list(syms)
    P = np.asarray(P, float)

    if not smiles:
        result["note"] = "no SMILES -> d-count undeterminable, silent"
        return result
    try:
        mol = Chem.MolFromSmiles(smiles)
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
        od = OX.oxidation_state(mol, s_idx)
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

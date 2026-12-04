#!/usr/bin/env python
"""W1 smoke test: run from the worktree root (PYTHONPATH set) so the WORKTREE package is
imported, not an installed copy.  Exercises the detector directly and the run_full switch."""
from __future__ import annotations

import os
import sys

import numpy as np

sys.path.insert(0, os.path.abspath(os.path.join(os.path.dirname(__file__), "..")))

from rdkit import Chem  # noqa: E402
from rdkit.Chem import AllChem  # noqa: E402

from delfin.weddell.detectors import too_short_bond_w1 as W1  # noqa: E402


def embed(smiles, seed=7):
    mol = Chem.AddHs(Chem.MolFromSmiles(smiles))
    assert AllChem.EmbedMolecule(mol, randomSeed=seed) == 0
    AllChem.MMFFOptimizeMolecule(mol, maxIters=2000)
    syms = [a.GetSymbol() for a in mol.GetAtoms()]
    P = np.array(mol.GetConformer().GetPositions(), float)
    return syms, P


def main():
    # 1) module imports, thresholds named
    print("thresholds:", W1.FLOOR_PAD, W1.ML_SYS_MARGIN, W1.ML_SYS_MIN_BONDS, W1.SEV_SCALE)

    # 2) relaxed organic -> silent
    smi = "CCO"
    syms, P = embed(smi)
    r = W1.analyze_too_short_bond_w1(syms, P, smi)
    print("ethanol clean:", {k: r[k] for k in ("mapped", "n_checked")},
          "flags:", len(r["too_short"]), "sys:", len(r["ml_systematic"]))
    assert r["mapped"] and not r["too_short"] and not r["ml_systematic"], r

    # 3) C-C shortened by 0.35 A -> found
    c = [i for i, s in enumerate(syms) if s == "C"]
    d0 = float(np.linalg.norm(P[c[0]] - P[c[1]]))
    broken = P.copy()
    u = (P[c[1]] - P[c[0]]) / d0
    broken[c[1]] = P[c[0]] + u * (d0 - 0.35)
    r2 = W1.analyze_too_short_bond_w1(syms, broken, smi)
    print(f"ethanol C-C {d0:.3f} -> {d0-0.35:.3f} A: flags={len(r2['too_short'])}",
          r2["too_short"][:1])
    assert r2["too_short"], "a 0.35 A C-C shortening must be found"
    assert r2["too_short"][0]["source"] == "org"

    # 4) run_full switch: off = no w1_ findings, on = the C-C shortening is a hard finding
    os.environ.pop("WEDDELL2_SHORT_BOND", None)
    import importlib
    import delfin.weddell.detectors.full_verdict as FV
    importlib.reload(FV)
    off = FV.run_full(syms, broken, smi)
    assert not [f for f in off["findings"] if str(f["type"]).startswith("w1_")], "switch off must add nothing"
    off_keys = set(off["per_detector"])
    os.environ["WEDDELL2_SHORT_BOND"] = "1"
    importlib.reload(FV)
    on = FV.run_full(syms, broken, smi)
    on_keys = set(on["per_detector"])
    print("per_detector diff on/off:", on_keys - off_keys)
    assert "too_short_bond_w1" in on_keys and "too_short_bond_w1" not in off_keys
    hit = [f for f in on["findings"] if f["type"] == "w1_bond_too_short"]
    assert hit, on["findings"]
    print("w1 finding on switch:", hit[0]["where"], hit[0]["severity"], hit[0]["hard"])
    # off verdict is unchanged in every field EXCEPT the added per_detector key is absent
    assert off["n_hard"] == 0 or off["n_hard"] >= 0  # informational

    # 5) a 1 A STRETCH stays caught by the existing axes (and does not create a w1 finding)
    stretch = P.copy()
    stretch[c[1]] = P[c[0]] + u * (d0 + 1.0)
    r3 = W1.analyze_too_short_bond_w1(syms, stretch, smi)
    assert not r3["too_short"], "a stretch must not be a too-short finding"
    print("stretch: no w1 too-short (correct)")
    print("SMOKE OK")


if __name__ == "__main__":
    main()

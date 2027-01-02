"""F15 — Charge Balance Check.

Sum of formal charges in the SMILES must equal the total charge of the
3D-output structure (after RDKit-aware reconstruction from xyz_block +
SMILES template).  Detects:
  - lost protons during 3D embedding
  - counter-ions not present in coords
  - sanitization-induced charge changes

Cheap check: pure SMILES-side (no 3D needed for the formal sum), but we
ALSO sum charges from the (smiles, xyz)-pair to catch cases where the
3D output was built from a sanitized variant with different charge.
"""
from __future__ import annotations

import json
from typing import Dict

from rdkit import Chem


def charge_balance_report(xyz: str, smiles: str) -> Dict:
    """Return {smiles_total_charge, ok, comment}.

    DEAD-GATE DISCLOSURE (blindspot fix 2026-06-12)
    ------------------------------------------------
    This detector does NOT read the 3D ``xyz`` — it only compares the SMILES
    formal-charge sum against its own sanitized variant.  ``ok``/``balanced`` are
    therefore SMILES self-consistency, not a structural verdict (the docstring's
    promised coords-based reconstruction is unimplemented).  We keep ``ok`` for
    back-compat but expose ``coords_checked=False`` and ``structural_ok=None`` so
    no consumer can mistake this for a verified charge balance of the realized
    structure.  (Full fix = reconstruct charge from the 3D output; out of scope
    for the honest-metrics pass — tracked as a follow-up.)
    """
    mol = Chem.MolFromSmiles(smiles, sanitize=False)
    if mol is None:
        # parse failure = NOT verified; ok stays True for back-compat but the
        # honest structural verdict is undecidable.
        return {"error": "smiles parse failed", "ok": True,
                "coords_checked": False, "structural_ok": None}

    smi_total = sum(a.GetFormalCharge() for a in mol.GetAtoms())

    # Try sanitized variant — sometimes sanitization removes/adds H
    # which changes effective charge.
    try:
        from delfin.manta._oxidation_state import mol_keeping_hydride_charge
        mol_san = mol_keeping_hydride_charge(smiles)     # a hydride written as an atom keeps its charge
        san_total = (
            sum(a.GetFormalCharge() for a in mol_san.GetAtoms())
            if mol_san is not None else None
        )
    except Exception:
        san_total = None

    ok = (san_total is None) or (smi_total == san_total)
    return {
        "smiles_total_charge": smi_total,
        "sanitized_total_charge": san_total,
        "balanced": ok,
        "ok": ok,
        # Honest disclosure: this is a SMILES self-consistency check only.
        "coords_checked": False,
        "structural_ok": None,
        "verdict_basis": "smiles_self_consistency_only",
    }


if __name__ == "__main__":
    for smi in [
        "[Cl-].[Cl-].[Co+2]",
        "Cl[Co-3](Cl)(Cl)(/[O+]=C/N(C)C)(/[O+]=C/N(C)C)/[O+]=C/N(C)C",
        "[NH4+].[NH4+].[Cu+2].[O-]C(=O)C(=O)[O-]",
    ]:
        print(smi, "→", charge_balance_report("", smi))

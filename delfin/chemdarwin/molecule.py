"""Canonical SMILES and validity -- the run's identity for a molecule.

One function decides what a candidate *is*: :func:`canonical` returns the
RDKit canonical SMILES with explicit hydrogens removed, or ``None`` when the
string is not a molecule. Two spellings of one structure therefore produce
one cache key, which is what makes "a repeated canonical candidate is never
scored twice" true rather than approximately true.

Kept apart from the operators so a contributed operator, a benchmark or a
future xTB oracle all agree on identity without importing each other.

Deliberately NOT one of the existing SMILES parsers. ``manta.
_ml_targets_bv._mol_from_smiles`` retries with ``sanitize=False`` and
``manta.hapto_detect.mol_from_smiles_rdkit`` is metal-aware; both are right
for a metal complex somebody drew and wrong here, because in a GA an
unsanitisable product is exactly the invalid offspring the validity filter
must reject -- an unsanitised Mol would carry it into the population.
"""

from __future__ import annotations

from rdkit import Chem, RDLogger

# RDKit writes parse errors to stderr by default. A GA proposes a lot of
# molecules, most of them invalid on purpose (that is what the validity
# filter is for), so the noise is switched off once here rather than
# filtered per call.
RDLogger.DisableLog("rdApp.*")

__all__ = ["canonical", "mol_from_smiles", "valid_smiles"]


def mol_from_smiles(smiles: str) -> "Chem.Mol | None":
    """A sanitised molecule, or ``None`` (never an exception)."""
    if not smiles or not isinstance(smiles, str):
        return None
    try:
        return Chem.MolFromSmiles(smiles)
    except Exception:  # RDKit raises on a few pathological inputs
        return None


def canonical(smiles: str) -> str | None:
    """Canonical SMILES for *smiles*, or ``None`` when it is not a molecule."""
    mol = mol_from_smiles(smiles)
    if mol is None:
        return None
    try:
        return Chem.MolToSmiles(Chem.RemoveHs(mol), canonical=True)
    except Exception:
        return None


def valid_smiles(smiles: str) -> bool:
    """Whether *smiles* is a molecule this package can score."""
    return canonical(smiles) is not None

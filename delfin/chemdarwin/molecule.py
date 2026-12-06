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

from rdkit import Chem, rdBase

__all__ = ["canonical", "mol_from_smiles"]


def _parse(smiles: str):
    """Parse with RDKit's parser noise blocked FOR THIS CALL only.

    ``RDLogger.DisableLog("rdApp.*")`` was called at import time before this,
    which switched the logging off process-wide: every other module in the
    process lost RDKit's parse diagnostics because it imported this one. The
    block is now scoped to the call that needs it -- a GA proposes many
    invalid molecules on purpose and none of that is worth a line of stderr.

    ``BlockLogs`` comes from ``rdBase``, not ``RDLogger``: the latter has no
    such name, and a bare ``except Exception`` around it turned that mistake
    into every molecule reading as invalid.
    """
    with rdBase.BlockLogs():
        return Chem.MolFromSmiles(smiles)


def mol_from_smiles(smiles: str) -> "Chem.Mol | None":
    """A sanitised molecule, or ``None`` (never an exception).

    Only RDKit's own parse/valence failures become ``None``. A ``TypeError``
    or ``AttributeError`` from this module is a bug here, not an invalid
    molecule, and must not be swallowed -- a bare ``except Exception`` made a
    broken logger import read as "every SMILES is invalid", which the tests
    caught only because the molecules stopped parsing.
    """
    if not smiles or not isinstance(smiles, str):
        return None
    try:
        return _parse(smiles)
    except (ValueError, RuntimeError):  # RDKit raises these on bad input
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

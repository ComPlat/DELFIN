"""The chemistry pack's identifier schemes, declared to the core's one table.

``SMILES``, ``InChI``, ``InChIKey`` and ``ChEBI`` are chemistry's words, so
they are registered HERE and not in :mod:`delfin.ontology.core.identifier` --
the same public call (``register_scheme``) a biology pack would use for
``UniProt`` and ``PDB``. That the core holds none of them is item 2 of the
rework, and ``tests/test_the_ontology_core_names_no_domain_vocabulary.py``
reads core's source to keep it so.

What each scheme's shape check is, and where it comes from
=========================================================
* **InChIKey** -- 14 uppercase letters, a hyphen, 10 letters, a hyphen, one
  character that is a letter or a digit (the protonation block). The InChI
  Trust's own format.
* **InChI** -- every InChI string begins with its version and standard /
  non-standard flag, ``InChI=1S/``. The InChI technical manual.
* **ChEBI** -- ``CHEBI:<digits>``. The ChEBI id form.
* **SMILES** -- no check. A SMILES has a grammar a regex cannot state, and a
  half-grammar would refuse correct strings, so this scheme states none and
  the value is carried as given. Said here rather than left to be assumed.

Registration timing is the same as for the units
===============================================
The registrations run when this module is imported, which
:mod:`delfin.ontology.domains.chemistry` does before anything else, so every
other module of the pack has the schemes in place.
"""

from __future__ import annotations

import re
from typing import Optional

from delfin.ontology.core.identifier import IdentifierScheme, register_scheme

SMILES = "SMILES"
INCHI = "InChI"
INCHIKEY = "InChIKey"
CHEBI = "ChEBI"

#: An InChIKey is 14 uppercase letters, a hyphen, 10 letters, a hyphen, and
#: one character that is a letter or a digit (the protonation block).
_INCHIKEY_RE = re.compile(r"^[A-Z]{14}-[A-Z]{10}-[A-Z0-9]$")
#: Every InChI string begins with its version and standard/non-standard flag.
_INCHI_RE = re.compile(r"^InChI=1S?/")
#: A ChEBI id is CHEBI:<digits>.
_CHEBI_RE = re.compile(r"^CHEBI:\d+$")


def _inchi_key_problem(value: str) -> Optional[str]:
    if _INCHIKEY_RE.match(value):
        return None
    return (f"{value!r} is not an InChIKey "
            "(expected AAAAAAAAAAAAAA-BBBBBBBBBB-C)")


def _inchi_problem(value: str) -> Optional[str]:
    if _INCHI_RE.match(value):
        return None
    return f"{value!r} is not an InChI (expected it to begin 'InChI=1S/')"


def _chebi_problem(value: str) -> Optional[str]:
    if _CHEBI_RE.match(value):
        return None
    return f"{value!r} is not a ChEBI id (expected 'CHEBI:<digits>')"


CHEMISTRY_SCHEMES = (
    IdentifierScheme(
        SMILES,
        "a linear notation for a molecular structure; its shape is a grammar "
        "no regular expression can state, so this scheme checks nothing",
        None,
        source="the SMILES specification (OpenSMILES)"),
    IdentifierScheme(
        INCHI,
        "the IUPAC International Chemical Identifier",
        _inchi_problem,
        source="the InChI technical manual"),
    IdentifierScheme(
        INCHIKEY,
        "the 27-character hash of an InChI",
        _inchi_key_problem,
        source="the InChI technical manual"),
    IdentifierScheme(
        CHEBI,
        "an id of a curated record in the ChEBI database",
        _chebi_problem,
        source="the ChEBI database"),
)


def register() -> None:
    """Register this pack's schemes into the core's one table."""
    for scheme_def in CHEMISTRY_SCHEMES:
        register_scheme(scheme_def)


register()

"""An identifier as a scheme plus a value, because a bare string is ambiguous.

An identity in chemistry arrives in several schemes that are not
interchangeable: a SMILES and an InChI are both "the molecule" and disagree
about what they say, an InChIKey is a hash of an InChI and cannot be turned
back into one, and a ChEBI id names a curated record rather than a structure.
Storing any of them as a bare ``str`` loses which one it is, and the mistake
that follows -- comparing a SMILES with an InChIKey, deduplicating by the
wrong one -- is silent.

So an identifier is a PAIR. The value is validated against its scheme where
the scheme has a shape worth checking (an InChIKey is 14-10-1 characters, an
InChI starts with ``InChI=1S/``), and a scheme this package does not know is
carried unchanged rather than refused: a domain may bring its own scheme, and
refusing it would make the core less general than it claims.

The schemes named as constants are the ones the draft's section 6 lists as
standards. They are vocabulary, not a closed set.
"""

from __future__ import annotations

import re
from dataclasses import dataclass
from typing import Optional

#: Scheme names this package understands the SHAPE of. A scheme outside the
#: set is carried as-is; only these are validated.
SMILES = "SMILES"
INCHI = "InChI"
INCHIKEY = "InChIKey"
CHEBI = "ChEBI"
DOI = "DOI"

#: An InChIKey is 14 uppercase letters, a hyphen, 10 letters, a hyphen, and
#: one character that is a letter or a digit (the protonation block).
_INCHIKEY_RE = re.compile(r"^[A-Z]{14}-[A-Z]{10}-[A-Z0-9]$")
#: Every InChI string begins with its version and standard/non-standard flag.
_INCHI_RE = re.compile(r"^InChI=1S?/")
#: A ChEBI id is CHEBI:<digits>.
_CHEBI_RE = re.compile(r"^CHEBI:\d+$")
#: A DOI is 10.<registrant>/<suffix>.
_DOI_RE = re.compile(r"^10\.\d{4,9}/\S+$")


@dataclass(frozen=True)
class Identifier:
    """A value in a named scheme, e.g. ``Identifier(INCHIKEY, "MWPLVEDNUUSJAV")``."""

    scheme: str
    value: str

    def __post_init__(self) -> None:
        if not isinstance(self.scheme, str) or not self.scheme.strip():
            raise ValueError("an identifier needs a scheme; a bare value is ambiguous")
        if not isinstance(self.value, str) or not self.value.strip():
            raise ValueError(
                f"a {self.scheme} identifier needs a non-empty value")
        problem = self.problem()
        if problem:
            raise ValueError(problem)

    def problem(self) -> Optional[str]:
        """Why this value does not fit its scheme, or None when it does.

        Only the schemes whose shape is stated in a standard are checked; an
        unknown scheme returns None rather than guessing a rule for it.
        """
        v = self.value.strip()
        if self.scheme == INCHIKEY and not _INCHIKEY_RE.match(v):
            return (f"{v!r} is not an InChIKey "
                    "(expected AAAAAAAAAAAAAA-BBBBBBBBBB-C)")
        if self.scheme == INCHI and not _INCHI_RE.match(v):
            return f"{v!r} is not an InChI (expected it to begin 'InChI=1S/')"
        if self.scheme == CHEBI and not _CHEBI_RE.match(v):
            return f"{v!r} is not a ChEBI id (expected 'CHEBI:<digits>')"
        if self.scheme == DOI and not _DOI_RE.match(v):
            return f"{v!r} is not a DOI (expected '10.<registrant>/<suffix>')"
        if self.scheme == SMILES and not v:
            return "a SMILES identifier is empty"
        return None

    def to_json(self) -> dict[str, str]:
        """``{"scheme": ..., "value": ...}``."""
        return {"scheme": self.scheme, "value": self.value}

    @classmethod
    def from_json(cls, data: dict) -> "Identifier":
        """The inverse of :meth:`to_json`."""
        return cls(scheme=data["scheme"], value=data["value"])

    def __str__(self) -> str:
        return f"{self.scheme}:{self.value}"


def identity_problem(identifiers) -> Optional[str]:
    """The first problem with a list of identifiers, or None when they agree.

    Two identifiers of ONE scheme that disagree mean the record claims one
    identity twice and says different things about it -- a warning in the
    draft's terms (it is not physically impossible, but no reader can tell
    which is meant). An empty list is not checked here; whether an entity
    needs an identity at all is the domain's rule.
    """
    seen: dict[str, str] = {}
    for ident in identifiers:
        prior = seen.get(ident.scheme)
        if prior is not None and prior != ident.value:
            return (f"two {ident.scheme} identifiers disagree: "
                    f"{prior!r} and {ident.value!r}")
        seen[ident.scheme] = ident.value
    return None

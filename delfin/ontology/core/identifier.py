"""An identifier as a scheme plus a value, because a bare string is ambiguous.

An identity arrives in several schemes that are not interchangeable, and which
scheme it is has to be carried with the value: a linear notation and a hashed
identifier both name "the same thing" and disagree about what they say, a hashed identifier cannot
be turned back into what it hashes, and a database id names a curated record
rather than a structure. Storing any of them as a bare ``str`` loses which one
it is, and the mistake that follows -- comparing one scheme with another,
deduplicating by the wrong one -- is silent.

So an identifier is a PAIR, and the SCHEMES are registered per domain
==================================================================
This core knows the mechanism and none of the vocabulary. A scheme is a name
plus, optionally, a validator for the shape the standard states; it is
declared with :func:`register_scheme`, which is also what
:meth:`delfin.ontology.core.registry.Registry.register_identifier_scheme`
calls, so a registry and this table cannot disagree (there is one table).

The chemistry pack registers its four schemes in
:mod:`delfin.ontology.domains.chemistry.identifiers`; a biology pack would
register its own, and a code domain its own. Core registers only ``DOI``,
which is the one scheme no science owns.

An identifier whose scheme is not registered is REFUSED. The earlier draft of
this module carried an unknown scheme unchanged "because a domain may bring
its own" -- but a domain brings its own by registering it, and an unknown
scheme that is silently carried is a misspelling that reads as a
different scheme for the rest of the record's life. The refusal names the
:func:`register_scheme` call that would admit it.
"""

from __future__ import annotations

import re
from dataclasses import dataclass
from typing import Callable, Optional


@dataclass(frozen=True)
class IdentifierScheme:
    """One scheme: its name, and how to recognise a value in it.

    ``check`` returns why a value does not fit the scheme, or ``None`` when it
    does. An empty ``check`` means the scheme states no shape worth checking
    (a linear notation has no grammar a regex can state), which is different from a
    scheme that refuses everything.
    """

    name: str
    description: str = ""
    check: Optional[Callable[[str], Optional[str]]] = None
    #: Where the scheme is defined, so a reader can check the rule.
    source: str = ""

    def problem(self, value: str) -> Optional[str]:
        """Why ``value`` does not fit this scheme, or ``None`` when it does."""
        if self.check is None:
            return None
        return self.check(value)


#: Every registered scheme, keyed by name.
_SCHEMES: dict[str, IdentifierScheme] = {}


def register_scheme(scheme: IdentifierScheme) -> IdentifierScheme:
    """Register ``scheme``; a duplicate name is refused.

    Refused rather than replaced: two validators for one name would make
    whether a value is accepted depend on the order the packs were imported
    in, which is the kind of difference nobody can reproduce from a report.
    """
    name = scheme.name.strip() if isinstance(scheme.name, str) else ""
    if not name:
        raise ValueError("identifier scheme name must be a non-empty string")
    if name in _SCHEMES:
        raise ValueError(
            f"the identifier scheme {name!r} is already registered; a domain "
            "that needs a different scheme declares a different name")
    _SCHEMES[name] = scheme
    return scheme


def schemes() -> dict[str, IdentifierScheme]:
    """A copy of every registered scheme, keyed by name."""
    return dict(_SCHEMES)


def scheme(name: str) -> IdentifierScheme:
    """The registered scheme called ``name``; ``ValueError`` when there is none."""
    try:
        return _SCHEMES[name]
    except KeyError:
        raise ValueError(
            f"the identifier scheme {name!r} is not registered; a domain "
            "admits a scheme with register_scheme / "
            "Registry.register_identifier_scheme. Registered: "
            f"{', '.join(sorted(_SCHEMES))}") from None


#: A DOI is 10.<registrant>/<suffix>. Registered here because it is the one
#: scheme every science uses for the same thing, not one domain's word.
_DOI_RE = re.compile(r"^10\.\d{4,9}/\S+$")
DOI = "DOI"
register_scheme(IdentifierScheme(
    DOI, "a digital object identifier, 10.<registrant>/<suffix>",
    lambda v: (None if _DOI_RE.match(v)
               else f"{v!r} is not a DOI (expected '10.<registrant>/<suffix>')"),
    source="the DOI handbook, a handle system prefix 10"))


@dataclass(frozen=True)
class Identifier:
    """A value in a registered scheme, e.g. ``Identifier("DOI", "10.1/x")``.

    The scheme must be registered. Only a scheme that states a shape is
    validated, because guessing a grammar for one that does not would refuse
    correct values.
    """

    scheme: str
    value: str

    def __post_init__(self) -> None:
        if not isinstance(self.scheme, str) or not self.scheme.strip():
            raise ValueError("an identifier needs a scheme; a bare value is ambiguous")
        if not isinstance(self.value, str) or not self.value.strip():
            raise ValueError(f"a {self.scheme} identifier needs a non-empty value")
        registered = scheme(self.scheme)          # refuses an unknown scheme
        problem = registered.problem(self.value.strip())
        if problem:
            raise ValueError(problem)

    def problem(self) -> Optional[str]:
        """Why this value does not fit its scheme, or None when it does."""
        return scheme(self.scheme).problem(self.value.strip())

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

"""Lookup registry: one place for everything the header search can find.

An ``Entry`` is one answerable thing (a CONTROL key, a dashboard tab, a
CLI command, ...).  Providers are plain functions that generate entries
from the code itself -- ``CONTROL_FIELD_SPECS``, ``_TABS_HELP`` -- so
they cannot drift from what DELFIN actually has.  Curated text lives in
``delfin/dashboard/lookup/data/`` (one file per kind) and is merged by
the provider for that kind.

Ranking reuses the tiers of ``delfin.common.help_lookup._score`` (exact >
prefix > word > substring in text) and adds an alias tier and a fuzzy
tier over summary/details.  The entry index is built once and cached, so
a keystroke is a dict lookup over pre-normalised text, not a rebuild.
"""

from __future__ import annotations

import json
from collections.abc import Callable, Iterable
from dataclasses import dataclass, field
from functools import cache, lru_cache
from pathlib import Path

#: Kinds the registry knows.  A provider registered under a kind outside
#: this set is a bug the contract test catches.
KNOWN_KINDS = ("key", "tab", "orca", "cli", "env", "control", "glossary")

DATA_DIR = Path(__file__).parent / "data"


@dataclass(frozen=True)
class Entry:
    """One answerable thing the header search can find."""

    kind: str
    name: str
    summary: str = ""
    aliases: tuple[str, ...] = ()
    details: str = ""
    where: str = ""
    #: module:line or file the entry was generated from -- provenance,
    #: so a card can say where the answer came from.
    source: str = ""
    #: CONTROL-key extras, kept as today's card shows them.
    default: str = ""
    allowed: str = ""
    required: bool = False
    #: extra free-form text a kind's provider may attach (tab purpose,
    #: CLI synopsis); searched, never displayed as structure.
    extra: str = field(default="", compare=False)


#: A provider is a function returning entries for its kind.
Provider = Callable[[], Iterable[Entry]]

#: Registry: kind -> provider.  Register with ``register_provider``;
#: the two moved sources register at import of ``delfin.dashboard.lookup``.
_PROVIDERS: dict[str, Provider] = {}


def register_provider(kind: str, provider: Provider) -> None:
    """Register a provider under ``kind`` (must be in KNOWN_KINDS)."""
    if kind not in KNOWN_KINDS:
        raise ValueError(f"unknown kind {kind!r}; known: {KNOWN_KINDS}")
    _PROVIDERS[kind] = provider
    # The cached index must be rebuilt after a new provider registers.
    _index.cache_clear()


def registered_kinds() -> tuple[str, ...]:
    """Kinds that currently have a provider, sorted for stable tests."""
    return tuple(sorted(_PROVIDERS))


def entries_by_kind(kind: str) -> list[Entry]:
    """All entries of one kind, from its provider."""
    provider = _PROVIDERS.get(kind)
    if provider is None:
        return []
    return list(provider())


def _curated(kind: str) -> dict[str, dict]:
    """Curated text for one kind, from ``data/<kind>.json`` if present."""
    path = DATA_DIR / f"{kind}.json"
    if not path.exists():
        return {}
    try:
        with open(path, encoding="utf-8") as fh:
            return json.load(fh)
    except (OSError, json.JSONDecodeError):
        # A broken curated file must never break the dashboard; the
        # generated entries still stand.
        return {}


@cache
def _index() -> dict[str, list[Entry]]:
    """All entries by kind, built once and cached (clears on register)."""
    out: dict[str, list[Entry]] = {}
    for kind, provider in _PROVIDERS.items():
        curated = _curated(kind)
        entries = []
        for e in provider():
            cur = curated.get(e.name) or {}
            if cur:
                # Curated text overrides generated text where given;
                # the generator stays the source of the name and kind.
                e = Entry(
                    kind=e.kind, name=e.name,
                    summary=cur.get("summary") or e.summary,
                    aliases=tuple(cur.get("aliases") or e.aliases),
                    details=cur.get("details") or e.details,
                    where=cur.get("where") or e.where,
                    source=e.source,
                    default=e.default, allowed=e.allowed,
                    required=e.required, extra=e.extra,
                )
            entries.append(e)
        out[kind] = entries
    return out


def _norm(text: str) -> str:
    return " ".join((text or "").lower().split())


@lru_cache(maxsize=512)
def search(query: str, *, kinds: Iterable[str] | None = None,
           limit: int = 12) -> list[Entry]:
    """Ranked, case-insensitive search over the registry.

    Tiers (best first): exact name > alias exact / name prefix > word of
    name > fuzzy/substring in summary, details and extra text.  Results
    are sorted within a tier by name so the order is stable.
    """
    q = _norm(query)
    if not q:
        return []
    allowed = set(kinds) if kinds is not None else set(_PROVIDERS)
    words = [w for w in q.split() if len(w) >= 4]
    hits: list[tuple[int, str, Entry]] = []
    for kind, entries in _index().items():
        if kind not in allowed:
            continue
        for e in entries:
            name = _norm(e.name)
            aliases = {_norm(a) for a in e.aliases}
            text = _norm(" ".join((e.summary, e.details, e.extra, e.allowed)))
            if q == name:
                tier = 3
            elif q in aliases or any(a.startswith(q) for a in aliases):
                tier = 3
            elif name.startswith(q):
                tier = 2
            elif any(len(w) >= 4 and w in name for w in words):
                tier = 2
            elif q in text or any(w in text for w in words if len(w) >= 4):
                tier = 1
            else:
                continue
            hits.append((tier, name, e))
    hits.sort(key=lambda p: (-p[0], p[1]))
    return [e for _t, _n, e in hits[:limit]]


# The two moved sources (today's header_keysearch._specs / _tab_entries)
# register at import so ``from delfin.dashboard.lookup import search``
# is enough -- no caller has to wire providers itself.  This lives at the
# bottom of the module: ``Entry`` and ``register_provider`` above must be
# defined before ``providers.py`` imports them.
from delfin.dashboard.lookup.providers import (  # noqa: E402,F401,F811
    key_provider,
    register_provider,
    tab_provider,
)

register_provider("key", key_provider)
register_provider("tab", tab_provider)

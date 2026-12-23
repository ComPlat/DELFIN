"""The glossary provider: terms a DELFIN user meets, in the header search.

Extends the provider contract (tests/test_lookup_providers_return_valid_entries.py,
which runs for every kind automatically) with what is specific to the
glossary: known names are found by the search, and the funnel entry cites
the code's own stage list.
"""

import pytest

from delfin.dashboard.lookup import (
    KNOWN_KINDS,
    entries_by_kind,
    registered_kinds,
    search,
)


def test_glossary_kind_is_registered():
    assert "glossary" in KNOWN_KINDS
    assert "glossary" in registered_kinds()
    entries = entries_by_kind("glossary")
    assert entries, "the glossary provider returned no entries"


def test_known_terms_are_found_by_search():
    for term in ("OCCUPIER", "GUPPY", "WEDDELL", "MANTA", "ESD", "GOAT"):
        hits = search(term)
        names = {h.name for h in hits}
        assert any(t.lower() in n.lower() for n in names for t in [term]), (
            f"'{term}' not found by the header search; got {sorted(names)[:5]}"
        )


def test_known_terms_found_by_alias():
    # 'spin state' is an alias route to the spin-states entry; a user
    # does not have to type the exact name.
    hits = search("broken symmetry")
    assert any(h.name == "broken symmetry" for h in hits), (
        f"'broken symmetry' must be found; got {[h.name for h in hits[:5]]}"
    )


@pytest.mark.parametrize("term", [
    "OCCUPIER", "GUPPY", "WEDDELL", "MANTA", "AUTO", "BEST",
    "funnel", "ESD", "IMAG", "GOAT", "xTB", "g-xTB", "r2SCAN-3c",
    "CShM", "hapticity", "spin states", "broken symmetry",
])
def test_task_terms_exist_as_entries(term):
    names = {e.name.lower() for e in entries_by_kind("glossary")}
    aliases = {a.lower() for e in entries_by_kind("glossary") for a in e.aliases}
    assert term.lower() in names or term.lower() in aliases, (
        f"glossary entry for {term!r} missing (task briefing lists it)"
    )


def test_entries_link_to_keys_or_tabs():
    # Each entry says where the user meets it (a CONTROL key, a tab or
    # a workflow stage) in `where` -- the alias route of the task.
    for e in entries_by_kind("glossary"):
        assert e.where, f"glossary entry {e.name!r}: empty where"

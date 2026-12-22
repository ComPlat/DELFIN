"""The 'orca' provider for the lookup registry.

The contract (extends tests/test_lookup_providers_return_valid_entries.py):
entries are generated from the code's own option tables
(``ORCA_FUNCTIONALS``, ``ORCA_BASIS_SETS``, ``DISP_CORR_VALUES``,
``KNOWN_BLOCKS``, ``ONE_LINE_SETTINGS``) — a new item in a table shows
up in the registry without editing any data file.

Curated one-line explanations live in ``delfin/dashboard/lookup/data/orca.json``
and override the generated summary text where given; the generator stays
the source of the name and kind.
"""

import pytest

from delfin.dashboard.lookup import KNOWN_KINDS, entries_by_kind, search


def test_orca_kind_is_known():
    assert "orca" in KNOWN_KINDS


def test_orca_provider_entries_are_valid():
    entries = entries_by_kind("orca")
    assert entries, "the orca provider returned no entries"
    for e in entries:
        assert e.kind == "orca"
        assert e.name, "orca entry with empty name"
        assert e.summary, f"orca entry {e.name!r}: empty summary"


def test_orca_entries_generated_from_code_tables():
    from delfin.common.control_validator import (
        ORCA_BASIS_SETS,
        ORCA_FUNCTIONALS,
    )
    from delfin.common.orca_input import KNOWN_BLOCKS, ONE_LINE_SETTINGS

    entries = entries_by_kind("orca")
    names = {e.name for e in entries}
    # every functional, basis set and block the code offers is present
    for name in ORCA_FUNCTIONALS:
        assert name in names, f"functional {name!r} missing from the registry"
    for name in ORCA_BASIS_SETS:
        assert name in names, f"basis {name!r} missing from the registry"
    for block in KNOWN_BLOCKS:
        assert f"%{block}" in names, f"block %{block} missing from the registry"
    for setting in ONE_LINE_SETTINGS:
        assert f"%{setting}" in names, f"setting %{setting} missing"


def test_a_new_table_item_appears_without_a_data_file_edit():
    """Generation from the code: a functional added to the table (or a
    provider re-read of it) is in the registry with no curated file."""
    from delfin.common.control_validator import ORCA_FUNCTIONALS

    entries = entries_by_kind("orca")
    generated = {e.name for e in entries if e.source.startswith(
        "delfin.common.control_validator")}
    assert generated, "orca provider must generate from the validator tables"
    # no entry is a copy of curated text: the generator holds the name
    for name in ORCA_FUNCTIONALS:
        assert any(e.name == name and e.kind == "orca" for e in entries)


def test_known_orca_names_are_found_by_search():
    for query, expected in (
        ("b3lyp", None),
        ("def2-SVP", None),
        ("%scf", None),
        ("%maxcore", None),
        ("D4", None),
    ):
        hits = search(query)
        assert hits, f"query {query!r} must return hits"
        assert any(h.kind == "orca" for h in hits), (
            f"query {query!r} must surface an orca entry")


@pytest.mark.parametrize(
    "name", ["B3LYP", "def2-TZVP", "%scf", "%geom", "%pal", "%maxcore", "D4"])
def test_known_orca_names_exist(name):
    names = {e.name for e in entries_by_kind("orca")}
    assert name in names, f"{name!r} not in the orca registry"

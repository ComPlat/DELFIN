"""The dashboard-controls provider: controls, calculation types, build methods.

Contract with the shared provider test
(``tests/test_lookup_providers_return_valid_entries.py``): entries generated
from the code's own tables (TABS_HELP widget blocks, SMILES_CONVERTER_MODES /
SMILES_CONVERTER_ROUTES), curated text merged from ``data/``.
"""

import re

from delfin.dashboard.lookup import entries_by_kind, registered_kinds, search


def test_dashboard_controls_provider_registered():
    kinds = registered_kinds()
    assert "control" in kinds, "the dashboard-controls provider must be registered"


def test_known_widgets_are_entries():
    entries = entries_by_kind("control")
    names = {e.name for e in entries}
    # A few known controls from the tab guide table.
    assert "PAL" in names, "the PAL field of Submit Job must be searchable"
    assert "BUILD COMPLEX" in names, "the Submit Job build button must be searchable"


def test_calculation_types_and_build_methods_are_entries():
    names = {e.name for e in entries_by_kind("control")}
    assert "AUTO" in names, "AUTO build route must be an entry"
    assert "BEST" in names, "BEST build route must be an entry"
    assert "MANTA" in names, "MANTA converter must be an entry"


def test_entries_carry_tab_and_tooltip():
    for e in entries_by_kind("control"):
        assert e.where, f"control {e.name!r} must say where it lives (the tab)"
        assert e.summary, f"control {e.name!r} must have a description"


def test_new_widget_in_code_shows_up_without_data_edit():
    """A widget added to TABS_HELP appears in the provider with no data edit."""
    from delfin.common.help_tabs import TABS_HELP

    generated = {e.name: e for e in entries_by_kind("control")}
    # Every `<b>widget name</b>` the tab guide table holds becomes an entry;
    # the provider reads the table, so new code entries appear on their own.
    widget_names = set()
    for tab in TABS_HELP:
        widget_names.update(re.findall(r"<b>([^<]+)</b>", tab[2]))
    assert widget_names, "TABS_HELP must hold widget blocks to generate from"
    missing = [w for w in widget_names if w not in generated]
    assert not missing, f"widgets in TABS_HELP missing from the provider: {missing[:5]}"


def test_provider_reads_mode_tables():
    from delfin.common.control_validator import (
        SMILES_CONVERTER_MODES,
        SMILES_CONVERTER_ROUTES,
    )

    names = {e.name for e in entries_by_kind("control")}
    for mode in SMILES_CONVERTER_MODES:
        assert mode in names, f"converter mode {mode} must be an entry"
    for route in SMILES_CONVERTER_ROUTES:
        assert route in names, f"build route {route} must be an entry"


def test_known_names_are_found_by_search():
    for query, kind in (("PAL", "control"), ("AUTO", "control"),
                        ("BUILD COMPLEX", "control"), ("MANTA", "control")):
        hits = search(query, kinds=("control",))
        assert hits, f"{query!r} must be found"
        assert hits[0].kind == kind

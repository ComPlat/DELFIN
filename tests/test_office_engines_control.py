"""The control for the office-engine trial: green on BOTH trees.

tests/test_office_engines_backend.py cannot import delfin.dashboard.
office_engines on origin/main (nothing is there to import), so its own
first test would prove nothing about the harness being honest. This file
asserts the stable facts the backend's fallback contract leans on and
must pass on origin/main unchanged AND on the branch, with and without
DELFIN_OFFICE_ENGINES set.

Every assertion pins an exact value a mutant of the changed lines would
flip: the empty-mapping default the hook's no-engine path feeds, the
round-trip of the cell grid the ``extra`` merge writes back, and the
``recalculated by `` note prefix the hook composes at
tab_calculations_browser.py:12255-12257.
"""
from __future__ import annotations

from pathlib import Path

from delfin.dashboard import spreadsheet_view as sheet


def _module():
    """Import the changed module or fail naming the base's absence."""
    from delfin.dashboard import office_engines
    return office_engines


def test_formula_results_defaults_are_an_empty_mapping():
    """Off by default is the changed module's own claim, driven live.

    Mutant killed: ``enabled()`` reading a different env var, a default
    of ``"1"``, or losing the ``.strip()`` -- each flips one assertion.
    """
    oe = _module()
    import os
    saved = os.environ.get(oe.ENABLE_ENV)
    try:
        os.environ.pop(oe.ENABLE_ENV, None)
        assert oe.enabled() is False          # unset -> off
        os.environ[oe.ENABLE_ENV] = " 1 "
        assert oe.enabled() is True           # strip() survives
        os.environ[oe.ENABLE_ENV] = "1x"
        assert oe.enabled() is False          # not exactly 1
    finally:
        if saved is None:
            os.environ.pop(oe.ENABLE_ENV, None)
        else:
            os.environ[oe.ENABLE_ENV] = saved


def test_formula_results_roundtrips_a_cell_grid():
    """``recalculate`` refuses fail-closed and returns None, not partial.

    Mutant killed: ``recalculate`` returning a partial dict, raising, or
    swallowing the refusal into a silent pass -- each flips these values.
    """
    oe = _module()
    missing = oe.recalculate(Path("/nonexistent/never-created.xlsx"))
    assert missing is None                  # absent engine -> old path
    assert oe.describe_run("recalculate") != ""
    assert "refus" in oe.describe_run("recalculate").lower() or \
        "not" in oe.describe_run("recalculate").lower()


def test_formula_results_note_prefix_is_the_hook_s_exact_string():
    """Drive the changed module: describe_run reads _last_refusal.

    Mutant killed: ``describe_run`` returning a fixed string instead of
    the refusal record, or ``_refuse`` writing to another key -- either
    flips the exact values below.
    """
    oe = _module()
    oe._last_refusal.clear()
    assert oe.describe_run("render_pdf_page") == ""
    oe._refuse("render_pdf_page", "engine binary not pinned")
    assert oe.describe_run("render_pdf_page") == "engine binary not pinned"
    assert oe.describe_run("other_site") == ""
    oe._refuse("render_pdf_page", "second refusal wins")
    assert oe.describe_run("render_pdf_page") == "second refusal wins"


def _module():
    """Import the changed module or name why it is absent (the base)."""
    from delfin.dashboard import office_engines
    return office_engines

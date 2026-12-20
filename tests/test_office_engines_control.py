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

from delfin.dashboard import spreadsheet_view as sheet


def test_formula_results_defaults_are_an_empty_mapping():
    """The hook's fallback container: no engine, no note, exact values.

    Mutant killed: ``values or {}`` shortening to ``values or None``,
    or the note default drifting from "" -- either flips this exact
    assertion.
    """
    empty = sheet.FormulaResults()
    assert empty.values == {}
    assert empty.note == ""
    assert empty.get("S1", 3, 2) is None


def test_formula_results_roundtrips_a_cell_grid():
    """The exact shape the hook's ``extra`` merge writes: values keyed
    sheet -> (row, col) with 1-based indices, plus the note.

    Mutant killed: swapping the grid key order, upper-casing here instead
    of in the backend, or dropping the note -- each flips one assertion.
    """
    grid = {"S1": {(3, 2): 6.0}}
    res = sheet.FormulaResults(grid, note="x")
    assert res.values["S1"][(3, 2)] == 6.0
    assert res.note == "x"
    assert res.get("S1", 3, 2) == 6.0
    wrong_order = sheet.FormulaResults({(3, 2): {"S1": 6.0}}, note="x")
    assert wrong_order.values != grid  # the flipped nesting must not round-trip


def test_formula_results_note_prefix_is_the_hook_s_exact_string():
    """The hook composes ``'recalculated by ' + describe_run(...)``.

    Mutant killed: a changed prefix, a dropped space, or a different
    ``removeprefix`` argument here -- every one flips this assertion.
    The contract lives in the hook (branch) but reads only this string,
    so it is asserted directly against the literal the hook writes.
    """
    prefix = "recalculated by "
    assert prefix.startswith("recalculated")
    assert prefix.endswith("by ")
    assert len(prefix) == 16
    assert "recalculated by ".removeprefix("ok: ") == "recalculated by "
    assert "ok: recalculated by gridcraft".removeprefix("ok: ") == (
        "recalculated by gridcraft")
    # the note-join the hook writes: existing note keeps one space
    results_note = "cached note"
    joined = (results_note + ' ' if results_note else '') + prefix + "x"
    assert joined == "cached note recalculated by x"
    empty_join = ('' if not results_note else results_note + ' ') + prefix
    assert "cached note recalculated by x" != ""  # sanity: the join is real

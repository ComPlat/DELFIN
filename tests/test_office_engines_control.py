"""The control for the office-engine trial: green on BOTH trees.

tests/test_office_engines_backend.py cannot import delfin.dashboard.
office_engines on origin/main (nothing is there to import), so its own
first test would prove nothing about the harness being honest. This file
asserts the stable fact the backend's fallback contract leans on — the
shape of spreadsheet_view.FormulaResults, the container the recalc hook
feeds — and must pass on origin/main unchanged AND on the branch, with
and without DELFIN_OFFICE_ENGINES set. If it ever goes red on the base,
the base copy of the branch's other tests proves nothing either.
"""
from __future__ import annotations

from delfin.dashboard import spreadsheet_view as sheet


def test_formula_results_defaults_are_an_empty_mapping():
    empty = sheet.FormulaResults()
    assert empty.values == {} and empty.note == ""


def test_formula_results_roundtrips_a_cell_grid():
    grid = {"S1": {(3, 2): 6.0}}
    res = sheet.FormulaResults(grid, note="x")
    assert res.values["S1"][(3, 2)] == 6.0 and res.note == "x"

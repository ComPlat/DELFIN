"""A string read from a calculation folder never becomes a spreadsheet formula.

Input: a calculation whose DELFIN_Data.json carries formula-like strings --
``input.smiles = "=cmd|' /C calc'!A0"``, ``final.E_ox = "=1+2"``,
``E_ref = "+1+cmd"``, ``metadata.functional = "@SUM(1+1)"`` -- next to a
real negative number, exported through the results overview's CSV and XLSX
writers.

Output: no XLSX cell is a formula cell -- the hostile text is kept verbatim
as a string cell -- and no CSV field starts with a formula trigger (``=``,
``+``, ``-``, ``@``, TAB, CR) unless it is a whole number; the hostile text
is there behind an apostrophe. A negative number stays a number: an XLSX
numeric cell, the plain ``-0.42`` in the CSV, and a numeric STRING such as
``-1234.567890`` from a custom regex column is not given an apostrophe.

Why: openpyxl stores any string that starts with ``=`` as a formula, and a
spreadsheet program evaluates a CSV field that starts with one of the
triggers. Both writers wrote such strings raw (CWE-1236).
"""

from __future__ import annotations

import csv
import io
import json
import os

import pytest

from delfin.analysis import results_overview as ro
from delfin.dashboard import tab_results_overview as tab

TRIGGERS = ("=", "+", "-", "@", "\t", "\r")


def _calc(tmp_path):
    d = tmp_path / "calc_a"
    d.mkdir()
    (d / "initial.xyz").write_text(
        "3\nCO2\nC 0.0 0.0 0.0\nO 1.16 0.0 0.0\nO -1.16 0.0 0.0\n",
        encoding="utf-8")
    (d / "DELFIN_Data.json").write_text(json.dumps({
        "input": {"smiles": "=cmd|' /C calc'!A0"},
        "metadata": {"functional": "@SUM(1+1)", "basis_set": "def2-SVP",
                     "solvent": "dmf", "charge": 0},
        "computed": {"redox_potentials": {
            "E_ref": "+1+cmd",
            "final": {"E_ox": "=1+2", "E_red": -0.42}}},
    }), encoding="utf-8")
    return str(d)


def _is_number(text):
    try:
        float(text)
    except ValueError:
        return False
    return True


class _Ctx:
    def __init__(self, root):
        self.calc_dir = root
        self.archive_dir = os.path.join(root, "no_archive")


def _panel(tmp_path):
    calc = _calc(tmp_path)
    panel = tab.ResultsOverviewPanel(_Ctx(str(tmp_path)))
    panel._table = ro.build_table(
        [calc], ["redox_E_ox", "redox_E_red", "redox_E_ref", "method"],
        custom_columns=[{"id": "custom_0", "label": "=evil()",
                         "type": "jsonpath", "pattern": "input.smiles",
                         "occurrence": "first"}])
    return panel


def test_the_neutraliser_prefixes_strings_and_leaves_numbers():
    from delfin.common.spreadsheet_cells import neutralise_formula

    for bad in ("=1+2", "+1+cmd", "-cmd", "-1/1 bs 1,1", "@SUM(A1)",
                "\t=1", "\r=1"):
        assert neutralise_formula(bad) == "'" + bad
    for good in ("C1=CC=CC=C1", "O=C=O", "", "plain", "1/2",
                 "-1234.567890", "+1", "-0.42"):
        assert neutralise_formula(good) == good
    for number in (-0.42, 0, 3, None):
        assert neutralise_formula(number) is number


def test_the_csv_has_no_field_a_spreadsheet_would_run(tmp_path):
    panel = _panel(tmp_path)
    text = panel._table_bytes_csv().decode("utf-8-sig")
    rows = list(csv.reader(io.StringIO(text), delimiter=";"))
    fields = [f for row in rows for f in row]
    # A field that is a plain number ("-0.42") is a number, not a formula.
    assert not [f for f in fields
                if f.startswith(TRIGGERS) and not _is_number(f)], fields
    # The text itself survives, shown as text.
    assert "'=cmd|' /C calc'!A0" in fields
    assert "'=1+2" in fields
    assert "'+1+cmd" in fields
    assert "'=evil()" in fields
    # A real negative number is written as the number, not as text.
    assert "-0.42" in text and "'-0.42" not in text


@pytest.mark.parametrize("with_2d", [True, False])
def test_the_xlsx_has_no_formula_cell(tmp_path, with_2d):
    openpyxl = pytest.importorskip("openpyxl")
    panel = _panel(tmp_path)
    panel._show_2d._trait_values["value"] = with_2d
    wb = openpyxl.load_workbook(io.BytesIO(panel._table_bytes_xlsx()))
    cells = [c for row in wb.active.iter_rows() for c in row]
    formulas = [c.value for c in cells if c.data_type == "f"]
    assert not formulas, formulas
    values = [c.value for c in cells]
    # Kept verbatim -- no apostrophe that was never part of the data --
    # as string cells that a spreadsheet program shows and never runs.
    assert "=1+2" in values and "'=1+2" not in values
    assert "+1+cmd" in values and "'+1+cmd" not in values
    assert all(c.data_type == "s" for c in cells if c.value == "=1+2")
    # E_red stays a number a reader can compute with.
    numeric = [c.value for c in cells if c.data_type == "n" and c.value is not None]
    assert -0.42 in numeric, numeric


def test_a_failure_after_the_walk_is_reported_not_left_scanning(tmp_path,
                                                                monkeypatch):
    """The scan runs in a thread at startup; an exception after the walk
    (filling the list) left the status at "Scanning ..." for good."""
    panel = _panel(tmp_path)
    monkeypatch.setattr(tab, "list_calculations",
                        lambda roots: [{"label": "a"}])     # no "path" key
    panel._on_rescan()
    assert "failed" in panel._status.value, panel._status.value


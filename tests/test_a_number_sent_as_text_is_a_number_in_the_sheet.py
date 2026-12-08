"""A model sends 3 as "3"; a new table must still add up to 15, not 0."""

from __future__ import annotations

import shlex
import sys

import pytest

openpyxl = pytest.importorskip("openpyxl")

from delfin.agent import office as O  # noqa: E402


def _rows(path, sheet=None):
    wb = openpyxl.load_workbook(path)
    ws = wb[sheet] if sheet else wb.active
    return [[c.value for c in r] for r in ws.iter_rows()]


def test_a_new_table_holds_numbers(tmp_path):
    p = tmp_path / "w.xlsx"
    out = O.create_sheet(p, [["Tag", "Wert"], ["Mo", "3"], ["Di", "5"],
                             ["Mi", "7"], ["", "=SUM(B2:B4)"]])
    assert [r[1] for r in _rows(p)] == ["Wert", 3, 5, 7, "=SUM(B2:B4)"]
    assert out["notes"] == []


@pytest.mark.parametrize("sent, stored", [
    (["1,5", "2,25"], [1.5, 2.25]),
    (["1.5", "-2.25"], [1.5, -2.25]),
    (["1.265,85", "3"], [1265.85, 3]),
    ([3, "5"], [3, 5]),
    (["0", "0,5"], [0, 0.5]),
])
def test_amounts_are_read_as_written(tmp_path, sent, stored):
    p = tmp_path / "w.xlsx"
    O.create_sheet(p, [["Wert"], *[[v] for v in sent]])
    assert [r[0] for r in _rows(p)][1:] == stored


@pytest.mark.parametrize("values", [
    ["01234", "76131"],             # a postcode keeps its zero
    ["+49721", "+49722"],           # a phone number
    ["4006381333931", "12"],        # a barcode
    ["3", "A4"], ["3", "n/a"],      # labels
    ["2026-12-03", "2026-12-04"],
    ["R-1", "R-2"],
    ["1e5", "2e5"], ["50%", "60%"],
])
def test_a_label_stays_as_it_was_sent(tmp_path, values):
    p = tmp_path / "w.xlsx"
    O.create_sheet(p, [["Wert"], *[[v] for v in values]])
    assert [r[0] for r in _rows(p)][1:] == values


def test_a_value_that_reads_two_ways_is_not_guessed_but_named(tmp_path):
    p = tmp_path / "w.xlsx"
    out = O.create_sheet(p, [["Wert"], ["1.265"], ["2.300"]])
    assert [r[0] for r in _rows(p)][1:] == ["1.265", "2.300"]
    assert "'Wert'" in out["notes"][0] and "TEXT" in out["notes"][0]


def test_a_csv_is_written_as_sent(tmp_path):
    p = tmp_path / "w.csv"
    O.create_sheet(p, [["Wert"], ["1,50"], ["3"]])
    assert '"1,50"' in p.read_text(encoding="utf-8-sig")


def test_rows_added_to_a_number_column_are_numbers(tmp_path):
    p = tmp_path / "w.xlsx"
    O.create_sheet(p, [["Tag", "Wert"], ["Mo", 3], ["Di", 5]])
    O.edit_sheet(p, append_rows=[["Mi", "7"]])
    O.edit_sheet(p, append_records=[{"Tag": "Do", "Wert": "1,5"}])
    assert _rows(p)[3:] == [["Mi", 7], ["Do", 1.5]]


def test_rows_added_to_a_text_column_stay_text(tmp_path):
    p = tmp_path / "w.xlsx"
    O.create_sheet(p, [["Nr"], ["A1"], ["B2"]])
    O.edit_sheet(p, append_rows=[["007"]])
    assert _rows(p)[3] == ["007"]


def test_the_automatic_test_run_uses_the_python_that_has_pytest(tmp_path):
    from delfin.agent import api_client as A
    (tmp_path / "mod.py").write_text("x = 1\n")
    (tmp_path / "test_mod.py").write_text(
        "import mod\ndef test_x():\n    assert mod.x\n")
    for cmd in (A._detect_test_command(tmp_path),
                A._scoped_test_cmd_for_edits([str(tmp_path / "mod.py")],
                                             str(tmp_path))):
        assert shlex.split(cmd)[:3] == [sys.executable, "-m", "pytest"]

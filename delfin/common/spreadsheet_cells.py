"""Cell values that a spreadsheet program shows as text, never runs.

A spreadsheet program reads a cell that starts with ``=``, ``+``, ``-`` or
``@`` as a formula, in a CSV file as much as in an XLSX one, and openpyxl
stores such a string as a formula cell. Values written by DELFIN's
exporters come from files on disk (DELFIN_Data.json, folder names, custom
column matches), so a value like ``=cmd|' /C calc'!A0`` or
``=HYPERLINK("http://...")`` would run in the reader's spreadsheet program
(CWE-1236, "CSV injection"). A leading TAB or CR is in the same class:
some programs strip it and then read the rest as a formula.

Two writers, two rules, because the formats differ:

* CSV has no cell types, so the rule is the OWASP one: a STRING that starts
  with one of those characters gets a leading apostrophe -- unless the whole
  string is a number (``-1234.567890`` from a custom regex column), which a
  program reads as that number and never as a formula. An apostrophe there
  turned the column into text (measured 2026-12-08).
* XLSX has cell types. openpyxl evaluates nothing but a leading ``=``, and
  the value is kept exactly as it is: ``as_text`` marks such a cell a string
  cell, so ``-1/1 bs 1,1`` and ``=1+2`` are both shown verbatim, without an
  apostrophe that was never part of the data.
"""

from __future__ import annotations

from typing import Any

#: First characters that make a spreadsheet program evaluate a cell.
FORMULA_TRIGGERS = ("=", "+", "-", "@", "\t", "\r")


def _is_number_text(value: str) -> bool:
    """Whether the whole string is a decimal number (``-1234.5``, ``+3``)."""
    try:
        float(value.strip())
    except ValueError:
        return False
    return value.strip().lower().lstrip("+-") not in ("nan", "inf",
                                                      "infinity")


def neutralise_formula(value: Any) -> Any:
    """A CSV cell: ``value`` with a leading apostrophe when it is a
    formula-like string that is not a number.

    Every other value -- numbers, None, a numeric string, a string that
    starts with anything else -- is returned unchanged.
    """
    if (isinstance(value, str) and value.startswith(FORMULA_TRIGGERS)
            and not _is_number_text(value)):
        return "'" + value
    return value


def as_text(cells: Any) -> None:
    """Mark every cell openpyxl took for a formula as a plain string cell.

    ``ws.append`` stores a string starting with ``=`` as a formula; the
    cell's type is set back to a string, so the value is written as text and
    never evaluated, with its characters unchanged.
    """
    for cell in cells:
        if getattr(cell, "data_type", None) == "f" and isinstance(
                cell.value, str):
            cell.data_type = "s"


__all__ = ["FORMULA_TRIGGERS", "as_text", "neutralise_formula"]

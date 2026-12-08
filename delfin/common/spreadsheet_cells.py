"""Cell values that a spreadsheet program shows as text, never runs.

A spreadsheet program reads a cell that starts with ``=``, ``+``, ``-`` or
``@`` as a formula, in a CSV file as much as in an XLSX one, and openpyxl
stores such a string as a formula cell. Values written by DELFIN's
exporters come from files on disk (DELFIN_Data.json, folder names, custom
column matches), so a value like ``=cmd|' /C calc'!A0`` or
``=HYPERLINK("http://...")`` would run in the reader's spreadsheet program
(CWE-1236, "CSV injection"). A leading TAB or CR is in the same class:
some programs strip it and then read the rest as a formula.

The rule here is the OWASP one: a STRING that starts with one of those
characters gets a leading apostrophe, so it is shown as the text it is.
Numbers are not strings and pass unchanged, so a real negative energy stays
a number a reader can compute with.
"""

from __future__ import annotations

from typing import Any

#: First characters that make a spreadsheet program evaluate a cell.
FORMULA_TRIGGERS = ("=", "+", "-", "@", "\t", "\r")


def neutralise_formula(value: Any) -> Any:
    """``value`` with a leading apostrophe when it is a formula-like string.

    Every other value -- numbers, None, a string that starts with anything
    else -- is returned unchanged.
    """
    if isinstance(value, str) and value.startswith(FORMULA_TRIGGERS):
        return "'" + value
    return value


__all__ = ["FORMULA_TRIGGERS", "neutralise_formula"]

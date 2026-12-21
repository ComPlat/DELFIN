"""The note a table read carries when it shows a window, not the whole table.

Measured 2026-11-27, on a weak model in Code mode: a 737-row by 21-column
sheet was to be split into one sheet per value of one column. The model read
the sheet whole into the conversation -- ``read_document`` twice with
identical arguments, 277,880 characters each -- then copied the rows out
sheet by sheet with ``edit_sheet``.

The reader pages correctly and said so:

    showing rows 1-200 of 738 — pass start_row to page further

Paging is the right answer to "show me this region" and the wrong one to
"reformat/regroup/total this sheet", because every page travels through the
conversation. The row count that decides the instrument was already in the
sentence and the conclusion was not. So the note states the size, then BOTH
routes: paging for the rows next to these, a script for the whole table.

Lives here rather than in ``office.py``, which is at its size ceiling, and
is shared by the three places a window is reported: .xlsx, .ods and .csv.
"""

from __future__ import annotations


def paging_note(first_row: int, last_shown: int, total_rows: int) -> str:
    """The rows not shown, and BOTH ways of reaching them."""
    return (
        f"showing rows {first_row}-{last_shown} of {total_rows} — pass "
        f"start_row to page further, or for a job over every row (split it "
        f"into sheets, regroup it, copy it, total it) write a Python script "
        f"with openpyxl and run it with bash instead of reading the sheet "
        f"through here.")


__all__ = ["paging_note"]

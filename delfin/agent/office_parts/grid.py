"""Cell addresses and the text grid a sheet window is shown as.

Column letters, ``B7``-style references, cell formatting and clipping,
and :func:`render_grid`.

Moved unchanged out of ``delfin/agent/office.py``, which re-exports
every name, so ``from delfin.agent.office import X`` keeps working.
"""

from __future__ import annotations

import re
from typing import Any

from .formats import OfficeError


def column_letter(index: int) -> str:
    """1-based column index to spreadsheet letters (1 -> A, 27 -> AA).

    Local rather than ``openpyxl.utils`` so the CSV path stays usable
    without the spreadsheet backend installed.
    """
    if index < 1:
        raise OfficeError(f"column index must be >= 1, got {index}")
    out = ""
    while index:
        index, rem = divmod(index - 1, 26)
        out = chr(ord("A") + rem) + out
    return out


_CELL_RE = re.compile(r"^\s*([A-Za-z]{1,3})\s*([1-9][0-9]{0,6})\s*$")


def parse_cell(ref: str) -> tuple[int, int]:
    """``"B7"`` -> ``(row, column)`` = ``(7, 2)``, both 1-based."""
    m = _CELL_RE.match(str(ref or ""))
    if not m:
        raise OfficeError(
            f"{ref!r} is not a cell reference — expected a form like 'B7'")
    letters, digits = m.group(1).upper(), m.group(2)
    col = 0
    for ch in letters:
        col = col * 26 + (ord(ch) - ord("A") + 1)
    return int(digits), col


# ---------------------------------------------------------------------------
# Rendering
# ---------------------------------------------------------------------------

def _fmt(value: Any) -> str:
    if value is None:
        return ""
    if isinstance(value, float) and value.is_integer():
        return str(int(value))
    return str(value)


_CLIP_MARK = "…"


def _clip_cell(text: str, limit: int) -> str:
    """Shorten a cell and say that it was shortened.

    The grid is the only representation of a cell the model ever sees, so
    a silent cut made "Rechnung 2026-0001 Storno wegen Rücksend" —
    the first forty characters of a purpose line — indistinguishable
    from a value that really ends there. The model could then quote it
    back as the cell's content, or write it into an edit.
    """
    if limit <= 1 or len(text) <= limit:
        return text
    return text[:limit - 1] + _CLIP_MARK


def clipped_cell_count(rows: list[list[Any]], limit: int = 40) -> int:
    """How many cells the grid had to shorten — for the reader's notes.

    The per-cell mark says THAT a value is cut; this says how much of the
    table is affected, which is what decides whether the window can be
    trusted for anything but orientation.
    """
    n = 0
    for row in rows:
        for value in row:
            if len(_fmt(value)) > limit:
                n += 1
    return n


def render_grid(
    rows: list[list[Any]],
    *,
    first_row: int = 1,
    first_col: int = 1,
    max_cell_chars: int = 40,
) -> str:
    """Render cells as an addressable text grid.

    The column letters and row numbers are part of the output on purpose:
    the model has to be able to name a cell (``Daten!B7``) in a follow-up
    edit, and it can only do that if it saw the coordinates.
    """
    if not rows:
        return "(empty)"
    width = max(len(r) for r in rows)
    cells = [
        [_clip_cell(_fmt(r[i]), max_cell_chars) if i < len(r) else ""
         for i in range(width)]
        for r in rows
    ]
    headers = [column_letter(first_col + i) for i in range(width)]
    row_label_w = max(len(str(first_row + len(rows) - 1)), 3)
    col_w = [
        max(len(headers[i]), *(len(c[i]) for c in cells)) for i in range(width)
    ]
    out = [
        " " * row_label_w + " | "
        + " | ".join(headers[i].ljust(col_w[i]) for i in range(width))
    ]
    out.append("-" * len(out[0]))
    for n, row in enumerate(cells):
        label = str(first_row + n).rjust(row_label_w)
        out.append(
            label + " | "
            + " | ".join(row[i].ljust(col_w[i]) for i in range(width))
        )
    return "\n".join(out)

#!/usr/bin/env python3
"""Every span docs/ARCHITECTURE_CORE.md cites must hold the symbol it names.

The document states that its numbers "come from one run of that script on
this tree". A citation is only worth that sentence if the span still
contains the symbol: a range that points at a different function is worse
than no range, because a reader trusts it.

Red on a tree where the document has drifted from the modules it measures:
the citation then names a line that holds something else. The check is
semantic, not a pin on integers, so a tree that legitimately grows does
not fail it -- only a citation that no longer lands on its own symbol does.
"""
from __future__ import annotations

import json
import re
import subprocess
import sys
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]
SCRIPT = REPO / "scripts" / "dev" / "map_agent_core.py"
DOC = REPO / "docs" / "ARCHITECTURE_CORE.md"

#: ``name`` followed by ``file.py:start-end`` / ``:start``; the doc writes
#: the file once per row and then bare ``:start`` for the other symbols in
#: that row, so the bare form is anchored to the row's last full path.
CITE = re.compile(r"`?(?P<name>[A-Za-z_][A-Za-z0-9_]*)`?"
                  r"\s*(?:(?P<path>[A-Za-z0-9_/]+\.py))?"
                  r"\s*:(?P<start>\d+)(?:[–-](?P<end>\d+))?")


_MAP_CACHE: dict = {}


def _map() -> dict:
    """One mapper run per session: the report is the same for every test."""
    if not _MAP_CACHE:
        res = subprocess.run(
            [sys.executable, str(SCRIPT), "--repo", str(REPO),
             "--no-git", "--json", "-"],
            capture_output=True, text=True, timeout=1200)
        assert res.returncode == 0, res.stderr
        rep = json.loads(res.stdout)
        spans = {}
        for rec in rep["files"]:
            keyed = spans.setdefault(rec["path"], {})
            for sym in rec["symbols"]:
                end = sym["lineno"] + (sym.get("lines") or 0)
                keyed[sym["name"]] = (sym["lineno"], end)
        _MAP_CACHE["spans"] = spans
        _MAP_CACHE["report"] = rep
    return _MAP_CACHE["spans"]


def _resolve(path: str) -> str | None:
    """The document cites bare basenames (``api_client.py``); map them back."""
    spans = _map()
    if path in spans:
        return path
    for known in spans:
        if known.rsplit("/", 1)[-1] == path:
            return known
    return None


def _citations(text: str):
    """Yield (symbol, path, start, end) for the doc's own citations."""
    row_path = None
    for line in text.splitlines():
        for m in CITE.finditer(line):
            if m.group("path"):
                row_path = m.group("path")
            if not row_path or not m.group("name"):
                continue
            yield (m.group("name"), row_path,
                   int(m.group("start")),
                   int(m.group("end") or m.group("start")))


def test_every_cited_span_holds_the_symbol_it_names():
    spans = _map()
    checked, wrong = 0, []
    for name, path, start, end in _citations(DOC.read_text()):
        full = _resolve(path)
        table = spans.get(full) if full else None
        if not table or name not in table:
            # A name the mapper does not report (a local, a module constant)
            # cannot be checked this way; it is not a span claim.
            continue
        real_start, real_end = table[name]
        checked += 1
        if not (real_start <= start and end <= real_end):
            wrong.append(f"{path}:{start}-{end} cites {name}, "
                         f"which spans {real_start}-{real_end}")
    assert checked >= 10, f"only {checked} citations were checkable; the parser went blind"
    assert not wrong, (
        "the document cites spans that no longer hold the symbol they name "
        "(a reader trusts these):\n  " + "\n  ".join(wrong))


def test_the_table_matches_one_run_of_the_mapper():
    """The headline table is the document's claim; it must equal the measurement."""
    spans = _map()
    text = DOC.read_text()
    rows = {}
    for line in text.splitlines():
        m = re.match(r"\|\s*`(delfin/agent/[a-z_]+\.py)`\s*\|(.+)\|\s*$", line)
        if m:
            cells = [c.strip().replace(",", "") for c in m.group(2).split("|")]
            rows[m.group(1)] = cells
    assert rows, "the document carries no measured table; the parser went blind"
    _map()
    rep = _MAP_CACHE["report"]
    by_path = {f["path"]: f for f in rep["files"]}
    wrong = []
    for path, cells in rows.items():
        rec = by_path.get(path)
        if not rec:
            continue
        lines_, symbols = cells[0], cells[1]
        if int(lines_) != rec["n_lines"]:
            wrong.append(f"{path}: document says {lines_} lines, "
                         f"the mapper measures {rec['n_lines']}")
        if int(symbols) != rec["n_symbols"]:
            wrong.append(f"{path}: document says {symbols} symbols, "
                         f"the mapper measures {rec['n_symbols']}")
    assert not wrong, ("the document's table is not one run of the mapper:\n  "
                       + "\n  ".join(wrong))

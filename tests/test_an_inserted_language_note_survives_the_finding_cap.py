"""An inserted non-English line is reported even when legacy lines fill the cap.

``_language_hint_for_write`` documented that ``inserted`` restricts the
report to the text the caller just wrote, "so untouched legacy lines are
never re-reported". But it ran the capped scan (three findings) over the
WHOLE file first and filtered to the inserted text afterwards: a file whose
first three non-English comments are legacy lines swallowed the cap, and a
new non-English line added below them got no advisory note at all.

Driven through the product path: the local tool executor's ``edit_file`` on
a file whose legacy lines already fill the three-finding cap.
"""

from __future__ import annotations

from pathlib import Path

import pytest

from delfin.agent.api_client import KitToolPermissions, _doc_executor
from delfin.agent.local_tools.code_language import (
    _language_hint_for_write as _direct_hint_for_write)

NOTE_MARKER = "non-English text in code"

#: Four German comment lines -- one more than the three-finding cap.
LEGACY = (
    "# Das ist alt.\n"
    "# Die Datei hier.\n"
    "# Noch ein Fehler.\n"
    "# Der Wert wird berechnet.\n"
)


@pytest.fixture
def workspace(tmp_path) -> Path:
    ws = tmp_path / "ws"
    ws.mkdir()
    return ws


@pytest.fixture
def perms(workspace) -> KitToolPermissions:
    return KitToolPermissions(workspace=workspace, mode="bypassPermissions")


def _note(out: str) -> str:
    idx = out.find("\n\nNote: " + NOTE_MARKER)
    return out[idx:] if idx >= 0 else ""


def _edit(perms, name: str, content: str, old: str, new: str) -> str:
    _doc_executor.execute("write_file", {"path": name, "content": content}, perms)
    _doc_executor.execute("read_file", {"path": name}, perms)
    return _doc_executor.execute("edit_file", {
        "path": name, "old_string": old, "new_string": new}, perms)


def test_changed_code_language_line_directly():
    """Direct call into the changed module (duty reach check): the inserted
    filter inside ``_language_hint_for_write`` must report the new line even
    when legacy lines already fill the cap."""
    text = LEGACY + "# Neuer Kommentar: die Ausgabe\nx = 2\n"
    out = _direct_hint_for_write(
        Path("legacy.py"), text,
        inserted=["# Neuer Kommentar: die Ausgabe\nx = 2"])
    assert NOTE_MARKER in out
    assert "Neuer Kommentar" in out
    assert "Das ist alt" not in out


def test_edit_below_the_cap_of_legacy_german_lines_is_still_flagged(perms):
    """RED on base: the three legacy lines consumed the cap before the
    ``inserted`` filter, so the new German line got no note."""
    out = _edit(perms, "legacy.py", LEGACY + "x = 1\n",
                "x = 1", "# Neuer Kommentar: die Ausgabe\nx = 2")
    assert NOTE_MARKER in out, out
    assert "Neuer Kommentar" in _note(out)
    assert "Das ist alt" not in _note(out)


def test_multi_edit_below_the_cap_of_legacy_german_lines_is_still_flagged(perms):
    """Sibling site: ``multi_edit`` passes the same ``inserted`` list."""
    _doc_executor.execute(
        "write_file",
        {"path": "legacy2.py", "content": LEGACY + "a = 1\nb = 2\n"}, perms)
    _doc_executor.execute("read_file", {"path": "legacy2.py"}, perms)
    out = _doc_executor.execute("multi_edit", {
        "path": "legacy2.py",
        "edits": [{"old_string": "b = 2",
                   "new_string": "# Zeile wird spaeter entfernt\nb = 2"}],
    }, perms)
    assert NOTE_MARKER in out, out
    assert "Zeile wird" in _note(out)


def test_edit_under_the_cap_still_flags_the_new_line(perms):
    """Control (green on both sides): the ordinary case under the cap."""
    out = _edit(perms, "short.py", "# Das ist alt.\nx = 1\n",
                "x = 1", "# Neuer Kommentar: die Ausgabe\nx = 2")
    assert NOTE_MARKER in out, out
    assert "Neuer Kommentar" in _note(out)


def test_notebook_edit_below_the_cap_of_legacy_german_lines_is_flagged(perms):
    """Sibling site: the notebook scan gets the same predicate, so a code
    cell whose legacy lines fill the cap still reports the inserted line."""
    import json
    content = json.dumps({
        "cells": [
            {"cell_type": "code", "source": LEGACY, "outputs": [],
             "execution_count": None, "metadata": {}},
            {"cell_type": "code", "source": "x = 1", "outputs": [],
             "execution_count": None, "metadata": {}},
        ],
        "metadata": {}, "nbformat": 4, "nbformat_minor": 5,
    }, indent=1)
    out = _edit(perms, "cap.ipynb", content, "x = 1",
                "# Neuer Kommentar: die Ausgabe")
    assert NOTE_MARKER in out, out
    assert "Neuer Kommentar" in _note(out)

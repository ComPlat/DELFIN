"""A number sent as text becomes a number only when it unambiguously is one.

The first version of this change asked a looser question — "does this text
hold nothing but digits and separators?" — and answered yes to a version
(``1.2.3`` became 123), a German date (``3.12.2026`` became 3122026), an
address (``192.168.1.1`` became 19216811), a list (``1,2,3`` became 123) and
a nineteen-digit decimal that a float cannot hold (it came back as a
different number, with nothing said). A label appended to a column of
amounts went the same way — ``007`` became 7, ``+49721`` became 49721 — and
a header cell that read as a year put that year inside ``SUM(B:B)``.

Every case below is measured through ``create_sheet`` / ``edit_sheet`` or
the ``edit_sheet`` tool the model actually calls, because the question is
what lands in the cell, not what a helper returns.
"""

from __future__ import annotations

import json

import pytest

openpyxl = pytest.importorskip("openpyxl")

from delfin.agent import office as O  # noqa: E402
from delfin.agent.api_client import (  # noqa: E402
    KitToolPermissions, _DocToolExecutor)


def _rows(path, sheet=None):
    wb = openpyxl.load_workbook(path)
    ws = wb[sheet] if sheet else wb.active
    try:
        return [[c.value for c in r] for r in ws.iter_rows()]
    finally:
        wb.close()


def _perms(ws):
    perms = KitToolPermissions(workspace=str(ws))
    perms.mode = "acceptEdits"
    perms.task_session_id = "num-rework"
    return perms


# ---------------------------------------------------------------------------
# 1. Text that is not a number stays text, whatever it is shaped like
# ---------------------------------------------------------------------------

_NOT_A_NUMBER = [
    ("1.2.3", "a version"),
    ("2.10.1", "a version, sorted the way a person sorts them"),
    ("3.12.2026", "a German date"),
    ("31.07.2026", "a German date with a two-digit day"),
    ("192.168.1.1", "an address"),
    ("1,2,3", "a list"),
    ("1.23.4", "a malformed version"),
    ("1.2.3.4", "an address with four groups"),
    ("0.12345678901234567891", "twenty significant digits"),
    ("1234567890123456789", "nineteen digits"),
]


@pytest.mark.parametrize("sent,what", _NOT_A_NUMBER)
def test_a_text_that_is_not_a_number_is_stored_as_it_was_sent(
        tmp_path, sent, what):
    p = tmp_path / "w.xlsx"
    O.create_sheet(p, [["Wert"], [sent], [sent]])
    assert _rows(p)[1:] == [[sent], [sent]], (
        f"{what} was stored as a number")


@pytest.mark.parametrize("sent,what", _NOT_A_NUMBER)
def test_appending_one_to_a_number_column_does_not_make_it_a_number(
        tmp_path, sent, what):
    p = tmp_path / "w.xlsx"
    O.create_sheet(p, [["Wert"], [1], [2]])
    out = O.edit_sheet(p, append_rows=[[sent]])
    assert _rows(p)[-1] == [sent], f"{what} was stored as a number"
    assert any("unreadable" in n for n in out["notes"]), (
        f"the row was left as text and the run did not say so: {out['notes']}")


# ---------------------------------------------------------------------------
# The control: what IS one number still becomes one
# ---------------------------------------------------------------------------

@pytest.mark.parametrize("sent,stored", [
    ("1.234.567", 1234567),        # German grouping
    ("1,234,567", 1234567),        # English grouping
    ("1.234.567,89", 1234567.89),  # German grouping and decimals
    ("1,234,567.89", 1234567.89),  # English grouping and decimals
    ("1234567", 1234567),          # ungrouped
    ("-12.5", -12.5),
    ("1,5", 1.5),
    ("0,5", 0.5),
    ("0", 0),
    ("1.234,560", 1234.56),
])
def test_a_number_a_convention_reads_is_still_stored_as_a_number(
        tmp_path, sent, stored):
    """The control: the strictness must not cost a real figure."""
    p = tmp_path / "w.xlsx"
    O.create_sheet(p, [["Wert"], [sent], [sent]])
    got = _rows(p)[1:]
    assert got == [[stored], [stored]], f"{sent!r} did not survive as a number"


# ---------------------------------------------------------------------------
# 2. One label rule, in the one place all three write paths reach
# ---------------------------------------------------------------------------

_LABELS = [
    ("007", "an article number keeps its zeros"),
    ("+49721", "a phone number keeps its plus"),
    ("4006381333931", "a barcode"),
    ("01234", "a postcode"),
]


@pytest.mark.parametrize("sent,what", _LABELS)
def test_a_label_appended_to_a_number_column_stays_text(tmp_path, sent, what):
    p = tmp_path / "w.xlsx"
    O.create_sheet(p, [["Wert"], [1], [2]])
    out = O.edit_sheet(p, append_rows=[[sent]])
    assert _rows(p)[-1] == [sent], f"{what} was stored as a number"
    assert any("label" in n for n in out["notes"]), out["notes"]


@pytest.mark.parametrize("sent,what", _LABELS)
def test_a_label_written_into_a_numeric_cell_stays_text(tmp_path, sent, what):
    p = tmp_path / "w.xlsx"
    O.create_sheet(p, [["Wert"], [1], [2]])
    out = O.edit_sheet(p, edits=[{"cell": "A2", "value": sent}])
    assert _rows(p)[1] == [sent], f"{what} was stored as a number"
    assert any("label" in n for n in out["notes"]), out["notes"]


@pytest.mark.parametrize("sent,what", _LABELS)
def test_a_label_addressed_by_key_stays_text(tmp_path, sent, what):
    p = tmp_path / "w.xlsx"
    O.create_sheet(p, [["Beleg", "Betrag"], ["R-001", 1], ["R-002", 2]])
    out = O.edit_sheet(p, key_column="Beleg",
                       updates=[{"key": "R-001", "set": {"Betrag": sent}}])
    assert _rows(p)[1][1] == sent, f"{what} was stored as a number"
    assert any("label" in n for n in out["notes"]), out["notes"]


def test_the_label_rule_is_the_same_one_for_all_three_paths(tmp_path):
    """One rule, not one per write path.

    ``append_records`` was never touched by the first version, so it kept
    the same silent reinterpretation the other three paths had.
    """
    p = tmp_path / "w.xlsx"
    O.create_sheet(p, [["Beleg", "Betrag"], ["R-001", 1], ["R-002", 2]])
    out = O.edit_sheet(p, append_records=[{"Beleg": "R-003", "Betrag": "007"}])
    assert _rows(p)[-1] == ["R-003", "007"]
    assert any("label" in n for n in out["notes"]), out["notes"]


# ---------------------------------------------------------------------------
# 3. A header row stays a header
# ---------------------------------------------------------------------------

def test_a_header_cell_that_reads_as_a_number_stays_text(tmp_path):
    """``["Item", "2025"]`` is a header, and a year in it is part of a name.

    As a number, ``SUM(B:B)`` counts the header — the total of the column
    is then wrong by a year, and the sheet shows nothing unusual.
    """
    p = tmp_path / "w.xlsx"
    O.create_sheet(p, [["Item", "2025"], ["a", "1"], ["b", "2"]])
    assert _rows(p)[0] == ["Item", "2025"]


def test_a_table_without_a_header_keeps_its_first_row_as_numbers(tmp_path):
    """The exception, and the reason the rule is 'every cell' not 'any'."""
    p = tmp_path / "w.xlsx"
    O.create_sheet(p, [["2025", "1999"], ["1", "2"]])
    assert _rows(p) == [[2025, 1999], [1, 2]]


def test_a_numeric_header_beside_a_word_header_is_not_data(tmp_path):
    """One cell that is not a number settles row 0 as a header."""
    p = tmp_path / "w.xlsx"
    O.create_sheet(p, [["Jahr", "2025"], ["a", "1"]])
    assert _rows(p)[0] == ["Jahr", "2025"]


# ---------------------------------------------------------------------------
# 4. The note a mixed column writes names both conventions
# ---------------------------------------------------------------------------

def test_an_even_split_names_both_conventions(tmp_path):
    """It read "1 like decimal_point, 1 like decimal_point" — one name twice.

    ``max()`` and ``min()`` of a one-item tie pick the same key, so the
    sentence told the model nothing it could act on.
    """
    convention, why = O.detect_number_convention(["1.5", "1,5"])
    assert convention == O.AMBIGUOUS
    assert O.DECIMAL_POINT in why and O.DECIMAL_COMMA in why, why
    assert "decimal_point (" in why and "decimal_comma (" in why, why


def test_both_conventions_are_named_when_one_side_wins(tmp_path):
    convention, why = O.detect_number_convention(
        ["1,234.50", "12,50", "1.234,50"])
    assert convention == O.AMBIGUOUS
    assert "2 value(s) look like decimal_comma" in why, why
    assert "1 like decimal_point" in why, why


def test_a_mixed_column_in_a_new_table_says_which_two_readings(tmp_path):
    p = tmp_path / "w.xlsx"
    out = O.create_sheet(p, [["Wert"], ["1,234.50"], ["1.234,50"]])
    note = " ".join(out["notes"])
    assert O.DECIMAL_POINT in note and O.DECIMAL_COMMA in note, note


# ---------------------------------------------------------------------------
# 5. The note reaches the model, through the tool it called
# ---------------------------------------------------------------------------

def test_the_create_tool_passes_the_notes_through(tmp_path):
    """``create=true`` built its own empty ``notes`` list.

    Everything the reader learned about the new file — a column stored as
    TEXT, a header kept as text — was dropped on the floor before the model
    saw it. The tool's answer is the only place it could ever have read it.
    """
    ws = tmp_path / "OFFICE"
    ws.mkdir()
    out = json.loads(_DocToolExecutor()._dispatch(
        "edit_sheet", {"path": str(ws / "neu.xlsx"), "create": True,
                       "append_rows": [["Wert"], ["1.234"], ["2.500"]]},
        _perms(ws)))
    assert out.get("status") == "ok", out
    assert out.get("notes"), (
        "the new file's column was stored as TEXT and the tool said nothing")
    assert "TEXT" in " ".join(out["notes"]), out["notes"]


def test_the_edit_tool_says_why_a_label_stayed_text(tmp_path):
    ws = tmp_path / "OFFICE"
    ws.mkdir()
    book = ws / "bestand.xlsx"
    O.create_sheet(book, [["Beleg", "Betrag"], ["R-001", 1], ["R-002", 2]])
    ex = _DocToolExecutor()
    perms = _perms(ws)
    ex.execute("read_document", {"path": str(book)}, perms)
    out = json.loads(ex._dispatch(
        "edit_sheet",
        {"path": str(book), "append_records": [{"Beleg": "R-003",
                                                "Betrag": "007"}]},
        perms))
    assert out.get("status") == "ok", out
    assert "label" in " ".join(out.get("notes") or []), out


# ---------------------------------------------------------------------------
# 6. A total reads the label the write path kept, not the number it hides
# ---------------------------------------------------------------------------

def test_a_total_reports_a_label_row_unreadable_not_its_hidden_number(
        tmp_path):
    """``007`` stored as text is 7 to any parser — and the write path's
    note promises a total will NOT quietly use it.

    Measured 2026-12-08 in the real run of this PR (probe
    ``label-stays-text``, branch side): the write kept ``"007"`` as text
    with the note, and the next ``sum_column`` read it as 7 each —
    14.0 from two label rows, counted 2 of 6. The note said those rows
    would be reported unreadable. This pins the same rule the write path
    holds: ``_label_reason`` decides, and a label is skipped with its
    reason, never summed. Driven through ``sum_column``, the entry point
    ``_execute_sum_column`` calls.
    """
    book = tmp_path / "labels.xlsx"
    O.create_sheet(
        book, [["Beleg", "Betrag"],
               ["A-001", "3"],
               ["A-002", "5"],
               ["A-003", "007"],
               ["A-004", "+49721"]])
    result = O.sum_column(book, "Betrag")
    # The labels are named as unreadable, not summed:
    assert "007" in result["skipped"], result["skipped"]
    assert "+49721" in result["skipped"], result["skipped"]
    # Only the two real amounts are in the total:
    assert result["total"] == pytest.approx(8.0)
    assert result["counted"] == 2
    # And the note says why, in the words the write path used:
    note = " ".join(result["notes"])
    assert "label" in note, note


# ---------------------------------------------------------------------------
# 7. The automatic test run uses DELFIN's own Python, not a PATH `python`
# ---------------------------------------------------------------------------

def test_the_scoped_test_command_names_delfin_own_interpreter(tmp_path):
    """A bare ``python`` is whatever the cage's PATH names first.

    On a host where that is a system interpreter without pytest, a green
    edit came back as a failed test run and the model went looking for a
    virtualenv until its time was up. The command now names the interpreter
    DELFIN runs under, exactly as ``test_runner``'s pytest command does.
    """
    import shlex
    import sys

    from delfin.agent import api_client as A

    ws = tmp_path / "proj"
    (ws / "tests").mkdir(parents=True)
    (ws / "mod.py").write_text("x = 1\n")
    (ws / "tests" / "test_mod.py").write_text(
        "import mod\ndef test_x():\n    assert mod.x\n")
    for cmd in (A._detect_test_command(ws),
                A._scoped_test_cmd_for_edits([str(ws / "mod.py")], str(ws))):
        assert cmd, "the command was not built at all"
        assert shlex.split(cmd)[:3] == [sys.executable, "-m", "pytest"], cmd


def test_the_auto_verify_run_actually_reaches_that_interpreter(
        tmp_path, monkeypatch):
    """The helper is not the claim: the turn path has to pass it on.

    ``_run_auto_verify`` builds its own command in two branches, and a
    helper nothing calls would leave both as they were.
    """
    import sys

    from delfin.agent import api_client as A

    ws = tmp_path / "proj"
    (ws / "tests").mkdir(parents=True)
    (ws / "mod.py").write_text("x = 1\n")
    (ws / "tests" / "test_mod.py").write_text(
        "import mod\ndef test_x():\n    assert mod.x\n")
    seen: list = []

    def fake_run(cmd, workspace, timeout, perms=None):
        seen.append(cmd)
        return "", False

    monkeypatch.setattr(A, "_run_test_command", fake_run)
    monkeypatch.setattr(A, "_auto_verify_confinement", lambda perms: "bwrap")
    status: dict = {}
    A._run_auto_verify([str(ws / "mod.py")], "smart", "", str(ws),
                       status=status, perms=_perms(ws))
    assert seen, "no test run happened"
    assert seen[0].startswith(sys.executable), (
        f"the turn path ran {seen[0]!r} instead of DELFIN's own interpreter")

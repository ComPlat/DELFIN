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


def test_a_mixed_column_in_a_new_table_says_which_two_readings(tmp_path):
    p = tmp_path / "w.xlsx"
    out = O.create_sheet(p, [["Wert"], ["1,234.50"], ["1.234,50"]])
    note = " ".join(out["notes"])
    assert O.DECIMAL_POINT in note and O.DECIMAL_COMMA in note, note


# ---------------------------------------------------------------------------
# 5. The note reaches the model, through the tool it called
# ---------------------------------------------------------------------------

def test_the_create_tool_passes_the_notes_through(tmp_path):
    """The notes the reader wrote survive the tool's own answer.

    This is the end-to-end control for the notes this change writes: the
    model only ever sees them here, so a note that never reaches the tool's
    answer is a note that does not exist. It is green on the base as well --
    the base already propagated notes -- and it is kept because it proves
    the carrier, not the new sentence. "TEXT" is asserted rather than the
    wording of a label, precisely so it does not re-assert this change.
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

    On a read only the leading zero marks a label (section 14): the
    postcode ``01234`` is the second label here, where a phone number with
    its plus sign stood before the read path took the plus as a sign.
    """
    book = tmp_path / "labels.xlsx"
    O.create_sheet(
        book, [["Beleg", "Betrag"],
               ["A-001", "3"],
               ["A-002", "5"],
               ["A-003", "007"],
               ["A-004", "01234"]])
    result = O.sum_column(book, "Betrag")
    # The labels are named as unreadable, not summed:
    assert "007" in result["skipped"], result["skipped"]
    assert "01234" in result["skipped"], result["skipped"]
    # Only the two real amounts are in the total:
    assert result["total"] == pytest.approx(8.0)
    assert result["counted"] == 2
    # And the note says why, in the words the write path used:
    note = " ".join(result["notes"])
    assert "label" in note, note


# ---------------------------------------------------------------------------
# 8. The limits that keep a number a number
#
# The two parametrizations below carry an explicit ``id``: pytest otherwise
# builds the case id from the parameter values, whose decimal points put a
# dot in the JUnit name, and a report reader that splits ``classname.name``
# on dots then reads the case as never run. The id is the fix; the values
# and the assertions are unchanged.
#
# Each of the four sections below pins a boundary the change introduced and
# no test held: a mutation of that one line changed no observable behaviour
# under the suite as it stood. They are measured through ``create_sheet`` /
# ``edit_sheet`` -- the write path a model actually takes -- so the cell is
# the evidence, not a helper's return value.
# ---------------------------------------------------------------------------

_SIGNIFICANT = [
    # The label rule refuses more than eleven integer digits, so a long
    # integer never reaches this limit. A fraction does, and that is where
    # a float has to be able to hold every digit the person wrote.
    pytest.param("0.12345678901234", 14, id="14-significant-digits"),
    pytest.param("0.123456789012345", 15, id="15-significant-digits"),
]

_PAST_A_FLOAT = [
    # (past the limit, its near side, the case id) -- the near side travels
    # with the case so the control cannot drift from what it controls.
    pytest.param("0.1234567890123456", "0.123456789012345", 15,
                 "sixteen significant digits", id="16-significant-digits"),
    pytest.param("0.12345678901234567891", "0.12345678901234", 14,
                 "twenty significant digits", id="20-significant-digits"),
]


@pytest.mark.parametrize("sent,near,near_significant,what", _PAST_A_FLOAT)
def test_a_figure_a_float_cannot_hold_stays_the_text_it_was(
        tmp_path, sent, near, near_significant, what):
    """Stored as a float it would come back as a DIFFERENT number.

    0.12345678901234567891 came back as 0.12345678901234568 -- digits
    changed, nothing raised, and no reader could see it. A value the
    format cannot carry stays the characters it was sent as.

    The first half is the case's own control, in the same test so that no
    test exists here whose near side could pass on a build without the
    change: one digit short of the limit, the same write path stores a
    float, and the value comes back unchanged. Without it the assertion
    below would also hold for a rule that refused every long figure.
    """
    assert len(near.replace("0.", "").lstrip("0")) == near_significant
    p_near = tmp_path / "near.xlsx"
    O.create_sheet(p_near, [["Wert"], [near]])
    held = _rows(p_near)[1][0]
    assert isinstance(held, float), (
        f"{near_significant} digits were stored as {held!r}: the near side of "
        f"the limit is broken, so this case measures the wrong boundary")
    assert held == float(near), (
        f"{near_significant} digits did not survive a float round trip")

    p = tmp_path / "w.xlsx"
    O.create_sheet(p, [["Wert"], [sent]])
    stored = _rows(p)[1][0]
    assert stored == sent, f"{what} was stored as {stored!r}"


_THE_DOCUMENTED_CASE = (
    "0.12345678901234567891", "0.12345678901234568")


def test_the_case_the_limit_exists_for_loses_digits_as_a_float(tmp_path):
    """The measured case, asserted on both sides of the limit.

    It is the value in the module docstring. Stored as a float it is a
    different number; the change keeps the characters instead. Both halves
    are asserted, so neither can drift from the other.
    """
    sent, as_a_float = _THE_DOCUMENTED_CASE
    assert repr(float(sent)) == as_a_float, (
        "the documented loss changed, so the case no longer measures it")
    p = tmp_path / "w.xlsx"
    O.create_sheet(p, [["Wert"], [sent]])
    assert _rows(p)[1][0] == sent, "the digits were not kept"


# The integer side of the same rule: the label check's boundary.
_ELEVEN_DIGITS = "12345678901"
_TWELVE_DIGITS = "123456789012"


def test_eleven_digits_before_a_separator_is_still_a_number(tmp_path):
    """An amount, not an account number: one digit short of the label rule."""
    p = tmp_path / "w.xlsx"
    O.create_sheet(p, [["Betrag"], [1], [2]])
    out = O.edit_sheet(p, append_rows=[[_ELEVEN_DIGITS]])
    assert _rows(p)[-1] == [int(_ELEVEN_DIGITS)], (
        f"a twelve-digit-safe amount was refused: {out['notes']}")
    assert not any("label" in n for n in out["notes"]), out["notes"]


def test_twelve_digits_before_a_separator_is_a_label(tmp_path):
    """One more digit and it is an account number, not a figure.

    The characters a number discards are the point only once the run is
    long enough to be an identifier -- which is why the rule counts digits
    rather than refusing every long value.
    """
    p = tmp_path / "w.xlsx"
    O.create_sheet(p, [["Betrag"], [1], [2]])
    out = O.edit_sheet(p, append_rows=[[_TWELVE_DIGITS]])
    assert _rows(p)[-1] == [_TWELVE_DIGITS], (
        "a twelve-digit identifier was stored as a number")
    assert any("label" in n for n in out["notes"]), out["notes"]


# ---------------------------------------------------------------------------
# 9. A value that reads two ways is refused, not guessed
# ---------------------------------------------------------------------------

def test_an_ambiguous_value_in_a_number_column_is_refused(tmp_path):
    """``1.234`` is a thousand and a bit or one and a quarter.

    Picking one silently moves the figure without moving anything a
    reader can see, so the write is refused and the message says both
    readings. Reached through ``edit_sheet``, the path the tool takes.
    """
    p = tmp_path / "w.xlsx"
    O.create_sheet(p, [["Betrag"], [1], [2]])
    with pytest.raises(O.OfficeError) as caught:
        O.edit_sheet(p, append_rows=[["1.234"]])
    message = str(caught.value)
    assert "two different numbers" in message, message
    assert "1.265,85" in message and "1,265.85" in message, message
    assert _rows(p)[-1] == [2], "the refused value was written anyway"


def test_a_settled_column_reads_the_value_it_holds(tmp_path):
    """The other side: with the column's convention known, ``1.234`` is read.

    ``1,5`` and ``2,5`` settle the column as decimal_comma, so the third
    value is 1234 and not 1.234. A refusal here would be the rule costing
    a real figure -- the control for the test above.
    """
    p = tmp_path / "w.xlsx"
    O.create_sheet(p, [["Wert"], ["1,5"], ["2,5"], ["1.234"]])
    assert _rows(p)[1:] == [[1.5], [2.5], [1234]]


# ---------------------------------------------------------------------------
# 10. A first row is data only when EVERY cell of it is a number
# ---------------------------------------------------------------------------

def test_a_boolean_in_the_first_row_keeps_that_row_a_header(tmp_path):
    """``True`` is not a number here, and it is not silently a 1 either.

    It marks the first row as a header like any other non-numeric cell: the
    rest of that row stays exactly as it was sent, and the body below it is
    converted as usual.
    """
    p = tmp_path / "w.xlsx"
    O.create_sheet(p, [[True, "2025"], ["1", "2"]])
    assert _rows(p) == [[True, "2025"], [1, 2]]


def test_a_name_in_the_first_cell_keeps_a_year_beside_it_text(tmp_path):
    """One word settles the whole row, not just its own cell.

    Row 0 is a header if ANY cell is not a number, so the ``2025`` next to
    ``Jahr`` stays a name too -- otherwise a year sits inside ``SUM(B:B)``
    while the sheet shows nothing unusual.
    """
    p = tmp_path / "w.xlsx"
    O.create_sheet(p, [["Jahr", "2025"], ["a", "1"]])
    assert _rows(p)[0] == ["Jahr", "2025"]


# ---------------------------------------------------------------------------
# 11. Both readings are named when an even split decides nothing
# ---------------------------------------------------------------------------

def test_an_even_split_names_each_convention_with_its_example(tmp_path):
    """One name twice is the bug: ``max`` and ``min`` of a tie agree.

    The note has to say which two readings are in play, and show what each
    one looks like -- a bare "decimal_point" twice told the model nothing it
    could act on.
    """
    convention, why = O.detect_number_convention(["1.5", "1,5"])
    assert convention == O.AMBIGUOUS
    assert "1 value(s) look like decimal_point (1,234.50)" in why, why
    assert "1 like decimal_comma (1.234,50)" in why, why


def test_the_side_that_wins_is_named_first(tmp_path):
    """Order is the finding: two votes for one convention, one for the other."""
    convention, why = O.detect_number_convention(
        ["1,234.50", "12,50", "1.234,50"])
    assert convention == O.AMBIGUOUS
    assert "2 value(s) look like decimal_comma (1.234,50)" in why, why
    assert "1 like decimal_point (1,234.50)" in why, why


# ---------------------------------------------------------------------------
# 12. A space or an apostrophe inside a number only groups its thousands
#
# Measured 2026-12-08 in the review of this change: the noise rule stripped
# a space and an apostrophe wherever they stood, so "1 2 3" was stored as
# 123 and "12 34" as 1234, with no note. Before the change those cells
# stayed text.
# ---------------------------------------------------------------------------

@pytest.mark.parametrize("sent", [
    pytest.param("1 2 3", id="three-numbers"),
    pytest.param("12 34", id="two-numbers"),
    pytest.param("1'2'3", id="apostrophes-not-in-threes"),
    pytest.param("1 23 456", id="a-group-of-two"),
    pytest.param("1234 567", id="a-head-of-four"),
    pytest.param("1 234 567", id="two-kinds-of-space"),
])
def test_a_space_that_does_not_group_thousands_keeps_the_text(tmp_path, sent):
    p = tmp_path / "w.xlsx"
    O.create_sheet(p, [["Wert"], [sent], [sent]])
    assert _rows(p)[1:] == [[sent], [sent]], f"{sent!r} was stored as a number"


@pytest.mark.parametrize("sent,stored", [
    pytest.param("1 234 567", 1234567, id="spaces-in-threes"),
    pytest.param("1 234", 1234, id="narrow-no-break-space"),
    pytest.param("1'234.5", 1234.5, id="swiss-apostrophe"),
    pytest.param("1 234,56", 1234.56, id="spaces-and-a-decimal-comma"),
    pytest.param("€ 12,50", 12.5, id="a-currency-sign-and-a-space"),
    pytest.param("1.234,56", 1234.56, id="german-grouping"),
    pytest.param("1,234,567.89", 1234567.89, id="english-grouping"),
])
def test_a_space_that_groups_thousands_is_still_a_number(tmp_path, sent,
                                                        stored):
    """The control: the same rule must not cost a grouped figure."""
    p = tmp_path / "w.xlsx"
    O.create_sheet(p, [["Wert"], [sent], [sent]])
    assert _rows(p)[1:] == [[stored], [stored]], (
        f"{sent!r} did not survive as a number")


def test_a_total_does_not_read_two_numbers_as_one(tmp_path):
    """The read path asks the same body question: ``12 34`` is not 1234."""
    p = tmp_path / "w.csv"
    p.write_text("Wert\n12 34\n5\n", encoding="utf-8")
    result = O.sum_column(p, "Wert")
    assert result["total"] == pytest.approx(5.0), result
    assert "12 34" in result["skipped"], result["skipped"]


# ---------------------------------------------------------------------------
# 13. An append asks each column once, not each cell
#
# Measured 2026-12-08: 1000 appended rows of 10 took 3.08 s against 0.26 s
# before the change, because the column check scanned up to 500 rows for
# every cell. Counted here, not timed: a call count does not depend on the
# machine.
# ---------------------------------------------------------------------------

def _count_column_checks(monkeypatch):
    calls = []
    real = O._column_is_numeric

    def counting(ws, col_index, skip_row):
        calls.append(col_index)
        return real(ws, col_index, skip_row)

    monkeypatch.setattr(O, "_column_is_numeric", counting)
    return calls


def test_appended_rows_ask_each_column_once(tmp_path, monkeypatch):
    p = tmp_path / "w.xlsx"
    O.create_sheet(p, [["A", "B", "C", "D"], [1, 2, 3, 4]])
    calls = _count_column_checks(monkeypatch)
    O.edit_sheet(p, append_rows=[[str(i)] * 4 for i in range(200)])
    assert sorted(calls) == [1, 2, 3, 4], (
        f"{len(calls)} column checks for 4 columns")
    assert _rows(p)[-1] == [199] * 4, "the rows were not converted"


def test_appended_records_ask_each_column_once(tmp_path, monkeypatch):
    p = tmp_path / "w.xlsx"
    O.create_sheet(p, [["A", "B"], [1, 2]])
    calls = _count_column_checks(monkeypatch)
    O.edit_sheet(p, append_records=[{"A": str(i), "B": str(i)}
                                    for i in range(200)])
    assert sorted(calls) == [1, 2], f"{len(calls)} column checks for 2 columns"
    assert _rows(p)[-1] == [199, 199], "the records were not converted"


# ---------------------------------------------------------------------------
# 14. On a read, a plus sign is a sign and a long integer is a figure
#
# Measured 2026-12-08: a CSV delta column "+5, -3, 1" totalled -2 (the "+5"
# skipped as a phone number; 3 before the change), a twelve-digit figure was
# left out, and "  007" was summed because the label check saw the spaces.
# ---------------------------------------------------------------------------

def _csv_total(tmp_path, column, text):
    p = tmp_path / "t.csv"
    p.write_text(text, encoding="utf-8")
    return O.sum_column(p, column)


def test_a_plus_sign_on_a_read_is_a_signed_figure(tmp_path):
    result = _csv_total(tmp_path, "Delta", "Delta\n+5\n-3\n1\n")
    assert result["total"] == pytest.approx(3.0), result
    assert result["skipped"] == [], result["skipped"]


def test_a_twelve_digit_integer_on_a_read_is_in_the_total(tmp_path):
    """The read takes it exactly; refusing it would drop a real row."""
    result = _csv_total(tmp_path, "Big", "Big\n123456789012\n1\n")
    assert result["total"] == pytest.approx(123456789013.0), result
    assert result["skipped"] == [], result["skipped"]


def test_a_leading_zero_behind_spaces_is_still_a_label(tmp_path):
    result = _csv_total(tmp_path, "Pad", "Pad\n5\n\"  007\"\n")
    assert result["total"] == pytest.approx(5.0), result
    assert [s.strip() for s in result["skipped"]] == ["007"], result


# ---------------------------------------------------------------------------
# 15. A label that keeps a column of figures text says so
# ---------------------------------------------------------------------------

def test_a_label_that_keeps_a_new_column_text_is_named(tmp_path):
    """``["+3", "-2", "+5"]`` stayed text with no note; SUM then read 0."""
    p = tmp_path / "w.xlsx"
    out = O.create_sheet(p, [["Delta"], ["+3"], ["-2"], ["+5"]])
    assert _rows(p)[1:] == [["+3"], ["-2"], ["+5"]]
    note = " ".join(out["notes"])
    assert "'Delta'" in note and "TEXT" in note and "'+3'" in note, note


def test_a_column_of_words_needs_no_note(tmp_path):
    """The control: a column with no figure in it is text by intent."""
    p = tmp_path / "w.xlsx"
    out = O.create_sheet(p, [["Item", "Code"], ["a", "007"], ["b", "008"]])
    assert out["notes"] == [], out["notes"]


# ---------------------------------------------------------------------------
# 16. Rows below a header-only sheet are a new table's body
#
# Measured 2026-12-08: "3" and "4" appended below a header stayed text, as
# no column held a number yet to call it numeric.
# ---------------------------------------------------------------------------

def test_rows_appended_below_a_header_only_sheet_become_numbers(tmp_path):
    p = tmp_path / "w.xlsx"
    O.create_sheet(p, [["Tag", "Wert"]])
    O.edit_sheet(p, append_rows=[["Mo", "3"], ["Di", "4"]])
    assert _rows(p) == [["Tag", "Wert"], ["Mo", 3], ["Di", 4]]


def test_records_appended_below_a_header_only_sheet_become_numbers(tmp_path):
    p = tmp_path / "w.xlsx"
    O.create_sheet(p, [["Tag", "Wert"]])
    O.edit_sheet(p, append_records=[{"Tag": "Mo", "Wert": "3"},
                                    {"Tag": "Di", "Wert": "4"}])
    assert _rows(p) == [["Tag", "Wert"], ["Mo", 3], ["Di", 4]]


def test_rows_appended_to_an_empty_sheet_start_at_row_one(tmp_path):
    """Reading row 1 through ``iter_rows`` created its cells, so on an empty
    sheet the table went to row 2 under a blank row (CI 2026-12-08, the
    per-group sheet test). An existing empty sheet, not only a new one."""
    import openpyxl
    from delfin.agent import office
    p = tmp_path / "book.xlsx"
    openpyxl.Workbook().save(p)                   # one empty sheet, "Sheet"
    office.edit_sheet(p, append_rows=[["Name", "Wert"], ["a", "3"]])
    ws = openpyxl.load_workbook(p).active
    assert [list(r) for r in ws.values] == [["Name", "Wert"], ["a", 3]]

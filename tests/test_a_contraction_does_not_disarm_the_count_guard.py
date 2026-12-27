"""A contraction must not silence the count guards.

Red on origin/main for the reason named in each assertion. The field
replay (x-explore-4, re-checked 2026-12-26): an answer that says
"I've verified 31 PDF-Dateien" above a list of 29 produced no flag at
all from either count guard, because ``_is_quoted`` read the
apostrophe of the contraction "I've" as an open quotation mark and
skipped the count as "a rule being cited". The guards exist to catch
exactly that answer — one count stated, a shorter list shown.

The controls (a count inside a real quote) pass on main and on the
branch: they are the ordinary case the fix must not disturb.
"""

import delfin.agent.verify_guard as vg

_ITEMS = "\n".join(f"{i}. Datei_{i}.pdf" for i in range(1, 30))


def _text(lead):
    return lead + "\n\n" + _ITEMS


def test_contraction_above_a_shorter_list_is_still_flagged():
    # Red on main: the guard returns [] because the apostrophe of
    # "I've" is misread as an open quote for the rest of the line.
    pairs = vg.scan_for_count_vs_enumeration(
        _text("I've verified 31 PDF-Dateien:"))
    assert pairs == [(31, 29)], (
        "a contraction before the count must not disarm the guard")


def test_contraction_above_a_shorter_list_flagged_after_truncation():
    # Red on main for the same reason on the sibling guard.
    counts = vg.scan_for_counts_over_truncated_output(
        _text("I've verified 31 PDF-Dateien:"), ["read_file"])
    assert counts == ["31 PDF-Dateien"], (
        "the truncated-output guard must survive a contraction too")


def test_word_internal_apostrophe_is_not_a_quote_boundary():
    # Red on main: _is_quoted says the count sits inside a quote.
    body = "It doesn't matter: I verified 31 PDF-Dateien."
    assert not vg._is_quoted(body, body.index("31")), (
        "an English contraction is not a quotation mark")


def test_multiple_contractions_on_one_line_do_not_parity_cancel():
    # "doesn't" alone is odd -> flagged quoted on main; "doesn't" twice
    # is even -> NOT quoted, so main caught the second sentence but not
    # the first: the disarm depends on how many contractions precede.
    body = "It doesn't matter; it doesn't: I verified 31 PDF-Dateien."
    assert not vg._is_quoted(body, body.index("31"))


# ---- controls: a count inside a real quote is still not a claim ----
# These pass on origin/main and on the branch unchanged.

def test_double_quoted_count_control():
    assert vg.scan_for_count_vs_enumeration(
        _text('Ich habe "31 PDF-Dateien" verifiziert:')) == []


def test_backticked_count_control():
    assert vg.scan_for_count_vs_enumeration(
        _text("Ziel: `31 PDF-Dateien` laut Liste:")) == []


def test_single_quoted_count_still_quoted():
    # A real single-quoted span (opener at a word boundary, closer at
    # the end) must stay exempt — the fix narrows apostrophes to quote
    # delimiters, it does not remove them.
    assert vg.scan_for_count_vs_enumeration(
        _text("Ich habe '31 PDF-Dateien' verifiziert:")) == []


def test_typographic_quoted_count_control():
    assert vg.scan_for_count_vs_enumeration(
        _text("Ich habe \u201e31 PDF-Dateien\u201c verifiziert:")) == []


def test_a_closed_single_quoted_span_does_not_quote_the_rest_of_the_line():
    # A closed 'fast' span earlier on the line ends before the count: the
    # count after it is a claim, as it was before the contraction fix.
    body = "Use the 'fast' mode: I verified 31 PDF-Dateien."
    assert not vg._is_quoted(body, body.index("31"))
    pairs = vg.scan_for_count_vs_enumeration(
        _text("Im 'fast'-Modus habe ich 31 PDF-Dateien verifiziert:"))
    assert pairs == [(31, 29)]

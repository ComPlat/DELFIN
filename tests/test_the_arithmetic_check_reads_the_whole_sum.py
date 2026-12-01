"""The equation check reads the whole sum, and says it may be wrong.

Measured on the Pi on 2026-12-01 (Blablador, Hydrogen 1.0): the answer
said "96 + 18.14085054 + 15.99491462 = 130.13576516", which is right. The
scanner knew only "A +/- B = C", matched the last two terms, read
"18.14085054 + 15.99491462 = 130.13576516" and sent the model a correction
that called the equation wrong; the model then apologised for an error it
had not made, and the answer carried a second version.

Held here: a chain of any length is checked whole; a chain inside a larger
expression the scanner does not evaluate is left alone; and the correction
names what the check computed, says the check can misread, and asks the
model to keep a right equation instead of apologising.
"""
from __future__ import annotations

from delfin.agent.verify_guard import arithmetic_feedback, scan_for_wrong_arithmetic


def _eqs(text: str) -> list[str]:
    return [f.equation for f in scan_for_wrong_arithmetic(text)]


def test_the_right_molar_mass_of_the_pi_answer_is_not_flagged():
    assert _eqs("Molmasse: 96 + 18.14085054 + 15.99491462 = 130.13576516 g/mol") == []


def test_a_wrong_three_term_sum_is_flagged_whole():
    eqs = _eqs("M = 96 + 18.14085054 + 15.99491462 = 120.13576516 g/mol")
    assert eqs == ["96 + 18.14085054 + 15.99491462 = 120.13576516"]


def test_chains_with_minus_and_brackets_are_read_in_order():
    assert _eqs("10 - 2 - 3 = 5") == []
    assert _eqs("10 - 2 - 3 = 15") == ["10 - 2 - 3 = 15"]
    assert _eqs("E = 1.5 + (-0.25) - 0.25 = 1.0") == []


def test_a_fragment_of_a_larger_expression_is_left_alone():
    # Read as "48 + 18 = 114" the fragment is wrong; the whole is right.
    assert _eqs("2 × 48 + 18 = 114") == []
    assert _eqs("2 * 48 + 18 = 114") == []
    assert _eqs("the sum 3.5 + 1.5 = 5 · 2 per unit") == []


def test_the_correction_says_what_it_computed_and_lets_a_right_equation_stand():
    text = arithmetic_feedback(scan_for_wrong_arithmetic("1.5 + 2.25 = 4.75"))
    assert "'1.5 + 2.25 = 4.75'" in text and "3.75" in text
    assert "can misread" in text
    assert "do not apologise" in text
    assert "do not hold" not in text


def test_a_long_run_of_terms_is_scanned_in_linear_time():
    """The scanner runs on every answer. An open-ended chain made each
    start position re-read the rest of the text (36 kB: 10.7 s); the
    bounded chain reads it once."""
    import time
    text = "1,1 + " * 6000 + "= 5"
    start = time.perf_counter()
    scan_for_wrong_arithmetic(text)
    assert time.perf_counter() - start < 2.0

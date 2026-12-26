"""A grouped thousands figure must be read as the number it states.

Red on origin/main for the reason named in each assertion. The field
replay (x-explore-4, re-checked 2026-12-26): "Die Frequenz liegt bei
1.650,4 cm-1." was matched as the claim "4 cm-1" — a digit the answer
never states — because the number token admitted only ONE separator
group, and the lookbehind blocked any start inside the token. The
consequence is not cosmetic: a correct answer whose 1650.4 the tools
really returned was flagged as an unsourced quantity, and the caveat
quoted the phantom "4 cm-1". The mirror "1,650.4 cm-1" lost its leading
group ("650.4 cm-1"), and "12.345,67 kcal/mol" became "67 kcal/mol".

The controls (plain decimals, the 1.234/1,650 ambiguity already
resolved by _claim_readings, version strings) pass on main and on the
branch: they are the ordinary cases the fix must not disturb.
"""

import delfin.agent.verify_guard as vg


def _claims(text, numbers=None):
    return [f.quantity for f in vg.scan_for_unsourced_quantities(
        text, numbers=numbers)]


def test_german_grouped_frequency_is_claimed_whole():
    # Red on main: the claim comes back as the fragment '4 cm-1'.
    assert _claims("Die Frequenz liegt bei 1.650,4 cm-1.",
                   numbers=[1.0, 2.0]) == ["1.650,4 cm-1"]


def test_german_grouped_frequency_grounds_the_real_value():
    # Red on main: the correct answer is flagged anyway, because the
    # fragment '4' is not 1650.4 and never can be.
    assert _claims("Die Frequenz liegt bei 1.650,4 cm-1.",
                   numbers=[1650.4, 1.0, 2.0]) == []


def test_english_grouped_frequency_keeps_its_leading_group():
    # Red on main: '650.4 cm-1' — the thousands digit is cut off, so a
    # pool carrying 1650.4 does not ground it and 650.4 does — the
    # wrong number excuses and the right one accuses.
    assert _claims("The frequency is 1,650.4 cm-1.",
                   numbers=[1650.4, 1.0, 2.0]) == []
    assert _claims("The frequency is 1,650.4 cm-1.",
                   numbers=[650.4, 1.0, 2.0]) == ["1,650.4 cm-1"], (
        "a grouped claim must not be grounded by its truncated fragment")


def test_grouped_decimal_kcal_readings_resolve_whole():
    # Red on main: readings("12.345,67") never saw the whole token.
    assert vg._claim_readings("12.345,67") == [(12345.67, 0.005)]


def test_grouped_kcal_claim_grounds_against_whole_value():
    assert _claims("Die Barriere betraegt 12.345,67 kcal/mol.",
                   numbers=[12345.67]) == []


# ---- controls: unchanged behaviour, green on main and on the branch ----

def test_plain_decimal_still_the_ordinary_case():
    assert _claims("The gap is 2.31 eV.", numbers=[9.9]) == ["2.31 eV"]
    assert _claims("The gap is 2.31 eV.", numbers=[2.31]) == []


def test_ambiguous_three_digit_reading_still_offers_both():
    # "1.234 eV" is one-and-a-bit or one-thousand-two-hundred-thirty-four;
    # either reading grounds it (the 2026 lesson _claim_readings keeps).
    assert vg._claim_readings("1.234") == [(1.234, 0.0005), (1234.0, 0.5)]
    assert _claims("The gap is 1.234 eV.", numbers=[1234.0]) == []
    assert _claims("The gap is 1.234 eV.", numbers=[1.234]) == []


def test_version_string_never_becomes_a_quantity():
    assert _claims("ORCA 6.0.1 prints it.", numbers=[9.9]) == []

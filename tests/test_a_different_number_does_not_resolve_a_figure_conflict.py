"""A different number must not 'address' a figure conflict.

Red on origin/main for the reason named in each assertion. The field
replay (x-explore-4, re-checked 2026-12-26): a conflict between 2.5 and
2.52 eV was reported as resolved by the correction "Der Wert ist 12.5
eV." — the old test asked only whether the digits "2.5" appeared
anywhere in the text, and 12.5 (or 32.52) contains them. The engine's
correction-turn gate (answer_caveats: the unresolved-conflict filter)
then never appended the caveat the gate exists to append.

The controls (the conflicted value stated, at either precision; prose
without a number) pass on main and on the branch: they are the ordinary
cases the fix must not disturb.
"""

import delfin.agent.verify_guard as vg

_FLAG = vg.FigureConflict(record="dye_a", field="gap_ev", values=(2.5, 2.52))


def test_a_number_merely_containing_the_digits_does_not_resolve_it():
    # Red on main: "2.5" is a substring of "12.5" -> reported addressed.
    assert not vg.conflict_is_addressed(_FLAG, "Der Wert ist 12.5 eV."), (
        "12.5 is not 2.5; the conflict is still open")


def test_a_longer_number_ending_in_the_value_does_not_resolve_it():
    # Red on main for the same reason on the second value's digits.
    assert not vg.conflict_is_addressed(_FLAG, "Der Wert ist 32.52 eV.")


def test_a_number_starting_with_the_value_does_not_resolve_it():
    # Boundary control: "25.2" was already silent on main (its digits do
    # not contain "2.5"); it pins that the new whole-token match stays
    # exact rather than regressing to a prefix test.
    assert not vg.conflict_is_addressed(_FLAG, "Der Wert ist 25.2 eV.")


# ---- controls: green on main and on the branch ----

def test_stating_either_conflicted_value_resolves_it():
    assert vg.conflict_is_addressed(_FLAG, "Der Wert ist 2.52 eV.")
    assert vg.conflict_is_addressed(_FLAG, "Delivering 2.5 eV, the source.")


def test_the_value_written_to_more_digits_still_counts():
    # 2.500 is 2.5 stated to the .4f form the conflict reports at.
    assert vg.conflict_is_addressed(_FLAG, "Der Wert ist 2.5000 eV.")


def test_a_correction_at_the_four_decimal_form_still_resolves_it():
    # A value whose .6g spelling and .4f spelling differ as NUMBERS:
    # 2.5160073 reads .6g -> "2.51601" but .4f -> "2.5160", i.e. 2.516.
    # A correction stating 2.516 resolves the conflict through the .4f
    # form. Red on main: no reported form of 2.5160073 is a substring of
    # "2.516", so the old substring test returned False for a correction
    # that did state the value at its reported precision.
    flag = vg.FigureConflict(record="dye_b", field="gap_ev",
                            values=(2.5160073, 2.52))
    assert vg.conflict_is_addressed(flag, "Der Wert ist 2.516 eV."), (
        "2.516 is the .4f form of 2.5160073; the correction stated it")


def test_prose_without_a_number_still_does_not_resolve_it():
    assert not vg.conflict_is_addressed(
        _FLAG, "Ich habe die Werte verglichen und einen Grund gefunden.")


def test_negative_value_stated_unsigned_still_resolves_it():
    # Sign-insensitivity is the old behaviour (form.lstrip("-")) and
    # stays: the correction may drop the sign of a dipole magnitude.
    flag = vg.FigureConflict(record="m", field="dipole_debye",
                             values=(-2.31, -2.58))
    assert vg.conflict_is_addressed(flag, "Der Wert ist 2.31 Debye.")
    assert not vg.conflict_is_addressed(flag, "Der Wert ist 22.31 Debye.")

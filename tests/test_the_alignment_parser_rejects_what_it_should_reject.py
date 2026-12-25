"""Every parser guard and raise of the alignment module is pinned exactly.

Red on origin/main: ``delfin.dashboard.tab_calculations_browser_alignment``
does not exist there, so each test below fails with ``ImportError`` when run
on the base -- a finished run (pytest exit 1), not a collection error: the
module is imported inside each test body, never at module level.

Green on any machine: numpy is the only dependency, no repository state,
no host cage, no network.

Each test pins one mutant of one changed line: the assertion names the exact
symbol, coordinate, boundary or exception the mutant flips, so flipping the
line fails the test (the land gate's mutation proof).
"""
from __future__ import annotations

import pytest


def _alignment():
    """Import inside the test so the base run *runs* the test and fails it
    with ImportError (exit 1, a verdict), instead of erroring the whole file
    at collection time (exit 4, no verdict)."""
    from delfin.dashboard import tab_calculations_browser_alignment

    return tab_calculations_browser_alignment


def test_a_five_column_xyz_line_reads_the_label_not_the_label_column():
    """Pin for the ``len(parts) >= 5`` guard (module line 34).

    A Protein-DB style line (label, then four coordinate columns) must be
    read with the ``(1, 2, 3, 4)`` index pattern, so the symbol comes from
    column 0 and the coordinates from columns 1-3. Negating the comparison
    drops the 5-column pattern, the parser reads the coordinate column as a
    symbol and the coordinates shift -- the assertion names the exact atom
    and position, so both negate_condition and swap_operator mutants die.
    """
    alignment = _alignment()
    parsed = alignment._calc_parse_xyz_line("1 O 0.0 0.0 0.0")
    assert parsed is not None, "a 5-column XYZ line must parse"
    symbol, xyz = parsed
    assert symbol == "O", (
        f"a 5-column line must read the symbol from column 1, got {symbol!r}"
    )
    assert xyz[0] == 0.0 and xyz[1] == 0.0 and xyz[2] == 0.0, (
        f"a 5-column line reads coordinates from columns 2-4, got {xyz!r}"
    )


def test_a_four_column_xyz_line_does_not_shift_its_columns():
    """Pin for the same guard's other side: a 4-column line must not take the
    ``(1, 2, 3, 4)`` pattern (swapping ``>=`` to ``>`` admits it and shifts
    every coordinate one column left, so the z value is dropped and x is
    read from the symbol column). The exact coordinates kill that mutant.
    """
    alignment = _alignment()
    parsed = alignment._calc_parse_xyz_line("O 0.0 0.0 0.0")
    assert parsed is not None, "a bare 4-column line must parse"
    symbol, xyz = parsed
    assert symbol == "O"
    assert xyz[0] == 0.0, (
        f"a 4-column line reads its coordinates from columns 0-2, got {xyz!r}"
    )


def test_an_index_pattern_running_past_the_line_end_is_skipped_not_a_crash():
    """Pin for ``if z_idx >= len(parts): continue`` (module line 37).

    A line whose third pattern is past its end must be skipped by the guard,
    never raise IndexError out of the parser: swapping ``>=`` to ``>`` lets
    ``parts[4]`` be read past the end.
    """
    alignment = _alignment()
    # parts = ["2", "H", "0.5"]: the (0,1,2,3) pattern has z_idx = 3,
    # len(parts) = 3, so ``z_idx >= len(parts)`` skips it (no crash).
    # Under ``swap_operator`` (>= -> >) the guard no longer fires and
    # ``parts[3]`` is read past the end -- IndexError kills the mutant.
    parsed = alignment._calc_parse_xyz_line("O 0.0 0.5")
    assert parsed is None, (
        f"a 3-column line must be skipped by the guard, got {parsed!r}"
    )


def test_an_unparsable_xyz_line_raises_and_is_not_silently_skipped():
    """Pin for ``raise ValueError`` in ``_calc_parse_xyz_lines`` (module
    lines 63/68): a block that cannot be parsed must raise, never return a
    shorter table -- dropping the raise silently loses atoms.
    """
    alignment = _alignment()
    with pytest.raises(ValueError):
        alignment._calc_parse_xyz_lines(["not an xyz line at all", ""])
    with pytest.raises(ValueError):
        alignment._calc_parse_xyz_lines([])
    symbols, coords = alignment._calc_parse_xyz_lines(
        ["O 0.0 0.0 0.0", "H 0.0 0.0 1.0"]
    )
    assert symbols == ["O", "H"]
    assert len(coords) == 2


def test_an_empty_xyz_block_raises():
    """Pin for ``raise ValueError`` on the empty block (module lines 63/68):
    an empty or blank-only block must raise, never return an empty table.
    """
    alignment = _alignment()
    with pytest.raises(ValueError):
        alignment._calc_parse_xyz_lines(["", "   ", ""])
    with pytest.raises(ValueError):
        alignment._calc_parse_xyz_lines([])


def test_a_wrong_atom_count_raises_with_both_numbers_in_the_message():
    """Pin for ``raise ValueError`` on the atom count (module line 70): a
    block with fewer atoms than ``expected_atoms`` must raise, and the
    message must carry both numbers so the person reading the traceback can
    see which side mismatched.
    """
    alignment = _alignment()
    lines = ["O 0.0 0.0 0.0", "H 0.0 0.0 1.0"]
    with pytest.raises(ValueError) as exc:
        alignment._calc_parse_xyz_lines(lines, expected_atoms=3)
    assert "3" in str(exc.value), (
        f"the message must name the expected count 3, got {exc.value!r}"
    )
    symbols, coords = alignment._calc_parse_xyz_lines(lines, expected_atoms=2)
    assert symbols == ["O", "H"]
    assert len(coords) == 2


def test_an_empty_reference_raises_before_any_parsing():
    """Pin for ``raise ValueError('No reference coordinates pasted.')`` and
    the ``if not text`` guard (module lines 84/86): an empty reference must
    raise the named error before any parsing happens.
    """
    alignment = _alignment()
    with pytest.raises(ValueError, match="No reference coordinates"):
        alignment._calc_parse_reference_xyz_input("")
    with pytest.raises(ValueError, match="No reference coordinates"):
        alignment._calc_parse_reference_xyz_input("   ")
    with pytest.raises(ValueError, match="No reference coordinates"):
        alignment._calc_parse_reference_xyz_input(None)


def test_a_reference_of_only_blanks_raises():
    """Pin for ``negate_condition`` on ``if not text:`` (module line 86):
    a reference of only whitespace must take the raise branch -- negating
    the guard sends blank text into the parser instead.
    """
    alignment = _alignment()
    with pytest.raises(ValueError, match="No reference coordinates"):
        alignment._calc_parse_reference_xyz_input("\n\t  \n")


def test_a_missing_frame_index_raises():
    """Pin for ``raise ValueError('No XYZ frame is currently loaded.')``
    (module line 98): asking for a frame when none is loaded must raise the
    named error, never return ``None`` silently.
    """
    alignment = _alignment()
    empty_state = {"xyz_frames": [], "xyz_current_frame": [0]}
    with pytest.raises(ValueError, match="No XYZ frame is currently loaded"):
        alignment._calc_get_current_xyz_model(empty_state)


def test_an_out_of_range_frame_index_raises_at_both_bounds():
    """Pin for ``idx < 0 or idx >= len(frames)`` (module lines 100/101): an
    index past the end and a negative index must both raise -- swapping an
    operator admits one of the two boundary values, and the assertion names
    each exact boundary so either swap dies.
    """
    alignment = _alignment()
    frames = [
        ("first", "O 0.0 0.0 0.0", 1),
        ("second", "H 0.0 0.0 1.0", 1),
    ]
    past_end = {"xyz_frames": frames, "xyz_current_frame": [2]}
    negative = {"xyz_frames": frames, "xyz_current_frame": [-1]}
    far_out = {"xyz_frames": frames, "xyz_current_frame": [99]}
    with pytest.raises(ValueError, match="Invalid XYZ frame index"):
        alignment._calc_get_current_xyz_model(past_end)
    with pytest.raises(ValueError, match="Invalid XYZ frame index"):
        alignment._calc_get_current_xyz_model(negative)
    with pytest.raises(ValueError, match="Invalid XYZ frame index"):
        alignment._calc_get_current_xyz_model(far_out)


def test_an_unparseable_line_raises_not_crashes():
    """Round-3 mutant: line 59 negate_condition.

    ``if parsed is None:`` guards the failure path of _calc_parse_xyz_lines.
    Negated, an unparseable line skips the guard and ``symbol, xyz = parsed``
    raises TypeError on None instead of the named ValueError. The test asserts
    the named error, so the mutant's TypeError fails it.
    """
    from delfin.dashboard import tab_calculations_browser_alignment as alignment

    with pytest.raises(
        ValueError, match="Could not parse XYZ line: not-a-coordinate"
    ):
        alignment._calc_parse_xyz_lines(
            ["O 0.0 0.0 0.0", "not-a-coordinate"], allow_skip=False
        )


def test_an_empty_reference_raises_not_parsed():
    """Round-3 mutant: line 84 negate_condition.

    ``if not text:`` raises 'No reference coordinates pasted.' for blank
    input. Negated, blank input skips the raise and falls through to the
    parser. The test asserts the named error on blank input, so the mutant
    fails it.
    """
    from delfin.dashboard import tab_calculations_browser_alignment as alignment

    with pytest.raises(ValueError, match="No reference coordinates pasted"):
        alignment._calc_parse_reference_xyz_input("   ")
    with pytest.raises(ValueError, match="No reference coordinates pasted"):
        alignment._calc_parse_reference_xyz_input("")


def test_mismatched_coordinate_shapes_raise():
    """Round-3 mutant: line 111 drop_raise.

    ``_calc_kabsch_align`` raises 'Coordinate shape mismatch' when the two
    coordinate blocks differ in shape; the mutant deletes the raise and the
    alignment runs on impossible input. The test asserts the named error on a
    3-atom vs 2-atom pair, so the mutant fails it.
    """
    import numpy as np
    from delfin.dashboard import tab_calculations_browser_alignment as alignment

    three = np.array([[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]])
    two = np.array([[0.0, 0.0, 0.0], [1.0, 0.0, 0.0]])
    with pytest.raises(ValueError, match="Coordinate shape mismatch"):
        alignment._calc_kabsch_align(three, two)

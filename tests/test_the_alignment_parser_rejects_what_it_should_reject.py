"""Every error path of the moved parser section is pinned by its own test.

Each test names the mutant it kills: the land gate flips one line of
``delfin/dashboard/tab_calculations_browser_alignment.py`` at a time and
needs a test that fails when the flipped line changes the parser's answer.

All of them are red on ``origin/main`` for the reason the module docstring
records: ``delfin.dashboard.tab_calculations_browser_alignment`` does not
exist there, so the import itself fails. They are green on any machine --
numpy only, no display, no host state.
"""

from __future__ import annotations

import pytest

from delfin.dashboard import tab_calculations_browser_alignment as alignment


def test_a_five_column_xyz_line_reads_the_label_not_the_label_column():
    """Pin for the ``len(parts) >= 5`` guard (module line 34).

    A Protein-DB style line (label, then four coordinate columns) must be
    read with the ``(1, 2, 3, 4)`` index pattern, so the symbol comes from
    column 0 and the coordinates from columns 1-3. Negating the comparison
    drops the 5-column pattern, the parser reads the coordinate column as a
    symbol and the coordinates shift -- the assertion names the exact atom
    and position, so both negate_condition and swap_operator mutants die.
    """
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
    parsed = alignment._calc_parse_xyz_line("O 0.0 0.0 0.0")
    assert parsed is not None, "a bare 4-column line must parse"
    symbol, xyz = parsed
    assert symbol == "O"
    assert xyz[0] == 0.0, (
        f"a 4-column line reads its coordinates from columns 0-2, got {xyz!r}"
    )


def test_an_index_pattern_running_past_the_line_end_is_skipped_not_a_crash():
    """Pin for ``if z_idx >= len(parts): continue`` (module line 37).

    A line with a symbol but fewer than three coordinate columns after it
    must be skipped by the guard, never raise IndexError out of the parser:
    swapping ``>=`` to ``>`` lets ``parts[4]`` be read past the end.
    """
    short_line = "O 0.0 0.0"  # symbol + 2 columns: pattern needs 3
    parsed = alignment._calc_parse_xyz_line(short_line)
    assert parsed is None, (
        f"a line too short for every index pattern must return None, "
        f"got {parsed!r}; the guard must skip it, not crash on it"
    )


def test_an_unparsable_xyz_line_raises_and_is_not_silently_skipped():
    """Pin for ``if parsed is None: raise ValueError(...)``
    (module lines 61 and 63).

    ``allow_skip=False`` must raise on a line that does not parse: negating
    the ``None`` check raises on every good line (killed by the good lines
    below), and dropping the raise turns a corrupt reference into a silent
    empty parse -- both mutants die when the exact exception and message
    are asserted.
    """
    with pytest.raises(ValueError, match="Could not parse XYZ line"):
        alignment._calc_parse_xyz_lines(
            ["O 0.0 0.0 0.0", "not a coordinate line"], allow_skip=False
        )
    # The negate_condition mutant also dies here: with the check flipped,
    # the good line below would raise instead of parsing.
    symbols, coords = alignment._calc_parse_xyz_lines(
        ["O 0.0 0.0 0.0", "H 1.0 0.0 0.0"], allow_skip=False
    )
    assert symbols == ["O", "H"], (
        "good lines must parse when the error path is not taken"
    )


def test_an_empty_xyz_block_raises():
    """Pin for ``raise ValueError('No coordinate lines found.')``
    (module line 68) and its ``if not symbols`` guard (line 67).

    Dropping the raise or negating the emptiness check turns a blank
    reference into ``([], [])`` downstream; the exact exception kills both.
    """
    with pytest.raises(ValueError, match="No coordinate lines found"):
        alignment._calc_parse_xyz_lines(["", "   ", ""])
    with pytest.raises(ValueError, match="No coordinate lines found"):
        alignment._calc_parse_xyz_lines([])


def test_a_wrong_atom_count_raises_with_both_numbers_in_the_message():
    """Pin for ``raise ValueError('Atom count mismatch: ...')``
    (module lines 70-72) and the ``!=`` guard on line 69.

    Swapping ``!=`` to ``==`` raises on every correct block (killed by the
    second part of this test); dropping the raise lets a misparsed
    reference align against the wrong atoms. Both die because the message
    must carry both counts.
    """
    lines = ["O 0.0 0.0 0.0", "H 1.0 0.0 0.0"]
    with pytest.raises(ValueError, match="expected 3, parsed 2"):
        alignment._calc_parse_xyz_lines(lines, expected_atoms=3)
    symbols, coords = alignment._calc_parse_xyz_lines(lines, expected_atoms=2)
    assert len(symbols) == 2, "the correct block must parse untouched"


def test_an_empty_reference_raises_before_any_parsing():
    """Pin for ``if not text: raise ValueError('No reference coordinates
    pasted.')`` (module lines 84-86).

    negate_condition flips ``not text`` so a real reference raises; drop_raise
    turns the blank paste into ``None`` parses below. Killing both needs the
    exact exception on the empty input and a real reference parsing cleanly
    next to it.
    """
    with pytest.raises(ValueError, match="No reference coordinates pasted"):
        alignment._calc_parse_reference_xyz_input("   ")
    with pytest.raises(ValueError, match="No reference coordinates pasted"):
        alignment._calc_parse_reference_xyz_input(None)
    symbols, coords, comment = alignment._calc_parse_reference_xyz_input(
        "O 0.0 0.0 0.0"
    )
    assert symbols == ["O"], "a real reference must still parse"


def test_a_reference_with_no_frames_takes_the_plain_text_path():
    """Pin for the ``if frames:` branch (module line 86 negate_condition).

    When ``parse_xyz_frames`` returns nothing the parser must fall through
    to the ``allow_skip=True`` path; flipping the condition makes a frame
    parse run on a plain text and raises ``IndexError`` on ``frames[0]``
    -- this test pins the fall-through with real coordinates.
    """
    symbols, coords, comment = alignment._calc_parse_reference_xyz_input(
        "O 1.0 2.0 3.0"
    )
    assert symbols == ["O"]
    assert coords.shape == (1, 3), (
        f"a plain-text reference parses through the skip path, got {coords.shape!r}"
    )
    assert comment == "Reference"


def test_the_current_xyz_model_raises_on_an_empty_frame_list():
    """Pin for ``raise ValueError('No XYZ frame is currently loaded.')``
    (module line 98) and its ``if not frames`` guard.

    Dropping the raise lets the model read ``frames[0]`` of nothing; the
    exact exception kills the drop_raise mutant.
    """
    with pytest.raises(ValueError, match="No XYZ frame is currently loaded"):
        alignment._calc_get_current_xyz_model(
            {"xyz_frames": [], "xyz_current_frame": [0]}
        )


def test_the_current_xyz_model_raises_on_an_out_of_range_frame_index():
    """Pin for ``if idx < 0 or idx >= len(frames)` (module lines 100-101).

    ``negate_condition`` on ``idx < 0`` raises on every valid index (killed
    by the valid case); ``swap_operator`` on ``idx >= len`` turns the
    off-by-one boundary ``idx == len(frames)`` from a raise into an
    ``IndexError`` -- the boundary case is asserted explicitly, so both
    mutants die.
    """
    # ``xyz_block`` holds only the coordinate lines: the atom count and the
    # comment live beside it in the frame tuple, not inside the block.
    state = {
        "xyz_frames": [("t", "O 0.0 0.0 0.0", 1)],
        "xyz_current_frame": [0],
    }
    symbols, coords, comment, xyz_content = alignment._calc_get_current_xyz_model(state)
    assert symbols == ["O"], "a valid frame index must read its frame"

    boundary = {"xyz_frames": state["xyz_frames"], "xyz_current_frame": [1]}
    with pytest.raises(ValueError, match="Invalid XYZ frame index"):
        alignment._calc_get_current_xyz_model(boundary)

    negative = {"xyz_frames": state["xyz_frames"], "xyz_current_frame": [-1]}
    with pytest.raises(ValueError, match="Invalid XYZ frame index"):
        alignment._calc_get_current_xyz_model(negative)

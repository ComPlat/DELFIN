"""Frames separated by a blank line are frames, not the end of the file.

An XYZ writer may put a blank line between frames (a legal,
viewer-tolerated spelling; CREST/GOAT and ORCA relaxed scans have been
saved that way). The dashboard's frame parser stopped at the blank line
and returned only the first frame, so such a file silently showed as a
one-frame structure in the molecule viewer's frame count and in the
remote-archive tab. Measured on the base: two 3-atom frames separated
by one blank line parse to 1 frame; the same text without the blank
line parses fully.
"""

from __future__ import annotations

from delfin.dashboard.xyz_frames import parse_xyz_frames

FRAME = "C 0.0 0.0 0.0\nH 0.0 0.0 1.0\nH 0.0 1.0 0.0"


def test_two_tight_frames_parse():
    """Control, green on BOTH sides: the spelling that always worked."""
    text = f"3\nfirst\n{FRAME}\n3\nsecond\n{FRAME}\n"
    frames = parse_xyz_frames(text)
    assert len(frames) == 2, frames
    assert frames[0][0] == "first" and frames[1][0] == "second"


def test_two_frames_separated_by_a_blank_line_parse():
    """The red case: the blank line is a separator, not an end."""
    text = f"3\nfirst\n{FRAME}\n\n3\nsecond\n{FRAME}\n"
    frames = parse_xyz_frames(text)
    assert len(frames) == 2, (
        f"the blank-separated second frame was dropped silently: {frames}")
    assert frames[0][0] == "first" and frames[1][0] == "second"
    assert frames[1][2] == 3


def test_a_trailing_blank_line_adds_no_phantom_frame():
    """The blank line at the END of a one-frame file is not a frame."""
    text = f"3\nonly\n{FRAME}\n\n"
    frames = parse_xyz_frames(text)
    assert len(frames) == 1, frames


def test_each_frame_keeps_its_own_atoms():
    """The frames that survive keep their coordinates, in order."""
    other = "O 1.0 2.0 3.0\nN 4.0 5.0 6.0\n"
    text = f"3\nfirst\n{FRAME}\n\n2\nsecond\n{other}\n"
    frames = parse_xyz_frames(text)
    assert len(frames) == 2, frames
    assert frames[1][2] == 2
    assert "O 1.0 2.0 3.0" in frames[1][1]
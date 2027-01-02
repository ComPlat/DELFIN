"""Frames separated by a blank line all parse (they are a legal spelling).

``parse_xyz_frames`` walked with ``i += 2 + n_atoms``; a blank line between
two frames then sat on ``int("")`` and the loop broke, silently dropping
every frame after the first. The same text without the blank parses fully.

Driven through the product path: ``static_viewer_html`` reports the frame
count it derives from ``parse_xyz_frames`` (molecule_viewer.py:6263), and
the dashboard browser uses the same parser for its frame selector.
"""

from __future__ import annotations

FRAME_A = "3\nframe 1\nC 0.0 0.0 0.0\nH 0.0 0.0 1.0\nH 0.0 1.0 0.0\n"
FRAME_B = "3\nframe 2\nC 0.0 0.0 0.0\nH 0.0 0.0 1.1\nH 0.0 1.1 0.0\n"


def test_two_frames_with_a_blank_line_between_them_both_parse():
    from delfin.dashboard.xyz_frames import parse_xyz_frames
    frames = parse_xyz_frames(FRAME_A + "\n" + FRAME_B)
    assert len(frames) == 2, [f[0] for f in frames]
    assert [f[0] for f in frames] == ["frame 1", "frame 2"]
    # The tight spelling (no blank line) is the form that already worked.
    assert len(parse_xyz_frames(FRAME_A + FRAME_B)) == 2


def test_the_viewer_counts_both_frames():
    from delfin.dashboard.molecule_viewer import static_viewer_html
    _vid, html = static_viewer_html(
        FRAME_A + "\n" + FRAME_B, frames=FRAME_A + "\n" + FRAME_B)
    assert '"frame_count": 2' in html

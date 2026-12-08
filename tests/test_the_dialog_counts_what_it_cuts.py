"""The approval dialog says how much of a long command line it cut.

RED on origin/main (measured): ``render_request`` re-truncates each body
line with a bare ``truncate_middle`` at ``terminal_confirm.py:742``, and a
command longer than the dialog's width is elided with a bare ``...`` and
no count -- the real-run probe ``approval-long-command-cut`` measured the
base answering "silent". GREEN once ``patches/terminal_confirm_counted_line_cut.patch``
is applied (the file is protected; the patch is delivered unapplied).

The test drives the real ``render_request`` -- the same function the
terminal dialog draws -- with a ``ConfirmRequest`` whose command exceeds
the width, and asserts the documented outcome: the hidden-character count
is on the card.
"""
from delfin.agent.terminal_confirm import ConfirmRequest, render_request


def _render(command: str, width: int = 80):
    req = ConfirmRequest(kind="CONFIRM", tool="bash", preview=command)
    # theme_for takes a stream, not a tool name (repl_render.py:250);
    # render_request builds its own theme when None is passed, so the
    # test drives the real dialog path with no fake.
    return render_request(req, theme=None, width=width)


def test_a_long_line_says_how_many_characters_were_hidden():
    long = "python -c " + "print('x');" * 10  # far wider than 80 columns
    out = _render(long)
    # RED on the base: the base draws a bare middle cut and no count.
    assert "chars hidden" in out


def test_a_short_line_is_not_cut_and_says_nothing():
    out = _render("true")
    # Control: passes on the base and on the branch -- a line that fits
    # is drawn whole, no count row, nothing hidden.
    assert "chars hidden" not in out
    assert "true" in out

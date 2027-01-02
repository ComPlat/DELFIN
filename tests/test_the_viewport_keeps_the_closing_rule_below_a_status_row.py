"""The scrolled viewport keeps the closing rule under a status row.

``viewport`` sliced content at ``hint_row - 1``, which is the STATUS row
when a status is set (render_box appends rule, status, then hint). The
closing rule was dropped from the picture and the status row printed where
the rule belongs.

Driven through render_box -> viewport, the same pair the prompt renderer
calls for a pasted block longer than the window.
"""

from __future__ import annotations

from delfin.agent.repl_box import render_box, viewport

TEXT = "one\ntwo\nthree\nfour\nfive\nsix\nseven\n"


def test_a_scrolled_box_with_status_keeps_its_closing_rule():
    view = render_box(TEXT, cursor=0, width=30, hint="Enter send",
                      status="running suite")
    shown = viewport(view, 5)
    rule = view.rows[0]
    assert shown.rows[0] == rule, shown.rows
    assert "…" in shown.rows, shown.rows
    # The closing rule sits directly above the status row, not dropped.
    assert shown.rows.count(rule) == 2, shown.rows
    assert shown.rows[-3] == rule, shown.rows
    assert shown.rows[-2].strip() == "running suite", shown.rows
    assert shown.rows[-1].strip() == "Enter send", shown.rows

    # Without a status row the closing rule is still the second-to-last row.
    plain = viewport(render_box(TEXT, cursor=0, width=30, hint="Enter send"), 5)
    assert plain.rows[0] == view.rows[0], plain.rows
    assert plain.rows[-2] == view.rows[0], plain.rows
    assert plain.rows[-1].strip() == "Enter send", plain.rows

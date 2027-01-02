"""A scrolled window with a status row keeps the closing rule.

``render_box`` stacks the rows: top rule, content, bottom rule, then --
when a background job is listed -- the status row, then the hint.
``viewport`` windowed the picture with ``hint_row - 1`` as the bottom
border, but with a status row present ``hint_row - 1`` IS the status
row: the bottom rule was swept into the content (and could scroll away)
while the status row was appended where the border belongs. Measured on
the base: with status + hint and content taller than the window, the
closing rule is gone from the picture and the status text sits where
the border belongs.

The product path: repl.read_boxed renders with ``status=`` from
``_bg_status_selected`` and the hint always drawn, then calls
``viewport`` -- so a listed background job plus a paste over the window
height fires it.
"""

from __future__ import annotations

from delfin.agent import repl_box as rb

HINT = "esc interrupt · /help"
STATUS = "running suite…"


def _rule_rows(view, width: int = 40) -> list[int]:
    """Indices of the rule rows in *view* (as in the four-faults suite)."""
    rule = rb._HORIZONTAL * (width - 1)
    return [i for i, r in enumerate(view.rows) if r == rule]


def test_a_scrolled_window_with_status_keeps_its_closing_rule():
    """The red case: status + hint + content taller than the window.

    Measured on the base with the cursor mid-text (as while typing):
    the content slice runs past the closing rule -- with a status row
    ``hint_row - 1`` IS the status row, so the rule was swept into the
    content -- and the picture carries ONE rule: the border is gone and
    the status row sits where the border belongs. The fixed window shows
    exactly two rules: the top one, and the closing one above the tail
    (status row, hint), with the cursor on a content row between them."""
    text = "\n".join(f"line {i}" for i in range(10))
    cursor = text.index("line 3") + 2          # mid-text, as while typing
    view = rb.render_box(text, cursor, 40, HINT, status=STATUS)
    out = rb.viewport(view, 5)
    rules = _rule_rows(out)
    assert len(rules) == 2, "\n".join(out.rows)
    assert rules[0] == 0, "\n".join(out.rows)
    # The tail is under the closing rule: the status row, then the hint.
    assert STATUS in out.rows[rules[-1] + 1], out.rows
    assert HINT in out.rows[-1], out.rows
    # The cursor is on a content row of the window, not an ellipsis.
    row, _col = out.cursor
    assert rules[0] < row < rules[-1], (row, out.rows)
    assert out.rows[row] != "…", out.rows


def test_a_window_with_status_only_still_has_both_rules():
    """Status without a hint: the closing rule must survive too, and the
    window shows exactly *height* content rows.

    Measured on the base: with no hint ``hint_row`` is None, and the
    content slice ``rows[1:-1]`` ran one row PAST the closing rule --
    the rule was swept into the content, so the base picture carried
    only SIX content rows (the rule among them) and the status row sat
    where the border belongs. The fixed window keeps the rule out of
    the content: five content rows, then the rule, then the status."""
    text = "\n".join(f"line {i}" for i in range(10))
    view = rb.render_box(text, len(text), 40, "", status=STATUS)
    out = rb.viewport(view, 5)
    rules = _rule_rows(out)
    assert rules == [0, len(out.rows) - 2], "\n".join(out.rows)
    assert STATUS in out.rows[-1], out.rows
    # Exactly five content rows between the rules (height=5); the base
    # swept the closing rule in as a sixth.
    content = [r for r in out.rows[1:-2] if r != "…"]
    assert len(content) == 5, "\n".join(out.rows)


def test_a_status_window_scrolled_from_the_middle_keeps_the_cursor():
    """The cursor stays on a content row of the window, and the closing
    rule survives the scroll.

    Measured on the base (cursor at the END of the text): the content
    slice runs to ``hint_row - 2``, which with a status row is the
    closing rule itself -- the rule is duplicated into the content and
    the status row is appended where the border belongs, so the picture
    carries the rule twice and no tail."""
    text = "\n".join(f"line {i}" for i in range(10))
    view = rb.render_box(text, len(text), 40, HINT, status=STATUS)
    out = rb.viewport(view, 5)
    rules = _rule_rows(out)
    assert len(rules) == 2, "\n".join(out.rows)
    assert rules[0] == 0, "\n".join(out.rows)
    assert STATUS in out.rows[rules[-1] + 1], out.rows
    assert HINT in out.rows[-1], out.rows
    for i in range(rules[0] + 1, rules[-1]):
        assert out.rows[i] != rb._HORIZONTAL * 39, "\n".join(out.rows)


def test_an_unscrolled_status_window_is_unchanged():
    """Control, green on BOTH sides: short content returns the view."""
    view = rb.render_box("short", 5, 40, HINT, status=STATUS)
    assert rb.viewport(view, 10) == view
"""The Submit tab's viewer column stays in view while the form scrolls.

The right column of the Submit tab (toolbar, status, the structure viewer
stack, isomer navigation, copy row) scrolls out of sight with the long
left form. What the rules here rest on is measured, not assumed
(browser check 21.12.2026):

* the whole Voila output area is the scrolling ancestor, so
  ``position: sticky`` holds the column while the form scrolls — pinned
  below the dashboard header, whose height the dashboard already keeps in
  the ``--dh-h`` variable (delfin/dashboard/header_ui.py);
* the column has no scroll of its own (that cut the viewer in the browser,
  21.12.2026); the picture takes the window height that is left instead,
  so the whole column fits;
* in the stacked narrow layout (@media 960px, where the two panes become
  one column) sticky would fight the page scroll, so it is turned off
  there: the media block must not carry a sticky rule and must neutralise
  the class.
"""
from pathlib import Path

# The tab, and its style sheet, which moved into submit_css.py to keep the tab
# within its size budget.
SRC = "\n".join(
    (Path(__file__).resolve().parents[1] / "delfin" / "dashboard" / name)
    .read_text(encoding="utf-8") for name in ("tab_submit.py", "submit_css.py"))
FLAT = " ".join(SRC.split())


def test_the_right_column_carries_the_sticky_class():
    assert "submit_right.add_class('submit-right-sticky')" in FLAT


def test_the_sticky_rule_pins_without_a_scrollport_of_its_own():
    # Browser check 21.12.2026: a column with max-height and its own scroll
    # showed a second scrollbar and cut the viewer off. The column carries no
    # scrollport and is not stretched to the row height (align-self), so it
    # can travel; the picture shrinks with the window instead.
    start = FLAT.index(".submit-right-sticky { --dh-h: 30px; position: sticky")
    rule = FLAT[start:FLAT.index("}", start)]
    assert "position: sticky" in rule
    assert "top:" in rule
    assert "align-self: flex-start" in rule
    assert "max-height" not in rule
    assert "overflow-y: auto" not in rule


def test_the_viewer_height_follows_the_window():
    assert "clamp(300px, calc(100vh - 250px), 650px)" in FLAT
    assert '.submit-split-root .submit-mol-output [id^="3dmolviewer_"]' in FLAT


def test_no_widget_box_around_the_tab_root_is_a_scroll_container():
    # ipywidgets gives every .widget-box overflow: auto; around the tab root
    # that made the sticky pin against a box instead of the page.
    # Only while the Submit tab is the one shown: the tab panel and the boxes
    # above it are shared by every tab (review sfr-layout R1), and Lumino
    # marks the hidden tabs lm-mod-hidden.
    visible = ":has(.submit-split-root:not(.lm-mod-hidden *))"
    for box in (".widget-box", ".lm-TabPanel-stackedPanel", ".widget-tab-contents"):
        assert box + visible in FLAT
        assert box + ":has(.submit-split-root)" not in FLAT
    assert "overflow-y: visible !important" in FLAT


def test_no_scroll_container_sits_between_the_column_and_the_page():
    # A box with `overflow: hidden` is a scroll container (CSS Overflow 3),
    # and a sticky child is constrained by its NEAREST ancestor scroll
    # container — an `overflow-x: hidden` on the tab root would make the
    # sticky rule inert. `clip` guards horizontal overflow without becoming
    # a scroll container. Both carriers of the guard must use it.
    assert "overflow_x='clip'" in SRC, (
        "tab_widget's Layout must use overflow_x='clip' — 'hidden' would be "
        "a scroll container and trap the sticky column"
    )
    root_rule = SRC[
        SRC.index(".submit-split-root {"):
        SRC.index(".submit-split-pane", SRC.index(".submit-split-root {"))
    ]
    assert "overflow-x: clip" in root_rule
    assert "overflow-x: hidden" not in root_rule


def test_the_sticky_offset_declares_its_own_header_height():
    # --dh-h is declared on .delfin-hdr (header_ui.py:241). The Submit tab
    # lives in a separate root, NOT a descendant of the header, so a
    # var(--dh-h, 30px) fallback would win forever and silently pin the
    # offset to 30 px even if the header changes. The element declares the
    # value it uses — the tab_help.py:587 pattern. The neutraliser in the
    # media block shares the selector, so the main rule is matched by its
    # declaration sequence, not the selector alone.
    start = FLAT.index(".submit-right-sticky { --dh-h: 30px")
    rule = FLAT[start:FLAT.index("}", start)]
    assert "--dh-h:" in rule, (
        "declare --dh-h on the element that uses it; it cannot inherit from "
        ".delfin-hdr"
    )
    assert "var(--dh-h, 30px)" not in SRC, (
        "the fallback never resolves to the header's height — .delfin-hdr is "
        "not an ancestor of the tab content"
    )


def test_the_stacked_layout_turns_the_sticky_off():
    start = FLAT.index("@media (max-width: 960px) {")
    block = FLAT[start:FLAT.index("} }", start) + 3]
    assert "position: sticky" not in block
    assert "position: static" in block


def test_the_fullscreen_sheet_is_still_added_to_this_tab():
    assert "structure_viewer_fullscreen_css()" in FLAT

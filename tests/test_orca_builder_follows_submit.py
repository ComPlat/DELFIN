"""The Builder is laid out like the Submit tab, through one shared sheet.

The Submit tab was reworked around a sticky viewer column: the form scrolls,
the viewer stays. The ORCA Builder does the same thing with the same rules,
so the CSS is written once, in ``submit_steps``, and both tabs call it --
never two sheets side by side. The Builder's own right column carries the
sticky classes the sheet positions, its root carries the split class the
960px stacked layout switches on, and the input the Builder generates is
pinned first (``test_orca_builder_input_pin.py``) so none of this moves a
single byte of it.

The source checks read the tabs as text, so they hold even before the tab
is built; the widget check drives the real ``create_tab``.
"""

from pathlib import Path
from types import SimpleNamespace

import pytest

from delfin.dashboard import submit_steps, tab_orca_builder, tab_submit


def _source(module) -> str:
    import inspect
    return inspect.getsource(module)


def _tab_source(module) -> str:
    with open(module.__file__, encoding="utf-8") as handle:
        return handle.read()


def test_shared_css_function_exists_and_is_written_once():
    """One function, one home: the sticky column sheet lives in submit_steps."""
    source = _source(submit_steps)
    assert "def split_viewer_css" in source, (
        "submit_steps must own the shared sheet so both tabs call the same one"
    )
    # The Submit rules the sheet carries: the sticky column, the viewer
    # height clamp, and the 960px stacked layout.
    for rule in ("submit-right-sticky", "submit-split-root"):
        assert rule in source, rule


def test_submit_tab_calls_the_shared_css():
    """The Submit tab's own sheet is the shared one now -- no second copy."""
    source = _tab_source(tab_submit)
    assert "split_viewer_css()" in source, (
        "tab_submit must call the shared sheet instead of its inline copy"
    )


def test_builder_tab_calls_the_shared_css():
    """The Builder calls the same shared sheet, and carries the classes."""
    source = _tab_source(tab_orca_builder)
    assert "split_viewer_css()" in source, (
        "the Builder calls the same shared sheet the Submit tab calls"
    )
    assert "submit-right-sticky" in source
    assert "submit-split-root" in source


def test_builder_tab_builds_with_the_sticky_classes():
    pytest.importorskip("ipywidgets")
    ctx = SimpleNamespace(
        backend=SimpleNamespace(),
        calc_dir=Path("."), run_js=lambda *_: None,
        add_init_js=lambda *_: None)
    _tab, widgets_map = tab_orca_builder.create_tab(ctx)
    # create_tab returns (tab_widget, refs); the sticky column lives on a
    # box the tab owns, so the source must name it where the tab builds it.
    source = _tab_source(tab_orca_builder)
    assert "add_class('submit-right-sticky')" in source
    assert widgets_map.get("generate_orca_input") is not None
    # Behaviour, not source text: the built tab must actually carry the
    # classes the shared sheet scopes its rules by, and its style block
    # must embed the sheet's rules.  With split_viewer_css mutated to
    # return '' the source asserts above still pass but these fail.
    classes = set()
    html_values = []

    def _collect(w):
        try:
            classes.update(getattr(w, '_dom_classes', ()))
        except AttributeError:
            pass
        if type(w).__name__ == 'HTML':
            html_values.append(getattr(w, 'value', '') or '')
        for child in getattr(w, 'children', ()) or ():
            _collect(child)

    _collect(_tab)
    assert 'submit-split-root' in classes, "tab root carries the split class"
    assert 'submit-right-sticky' in classes, "viewer column carries the sticky class"
    sheet = submit_steps.split_viewer_css()
    assert sheet, "the shared sheet must not be empty"
    styles = " ".join(html_values)
    assert 'submit-right-sticky' in styles, (
        "the built tab's style block must embed the shared sheet's rules")

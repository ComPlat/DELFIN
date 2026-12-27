"""An abandoned Word edit never reaches a later save.

A paragraph made with Enter, or taken away with Backspace, is kept in its own
journal next to the changed blocks.  Moving to another file, or pressing
Cancel, threw the changed blocks away and kept the journal -- so the next
save of any document wrote the abandoned paragraph in, or deleted whichever
paragraph carried the dropped index.
"""

from __future__ import annotations

import json

import pytest

from delfin.dashboard.context import DashboardContext

docx = pytest.importorskip("docx")
pytest.importorskip("ipywidgets")


@pytest.fixture
def tab(tmp_path):
    from delfin.dashboard import tab_calculations_browser as browser

    for name in ("calc", "archive", "office"):
        (tmp_path / name).mkdir()
    doc = docx.Document()
    doc.add_paragraph("First paragraph.")
    doc.add_paragraph("Second paragraph.")
    path = tmp_path / "calc" / "report.docx"
    doc.save(path)
    (tmp_path / "calc" / "notes.txt").write_text("other file\n", encoding="utf-8")

    ctx = DashboardContext(
        calc_dir=tmp_path / "calc",
        archive_dir=tmp_path / "archive",
        office_dir=tmp_path / "office",
    )
    ctx.run_js = lambda *a, **k: None
    widget, refs = browser.create_tab(ctx)
    refs["calc_list_directory"]()
    refs["edit"] = _button(widget, "calc_on_text_edit")
    refs["cancel"] = _button(widget, "calc_on_text_cancel")
    return refs, path


def _select(refs, name):
    listing = refs["calc_file_list"]
    label = next(o for o in listing.options if name in str(o))
    listing.value = (label,) if isinstance(listing.value, tuple) else label


def _button(widget, handler):
    """The button wired to *handler*, found in the tab's widget tree."""
    stack = [widget]
    while stack:
        node = stack.pop()
        handlers = getattr(getattr(node, "_click_handlers", None), "callbacks", [])
        if any(getattr(h, "__name__", "") == handler for h in handlers):
            return node
        stack.extend(getattr(node, "children", ()) or ())
    raise LookupError(handler)


def _message(refs, **payload):
    refs["calc_sheet_payload_input"].value = json.dumps({"kind": "docx", **payload})
    refs["calc_sheet_action_btn"].click()


def _texts(path):
    return [p.text for p in docx.Document(str(path)).paragraphs]


def _open_for_editing(refs, name="report.docx"):
    _select(refs, name)
    assert refs["sheet_state"]["search_kind"] == "docx", "not opened as Word"
    refs["edit"].click()
    assert refs["sheet_state"]["docx_edit"].get("active")


def test_a_paragraph_made_before_a_selection_change_is_not_saved_later(tab):
    refs, path = tab
    _open_for_editing(refs)
    _message(refs, address="new:1", after="p:0",
             runs=[{"t": "oops", "b": 0, "i": 0, "u": 0}])
    _select(refs, "notes.txt")

    _open_for_editing(refs)
    _message(refs, address="p:0",
             runs=[{"t": "First paragraph, edited.", "b": 0, "i": 0, "u": 0}])
    refs["calc_docx_save"]()

    assert _texts(path) == ["First paragraph, edited.", "Second paragraph."]


def test_a_paragraph_dropped_before_a_selection_change_stays(tab):
    refs, path = tab
    _open_for_editing(refs)
    _message(refs, address="p:1", drop=1)
    _select(refs, "notes.txt")

    _open_for_editing(refs)
    _message(refs, address="p:0",
             runs=[{"t": "First.", "b": 0, "i": 0, "u": 0}])
    refs["calc_docx_save"]()

    assert _texts(path) == ["First.", "Second paragraph."]


def test_a_paragraph_made_and_then_cancelled_is_not_saved_later(tab):
    refs, path = tab
    _open_for_editing(refs)
    _message(refs, address="new:1", after="p:0",
             runs=[{"t": "oops", "b": 0, "i": 0, "u": 0}])
    refs["cancel"].click()
    if refs["sheet_state"]["docx_edit"].get("confirm"):
        refs["cancel"].click()
    assert not refs["sheet_state"]["docx_edit"].get("active")

    refs["edit"].click()
    _message(refs, address="p:0",
             runs=[{"t": "First.", "b": 0, "i": 0, "u": 0}])
    refs["calc_docx_save"]()

    assert _texts(path) == ["First.", "Second paragraph."]

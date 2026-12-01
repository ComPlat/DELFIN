"""When the Agent tab's session list fails to build, the tab says so.

The dashboard falls back to the single agent tab. Before this it did so
without a word: the sessions sidebar was simply gone (a PermissionError
from another account's home on a box with one account per person,
2026-12-01), and neither the person nor the admin could tell why.
"""
from __future__ import annotations

import pytest

widgets = pytest.importorskip("ipywidgets")

from delfin.dashboard import agent_tab_with_session_list  # noqa: E402


def _single(ctx):
    return widgets.Label("single agent tab"), {}


def test_a_built_session_list_is_the_tab_itself():
    shell = widgets.HBox()
    got = agent_tab_with_session_list(object(), sessions=lambda ctx: (shell, {}), single=_single)
    assert got is shell


def test_a_failing_session_list_leaves_the_single_tab_under_a_note_with_the_reason(capsys):
    def sessions(ctx):
        raise PermissionError(13, "Permission denied", "/home/other/__init__.py")

    got = agent_tab_with_session_list(object(), sessions=sessions, single=_single)

    assert isinstance(got, widgets.VBox)
    note, tab = got.children
    assert isinstance(tab, widgets.Label) and tab.value == "single agent tab"
    assert "session list could not be built" in note.value
    assert "PermissionError" in note.value
    assert "/home/other/__init__.py" in note.value
    err = capsys.readouterr().err
    assert "session list could not be built" in err
    assert "Traceback" in err and "PermissionError" in err


def test_the_reason_is_shown_as_text_not_markup():
    def sessions(ctx):
        raise RuntimeError("<img src=x onerror=alert(1)>")

    note = agent_tab_with_session_list(object(), sessions=sessions, single=_single).children[0]
    assert "<img" not in note.value
    assert "&lt;img src=x onerror=alert(1)&gt;" in note.value

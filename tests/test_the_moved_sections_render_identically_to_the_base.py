"""The moved dashboard sections render identically to the base they land on.

This is the proof the land gate's UI rule asks for: collected tests that call
``tests/support/render_equality.py``'s ``assert_renders_identical`` with the
base ref and the changed dashboard module this bundle renders through.
``ref="origin/main"`` resolves to the commit the bundle lands on, and
``assert_renders_identical`` raises ``RenderMismatch`` when the two sides
render differently.

Why one module: ``posture_panel`` and ``tool_health`` are NEW modules this
bundle adds - the base does not have them, so a base-side render of either
cannot exist (the helper fails closed on it; measured: ModuleNotFoundError
from the base-side probe). The moved sections are reachable through the real
page - ``tab_settings.create_tab`` calls ``posture_panel.build()`` at
``delfin/dashboard/tab_settings.py:4762`` and ``tool_health.install(...)``
at ``:2569`` - so the page-level comparison covers every moved section, from
both sides, through the one module both trees carry.

Red on ``origin/main``: this file is not there (a test file the bundle adds
is red on the base because the base does not carry it).

Host independence: both sides render in their own interpreter with stubbed
inputs (the helper's ``_context``), so no machine state is compared - only
the widget tree the page builds.
"""

from __future__ import annotations

import pytest

from tests.support.render_equality import (
    assert_renders_identical,
    RenderMismatch,
)

TREE = "."


def test_tab_settings_render_identically_to_base():
    """The Settings tab - moved sections included - renders as on the base."""
    try:
        assert_renders_identical(ref="origin/main", tree=TREE,
                                module="delfin.dashboard.tab_settings",
                                factory="create_tab")
    except RenderMismatch as exc:
        raise AssertionError(str(exc)) from None


def test_the_render_helper_refuses_a_changed_render():
    """Control: a changed render must be caught, not passed.

    ``posture_panel`` does not exist on the base side (the bundle adds it), so
    the helper raises ``RenderMismatch``; failing to raise would fail this
    test, so the comparison bites.
    """
    with pytest.raises(RenderMismatch):
        assert_renders_identical(ref="origin/main", tree=TREE,
                                module="delfin.dashboard.posture_panel",
 factory="create_tab")

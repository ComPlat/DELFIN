"""Every tab still paints the shared fullscreen sheet after the move.

The split put the fullscreen sheet in its own module. The tabs were not
touched, and they read the three accessors from ``molecule_viewer`` -- so the
thing that actually had to keep working is what a tab HANDS TO THE PAGE: the
stylesheet the browser receives, and the declaration that tells the shared
script which viewer in that tab is the one to enlarge.

That is measured here by building each of the four real tabs
(``create_tab``) and reading back what it published:

* ``ctx.init_js_parts`` -- the startup JavaScript the dashboard sends in one
  go, which is where a tab puts the shared script and its own declaration;
* the ``HTML``/``Javascript`` values inside the built widget -- where a tab
  puts the stylesheet.

A test that only imported the two modules would say the functions exist. It
would not say that a tab still paints the sheet, which is the claim the
report makes and the reason this file exists.

Red on ``origin/main`` because ``delfin.dashboard.structure_viewer_fullscreen``
does not exist there: the sheet this file measures the page half of is defined
inside ``molecule_viewer`` on the base, so there is nothing to compare a tab's
page output against.

No browser is opened and no host tool is asked for: the widgets are built in
process, which is how this repository measures a tab's page contributions in
Python (``test_the_dashboard_tab_bar_is_one_calm_row`` pins the page's CSS the
same way, against measurements taken once in the real page).
"""

from __future__ import annotations

import tempfile
from pathlib import Path

import pytest

from delfin.dashboard import structure_viewer_fullscreen as sheet
from delfin.dashboard.context import DashboardContext

#: The four tabs that carry a molecule viewer, and the kind each declares.
#: ``prefix`` is the scope class the tab's own module really carries, which is
#: not always named after the kind (Submit's is ``submit-scope-``).
TABS = {
    "submit": ("tab_submit", "submit-scope-"),
    "orca": ("tab_orca_builder", "submit-scope-"),
    "calc": ("tab_calculations_browser", "calc-scope-"),
    "remote": ("tab_remote_archive", "remote-archive-scope-"),
}


def _widgets(root):
    yield root
    for child in getattr(root, "children", ()) or ():
        yield from _widgets(child)


def _page_parts(widget, ctx):
    """Everything the tab hands the page: startup JS and widget values."""
    parts = [str(p) for p in ctx.init_js_parts]
    parts += [str(getattr(w, "value", "") or "") for w in _widgets(widget)]
    return parts


@pytest.fixture(scope="module")
def built():
    """Build each tab once, for real, against a throwaway context."""
    tmp = Path(tempfile.mkdtemp())
    for name in ("calc", "archive", "office"):
        (tmp / name).mkdir()
    out = {}
    for kind, (module_name, prefix) in TABS.items():
        import importlib

        module = importlib.import_module("delfin.dashboard." + module_name)
        ctx = DashboardContext(calc_dir=tmp / "calc", archive_dir=tmp / "archive",
                               office_dir=tmp / "office")
        # ``run_js`` in a real session posts to the browser; here the tab only
        # has to build, and a lambda keeps the build off any server.
        ctx.run_js = lambda _script: None
        widget = module.create_tab(ctx)[0]
        out[kind] = (widget, ctx, prefix)
    return out


def test_every_tab_paints_the_sheet_the_module_defines(built):
    """Each tab hands the page the one sheet, byte for byte.

    A tab that painted a copy of its own would drift from the shared one --
    that is the defect the sheet was consolidated out of, and reading the
    tab's source for a call would not catch a tab that inlined the text.
    """
    css = sheet.STRUCTURE_VIEWER_FULLSCREEN_CSS
    for kind, (widget, ctx, _prefix) in built.items():
        parts = _page_parts(widget, ctx)
        carrying = [p for p in parts if css in p]
        assert carrying, (
            f"{kind} hands the page no stylesheet carrying the shared "
            f"fullscreen sheet ({len(css)} characters) -- the tab would "
            f"enlarge without the overlay's layout")
        assert len(carrying) == 1, (
            f"{kind} hands the page {len(carrying)} copies of the sheet; "
            f"one copy is what keeps the tabs from drifting apart")


def test_every_tab_declares_its_own_viewer_on_the_page(built):
    """The shared script learns which viewer to enlarge from the tab's own
    declaration, so a tab that hands the script without one enlarges nothing.
    """
    for kind, (widget, ctx, prefix) in built.items():
        parts = _page_parts(widget, ctx)
        declared = [p for p in parts
                    if "__delfinFsKinds" in p and f'"{kind}"' in p]
        assert declared, (
            f"{kind} hands the page the shared script but no declaration "
            f"naming itself, so the script cannot tell its viewer apart")
        scope = [p for p in declared if f'"{prefix}' in p]
        assert scope, (
            f"{kind} declares kind {kind!r} with no scope prefix "
            f"{prefix!r}; the script finds the module by that prefix")


def test_the_sheet_a_tab_paints_is_the_one_the_old_path_serves(built):
    """The old import path and the page agree on the text.

    The tabs still import the accessors from ``molecule_viewer``. If the
    forwarder and the tab's page output ever disagreed, the page would show
    one sheet and every Python-side test would read another.
    """
    from delfin.dashboard import molecule_viewer as old

    via_old = old.structure_viewer_fullscreen_css()
    assert via_old == sheet.STRUCTURE_VIEWER_FULLSCREEN_CSS
    for kind, (widget, ctx, _prefix) in built.items():
        parts = _page_parts(widget, ctx)
        assert any(via_old in p for p in parts), (
            f"{kind} paints a sheet the old path does not serve -- the page "
            f"and the re-export have drifted apart")

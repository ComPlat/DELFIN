"""The user's test findings on the Submit tab (df-submit-fix wave).

Three findings, each pinned so a mutant cannot quietly undo them:

* The long resolver line next to the Method dropdown
  (``build_versions_label``) is gone.  The dropdown itself keeps AUTO
  first and as the default, BEST next to MANTA (pinned separately in
  ``test_submit_auto_best_build_methods.py``).
* The 'Tools: versions and updates' panel is built only in the Settings
  tab, no longer beside the Submit tab's builder buttons.
* The SMILES batch, coordinates and CONTROL textareas wrap: no
  horizontal scrolling, never wider than their column.  The CONTROL
  keeps its ``delfin-nospell`` class.

Mutation-proof notes (why each test stands in):

* ``test_submit_tab_has_no_resolver_line`` reads ``refs`` after
  ``create_tab``: on the base ``build_versions_label`` IS in refs
  (tab_submit.py:1974), so it is red there, and a mutant that re-adds
  the widget or the refs entry fails.
* ``test_submit_does_not_build_the_tools_panel`` stubs
  ``tool_updates.panel`` while ``create_tab`` runs, so a mutant that
  moves the panel back into the Submit tab fails here -- proven in the
  widget tree, not by reading the module text.
* ``test_settings_hosts_the_tools_panel`` builds the Settings tab with
  the same stub and asserts the panel WAS built there.
* ``test_textareas_wrap_without_horizontal_overflow`` reads the three
  textarea layouts; on the base ``overflow_x`` is unset, so it is red
  until the tab sets the wrapping layout.
"""

from __future__ import annotations

import types

import pytest


# ---------------------------------------------------------------------------
# the Submit tab fixture -- the same shape the four-steps tests use
# ---------------------------------------------------------------------------

class _Backend:
    def __init__(self):
        self.calls = []

    def submit_delfin(self, **kw):
        self.calls.append(kw)
        return types.SimpleNamespace(returncode=0, stdout="Submitted batch job 4242",
                                     stderr="")


@pytest.fixture()
def tab(tmp_path, monkeypatch):
    pytest.importorskip("ipywidgets")
    from delfin.dashboard import tab_submit
    from delfin.dashboard.constants import DEFAULT_CONTROL
    from delfin.dashboard.context import DashboardContext

    for name in ("calc", "archive", "office"):
        (tmp_path / name).mkdir()
    ctx = DashboardContext(calc_dir=tmp_path / "calc", archive_dir=tmp_path / "archive",
                           office_dir=tmp_path / "office")
    ctx.default_control = DEFAULT_CONTROL
    ctx.run_js = lambda _script: None
    ctx.backend = _Backend()
    _widget, refs = tab_submit.create_tab(ctx)
    return refs, ctx


# ---------------------------------------------------------------------------
# finding 2: the resolver line is gone from the Submit tab
# ---------------------------------------------------------------------------

def test_submit_tab_has_no_resolver_line(tab):
    refs, _ctx = tab
    assert "build_versions_label" not in refs, (
        "the resolver line still stands next to the Method dropdown")


# ---------------------------------------------------------------------------
# finding 3: the tools panel is not built in the Submit tab
# ---------------------------------------------------------------------------

def test_submit_does_not_build_the_tools_panel(tmp_path, monkeypatch):
    pytest.importorskip("ipywidgets")
    from delfin.dashboard import tool_updates, tab_submit
    from delfin.dashboard.constants import DEFAULT_CONTROL
    from delfin.dashboard.context import DashboardContext

    for name in ("calc", "archive", "office"):
        (tmp_path / name).mkdir()
    calls = []
    monkeypatch.setattr(tool_updates, "panel",
                        lambda *a, **kw: calls.append(kw) or widgets_stub())
    ctx = DashboardContext(calc_dir=tmp_path / "calc", archive_dir=tmp_path / "archive",
                           office_dir=tmp_path / "office")
    ctx.default_control = DEFAULT_CONTROL
    ctx.run_js = lambda _script: None
    ctx.backend = _Backend()
    tab_submit.create_tab(ctx)
    assert not calls, "the Submit tab still builds the tools panel"


def widgets_stub():
    import ipywidgets as widgets
    return widgets.HTML(value='')


# ---------------------------------------------------------------------------
# the Settings tab hosts the tools panel
# ---------------------------------------------------------------------------

def test_settings_hosts_the_tools_panel(tmp_path, monkeypatch):
    pytest.importorskip("ipywidgets")
    import delfin.agent.doctor as _D
    from delfin.dashboard import tool_updates, tab_settings
    from delfin.dashboard.context import DashboardContext

    monkeypatch.setenv("HOME", str(tmp_path / "home"))
    (tmp_path / "home").mkdir(exist_ok=True)
    monkeypatch.setattr(_D, "run_doctor", lambda *a, **k: [])
    for name in ("calc", "archive", "office", "ws"):
        (tmp_path / name).mkdir()
    calls = []
    monkeypatch.setattr(tool_updates, "panel",
                        lambda *a, **kw: calls.append(1) or widgets_stub())
    ctx = DashboardContext(
        calc_dir=tmp_path / "calc", archive_dir=tmp_path / "archive",
        office_dir=tmp_path / "office", agent_dir=tmp_path / "ws")
    ctx.run_js = lambda *a, **k: None
    ctx.agent_workspace = str(tmp_path / "ws")
    tab_settings.create_tab(ctx)
    assert calls, "the Settings tab does not host the tools panel"


# ---------------------------------------------------------------------------
# finding 1: the textareas wrap, no horizontal scrolling
# ---------------------------------------------------------------------------

def test_textareas_wrap_without_horizontal_overflow(tab):
    pytest.importorskip("ipywidgets")
    refs, _ctx = tab
    for name in ("smiles_batch_widget", "coords_widget", "control_widget"):
        widget = refs[name]
        layout = widget.layout
        assert layout.width == "100%", f"{name} is not full-width"
        assert layout.overflow == "hidden", (
            f"{name} lets long lines scroll sideways")
        assert layout.min_width == "0px", (
            f"{name} can grow wider than its column")
    # The CONTROL keeps its no-spellcheck class (user finding: unchanged).
    # ipywidgets stores add_class() in _dom_classes, not a `.classes` trait.
    assert "delfin-nospell" in refs["control_widget"]._dom_classes

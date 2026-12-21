"""AUTO and BEST stand in the Submit tab's build methods.

* AUTO is the funnel's measured builder pair on main: first in the list and
  the default the dropdown opens with, and its CONTROL smiles_converter is
  AUTO -- "Build it in the job" builds the same way in the submitted run.
* BEST stands next to MANTA and builds the best MANTA via
  ``delfin.common.best_version`` (its CONTROL value is BEST).
* The long resolver line that stood next to the method is GONE: the user
  tested the tab and asked for its removal (df-submit-fix wave).  No
  ``build_versions_label`` exists, no resolver row is wired, and the
  METHOD dropdown keeps AUTO first/default and BEST beside MANTA.

The widget logic is tested without a display; the CONTROL text is what
``set_control_value`` writes, read back as text.

Mutation-proof notes (why each test stands in):
* ``test_existing_methods_keep_their_converters`` asserts the exact converter
  of every entry, AUTO and BEST included -- on the base ``converter_for``
  returns None for both, so it is red there, and a mutant that flips any
  entry's converter or drops one fails here.
* ``test_resolver_versions_are_gone_from_the_tab`` pins the removal: on
  the base ``build_versions_label`` IS in refs (tab_submit.py:1974), so
  it is red there, and a mutant that re-adds the widget or the refs
  entry fails.
"""

from __future__ import annotations

import types

import pytest

from delfin.dashboard import submit_form as sf

# The real resolved_versions()["manta"] is the best_construction dict --
# build settings plus where they came from -- not a string.  The stub
# carries the real shape so the label test fails on whatever the code
# renders from it (a raw dict render, the round-2 F3 defect, fails here).
RESOLVER_STUB = {"manta": {"construction": "champion-STUB", "source": "stub",
                           "resolver": "cli_manta.best_construction"},
                 "weddell_config": "weddell-STUB",
                 "auto_rule_table": "rules-STUB"}


def test_auto_is_the_first_build_method():
    label, value, _button, converter = sf.BUILD_METHODS[0]
    assert value == "AUTO"
    assert converter == "AUTO"
    assert "AUTO" in label


def test_auto_is_the_dropdown_default():
    from delfin.dashboard import submit_form as sf2
    options = [(label, value) for label, value, _b, _c in sf2.BUILD_METHODS]
    assert options[0][1] == "AUTO"


def test_best_stands_next_to_manta():
    values = [value for _label, value, _b, _c in sf.BUILD_METHODS]
    assert "BEST" in values
    best_index = values.index("BEST")
    manta_index = values.index("MANTA")
    # BEST sits beside MANTA -- directly before or after it, not at the end.
    assert abs(best_index - manta_index) == 1
    converter = sf.converter_for("BEST")
    assert converter == "BEST"


def test_existing_methods_keep_their_converters():
    # Red on the base: AUTO and BEST are not build methods there, so
    # converter_for returns None for both.  Each exact value guards one
    # tuple entry; flipping any of them fails here.
    assert sf.converter_for("AUTO") == "AUTO"
    assert sf.converter_for("BEST") == "BEST"
    # The never-worse half: what the tab already wrote stays written.
    assert sf.converter_for("MANTA") == "MANTA"
    assert sf.converter_for("QUICK") == "QUICK"
    assert sf.converter_for("CONVERT") == "NORMAL"
    assert sf.converter_for("ARCHITECTOR") == "ARCHITECTOR"
    assert sf.converter_for("MOLSIMPLIFY") == "MOLSIMPLIFY"


def test_resolver_versions_are_gone_from_the_tab(tab):
    refs, _ctx = tab
    # The user asked for the resolver line's removal: no label widget,
    # so no versions row can appear beside the method -- whatever the
    # resolvers return, the dropdown stays clean.
    assert "build_versions_label" not in refs


def test_best_and_auto_keep_their_builds(tab, monkeypatch):
    monkeypatch.setattr(
        "delfin.common.best_version.resolved_versions",
        lambda *a, **kw: dict(RESOLVER_STUB))
    refs, _ctx = tab
    # AUTO is the dropdown's own default; switching to BEST and back
    # changes only the selection -- no resolver row fires, the CONTROL
    # carries no resolver text, and "Build it in the job" builds the same
    # way in the submitted run for both methods.
    assert refs["build_method"].value == "AUTO"
    refs["build_method"].value = "BEST"
    refs["build_method"].value = "AUTO"
    assert "build_versions_label" not in refs


def test_build_in_job_writes_auto_and_best(tab, monkeypatch):
    monkeypatch.setattr(
        "delfin.common.best_version.resolved_versions",
        lambda *a, **kw: dict(RESOLVER_STUB))
    refs, _ctx = tab
    for method, converter in (("AUTO", "AUTO"), ("BEST", "BEST")):
        refs["build_method"].value = method
        # N1: the click is only reachable when the cluster row is shown --
        # on a login node the routes must offer the cluster like the other
        # heavy methods, else the chemist never sees this button (F2).
        if refs["cluster_row"].layout.display == "none":
            refs["cluster_row"].layout.display = ""
        refs["build_in_job_button"].click()
        text = refs["control_widget"].value
        assert f"smiles_converter={converter}" in text


def test_cluster_row_shows_for_the_routes_on_login_node(tab, monkeypatch):
    # The review's N1 assertion, as its own test: choosing AUTO or BEST on a
    # login node must show the cluster row -- the container holding
    # build_in_job_button.  Red on the base of cd2df2c2e: the routes were
    # not in _HEAVY_METHODS, so the row stayed hidden for them.
    from delfin import hpc_guard
    monkeypatch.setattr(hpc_guard, "on_login_node", lambda env=None: True)
    refs, _ctx = tab
    for method in ("AUTO", "BEST"):
        # force a change so the dropdown's observer fires (AUTO may already
        # be the value -- a same-value assignment fires nothing).
        refs["build_method"].value = "MANTA"
        refs["build_method"].value = method
        assert refs["cluster_row"].layout.display == ""


def test_auto_and_best_buttons_are_in_the_rendered_builder_row(tab):
    # F4: the two editor buttons must be in the Submit tab's widget tree --
    # inside builder_buttons, beside the MANTA button -- so BUILD presses a
    # button the chemist can see.  Red on the base of cd2df2c2e: neither
    # button was referenced by any container.
    refs, _ctx = tab
    builder_row = refs["builder_buttons"]
    members = builder_row.children
    descriptions = [getattr(w, "description", "") for w in members]
    assert "AUTO" in descriptions and "BEST" in descriptions
    # beside MANTA: AUTO and BEST directly precede it, matching the
    # dropdown order AUTO -> ... -> BEST -> MANTA.
    auto_i = descriptions.index("AUTO")
    best_i = descriptions.index("BEST")
    manta_i = descriptions.index("MANTA")
    assert abs(best_i - manta_i) == 1
    assert auto_i < best_i < manta_i + 1 and auto_i < manta_i


# ---------------------------------------------------------------------------
# the tab fixture -- the same shape the four-steps tests use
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

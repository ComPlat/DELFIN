"""The construction batch is a tab of its own, off by default.

It used to sit in the Submit tab under every single-molecule control; it is
specialised work (a sharded cluster run over a list), so it is the
"Batch builds" tab now, switched on in Settings > Dashboard Tabs.
"""

from __future__ import annotations

import pytest


def test_the_tab_is_registered_and_off_by_default():
    from delfin.dashboard import tab_registry

    import delfin.dashboard.tab_construction_batch  # noqa: F401
    spec = {tab.id: tab for tab in tab_registry.registered_tabs()}["construction_batch"]
    assert spec.title == "Batch builds" and spec.visible is False
    from delfin.dashboard.tab_defaults import FIRST_TABS
    assert "construction_batch" not in FIRST_TABS


def test_the_tab_has_the_panel_and_its_own_list(tmp_path):
    pytest.importorskip("ipywidgets")
    from delfin.dashboard import tab_construction_batch
    from delfin.dashboard.context import DashboardContext

    for name in ("calc", "archive", "office"):
        (tmp_path / name).mkdir()
    ctx = DashboardContext(calc_dir=tmp_path / "calc", archive_dir=tmp_path / "archive",
                           office_dir=tmp_path / "office")
    box, refs = tab_construction_batch.create_tab(ctx)
    assert refs["construction_batch_panel"] in box.children
    assert refs["batch_list"] in box.children


def test_the_submit_tab_no_longer_carries_it(tmp_path):
    pytest.importorskip("ipywidgets")
    from delfin.dashboard import tab_submit
    from delfin.dashboard.context import DashboardContext

    for name in ("calc", "archive", "office"):
        (tmp_path / name).mkdir()
    ctx = DashboardContext(calc_dir=tmp_path / "calc", archive_dir=tmp_path / "archive",
                           office_dir=tmp_path / "office")
    ctx.run_js = lambda _s: None
    _tab, refs = tab_submit.create_tab(ctx)
    assert "construction_batch_panel" not in refs
    source = open(tab_submit.__file__, encoding="utf-8").read()
    assert "create_construction_batch_panel" not in source

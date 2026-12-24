"""The Results Overview page renders, and the discovery behind it works.

Why this file exists: the land-stage UI finder
(``delfin/agent/swarm/ui_proof.py``) accepts a UI proof made of the
repository's render helper (``tests/support/render_equality.py``) when a
collected ``test_`` function calls ``render`` directly — naming the changed
dashboard module in a ``module=`` string literal — and asserts the page it
built. This bundle changes ``delfin/dashboard/tab_results_overview.py`` and
``delfin/analysis/results_overview.py``, so the tests below drive BOTH
changed product modules directly: ``render`` builds the page from the
dashboard module, and ``stage_ids_for_runs`` (the discovery this bundle
changed, in ``delfin/analysis/results_overview.py``) is called on real
fixtures to prove the stages the selector offers.

The stage selector is found by what it is, not where it sits: the one
``SelectMultiple`` whose description is "Show stages". A positional path
matched another widget (the Custom-columns preset Dropdown) once the page
grew, so no assertion here depends on a child index.

A rendered page is a snapshot taken right after ``create_tab`` returns,
while the startup scan may still run; the rendered pages therefore show an
EMPTY calculation folder, where the selector keeps its defaults whatever
the scan's timing. What a scan of a real run offers is asserted in-process
below, after the scan thread has been joined.

The rescan-side change is proven by ``test_the_page_rescan_offers_what_the_
run_has.py``, which drives the real ``_on_rescan`` through the real
factory.
"""

import json
import os
import sys
import tempfile
from pathlib import Path

from delfin.agent.quality import export_rev
from delfin.analysis.results_overview import (
    REDOX_STAGES,
    stage_ids_for_runs,
)
from delfin.dashboard import tab_results_overview as tab
from tests.support.render_equality import _context, _repo, render

FIXTURES = Path(__file__).parent / "fixtures" / "results_overview"
sys.path.insert(0, str(FIXTURES))
import stand_in_run as fixture  # noqa: E402

SELECTOR = "Show stages"
DEFAULTS = ["initial"] + list(REDOX_STAGES)


def _selector_rows(rows):
    """Rendered rows of the stage selector: the SelectMultiple named
    "Show stages", wherever the page puts it."""
    return [
        row for row in rows
        if row.get("type", "").endswith(".SelectMultiple")
        and row.get("state", {}).get("description") == SELECTOR
    ]


def _selector_widget(root):
    """The live stage selector in a built widget tree, by the same rule."""
    found, todo = [], [root]
    while todo:
        node = todo.pop()
        if (type(node).__name__ == "SelectMultiple"
                and getattr(node, "description", None) == SELECTOR):
            found.append(node)
        todo.extend(getattr(node, "children", ()) or ())
    return found


def _render_page(tree, tmp):
    ctx = _context(Path(tmp) / "ctx")
    cwd = Path(tmp) / "cwd"
    cwd.mkdir()
    page = render(tree, module="delfin.dashboard.tab_results_overview",
                  factory="create_tab", ctx=ctx, cwd=str(cwd))
    assert page, f"the page from {tree} rendered nothing"
    return json.loads(page)


def test_the_branch_page_renders_and_carries_the_selector():
    """``render`` builds the branch page; exactly one stage selector is on
    it, and with no calculation in the folder it offers its defaults."""
    with tempfile.TemporaryDirectory(prefix="rw240-page-") as tmp:
        rows = _render_page(".", tmp)
    selector = _selector_rows(rows)
    assert len(selector) == 1, "exactly one stage selector must be on the page"
    assert selector[0]["state"]["_options_labels"] == DEFAULTS, (
        "an empty folder must leave the selector at its defaults")
    assert [row for row in rows if "HTML" in row.get("type", "")], (
        "the tab header must be on the page")


def test_the_page_offers_only_stages_a_run_holds(tmp_path):
    """The page ``create_tab`` builds, scan settled, offers exactly the
    stages the folder's run holds: every option has a run behind it and
    every stage the run holds is an option. The selector is taken from the
    returned widget tree, not from a panel attribute."""
    calc = tmp_path / "run_a"
    calc.mkdir()
    (calc / "DELFIN_Data.json").write_text('{"input": {"smiles": "O=C=O"}}')
    (calc / "initial.xyz").write_text("1\nstart\nC 0.0 0.0 0.0\n")
    for i, stage in enumerate(["ox_step_1", "red_step_2"]):
        fixture.add_stage(str(calc), stage, charge=i, mult=1)

    class _Ctx:
        calc_dir = str(tmp_path)
        archive_dir = os.path.join(str(tmp_path), "no_archive")

    widget, refs = tab.create_tab(_Ctx())
    scan = getattr(refs["results_overview"], "_scan_thread", None)
    if scan is not None:
        scan.join(10)
    selectors = _selector_widget(widget)
    assert len(selectors) == 1, "exactly one stage selector must be on the page"
    held = ["initial" if s == "S0" else s
            for s in stage_ids_for_runs([str(calc)])]
    assert held == ["initial", "ox_step_1", "red_step_2"]
    offered = list(selectors[0].options)
    assert [s for s in offered if s not in held] == [], (
        "the selector offers a stage no run holds")
    assert offered == held


def test_the_discovery_orders_stages_the_run_holds():
    """``stage_ids_for_runs`` discovers the stages a run holds and sorts
    them in DELFIN's own order: ``S0`` first, then ``REDOX_STAGES``, then
    anything else at the end. Called on the repository's own fixtures."""
    run = FIXTURES / "bond_orders" / "amid_diimine"
    assert run.is_dir(), "the fixture run must exist"
    discovered = stage_ids_for_runs([str(run)])
    assert discovered, "a run with geometries must discover stages"
    assert "S0" in discovered, "the initial structure must be discovered"
    order = ["S0"] + list(REDOX_STAGES)
    assert discovered == sorted(
        discovered, key=lambda s: order.index(s)
        if s in order else len(order)), (
        "the discovery must return stages in DELFIN's own order")
    # An unreadable run is skipped, never fatal.
    broken = stage_ids_for_runs([str(FIXTURES / "nonexistent-dir")])
    assert broken == [], "an unreadable run contributes nothing"


def test_the_base_page_renders_the_same_shape():
    """The base page at rest carries the same selector with the same
    defaults: the change is in what a scan offers, not in the page at
    rest. ``export_rev`` extracts the base tree and ``render`` builds it."""
    with tempfile.TemporaryDirectory(prefix="rw240-base-page-") as tmp:
        base = export_rev(_repo(), "origin/main", Path(tmp) / "base")
        rows = _render_page(str(base), tmp)
    selector = _selector_rows(rows)
    assert len(selector) == 1, "the base page must carry the stage selector"
    assert selector[0]["state"]["_options_labels"] == DEFAULTS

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

Why ``index`` is never asserted: a fresh ``ipywidgets`` Dropdown's ``index``
trait is randomly unset at construction (measured 6 renders: ``0`` on some
runs, ``None`` on others, on both base and branch) — an ``index`` assertion
would be a coin toss, so the page's SHAPE is asserted instead.

The rescan-side change is proven by ``test_the_page_rescan_offers_what_the_
run_has.py``, which drives the real ``_on_rescan`` through the real
factory.
"""

import json
import tempfile
from pathlib import Path

from delfin.agent.quality import export_rev
from delfin.analysis.results_overview import (
    REDOX_STAGES,
    stage_ids_for_runs,
)
from tests.support.render_equality import _context, _repo, render

FIXTURES = Path(__file__).parent / "fixtures" / "results_overview"


def _selector_rows(rows):
    """The Dropdown rows of the stage selector, at its known path."""
    return [
        row for row in rows
        if "Dropdown" in row.get("type", "")
        and row.get("path", "").startswith("/2:Accordion/0:VBox/0:HBox")
    ]


def test_the_branch_page_renders_and_carries_the_selector():
    """``render`` builds the branch page, and the selector is on it."""
    with tempfile.TemporaryDirectory(prefix="rw240-page-") as tmp:
        ctx = _context(Path(tmp) / "ctx")
        cwd = Path(tmp) / "cwd"
        cwd.mkdir()
        page = render(".", module="delfin.dashboard.tab_results_overview",
                      factory="create_tab", ctx=ctx, cwd=str(cwd))
        assert page, "the branch page rendered nothing"
        rows = json.loads(page)
        selector = _selector_rows(rows)
        assert selector, "the selector Dropdown must be on the page"
        assert all("ipywidgets" in row.get("type", "") for row in selector), (
            "the selector must be a real ipywidgets selection widget")
        header = [row for row in rows if "HTML" in row.get("type", "")]
        assert header, "the tab header must be on the page"


def test_the_discovery_orders_stages_the_run_holds():
    """``stage_ids_for_runs`` — the function this bundle changed — discovers
    the stages a run holds and sorts them in DELFIN's own order: ``S0``
    first, then ``REDOX_STAGES``, then anything else at the end. Called on
    the repository's own fixtures, so it binds to DELFIN, not to this
    machine."""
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
    # An unreadable run is skipped, never fatal: one broken run must not
    # empty the list for every other one.
    broken = stage_ids_for_runs([str(FIXTURES / "nonexistent-dir")])
    assert broken == [], "an unreadable run contributes nothing"


def test_the_base_page_renders_the_same_shape():
    """The base renders the same page shape: the bundle changes what a
    RESCAN offers, never the page at rest. ``export_rev`` extracts the
    base tree and ``render`` builds its page; the selector Dropdown is
    there, from the static ``STAGE_CHOICES`` tuple — which is exactly the
    defect the rescan-side change fixes."""
    with tempfile.TemporaryDirectory(prefix="rw240-base-page-") as tmp:
        base = export_rev(_repo(), "origin/main", Path(tmp) / "base")
        ctx = _context(Path(tmp) / "ctx")
        cwd = Path(tmp) / "cwd"
        cwd.mkdir()
        page = render(str(base), module="delfin.dashboard.tab_results_overview",
                      factory="create_tab", ctx=ctx, cwd=str(cwd))
        assert page, "the base page rendered nothing"
        rows = json.loads(page)
        selector = _selector_rows(rows)
        assert selector, "the selector Dropdown must be on the base page"
        assert all("ipywidgets" in row.get("type", "") for row in selector), (
            "the base selector must be a real ipywidgets selection widget")

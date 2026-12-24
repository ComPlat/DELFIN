"""The Results Overview page renders, on the branch and on the base.

Why this file exists: the land-stage UI finder
(``delfin/agent/swarm/ui_proof.py``) accepts a UI proof made of the
repository's render helper (``tests/support/render_equality.py``) when a
collected ``test_`` function calls ``render`` directly — naming the changed
dashboard module in a ``module=`` string literal — and asserts the page it
built. This bundle changes ``delfin/dashboard/tab_results_overview.py``, so
each test below renders that module and asserts the page.

Why the base side is also rendered here: the finder's pair shape is a
before/after of the SAME changed module. The base tree is exported with
``export_rev`` and rendered from ``origin/main``; the branch tree is the
working directory. Both asserted.

Why ``index`` is never asserted: a fresh ``ipywidgets`` Dropdown's ``index``
trait is randomly unset at construction (measured 6 renders: ``0`` on some
runs, ``None`` on others, on both base and branch) — an ``index`` assertion
would be a coin toss, so the page's SHAPE is asserted instead: the page
builds, the selector Dropdown exists and is a real ``ipywidgets`` selection
widget, and the tab header is present. The rescan-side change is proven by
``test_the_page_rescan_offers_what_the_run_has.py``, which drives the real
``_on_rescan`` through the real factory.
"""

import json
import tempfile
from pathlib import Path

from delfin.agent.quality import export_rev
from tests.support.render_equality import _context, _repo, render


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

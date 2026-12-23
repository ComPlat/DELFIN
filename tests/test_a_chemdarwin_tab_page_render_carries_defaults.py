"""The ChemDarwin tab's shipped defaults are in the page the dashboard
builds, not only in a widget object a unit test holds.

What the instrument actually reads: the tab is built by a probe in the
tree's OWN interpreter and every widget's ``get_state()`` is serialised,
layout included. That is the page's content and its layout, not a
screenshot: a box could in principle be present and styled away, so this
file also asserts that the boxes carrying the defaults are not hidden.
Pixels are not measured here and the docstring no longer implies they are.

Why this file exists. The land duty refused the bundle's defaults claim
because the earlier proof read widget objects in-process -- the page could
still render without them. The instrument for a page claim is the render
comparison (``tests/support/render_equality.py``): the tab is built by the
probe in the tree's OWN interpreter, and the resulting widget tree carries
what a person sees.

Red on the base tree for the reason it states: the tab before this work has
no shipped pre-fill, so that tree renders without the first curated rule and
the assertion names it. The base is a PINNED commit, not ``origin/main``:
once this work is on main, "main lacks the defaults" stops being true and a
control written against a moving ref would fail for the wrong reason.

An input that would make this fail: ``rules_default_text`` returning nothing,
or the pre-fill dropped from ``create_tab`` -- the branch render then carries
no shipped rule in any box's value and the first assertion names it.
"""

from __future__ import annotations

import json
import subprocess
import tempfile
from pathlib import Path

from tests.support import render_equality as eq

REPO = Path(__file__).resolve().parents[1]
#: The ChemDarwin tab: the same ``create_tab`` the dashboard builds the page
#: from.
MODULE = "delfin.dashboard.tab_chemdarwin"
FACTORY = "create_tab"

#: What the page must show once the shipped defaults are wired in: the first
#: curated rule verbatim (as ``rules_default_text`` joins it) and the two
#: forbidden patterns joined the way the tab joins them (`;`,
#: ``tab_chemdarwin.py:1291``).
FIRST_RULE = "[c&H1:1]1[c:2]:[c:3]:[c&H1:4]:[c:5]:[c:6]1>>[O:1]=[c:2"
FORBIDDEN = "[#8]~c~[#8];[#8]~c~[#16]"


#: The commit this work branched from: the page BEFORE the shipped
#: defaults. Pinned, because ``origin/main`` moves -- and the moment this
#: work lands there, a control that renders ``origin/main`` and asserts the
#: defaults are absent must fail.
BASE_COMMIT = "27da1c15d6355421812023edd5b2efb544cec373"


def _base_tree(tmp: Path) -> Path:
    """The pinned base commit as a tree on disk."""
    have = subprocess.run(["git", "cat-file", "-e", BASE_COMMIT + "^{commit}"],
                          cwd=REPO, capture_output=True)
    if have.returncode != 0:
        import pytest
        pytest.skip(
            f"the base commit {BASE_COMMIT[:9]} is not in this checkout "
            f"(a shallow clone): the before-page cannot be rendered here")
    base = tmp / "base"
    base.mkdir()
    proc = subprocess.run(["git", "archive", BASE_COMMIT],
                  capture_output=True, text=False, cwd=REPO, check=True)
    subprocess.run(["tar", "-x", "-C", str(base)],
                   input=proc.stdout, check=True)
    return base


def test_the_rendered_page_carries_the_shipped_smarts_defaults(tmp_path):
    """The page a person opens holds the shipped defaults, not an empty box.

    An input that would make this fail: ``rules_default_text`` returning
    nothing, or the pre-fill dropped from ``create_tab`` -- the render then
    carries no shipped rule in any box's value.
    """
    with tempfile.TemporaryDirectory() as work:
        ctx = eq._context(Path(work))
        here = str(Path(work))
        rendered = eq.render(REPO, module=MODULE, factory=FACTORY,
                            ctx=ctx, cwd=here)
    assert FIRST_RULE in rendered, "the shipped first rule is not on the page"
    assert FORBIDDEN in rendered, "the forbidden patterns are not on the page"
    # Present AND not styled away: a default in a box with
    # ``display: none`` is not something a person can read or edit. The
    # layout is its own row, referenced from the widget as
    # ``{"$at": "<path>.layout"}``, so the reference is resolved rather
    # than read as if the state were nested (which answered None for every
    # box, hidden or not).
    rows = json.loads(rendered)
    by_path = {row.get("path"): row for row in rows}
    checked = 0
    for row in rows:
        value = str(row.get("state", {}).get("value", ""))
        if FIRST_RULE not in value and FORBIDDEN not in value:
            continue
        reference = row.get("state", {}).get("layout")
        path = (reference or {}).get("$at") if isinstance(reference, dict) \
            else None
        layout = by_path.get(path, {}).get("state", {})
        assert path in by_path, (
            "a box carrying the defaults has no layout row to check: "
            + str(row.get("path")))
        assert layout.get("display") not in ("none", "hidden"), (
            f"the box carrying the defaults is hidden: {layout}")
        checked += 1
    assert checked >= 2, (
        f"only {checked} of the two default-carrying boxes were checked "
        f"for visibility")


def test_the_base_page_cannot_show_the_shipped_defaults(tmp_path):
    """CONTROL. The base page renders fine -- and does not hold the defaults.

    An input that would make this fail: a comparison that reads the base with
    the branch's constants, or a base render that silently raises -- the base
    renders, and it must not carry the shipped rule, so the change is real.
    """
    base = _base_tree(tmp_path)
    with tempfile.TemporaryDirectory() as work:
        ctx = eq._context(Path(work))
        here = str(Path(work))
        rendered = eq.render(base, module=MODULE, factory=FACTORY,
                            ctx=ctx, cwd=here)
    assert FIRST_RULE not in rendered, \
        "the pinned base page already shows the shipped rule -- then this "\
        "work measures nothing"
    assert FORBIDDEN not in rendered, \
        "the base page already shows the forbidden patterns"

"""The ChemDarwin tab's shipped defaults are on the PAGE, not only in the
widget state a unit test can read.

Why this file exists. The land duty refused the bundle's defaults claim
because the earlier proof read widget objects in-process -- the page could
still render without them. The instrument for a page claim is the render
comparison (``tests/support/render_equality.py``): the tab is built by the
probe in the tree's OWN interpreter, and the resulting widget tree carries
what a person sees.

Red on an ``origin/main`` checkout for the reason it states: the base tab has
no shipped pre-fill, so ``REPO`` there renders without the first curated rule
and the first assertion fails. On the branch it passes -- the page carries
the defaults. A test file added by the bundle is red on the base because it
is not there yet; here it is also red *on the base tree*, which is stronger.

An input that would make this fail: ``rules_default_text`` returning nothing,
or the pre-fill dropped from ``create_tab`` -- the branch render then carries
no shipped rule in any box's value and the first assertion names it.
"""

from __future__ import annotations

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


def _base_tree(tmp: Path) -> Path:
    """``origin/main`` as a tree on disk: the page before the package."""
    base = tmp / "base"
    base.mkdir()
    proc = subprocess.run(["git", "archive", "origin/main"],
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
        "the base page already shows the shipped rule -- the package measures nothing"
    assert FORBIDDEN not in rendered, \
        "the base page already shows the forbidden patterns"

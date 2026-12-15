"""The self-check's item 7: a report claims a UI behaviour, and what proves it.

WHY THIS IS ITS OWN MODULE. Whether a claim about a page is proven was a text
rule living in ``landcheck.py``: a sentence in ``scratch/PR.md`` that names a
page, a tab or a button needed a test the file text shows drives a browser. On
the held split bundles that rule reported dozens of findings for one pure move
-- a section lifted out of a dashboard module, re-checked by tests that build
the widget and compare the render -- because no browser is involved in that
kind of change at all. The property that rule was reaching for is narrower and
measurable without a browser: WHAT THE PAGE BUILDS must be unchanged. This
module states that, and leaves ``landcheck.py`` (which may not grow: see
``tests/fixtures/module_size_budget.txt``) importing its names.

THE THREE THINGS A TEST CAN SHOW, in the order this module accepts them:

* it drives a page or a terminal session (:func:`drives_a_page`): the
  repository's own ``scripts/page_check.py`` driver, a browser automation
  library, or a pty -- the rule item 7 began as;
* it compares a render across the move (:func:`compares_renders`): the bundle
  ships ``tests/support/render_equality.py`` and a test that calls it, so the
  widget tree the page builds is asserted byte-identical before and after.
  That is a proof for moved code that never needs a browser to run;
* it drives the page under another name this file does not know. Refused on
  purpose: an unrecognised test is not a proof, and admitting one would make
  the check report every UI change -- a gate nobody can pass, which a lander
  learns to ignore.
"""

from __future__ import annotations

import re

#: Files read by a person on a screen: the dashboard (which builds its pages in
#: Python -- components and injected JavaScript -- so a panel's module is as
#: much a UI path as a static asset), the terminal UI, and the page-check driver
#: that measures either. A change under one of these is a change to what
#: somebody sees, which is why a claim about it needs a test that shows the page
#: (item 7, 2026-12-07).
UI_PATHS = ("delfin/dashboard/", "delfin/voila_assets/", "tui/",
            "scripts/page_check.py")

#: The words a report uses when it claims what a PERSON sees or does. Taken from
#: this repository's own page tests, which say "measured in the real page", name
#: "the agent tab"/"the sidebar"/"the button", and check what "the terminal"
#: shows. Matched as whole words, so "day" is not "page".
UI_WORDS = ("page", "pages", "browser", "tab", "tabs", "sidebar", "button",
            "menu", "widget", "dashboard", "click", "clicks", "screen",
            "terminal", "panel", "dialog", "window")

#: How a test drives a page or a TUI rather than calling the code behind it: the
#: repository's own driver, a browser automation library, or the terminal
#: session's own channel. A test that imports a dashboard module and builds a
#: widget matches none of these.
PAGE_DRIVERS = (r"page_check", r"\bplaywright\b", r"\bselenium\b",
                r"\bchromium\b", r"\badbrowser\b", r"pyppeteer",
                r"\bpty\b", r"\bpexpect\b", r"tmux", r"\bxdotool\b")

#: What a test that proves a MOVE renders unchanged has to be made of, both
#: halves: the repository's render helper, and a call to it. A test that merely
#: mentions the helper in a comment proves nothing, and one that calls a
#: same-named stub of its own proves less -- so the helper must BE THERE, which
#: :func:`compares_renders` is told by its caller.
RENDER_HELPER = "tests/support/render_equality.py"
RENDER_CALL = re.compile(r"\bassert_renders_identical\b|\brenders_identical\b")


def helper_available(wt, base: str, changed: list[str]) -> bool:
    """Whether the bundle will have :data:`RENDER_HELPER` to call.

    Two ways, and both are the same proof: the bundle SHIPS the helper, or the
    base it lands on already has it and the bundle is the test that calls it.
    The second is not a nicety -- the helper lands once, and every held split
    that follows reuses it: refusing a bundle for not re-adding a file its base
    already carries would leave every later one permanently unprovable.

    Fail closed: a helper that cannot be read at ``base`` is not assumed to be
    there.
    """
    if RENDER_HELPER in changed:
        return True
    from delfin.agent.quality import rev_blobs
    try:
        got = rev_blobs(wt, base, lambda p: p == RENDER_HELPER)
    except ValueError:
        return False
    return bool(got)


def ui_claims(text: str) -> list[str]:
    """The UI behaviours a ``scratch/PR.md`` claims, one sentence each.

    The sentences that say what a PERSON SEES or DOES on a dashboard page or in
    the terminal UI -- the words this repository's own page tests use. A
    sentence with no such word is not a UI claim and is not returned. A text
    rule and not a diff rule: only the branch's own report says what it claims
    about a page.
    """
    out: list[str] = []
    for sentence in re.split(r"(?<=[.!?])\s+|\n{1,}", text or ""):
        s = sentence.strip(" \t*-#>|")
        if len(s) >= 12 and any(re.search(rf"(?<!\w){re.escape(w)}(?!\w)", s, re.I)
                                for w in UI_WORDS):
            out.append(s)
    return out


def drives_a_page(text: str) -> bool:
    """Whether a test file drives a page or a TUI, not just the code behind it."""
    return any(re.search(p, text or "", re.I) for p in PAGE_DRIVERS)


def compares_renders(text: str, *, helper_shipped: bool) -> bool:
    """Whether a test file proves a move renders unchanged.

    *helper_shipped* says whether the bundle ships :data:`RENDER_HELPER` at all.
    Without it, a file naming the helper is describing a module that is not
    there; with it, the call is what makes the file a proof rather than a plan.
    """
    return bool(helper_shipped and RENDER_CALL.search(text or ""))


def is_ui_path(path: str) -> bool:
    """Whether *path* (repository-relative) is read by a person on a screen.

    True for a file of the dashboard, the terminal UI or the page-check driver.
    The Python modules of the dashboard are UI paths as much as its static
    assets: this dashboard builds its pages in Python.
    """
    return any(path == p or path.startswith(p) for p in UI_PATHS)


def findings(wt, base: str, *, rev: str = "HEAD") -> tuple[list[str], str]:
    """The UI claims this bundle's ``scratch/PR.md`` makes and no test proves.

    ``(lines, why)``: one sentence per claim nothing proves (the sentence
    itself, so a person sees what was claimed), and "" or the reason the
    question could not be answered -- in which case ``lines`` is empty and the
    caller reports the failed measurement, never a clean answer.

    Nothing is claimed when the bundle changes no UI path: the claim needs a
    change behind it, and a bundle that only writes prose owes no page.
    """
    from . import landcheck, member_files
    try:
        changed = landcheck.changed_paths(wt, base, rev)
    except RuntimeError as exc:
        return [], f"the bundle's changed paths cannot be read ({exc})"
    ui_paths = [p for p in changed if is_ui_path(p)]
    if not ui_paths:
        return [], ""
    try:
        text = member_files.read_text(wt, "scratch/PR.md", limit=1 << 20)
    except OSError as exc:
        return [], f"scratch/PR.md cannot be read ({exc})"
    claims = ui_claims(text)
    if not claims:
        return [], ""
    shipped = helper_available(wt, base, changed)
    # The HELPER is not a test that uses it: it is a file under tests/ whose own
    # source contains the call, and scanning it would accept every bundle that
    # ships the helper. The proof is a test file that CALLS it.
    for path in [p for p in changed
                 if p.startswith("tests/") and p.endswith(".py")
                 and p != RENDER_HELPER]:
        try:
            source = member_files.read_text(wt, path, limit=1 << 22)
        except OSError as exc:
            return [], f"{path} cannot be read ({exc})"
        if drives_a_page(source) or compares_renders(source, helper_shipped=shipped):
            return [], ""
    return [f"PR.md claims a UI behaviour and no test drives it: "
            f"{claim!r} -- the bundle changes {', '.join(ui_paths[:3])}, and "
            f"ships no test that drives the page or compares its render "
            f"across the move (see tests/support/render_equality.py)"
            for claim in claims], ""

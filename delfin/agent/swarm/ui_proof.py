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

import ast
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
#: halves: the repository's render helper, and a CALL to it. A test that merely
#: names the helper in a docstring or a comment proves nothing, and one that
#: calls a same-named stub of its own proves less -- so the helper must BE
#: THERE and BE THE REAL ONE, which :func:`compares_renders` is told by its
#: caller and :func:`helper_available` checks.
RENDER_HELPER = "tests/support/render_equality.py"
RENDER_MODULE = "tests.support.render_equality"
#: The two public entry points a test can call.
RENDER_CALLS = frozenset({"assert_renders_identical", "renders_identical"})
#: The normalisation anchors an intact helper is made of: the IPY_MODEL
#: reference matcher and the get_state trait walk. A same-named stub without
#: them compares nothing.
RENDER_ANCHORS = ("IPY_MODEL", "get_state")
#: The functions the helper's callers import.
RENDER_FUNCS = ("renders_identical", "assert_renders_identical")


def _anchors_in_body(tree: ast.AST) -> set[str]:
    """The anchors naming a normalisation step in *tree*'s CODE, not in prose.

    A comment is not in the syntax tree at all; a docstring is a bare string
    statement and is prose. A string the helper actually uses -- its embedded
    probe source -- is code. So an anchor named only in a comment or docstring
    names nothing, and a same-named stub cannot claim the normalisation by
    describing it.
    """
    docstrings = {id(n.value) for n in ast.walk(tree)
                  if isinstance(n, ast.Expr)
                  and isinstance(n.value, ast.Constant)
                  and isinstance(n.value.value, str)}
    found: set[str] = set()
    for node in ast.walk(tree):
        if isinstance(node, ast.Name):
            text = node.id
        elif isinstance(node, ast.Attribute):
            text = node.attr
        elif (isinstance(node, ast.Constant) and isinstance(node.value, str)
              and id(node) not in docstrings):
            text = node.value
        elif isinstance(node, (ast.FunctionDef, ast.AsyncFunctionDef,
                               ast.ClassDef)):
            text = node.name
        else:
            continue
        for anchor in RENDER_ANCHORS:
            if anchor in text:
                found.add(anchor)
    return found


def _helper_intact(source: str) -> bool:
    """Whether *source* is the render helper and not a same-named stub.

    Fail closed: a source that does not parse, lacks a normalisation anchor
    in its body (comments and docstrings do not count), or lacks either public
    function is not the helper.
    """
    try:
        tree = ast.parse(source or "")
    except SyntaxError:
        return False
    if not set(RENDER_ANCHORS) <= _anchors_in_body(tree):
        return False
    funcs = {n.name for n in tree.body
             if isinstance(n, (ast.FunctionDef, ast.AsyncFunctionDef))}
    return set(RENDER_FUNCS) <= funcs


def helper_available(wt, base: str, changed: list[str]) -> bool:
    """Whether the bundle will have an INTACT :data:`RENDER_HELPER` to call.

    Two ways, and both are the same proof: the bundle SHIPS the helper, or the
    base it lands on already has it and the bundle is the test that calls it.
    The second is not a nicety -- the helper lands once, and every held split
    that follows reuses it: refusing a bundle for not re-adding a file its base
    already carries would leave every later one permanently unprovable.

    Either way the helper's source is read and checked (:func:`_helper_intact`):
    a same-named stub at the same path is not the proof.

    Fail closed: a helper that cannot be read at ``base`` or in the worktree
    is not assumed to be the intact one.
    """
    if RENDER_HELPER in changed:
        from . import member_files
        try:
            source = member_files.read_text(wt, RENDER_HELPER, limit=1 << 22)
        except OSError:
            return False
        return _helper_intact(source)
    from delfin.agent.quality import rev_blobs
    try:
        got = rev_blobs(wt, base, lambda p: p == RENDER_HELPER)
    except ValueError:
        return False
    if not got:
        return False
    return _helper_intact(got[0][1].decode("utf-8", "replace"))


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
    """Whether a test file CALLS the render helper across a move.

    *helper_shipped* says whether the bundle ships (or inherits) an intact
    :data:`RENDER_HELPER`. Without it, a file naming the helper is describing a
    module that is not there; with it, a real call imported from that module
    is what makes the file a proof rather than a plan.

    The call is read from the parsed syntax tree, not the raw text: a docstring
    or a comment that names ``assert_renders_identical`` is prose, and a file
    that does not parse has no call in it. Fail closed on a parse error.
    """
    if not helper_shipped:
        return False
    try:
        tree = ast.parse(text or "")
    except SyntaxError:
        return False
    from . import landcheck
    imports = landcheck._imported_modules(tree)
    if not any(m == RENDER_MODULE or m.startswith(RENDER_MODULE + ".")
               for m in imports):
        return False
    return bool(landcheck._called_names(tree) & RENDER_CALLS)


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
    from . import land, landcheck, member_files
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
    # ships the helper. A run-configuration file (conftest.py and friends) is
    # not a test either: it decides how a run REPORTS, and the gate never
    # trusts a bundle's conftest as evidence. The proof is a collected TEST
    # MODULE that CALLS the helper.
    for path in [p for p in changed
                 if p.startswith("tests/") and p != RENDER_HELPER
                 and land._is_test_module(p)
                 and not landcheck.is_config_path(p)]:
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

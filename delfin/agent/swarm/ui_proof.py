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
#: The public entry points a test can call. ``render`` builds one tree's page;
#: it proves a page that is MEANT to change (2026-12-22: a bundle adding
#: defaults to a tab could not prove them with the two equality calls), and is
#: accepted only as a before/after pair whose results are asserted.
RENDER_CALLS = frozenset({"assert_renders_identical", "renders_identical",
                          "render"})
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

    Once the base carries the helper, the BASE copy is the one the move is
    measured with and any bundle change to it is refused: a bundle that
    rewrites the helper into a stub would otherwise be judged by its own copy.
    When the base does not carry it, the bundle may ship it, and the shipped
    source is checked (:func:`_helper_intact`) like the base copy.

    Fail closed: a helper that cannot be read at ``base`` or in the worktree
    is not assumed to be the intact one.
    """
    from delfin.agent.quality import rev_blobs
    from .worktree_config import operator_repo_of
    try:      # the base's content: read in the run's own repository
        got = rev_blobs(operator_repo_of(wt) or wt, base, lambda p: p == RENDER_HELPER)
    except ValueError:
        return False
    if got:
        if RENDER_HELPER in changed:
            return False
        return _helper_intact(got[0][1].decode("utf-8", "replace"))
    if RENDER_HELPER not in changed:
        return False
    from . import member_files
    try:
        source = member_files.read_text(wt, RENDER_HELPER, limit=1 << 22)
    except OSError:
        return False
    return _helper_intact(source)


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


def _helper_bindings(tree: ast.AST) -> tuple[dict[str, str], set[str], set[str]]:
    """``(bare, modules, defined)``: the names bound to the helper by import.

    ``bare`` maps a local name to the helper function it imports (``from
    tests.support.render_equality import assert_renders_identical [as x]``);
    ``modules`` holds the names bound to the helper MODULE itself (``from
    tests.support import render_equality [as x]`` or ``import ... as x``);
    ``defined`` is every other module-level name the file binds or defines, so
    a same-named local function shadows the import and a call to it is not a
    call to the helper.
    """
    bare: dict[str, str] = {}
    modules: set[str] = set()
    defined: set[str] = set()
    for node in tree.body:
        if isinstance(node, ast.ImportFrom):
            mod = node.module or ""
            if node.level == 0 and mod == RENDER_MODULE:
                for a in node.names:
                    if a.name in RENDER_CALLS:
                        bare[a.asname or a.name] = a.name
                    elif a.asname:
                        defined.add(a.asname)
            elif node.level == 0 and mod == "tests.support":
                for a in node.names:
                    if a.name == "render_equality":
                        modules.add(a.asname or a.name)
                    elif a.asname:
                        defined.add(a.asname)
            else:
                for a in node.names:
                    if a.asname:
                        defined.add(a.asname)
        elif isinstance(node, ast.Import):
            for a in node.names:
                if a.name == RENDER_MODULE and a.asname:
                    modules.add(a.asname)
                elif a.asname:
                    defined.add(a.asname)
        elif isinstance(node, (ast.FunctionDef, ast.AsyncFunctionDef,
                               ast.ClassDef)):
            defined.add(node.name)
        elif isinstance(node, ast.Assign):
            for t in node.targets:
                if isinstance(t, ast.Name):
                    defined.add(t.id)
        elif isinstance(node, ast.AnnAssign) and isinstance(node.target, ast.Name):
            defined.add(node.target.id)
    bare = {k: v for k, v in bare.items() if k not in defined}
    return bare, modules - defined, defined


def _call_kind(call: ast.Call, bare: dict[str, str], modules: set[str]) -> str | None:
    """The helper function *call* invokes, or None when it is not the helper's."""
    f = call.func
    if isinstance(f, ast.Name):
        return bare.get(f.id)
    if (isinstance(f, ast.Attribute) and isinstance(f.value, ast.Name)
            and f.value.id in modules and f.attr in RENDER_CALLS):
        return f.attr
    return None


def _is_skipped(decorator: ast.expr) -> bool:
    """Whether a decorator marks a test skipped (or xfailed)."""
    node = decorator.func if isinstance(decorator, ast.Call) else decorator
    parts: list[str] = []
    while isinstance(node, ast.Attribute):
        parts.append(node.attr)
        node = node.value
    if isinstance(node, ast.Name):
        parts.append(node.id)
    dotted = ".".join(reversed(parts))
    return bool(re.search(r"(?:^|\.)(?:skip|skipif|xfail)(?:$|\.)", dotted))


def _module_level_skip(tree: ast.AST) -> bool:
    """Whether ``pytestmark`` at module level skips the whole file."""
    for node in tree.body:
        if (isinstance(node, ast.Assign)
                and any(isinstance(t, ast.Name) and t.id == "pytestmark"
                        for t in node.targets)):
            for sub in ast.walk(node.value):
                if (isinstance(sub, ast.Attribute)
                        and sub.attr in ("skip", "skipif", "xfail")):
                    return True
    return False


def _calls_in_body(func: ast.AST) -> list[ast.Call]:
    """Calls in a test function's body, never inside a nested def or lambda."""
    out: list[ast.Call] = []

    def walk(node: ast.AST) -> None:
        for child in ast.iter_child_nodes(node):
            if isinstance(child, (ast.FunctionDef, ast.AsyncFunctionDef,
                                  ast.Lambda, ast.ClassDef)):
                continue
            if isinstance(child, ast.Call):
                out.append(child)
            walk(child)

    for stmt in getattr(func, "body", ()):
        if isinstance(stmt, (ast.FunctionDef, ast.AsyncFunctionDef, ast.ClassDef)):
            continue
        walk(stmt)
    return out


def _result_checked(call: ast.Call, parent: dict) -> bool:
    """Whether ``renders_identical(...)``'s result is asserted as a verdict.

    The tuple ``(same, why)`` is only checked by ``assert ... [0]`` (or
    ``assert ... [0] is True``); a bare call throws the verdict away.
    """
    sub = parent.get(call)
    if not (isinstance(sub, ast.Subscript) and isinstance(sub.slice, ast.Constant)
            and sub.slice.value == 0):
        return False
    up = parent.get(sub)
    if isinstance(up, ast.Assert) and up.test is sub:
        return True
    if (isinstance(up, ast.Compare) and up.left is sub and len(up.ops) == 1
            and isinstance(up.ops[0], ast.Is)
            and isinstance(up.comparators[0], ast.Constant)
            and up.comparators[0].value is True):
        top = parent.get(up)
        return isinstance(top, ast.Assert) and top.test is up
    return False


def _render_asserted(call: ast.Call, parent: dict, test: ast.AST) -> bool:
    """Whether ``render(...)``'s page reaches an ``assert`` of *test*: inside
    the assert itself, or through one name it is bound to (``page = render(..)``
    and later ``assert ... page ...``). A page built and never asserted proves
    nothing."""
    node = call
    while node in parent and node is not test:
        node = parent[node]
        if isinstance(node, ast.Assert):
            return True
        if isinstance(node, (ast.Assign, ast.AnnAssign)):
            targets = node.targets if isinstance(node, ast.Assign) else [node.target]
            names = {t.id for t in targets if isinstance(t, ast.Name)}
            return bool(names) and any(
                isinstance(a, ast.Assert) and any(
                    isinstance(n, ast.Name) and n.id in names
                    for n in ast.walk(a.test))
                for a in ast.walk(test))
        if isinstance(node, ast.stmt):
            return False
    return False


def _proof_calls(tree: ast.AST, parent: dict) -> list[ast.Call]:
    """The helper calls that can prove a move: in a collected, unskipped test."""
    from . import landcheck
    bare, modules, _ = _helper_bindings(tree)
    if _module_level_skip(tree):
        return []
    out: list[ast.Call] = []
    for _prefix, test in landcheck._test_defs(tree):
        if any(_is_skipped(d) for d in getattr(test, "decorator_list", ())):
            continue
        for call in _calls_in_body(test):
            kind = _call_kind(call, bare, modules)
            if kind is None:
                continue
            if kind == "renders_identical" and not _result_checked(call, parent):
                continue
            if kind == "render" and not _render_asserted(call, parent, test):
                continue
            out.append(call)
    return out


def _literal_kwarg(call: ast.Call, name: str) -> str:
    """The string literal a keyword argument carries, or "" when not literal."""
    for kw in call.keywords:
        if kw.arg == name:
            if isinstance(kw.value, ast.Constant) and isinstance(kw.value.value, str):
                return kw.value.value
            return ""
    return ""


def _module_path(name: str) -> str:
    """The repository path of a dotted module name, or "" when not dotted."""
    if not re.fullmatch(r"[A-Za-z_]\w*(\.[A-Za-z_]\w*)+", name or ""):
        return ""
    return name.replace(".", "/") + ".py"


def _ref_matches_base(wt, ref: str, base: str) -> bool:
    """Whether the literal *ref* names the BASE commit, not the bundle's tree.

    ``ref='HEAD'`` is the tree being compared in a landing worktree; any ref
    must resolve to the same commit as the base the bundle lands on.
    """
    from . import landcheck
    if not wt or not base or not ref:
        return False
    if ref == "HEAD" or ref.startswith(("HEAD~", "HEAD^", "@")):
        return False

    def commit(name: str) -> str:
        got = landcheck._git(["rev-parse", "--verify", "--quiet",
                              f"{name}^{{commit}}"], wt)
        return (got.stdout or "").strip() if got.returncode == 0 else ""

    target = commit(base)
    return bool(target) and commit(ref) == target


def _call_targets_base_and_changed(call: ast.Call, wt, base: str,
                                   changed: list[str]) -> bool:
    """B5: the call names the base ref and a CHANGED dashboard module."""
    module = _literal_kwarg(call, "module")
    path = _module_path(module)
    if not path or path not in changed or not path.startswith("delfin/dashboard/"):
        return False
    return _ref_matches_base(wt, _literal_kwarg(call, "ref"), base)


def compares_renders(text: str, *, helper_shipped: bool, base: str = "",
                     changed: list[str] | None = None, wt=None,
                     renderable: bool = False) -> bool:
    """Whether a test file CALLS the render helper across a move.

    *helper_shipped* says whether the bundle ships (or inherits) an intact
    :data:`RENDER_HELPER`. *renderable* says every changed UI path is a
    dashboard module the helper can import and render (a tui/ change is not).
    The call must be the imported helper's name (not a local same-named
    function), inside a collected unskipped ``test_`` function, its result
    checked when it is ``renders_identical``, and it must name the base ref
    and a changed dashboard ``module=``. Fail closed on a parse error.
    """
    if not helper_shipped or not renderable or not wt:
        return False
    try:
        tree = ast.parse(text or "")
    except SyntaxError:
        return False
    parent = {c: n for n in ast.walk(tree) for c in ast.iter_child_nodes(n)}
    paths = list(changed or ())
    bare, modules, _ = _helper_bindings(tree)
    renders: dict[str, int] = {}
    for call in _proof_calls(tree, parent):
        if _call_kind(call, bare, modules) == "render":
            # A page meant to change: a before/after pair of asserted renders
            # of the same changed dashboard module (the base side renders an
            # extracted base tree, so it carries no ref this file could check).
            path = _module_path(_literal_kwarg(call, "module"))
            if path in paths and path.startswith("delfin/dashboard/"):
                renders[path] = renders.get(path, 0) + 1
            continue
        if _call_targets_base_and_changed(call, wt, base, paths):
            return True
    return any(n >= 2 for n in renders.values())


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
    # The helper renders a dashboard module of the repository; a change under
    # tui/ (or the page-check driver itself) is not something it can compare.
    renderable = all(p.startswith("delfin/dashboard/") and p.endswith(".py")
                     for p in ui_paths)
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
        if drives_a_page(source) or compares_renders(
                source, helper_shipped=shipped, base=base, changed=changed,
                wt=wt, renderable=renderable):
            return [], ""
    return [f"PR.md claims a UI behaviour and no test drives it: "
            f"{claim!r} -- the bundle changes {', '.join(ui_paths[:3])}, and "
            f"ships no test that drives the page or compares its render "
            f"across the move (see tests/support/render_equality.py)"
            for claim in claims], ""

"""The size guard sees a function nested inside a try/if/with/for/while/match.

The ratchet in ``test_no_agent_module_grows_past_its_budget.py`` measured a
def only through a chain of ``def``/``class`` nodes: a ``def`` inside a
``try``/``if``/``with``/``for``/``while``/``match`` body was invisible to
``measure`` and got no fixture row, however large. Measured on origin/main
4423b0334 (2026-12-30): ``delfin/dashboard/tab_agent.py``'s ``_on_tool_use``
-- 320 lines at 19367-19686, nested inside ``_on_send`` -- had no row,
while every ``def``/``class`` chain was covered.

Each test here plants a fixture module under ``tmp_path`` and drives the
guard's REAL entry points (``measure`` -> ``compare``), so the claim is
about the guard, not a copy of it. Every test that asserts a nested def is
found is RED on origin/main for the reason it names: there ``walk`` never
enters the statement, so ``measure`` returns no entry and ``compare``
reports nothing. The controls (a 300-line def, a def reachable through the
old ``def``-chain) pass on both trees.

The planted defs are exactly FUNCTION_LIMIT + 1 = 301 lines counted the
way the guard counts them: the def line plus 300 body lines (AST
``end_lineno - lineno + 1``). The wrapper that holds them then runs over
300 lines itself -- a true reading of the ratchet -- so assertions pin
that the nested def's exact finding is reported, not the absence of any
other finding.
"""
from __future__ import annotations

import pytest

from test_no_agent_module_grows_past_its_budget import (  # noqa: F401
    FUNCTION_LIMIT,
    compare,
    measure,
)


def _tree(tmp_path, files: dict[str, str]):
    for rel, text in files.items():
        path = tmp_path / rel
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text(text, encoding="utf-8")
    return tmp_path


def _fragment(def_indent: str, body_lines: int, var: str = "n",
              tail: str = "") -> str:
    """A def of ``body_lines`` body lines at ``def_indent``, plus nothing.

    The body sits one level deeper than the def line, so the fragment is
    valid Python at any nesting. ``tail`` closes an open statement after
    the fragment (a bare ``try:`` needs its ``except``/``finally``).
    The planted def counts as ``body_lines + 1`` lines (def line included),
    so callers pass FUNCTION_LIMIT - 1 body lines for a 301-line def.
    """
    body = "".join(f"{def_indent}    {var}{i} = {i}\n"
                   for i in range(body_lines))
    return f"{def_indent}def inner():\n" + body + tail


# The finding compare() writes for an unrowed over-limit function.
def _new_finding(name: str, size: int) -> str:
    return (f"NEW function over {FUNCTION_LIMIT} lines: {name} has {size}. "
            f"Split it; a row is not the fix.")


# The planted def: 301 lines (def line + 300 body), named ``inner``.
def _planted(def_indent: str, tail: str = "", var: str = "n") -> str:
    return _fragment(def_indent, FUNCTION_LIMIT, var=var, tail=tail)


# -- the statement spellings the old walk never entered ---------------------
# (header text, the indent the inner def sits at inside that header)

@pytest.mark.parametrize("header,def_indent,tail", [
    pytest.param("def outer():\n    try:\n", "        ",
                 "    except Exception:\n        pass\n", id="try"),
    pytest.param("def outer():\n    if True:\n", "        ", "", id="if"),
    pytest.param("def outer():\n    with open(__file__):\n", "        ", "",
                 id="with"),
    pytest.param("def outer():\n    for _ in (1,):\n", "        ", "",
                 id="for"),
    pytest.param("def outer():\n    while False:\n", "        ", "",
                 id="while"),
    # a match case arm already carries a statement; the def follows it
    pytest.param("def outer():\n    match 1:\n        case _:\n            "
                 "pass\n", "            ", "", id="match"),
])
def test_a_def_nested_in_a_statement_body_is_measured(tmp_path, header,
                                                      def_indent, tail):
    """The planted case: one 301-line ``def`` inside one statement form.

    Red on origin/main: its ``walk`` stops at ``outer`` and never enters the
    ``try``/``if``/``with``/``for``/``while``/``match``, so the inner def has
    no entry and ``compare`` finds nothing.
    """
    src = header + _planted(def_indent, tail=tail)
    root = _tree(tmp_path, {"delfin/agent/f.py": src})
    found = compare(measure(root), {})
    assert _new_finding("delfin/agent/f.py::outer.inner",
                        FUNCTION_LIMIT + 1) in found, found


@pytest.mark.parametrize("header,def_indent", [
    pytest.param("def outer():\n    try:\n        pass\n"
                 "    except Exception:\n", "        ", id="except-handler"),
    pytest.param("def outer():\n    try:\n        pass\n    finally:\n",
                 "        ", id="finally"),
    pytest.param("def outer():\n    for _ in (1,):\n        pass\n"
                 "    else:\n", "        ", id="for-else"),
    pytest.param("def outer():\n    if True:\n        pass\n    else:\n",
                 "        ", id="if-else"),
])
def test_a_def_in_a_secondary_body_is_measured(tmp_path, header, def_indent):
    """Handlers, ``finally``, ``orelse`` bodies are statement bodies too."""
    src = header + _planted(def_indent)
    root = _tree(tmp_path, {"delfin/agent/f.py": src})
    found = compare(measure(root), {})
    assert _new_finding("delfin/agent/f.py::outer.inner",
                        FUNCTION_LIMIT + 1) in found, found


# -- controls: what the old walk already saw, and the boundary ------------

def test_a_def_at_the_boundary_is_not_reported(tmp_path):
    """Control passing on both trees: a 300-line def is under the limit.

    The wrapper that holds it runs over 300 lines itself (a true reading of
    the ratchet), so the assertion is that the boundary def is NOT among the
    findings -- not that no finding exists.
    """
    src = ("def outer():\n    try:\n"
           + _fragment("        ", FUNCTION_LIMIT - 1,
                       tail="    except Exception:\n        pass\n"))
    root = _tree(tmp_path, {"delfin/agent/f.py": src})
    found = compare(measure(root), {})
    assert not any("::outer.inner" in f for f in found), found


def test_a_def_in_a_def_chain_is_still_measured(tmp_path):
    """Control passing on both trees: the old ``def``-chain path is intact.

    The assertion is the SAME finding the base already reports, so it passes
    there too -- it pins that the fix did not move the chain spelling.
    """
    src = "def outer():\n" + _planted("    ")
    root = _tree(tmp_path, {"delfin/agent/f.py": src})
    found = compare(measure(root), {})
    assert _new_finding("delfin/agent/f.py::outer.inner",
                        FUNCTION_LIMIT + 1) in found, found


# -- the qualname carries the parent path ---------------------------------

def test_the_qualname_names_the_parent_scope(tmp_path):
    """A nested def is named ``parent.inner``, not ``inner`` alone.

    Red on origin/main: the finding does not exist there at all, so the
    parent-path assertion cannot hold.
    """
    src = ("def create_tab():\n"
           "    def on_send():\n"
           "        try:\n"
           + _planted("            ", var="x",
                      tail="        except Exception:\n            pass\n"))
    root = _tree(tmp_path, {"delfin/dashboard/f.py": src})
    found = compare(measure(root, package="delfin/dashboard"), {})
    assert _new_finding("delfin/dashboard/f.py::create_tab.on_send.inner",
                        FUNCTION_LIMIT + 1) in found, found


def test_a_nested_class_method_is_measured_under_its_class(tmp_path):
    """A class inside a statement body: its methods keep the class name."""
    src = ("try:\n"
           "    class Holder:\n"
           "        def method(self):\n"
           + "".join(f"            x{i} = {i}\n"
                     for i in range(FUNCTION_LIMIT))
           + "except Exception:\n    pass\n")
    root = _tree(tmp_path, {"delfin/agent/f.py": src})
    found = compare(measure(root), {})
    assert _new_finding("delfin/agent/f.py::Holder.method",
                        FUNCTION_LIMIT + 1) in found, found


# -- the row lifecycle works for nested names ------------------------------

def test_a_rated_nested_def_reports_grew_and_stale(tmp_path):
    """A nested def WITH a row is ratcheted like any other.

    Red on origin/main for the first half: there the def is not measured at
    all, so no GREW finding exists.
    """
    src = ("def outer():\n    try:\n"
           + _fragment("        ", FUNCTION_LIMIT + 10,
                       tail="    except Exception:\n        pass\n"))
    root = _tree(tmp_path, {"delfin/agent/f.py": src})
    ceilings = {("function", "delfin/agent/f.py::outer.inner"):
                FUNCTION_LIMIT + 10}
    found = compare(measure(root), ceilings)
    assert any(f.startswith("GREW function delfin/agent/f.py::outer.inner")
               for f in found), found
    # and the row for a nested def that is gone is stale
    root2 = _tree(tmp_path / "b", {"delfin/agent/g.py": "X = 1\n"})
    found2 = compare(measure(root2), ceilings)
    assert any(f.startswith("STALE row") for f in found2), found2


# -- the planted real-world case from the package brief --------------------

def test_the_planted_tab_agent_shape_is_red_without_a_row(tmp_path):
    """A 301-line def inside ``_on_send``'s ``try`` (X6 19).

    The shape measured in ``delfin/dashboard/tab_agent.py`` before the fix:
    ``create_tab`` -> ``_on_send`` -> ``try`` -> a 320-line callback.
    Red on origin/main: no finding at all there.
    """
    src = ("def create_tab():\n"
           "    def _on_send():\n"
           "        try:\n"
           + _fragment("            ", FUNCTION_LIMIT, var="x",
                       tail="        except Exception:\n            pass\n")
           .replace("def inner():", "def _on_tool_use(tool_name):", 1))
    root = _tree(tmp_path, {"delfin/dashboard/tab_f.py": src})
    found = compare(measure(root, package="delfin/dashboard"), {})
    assert _new_finding("delfin/dashboard/tab_f.py::create_tab._on_send."
                        "_on_tool_use", FUNCTION_LIMIT + 1) in found, found
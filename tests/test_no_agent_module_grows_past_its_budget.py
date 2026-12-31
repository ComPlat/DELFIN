"""No module or function of the agent framework or the dashboard grows past
its budget.

The rule (2026-12-11): no large monoliths in the agent framework. The
extraction plan (docs/ARCHITECTURE_CORE.md) was in force while
``delfin/agent/api_client.py`` grew from 39,680 lines to 40,455: without a
ceiling, every extraction is refilled by the next feature.

The same ratchet was extended to ``delfin/dashboard`` (2026-12-11): the
dashboard holds ``tab_agent.py`` at 26,693 lines, the largest module in
the repository outside ``delfin/agent``, with the same refill risk. Its
rows were seeded from ``origin/main`` as it was, and its numbers obey the
same rule: down only.

And to ``delfin/manta`` (2026-12-24), seeded from ``origin/main`` ed2a8fa01:
``topo_isomers.py`` (4,646 lines, one function of 1,430) is split by pure
moves, and each move lowers its row in the same change. The census and the
import-cycle ratchet leave ``delfin/manta`` alone (frozen Paper-1 code); this
one only measures lines, which a pure move changes and a build never sees.

``tests/fixtures/module_size_budget.txt`` records the CEILINGS:

* ``module <lines> <path>`` for every ``delfin/agent/**/*.py`` over
  :data:`MODULE_LIMIT` lines; a file without a row may not exceed the limit;
* ``function <lines> <path>::<qualname>`` for every function over
  :data:`FUNCTION_LIMIT` lines; a function without a row may not exceed it.

The numbers may only go DOWN:

* a file or function above its ceiling fails, naming it;
* one that shrank more than :data:`SLACK` lines below its ceiling fails too,
  until the row is lowered in the same change -- otherwise the paid-down lines
  could be spent again unseen;
* a row whose file or function no longer exists, or is now under the limit,
  fails as stale.

A ceiling is lowered by a person editing the row; it is never raised to make
this test green. A change that must grow a listed module extracts code from it.
"""
from __future__ import annotations

import ast
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
FIXTURE = ROOT / "tests" / "fixtures" / "module_size_budget.txt"

#: Lines a module may have without a row in the fixture.
MODULE_LIMIT = 1500
#: Lines a function may have without a row in the fixture.
FUNCTION_LIMIT = 300
#: How far under its ceiling a listed item may sit before its row must be lowered.
SLACK = 50
#: Generated or frozen trees the ratchet does not judge.
EXCLUDED_PREFIXES = ("delfin/agent/pack/benchmark/",)


def _lines(text: str) -> int:
    """Lines of the module's BODY: leading blank lines do not count.

    A blank line above the docstring is formatting, not code. Counting it
    made the ratchet fail with ``GREW <module>: N -> N+1`` whenever a tool
    or a formatter put one there -- a test of nothing, since no code was
    added. ``test_a_blank_line_at_the_top_is_not_growth`` below pins this.
    """
    text = text.lstrip("\n")
    return text.count("\n") + (0 if text.endswith("\n") or not text else 1)


def measure(root: Path = ROOT,
            package: str = "delfin/agent") -> dict[tuple[str, str], int]:
    """``{(kind, name): lines}`` for one package tree, over its limit."""
    out: dict[tuple[str, str], int] = {}
    for path in sorted((root / package).rglob("*.py")):
        rel = path.relative_to(root).as_posix()
        if rel.startswith(EXCLUDED_PREFIXES):
            continue
        src = path.read_text(encoding="utf-8", errors="replace")
        n = _lines(src)
        if n > MODULE_LIMIT:
            out[("module", rel)] = n
        tree = ast.parse(src, filename=rel)

        def walk(node, prefix: str) -> None:
            for child in ast.iter_child_nodes(node):
                if isinstance(child, (ast.FunctionDef, ast.AsyncFunctionDef,
                                      ast.ClassDef)):
                    qual = prefix + child.name
                    if not isinstance(child, ast.ClassDef):
                        size = child.end_lineno - child.lineno + 1
                        if size > FUNCTION_LIMIT:
                            out[("function", f"{rel}::{qual}")] = size
                    walk(child, qual + ".")
                else:
                    # Every other statement is a body to descend into: a def
                    # inside a try/if/with/for/while/match body -- handlers,
                    # orelse, finalbody and every future statement spelling
                    # included -- is the module's code, named under its parent
                    # def/class path. Measured blind until 2026-12-30
                    # (tab_agent.py's 320-line ``_on_tool_use``, nested inside
                    # ``_on_send``, had no row). The prefix does not grow: a
                    # statement is not a scope, and a future statement
                    # spelling needs no allow-list entry here: else covers
                    # every statement node, listed or not.
                    walk(child, prefix)

        walk(tree, "")
    return out


def parse(text: str) -> dict[tuple[str, str], int]:
    rows: dict[tuple[str, str], int] = {}
    for number, line in enumerate(text.splitlines(), 1):
        if not line.strip() or line.lstrip().startswith("#"):
            continue
        parts = line.split("\t")
        if len(parts) != 3 or parts[0] not in ("module", "function") \
                or not parts[1].isdigit():
            raise ValueError(f"{FIXTURE.name}:{number}: not "
                             f"'module|function<TAB>lines<TAB>name': {line!r}")
        key = (parts[0], parts[2])
        if key in rows:
            raise ValueError(f"{FIXTURE.name}:{number}: duplicate row {key}")
        rows[key] = int(parts[1])
    return rows


def compare(now: dict, ceilings: dict) -> list[str]:
    """Every finding, one line each, naming the row to write."""
    found: list[str] = []
    for (kind, name), size in sorted(now.items()):
        limit = MODULE_LIMIT if kind == "module" else FUNCTION_LIMIT
        ceiling = ceilings.get((kind, name))
        if ceiling is None:
            found.append(f"NEW {kind} over {limit} lines: {name} has {size}. "
                         f"Split it; a row is not the fix.")
        elif size > ceiling:
            found.append(f"GREW {kind} {name}: {ceiling} -> {size}. Extract "
                         f"code; the ceiling is not raised.")
        elif size < ceiling - SLACK:
            found.append(f"SHRANK {kind} {name}: {ceiling} -> {size}. Lower "
                         f"its row to: {kind}\t{size}\t{name}")
    for (kind, name), ceiling in sorted(ceilings.items()):
        if (kind, name) not in now:
            found.append(f"STALE row {kind}\t{ceiling}\t{name}: it is gone or "
                         f"under the limit now; remove the row")
    return found


def _rows_for(ceilings: dict, package: str) -> dict:
    return {k: v for k, v in ceilings.items()
            if k[1].startswith(package + "/")}


def test_the_agent_framework_stays_within_its_budget():
    all_rows = parse(FIXTURE.read_text(encoding="utf-8"))
    found = compare(measure(), _rows_for(all_rows, "delfin/agent"))
    assert not found, "\n".join(found)


def test_the_dashboard_stays_within_its_budget():
    all_rows = parse(FIXTURE.read_text(encoding="utf-8"))
    found = compare(measure(package="delfin/dashboard"),
                    _rows_for(all_rows, "delfin/dashboard"))
    assert not found, "\n".join(found)


def test_the_manta_constructor_stays_within_its_budget():
    all_rows = parse(FIXTURE.read_text(encoding="utf-8"))
    found = compare(measure(package="delfin/manta"),
                    _rows_for(all_rows, "delfin/manta"))
    assert not found, "\n".join(found)


def test_the_dashboard_tree_is_scanned_at_all(tmp_path):
    """A dashboard module over the limit with no row must be reported.

    Red on the base: there ``measure`` only ever walks ``delfin/agent``,
    so an over-budget module in ``delfin/dashboard`` produces no finding
    (and the package argument does not exist). Green here: the new module
    is named as NEW. The agent-tree equivalent below is the control that
    passes on both trees.
    """
    root = _tree(tmp_path, {"delfin/dashboard/new.py": _body(MODULE_LIMIT + 1)})
    found = compare(measure(root, "delfin/dashboard"), {})
    assert any(f.startswith("NEW module") and "delfin/dashboard/new.py" in f
               for f in found), found


def test_an_agent_module_over_the_limit_still_fails(tmp_path):
    """Control for the test above: the agent scan behaves as before."""
    root = _tree(tmp_path, {"delfin/agent/new.py": _body(MODULE_LIMIT + 1)})
    found = compare(measure(root), {})
    assert any(f.startswith("NEW module") and "delfin/agent/new.py" in f
               for f in found), found


def test_the_agent_scan_does_not_report_a_dashboard_module(tmp_path):
    """Control: the two packages are accounted for separately, so an
    over-budget dashboard module is not a finding of the agent scan."""
    root = _tree(tmp_path, {"delfin/dashboard/new.py": _body(MODULE_LIMIT + 1)})
    assert measure(root) == {}


def _tree(tmp_path: Path, files: dict[str, str]) -> Path:
    for rel, text in files.items():
        path = tmp_path / rel
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text(text, encoding="utf-8")
    return tmp_path


def _body(n: int) -> str:
    return "".join(f"X{i} = {i}\n" for i in range(n))


def test_a_listed_module_that_grows_by_one_line_fails(tmp_path):
    root = _tree(tmp_path, {"delfin/agent/big.py": _body(MODULE_LIMIT + 11)})
    ceilings = {("module", "delfin/agent/big.py"): MODULE_LIMIT + 10}
    found = compare(measure(root), ceilings)
    assert any(f.startswith("GREW module delfin/agent/big.py") for f in found), found


def test_a_blank_line_at_the_top_is_not_growth(tmp_path):
    """A leading blank line is formatting; it must not count as a new line.

    The land duty inserts one blank line at the top of every core file to find
    a test that pins line numbers. This one did: the module was reported as
    ``GREW <module>: N -> N+1`` although no code was added -- a real line
    dependency, measured as 5 findings on the finished bundle. The count is
    of the BODY, so a blank line above the docstring changes nothing.

    Red on the base: there ``_lines`` counts it and the module "grows".
    """
    root = _tree(tmp_path, {"delfin/agent/big.py": "\n\n" + _body(MODULE_LIMIT + 10)})
    ceilings = {("module", "delfin/agent/big.py"): MODULE_LIMIT + 10}
    assert compare(measure(root), ceilings) == []


def test_real_code_above_the_docstring_still_counts(tmp_path):
    """Control: only BLANK lines are ignored, so a real line still fails."""
    root = _tree(tmp_path, {"delfin/agent/big.py": "X = 1\n" + _body(MODULE_LIMIT + 10)})
    ceilings = {("module", "delfin/agent/big.py"): MODULE_LIMIT + 10}
    found = compare(measure(root), ceilings)
    assert any(f.startswith("GREW module delfin/agent/big.py") for f in found), found


def test_a_new_module_over_the_limit_fails(tmp_path):
    root = _tree(tmp_path, {"delfin/agent/new.py": _body(MODULE_LIMIT + 1)})
    found = compare(measure(root), {})
    assert any(f.startswith("NEW module") for f in found), found


def test_a_long_new_function_fails(tmp_path):
    body = "def huge():\n" + "".join(f"    a{i} = {i}\n" for i in range(FUNCTION_LIMIT))
    root = _tree(tmp_path, {"delfin/agent/f.py": body})
    found = compare(measure(root), {})
    assert found == [f"NEW function over {FUNCTION_LIMIT} lines: "
                     f"delfin/agent/f.py::huge has {FUNCTION_LIMIT + 1}. "
                     f"Split it; a row is not the fix."], found


def _nested_module(header: list[str], close: list[str]) -> str:
    """A module with a FUNCTION_LIMIT+6-line ``deep`` planted inside the last
    statement of ``header``, closed by ``close``.

    ``deep`` sits 4 spaces deeper than the last header line, so the planting
    depth follows the header instead of being hand-spaced, and the module is
    parsed before it is measured: an unparseable fixture proves nothing.
    """
    last = header[-1]
    depth = len(last) - len(last.lstrip())
    lines = header + [" " * (depth + 4) + "def deep():"]
    lines += [" " * (depth + 8) + f"x{i} = {i}"
              for i in range(FUNCTION_LIMIT + 5)]
    lines += close
    text = "\n".join(lines) + "\n"
    ast.parse(text)
    return text


def test_a_def_inside_a_try_body_is_measured(tmp_path):
    """A def nested in a try body is in the census, named with its path.

    Red on the base: there ``walk`` recurses through def/class children only,
    so a def planted under a Try is invisible -- measured on 4423b0334, where
    ``_on_tool_use`` (320 lines, inside a Try inside ``_worker`` in
    ``tab_agent.py``) had no row.
    """
    module = _nested_module(
        ["def outer():", "    try:"],
        ["    except Exception:", "        pass"])
    root = _tree(tmp_path, {"delfin/agent/nested.py": module})
    found = compare(measure(root), {})
    # ``outer`` spans the try body too, so the guard reports it as well;
    # asserting both is the honest measured outcome.
    assert found == [
        f"NEW function over {FUNCTION_LIMIT} lines: "
        f"delfin/agent/nested.py::outer has 310. "
        f"Split it; a row is not the fix.",
        f"NEW function over {FUNCTION_LIMIT} lines: "
        f"delfin/agent/nested.py::outer.deep has 306. "
        f"Split it; a row is not the fix.",
    ], found


def test_the_nested_def_is_named_with_its_parent_path(tmp_path):
    """The prefix walks statements transparently: try/if/with/for/while and
    match-case do not add a segment, so the row name matches the one a def
    inside a plain def body gets."""
    module = _nested_module(
        ["def outer():", "    if x:", "        with open('p') as f:",
         "            for i in range(3):", "                while x:",
         "                    match x:", "                        case 1:",
         "                            try:"],
        ["                            except Exception:",
         "                                pass"])
    root = _tree(tmp_path, {"delfin/agent/nested.py": module})
    found = compare(measure(root), {})
    assert any("::outer.deep" in f for f in found), found


def test_plain_defs_are_unchanged(tmp_path):
    """Control (green on the base too): the descent adds no finding for a
    plain def, and a def inside a plain def body keeps the old spelling."""
    body = "def outer():\n" + "".join(
        f"    a{i} = {i}\n" for i in range(FUNCTION_LIMIT))
    root = _tree(tmp_path, {"delfin/agent/plain.py": body})
    found = compare(measure(root), {})
    assert found == [f"NEW function over {FUNCTION_LIMIT} lines: "
                     f"delfin/agent/plain.py::outer has "
                     f"{FUNCTION_LIMIT + 1}. "
                     f"Split it; a row is not the fix."], found


def test_the_nested_def_has_a_row(tmp_path):
    """Point B pins the fixture: the one nested def the fixed walk reveals
    carries a row at today's size (320), so GREW fires if it grows.

    Red on the base: the walk could not see the def there, so the row
    check below would be STALE on main -- and the row is absent.
    """
    rows = parse(FIXTURE.read_text(encoding="utf-8"))
    name = "delfin/dashboard/tab_agent.py::create_tab._on_send._worker._on_tool_use"
    assert rows.get(("function", name)) == 320, sorted(
        k for k in rows if k[0] == "function" and "tab_agent" in k[1])


def test_a_paid_down_module_must_lower_its_row(tmp_path):
    root = _tree(tmp_path, {"delfin/agent/big.py": _body(MODULE_LIMIT + 10)})
    ceilings = {("module", "delfin/agent/big.py"): MODULE_LIMIT + 100}
    found = compare(measure(root), ceilings)
    assert any(f.startswith("SHRANK module") for f in found), found


def test_a_row_for_a_gone_file_is_stale(tmp_path):
    root = _tree(tmp_path, {"delfin/agent/small.py": "X = 1\n"})
    found = compare(measure(root), {("module", "delfin/agent/gone.py"): 2000})
    assert any(f.startswith("STALE row") for f in found), found


def test_a_malformed_row_is_refused():
    with pytest.raises(ValueError):
        parse("module\tmany\tdelfin/agent/x.py\n")

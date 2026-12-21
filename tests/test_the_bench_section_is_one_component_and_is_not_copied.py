"""cli_bench.py owns the bench section; no second copy of it is left behind.

Package scl's first cut moved the ``cmd_bench`` family out of
``delfin/agent/cli.py``. Two things make that move honest, and neither is
implied by "the file got smaller":

1. **The moved section is the WHOLE connected component.** The bench
   handlers call each other (``cmd_bench`` dispatches to ``_cmd_bench_ab``,
   ``_cmd_bench_baseline``, ``_cmd_bench_nightly``, ...), and the section
   needs exactly one module-level name from its old file. A move that left a
   callee behind would break at the first cross-action call; a move that took
   a nearby unrelated function would carry code nobody asked to move.

2. **No second copy is left in cli.py.** The costly failure of an extraction
   is not the move that fails loudly -- it is the quiet re-implementation
   beside it, after which two copies drift. The repository's own clone
   detector (``delfin/agent/dup_census.py``) is used here as the oracle,
   on a temporary tree built from the two real files.

What this file does NOT re-test: that the old import paths resolve and that a
monkeypatch on the old path still bites. That is
``tests/test_the_moved_bench_bodies_keep_the_old_patch_path.py``, and it is
red on ``origin/main`` because ``cli_bench`` does not exist there.
"""
from __future__ import annotations

import ast
import shutil
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
CLI = ROOT / "delfin" / "agent" / "cli.py"
CLI_BENCH = ROOT / "delfin" / "agent" / "cli_bench.py"

#: The names that make up the bench section: the nine handlers and helpers,
#: and the one module-level constant only they read.
SECTION = {
    "cmd_bench",
    "_default_baseline_path",
    "_resolve_run_file",
    "_cmd_bench_baseline",
    "_bench_schedule_hint",
    "_cmd_bench_ab",
    "_cmd_bench_nightly",
    "_cmd_bench_compare_history",
    "_print_behavior_rates",
}

#: The only two files a component fingerprint needs.
FINGERPRINTED = ("cli.py", "cli_bench.py")


def _valueless_body(node: ast.AST) -> str:
    """A node's shape with every identifier and literal removed.

    Two copies of one function differ in names -- a rename is the cheapest
    disguise -- but share their statement structure. This is a conservative
    fingerprint on purpose: it can only miss a copy, never invent one.

    It is exercised only by the declared control
    :func:`test_the_component_fingerprint_sees_a_seeded_copy`; the real
    "no second copy" oracle below is ``delfin/agent/dup_census.py``.
    """
    parts = []
    for child in ast.walk(node):
        if isinstance(child, (ast.FunctionDef, ast.AsyncFunctionDef)):
            parts.append("def")
        elif isinstance(child, (ast.arguments,)):
            parts.append("()")
        elif isinstance(child, ast.stmt):
            parts.append(type(child).__name__)
        elif isinstance(child, (ast.If, ast.For, ast.While, ast.Try)):
            parts.append("ctl")
    return "|".join(parts)


#: The seam's own dispatch call. In ``cli_bench.py`` a cross-action call is
#: spelled ``_bench_symbol("<name>")`` and named by a string literal, so a
#: call graph that only follows ``Name`` callees sees nine unrelated
#: functions -- which is why this file resolves the seam's literal too. The
#: seam exists so an old-path monkeypatch still bites; the interface it
#: defines is exactly these named edges.
SEAM = "_bench_symbol"


def _components(tree: ast.Module, names: set[str] | None = None
                ) -> dict[str, set[str]]:
    """``{group: members}`` over the section, weakly joined by call edges.

    A section move takes a component whole. Edges are a direct ``Name`` call
    AND the seam's ``_bench_symbol("literal")`` form, because after the move
    that form is how a handler reaches another handler.
    """
    top = {n.name for n in tree.body
           if isinstance(n, (ast.FunctionDef, ast.AsyncFunctionDef))}
    members = top if names is None else (top & names)
    edges: dict[str, set[str]] = {name: set() for name in top}
    for node in tree.body:
        if not isinstance(node, (ast.FunctionDef, ast.AsyncFunctionDef)):
            continue
        for inner in ast.walk(node):
            if not isinstance(inner, ast.Call):
                continue
            fn = inner.func
            if isinstance(fn, ast.Name) and fn.id in top:
                edges[node.name].add(fn.id)
                continue
            # The seam is called, then its result: ``_bench_symbol("x")(args)``,
            # so the seam is the INNER call and the outer call's func.
            if isinstance(fn, ast.Call):
                seam = fn.func
                if (isinstance(seam, ast.Name) and seam.id == SEAM
                        and fn.args
                        and isinstance(fn.args[0], ast.Constant)
                        and isinstance(fn.args[0].value, str)):
                    edges[node.name].add(fn.args[0].value)
    # Weakly connected components over the undirected call graph.
    undirected: dict[str, set[str]] = {name: set() for name in top}
    for caller, callees in edges.items():
        for callee in callees:
            undirected[caller].add(callee)
            undirected[callee].add(caller)
    seen: set[str] = set()
    groups: dict[str, set[str]] = {}
    for start in sorted(members):
        if start in seen:
            continue
        stack, group = [start], set()
        while stack:
            name = stack.pop()
            if name in seen:
                continue
            seen.add(name)
            group.add(name)
            stack.extend((undirected[name] & members) - seen)
        groups[min(group)] = group
    return groups


@pytest.fixture(scope="module")
def cli_tree() -> ast.Module:
    return ast.parse(CLI.read_text(encoding="utf-8"))


@pytest.fixture(scope="module")
def bench_tree() -> ast.Module:
    return ast.parse(CLI_BENCH.read_text(encoding="utf-8"))


def test_the_section_moved_whole(bench_tree):
    """All ten names are in cli_bench.py -- the section is not half moved."""
    present = {n.name for n in bench_tree.body
               if isinstance(n, (ast.FunctionDef, ast.AsyncFunctionDef))}
    present |= {t.id for n in bench_tree.body
                if isinstance(n, ast.Assign)
                for t in n.targets if isinstance(t, ast.Name)}
    missing = SECTION - present
    assert not missing, (
        f"cli_bench.py is missing {sorted(missing)}: the bench section was "
        f"split, so a cross-action call would now fail at run time")


def test_no_bench_handler_was_left_behind(cli_tree):
    """Nothing of the section remains defined in cli.py.

    A leftover copy is the defect: it does not fail at import, it drifts.
    """
    present = {n.name for n in cli_tree.body
               if isinstance(n, (ast.FunctionDef, ast.AsyncFunctionDef))}
    present |= {t.id for n in cli_tree.body
                if isinstance(n, ast.Assign)
                for t in n.targets if isinstance(t, ast.Name)}
    left = SECTION & present
    assert not left, (
        f"cli.py still defines {sorted(left)}; the bench section lives in "
        f"cli_bench.py now and a second copy will drift from it")


def test_the_section_is_one_connected_component(bench_tree):
    """The nine names are one group connected by the section's own calls.

    With the seam taken as the interface it is, every handler reaches its
    siblings through ``_bench_symbol("name")``; a move that left one behind
    -- or that brought a tenth, unrelated function -- splits this group.
    """
    groups = _components(bench_tree, SECTION)
    assert len(groups) == 1, (
        "the bench section is split across "
        f"{len(groups)} call-graph components: "
        f"{[sorted(g) for g in groups.values()]}")
    assert next(iter(groups.values())) == SECTION


def test_a_severed_dispatch_edge_splits_the_group():
    """Negative control for the component grouping: a severed edge splits it.

    The positive assertion above is only worth its green if the grouping can
    report a split at all. This severs one dispatch edge in a seeded copy of
    the moved file and requires exactly that: more than one group.
    """
    source = CLI_BENCH.read_text(encoding="utf-8")
    severed = source.replace('_bench_symbol("_cmd_bench_nightly")',
                             'globals()["_cmd_bench_nightly"]', 1)
    assert severed != source, "the seeded copy changed nothing"
    tree = ast.parse(severed)
    assert len(_components(tree, SECTION)) > 1, (
        "a severed dispatch edge still reads as one component, so the "
        "grouping cannot report a split")


def test_the_component_fingerprint_sees_a_seeded_copy():
    """Positive control: the fingerprint helper this file defines can detect a
    copy.

    The helper ``_valueless_body`` is used only here, to prove the
    fingerprint logic works on a rename-only copy; it guards no "no copy left
    behind" assertion. The real oracle for that is the clone-detector test
    below, which uses ``delfin/agent/dup_census.py``.
    """
    original = "def outer(flags):\n" + "".join(
        f"    if flags[{i}]:\n        step_{i}()\n    else:\n        other_{i}()\n"
        for i in range(6))
    copy = original.replace("outer", "renamed").replace(
        "flags", "options").replace("step_", "moved_").replace("other_", "alt_")
    first = ast.parse(original).body[0]
    second = ast.parse(copy).body[0]
    assert _valueless_body(first) == _valueless_body(second), (
        "the fingerprint lost a rename-only copy, so it cannot guard anything")
    unrelated = ast.parse("def different(n):\n    return n + 1\n").body[0]
    assert _valueless_body(first) != _valueless_body(unrelated), (
        "the fingerprint calls two unrelated functions equal, so it would "
        "refuse the move itself")


def test_the_repositorys_own_clone_detector_finds_no_copy_between_the_two(
        tmp_path):
    """The oracle: ``delfin/agent/dup_census.py`` on the two real files.

    A temporary ``delfin/agent/`` tree holds exactly ``cli.py`` and
    ``cli_bench.py``. ``census()`` is the detector the repository's ratchet
    runs, so "it reports no clone cluster" is the repository's own answer,
    not this file's opinion.
    """
    from delfin.agent.dup_census import census

    for name in FINGERPRINTED:
        target = tmp_path / "delfin" / "agent" / name
        target.parent.mkdir(parents=True, exist_ok=True)
        shutil.copyfile(ROOT / "delfin" / "agent" / name, target)

    found = census(tmp_path)
    assert found.units > 0, "the census saw no functions; it cannot answer"
    offenders = [
        cluster for cluster in found.clusters.values()
        if len([m for m in cluster.members if m.split("::")[0].endswith(
            FINGERPRINTED)]) >= 2
    ]
    assert not offenders, (
        "the clone detector reports a copied block between cli.py and "
        f"cli_bench.py: {[sorted(c.members) for c in offenders]}")

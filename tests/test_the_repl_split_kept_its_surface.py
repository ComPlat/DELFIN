"""The repl split kept the surface, the behaviour and the patch points.

``delfin/agent/repl.py`` was 5269 lines with one 3734-line class in it. The
fresh-turn helpers, the shell escape and the block reader were moved into
``repl_fresh``/``repl_shell``/``repl_transcript``. A move is only a move if
nothing observable changed, and "nothing observable" is four different things
that fail in four different ways:

1. **the surface** -- a name that stops being reachable from ``repl`` breaks an
   importer at import time. Loud, and caught here by comparing
   ``sorted(dir(repl))`` with a list recorded on the commit BEFORE the move
   (``tests/fixtures/repl_surface_base``).
2. **the behaviour** -- a name that is still reachable but now runs a copy with
   one condition reversed is silent. So the fresh-turn hook, the two shell
   escapes and the block reader are characterized over every branch, against
   the tables recorded on the base. The tables themselves live in
   ``tests/_repl_split_characterization.py``, shared with the recorder, so the
   two cannot drift into agreeing with each other instead of with the code.
3. **the names a moved definition reads** -- a global left behind in ``repl.py``
   raises ``NameError`` only on the branch that reaches it. Measured with an
   AST walk over the moved definitions, not by eye.
4. **the patch points** -- a patch reaches the code that RESOLVES the name, not
   the object the name points at. Six existing tests patch a moved name, and
   which module their patch must land on depends on which module calls it:
   ``run_turn`` stayed in ``repl.py``, so the five that drive it keep patching
   ``repl``; ``prepare_fresh_turn`` moved, so the one that drives it patches
   ``repl_fresh``. Getting this backwards produces a green test measuring
   nothing, with no symptom at all.

Nothing here reads the host: no terminal, no gate, no network, no installed
tool. Every engine is a fake and every fixture was recorded on this repository.
"""
from __future__ import annotations

import ast
import builtins
import importlib
import importlib.util
import inspect
import json
from pathlib import Path

import pytest

from tests._repl_split_characterization import (
    block_table,
    fresh_edges,
    fresh_table,
    shell_table,
)

FIXTURES = Path(__file__).resolve().parent / "fixtures" / "repl_surface_base"

#: The three modules the split created, and what each one owns. One place, so
#: a moved name cannot quietly stop being covered by the identity test.
GROUPS = {
    "delfin.agent.repl_transcript": ("Transcript", "RenderItem", "TurnResult"),
    "delfin.agent.repl_fresh": (
        "open_tasks_for_fresh_start", "fresh_context_for_turn",
        "_archive_cut_history", "_resolve_fresh_budget", "_compact_to_fit",
        "prepare_fresh_turn", "_OpenTasksBlock", "_context_tokens", "_usage"),
    "delfin.agent.repl_shell": (
        "shell_escape", "shell_escape_result", "read_block",
        "read_block_wakeable", "_read_block_tail", "_fit_to_width",
        "_is_a_note"),
}


def _fixture(name: str):
    return json.loads((FIXTURES / name).read_text(encoding="utf-8"))


def _repl():
    return importlib.import_module("delfin.agent.repl")


# --------------------------------------------------------------------------
# 1. the surface
# --------------------------------------------------------------------------

def test_every_name_repl_had_before_the_move_is_still_there():
    """A move must not lose a name from ``dir(repl)``.

    The fixture was written on the parent commit, so this compares the branch
    with the base -- not the branch with itself.
    """
    before = _fixture("surface.json")
    after = sorted(n for n in dir(_repl()) if not n.startswith("__"))
    missing = sorted(set(before) - set(after))
    added = sorted(set(after) - set(before))
    assert not missing, (
        f"the move removed these names from delfin.agent.repl: {missing}; an "
        f"importer of any of them now fails at import time")
    assert not added, (
        f"the move added these names to delfin.agent.repl: {added}; a new "
        f"public name has to be a decision, not a side effect of an import")


@pytest.mark.parametrize("module,name", [
    pytest.param(module, name,
                 # A DOTTED parameter id is not readable by a JUnit-report
                 # matcher that splits the case name on ".", which reads
                 # `...[delfin.agent.repl.X]` as a name ending in "X]". The ids
                 # are spelled without dots so a reader of the report can find
                 # these cases at all; nothing they assert changes.
                 id=f"{module.rsplit('.', 1)[-1]}-{name}")
    for module, names in GROUPS.items() for name in names])
def test_a_moved_name_is_the_same_object_in_both_modules(module, name):
    """Re-export, not a wrapper.

    ``is`` rather than ``==``: a copy of the class would answer ``isinstance``
    differently for objects created before and after the move, and a copy of
    the function would let the two drift apart one edit at a time.
    """
    new = importlib.import_module(module)
    assert hasattr(new, name), f"{module} does not define {name}"
    assert getattr(_repl(), name) is getattr(new, name), (
        f"repl.{name} is not {module}.{name}; the split has two copies")


@pytest.mark.parametrize("module", sorted(GROUPS),
                         # Same reason as the parametrize above: a dotted id
                         # is unreadable from the JUnit report.
                         ids=lambda m: m.rsplit(".", 1)[-1])
def test_no_new_module_imports_repl(module):
    """The split's one hard rule: no import-time cycle back into repl.

    Measured on the SOURCE, because a deferred import inside a function is the
    normal way to break a cycle and would not be an import-time edge at all.
    """
    path = Path(importlib.import_module(module).__file__)
    tree = ast.parse(path.read_text(encoding="utf-8"))
    found = []
    for node in ast.walk(tree):
        if isinstance(node, ast.ImportFrom):
            if node.module in ("repl", "delfin.agent.repl"):
                names = ", ".join(a.name for a in node.names)
                found.append(f"from {node.module} import {names}")
        elif isinstance(node, ast.Import):
            for alias in node.names:
                if alias.name in ("repl", "delfin.agent.repl"):
                    found.append(f"import {alias.name}")
    assert not found, (
        f"{module} imports repl at import time ({found}); that is the cycle "
        f"the split exists to avoid")


# --------------------------------------------------------------------------
# 2. the behaviour
# --------------------------------------------------------------------------

def test_prepare_fresh_turn_still_answers_every_recorded_history_the_same():
    """Eighteen histories, every branch of the hook, base vs branch.

    Each row carries the message, whether ``start_fresh`` was armed and how
    many messages were archived -- so a reversed budget comparison, a lost
    task block or a skipped archive all change the answer.
    """
    repl_fresh = importlib.import_module("delfin.agent.repl_fresh")
    golden = _fixture("fresh.json")
    live = fresh_table(repl_fresh)
    assert [r["name"] for r in live] == [r["name"] for r in golden], (
        "the history list itself changed, so nothing below is a comparison")
    for want, got in zip(golden, live):
        assert got == want, f"history {want['name']!r} changed: {got} != {want}"


def test_the_fresh_helpers_still_answer_the_recorded_edges_the_same():
    """The branches a budget decision cannot reach, one case each."""
    repl_fresh = importlib.import_module("delfin.agent.repl_fresh")
    golden = _fixture("edges.json")["fresh"]
    live = fresh_edges(repl_fresh)
    assert [r["name"] for r in live] == [r["name"] for r in golden]
    for want, got in zip(golden, live):
        assert got == want, f"edge {want['name']!r} changed: {got} != {want}"


def test_the_shell_escape_still_answers_every_envelope_the_same():
    """Twelve executor answers, a raising one and a backend with no gate."""
    repl_shell = importlib.import_module("delfin.agent.repl_shell")
    golden = _fixture("shell.json")
    live = shell_table(repl_shell)
    assert [r["engine"] for r in live] == [r["engine"] for r in golden]
    for want, got in zip(golden, live):
        assert got == want, f"engine {want['engine']!r} changed: {got} != {want}"


def test_the_block_reader_still_answers_the_recorded_cases_the_same():
    repl_shell = importlib.import_module("delfin.agent.repl_shell")
    golden = _fixture("edges.json")["blocks"]
    live = block_table(repl_shell)
    assert [r["name"] for r in live] == [r["name"] for r in golden]
    for want, got in zip(golden, live):
        assert got == want, f"case {want['name']!r} changed: {got} != {want}"


# --------------------------------------------------------------------------
# 3. every free name a moved definition reads is available in its new module
# --------------------------------------------------------------------------

def _bound_names(node) -> set[str]:
    """Every name ``node`` binds, including inside nested scopes."""
    bound: set[str] = set()
    for inner in ast.walk(node):
        if isinstance(inner, (ast.FunctionDef, ast.AsyncFunctionDef,
                             ast.ClassDef)):
            bound.add(inner.name)
        if isinstance(inner, ast.arg):
            bound.add(inner.arg)
        if isinstance(inner, ast.Name) and isinstance(
                inner.ctx, (ast.Store, ast.Del)):
            bound.add(inner.id)
        if isinstance(inner, ast.Import):
            for alias in inner.names:
                bound.add(alias.asname or alias.name.split(".")[0])
        if isinstance(inner, ast.ImportFrom):
            for alias in inner.names:
                bound.add(alias.asname or alias.name)
        if isinstance(inner, ast.ExceptHandler) and inner.name:
            bound.add(inner.name)
        if isinstance(inner, (ast.Global, ast.Nonlocal)):
            bound.update(inner.names)
    return bound


def _loaded_names(node) -> set[str]:
    """Every name ``node`` reads."""
    return {inner.id for inner in ast.walk(node)
            if isinstance(inner, ast.Name) and isinstance(inner.ctx, ast.Load)}


def test_every_name_a_moved_definition_reads_resolves_in_its_new_module():
    """The check the split is bound by: no name was left behind.

    A global a moved function reads but its new module does not have raises
    ``NameError`` only on the branch that reaches it, so a test that never
    takes that branch sees nothing -- and neither does a reviewer reading the
    diff. This walks the AST of every moved definition and resolves its free
    names against the NEW module's real namespace.

    ``bound`` is deliberately generous: parameters, assignments, comprehension
    targets, imports and nested definition names all count as bound, so the
    walk reports a genuine leftover rather than every local variable.
    """
    failures = []
    for module_name, names in GROUPS.items():
        module = importlib.import_module(module_name)
        tree = ast.parse(Path(module.__file__).read_text(encoding="utf-8"))
        available = set(vars(module)) | set(dir(builtins))
        for node in tree.body:
            if not isinstance(node, (ast.FunctionDef, ast.ClassDef)):
                continue
            if node.name not in names:
                failures.append(f"{module_name}: {node.name} is missing")
                continue
            missing = _loaded_names(node) - _bound_names(node) - available
            if missing:
                failures.append(
                    f"{module_name}.{node.name} reads {sorted(missing)}")
    assert not failures, (
        "a moved definition reads a name its new module does not have; it "
        "would raise NameError only on the branch that reaches it: "
        + "; ".join(failures))


# --------------------------------------------------------------------------
# 4. the patch points -- the silent failure
# --------------------------------------------------------------------------

def _engine_over_budget():
    """An engine whose context is over budget, so the hook has work to do."""
    class _Engine:
        messages = [{"role": "user", "content": "x" * 200} for _ in range(40)]
        session_id = ""
        token_usage = {"input": 0, "output": 0}
        context_budget = 1_000
        start_fresh = False
        _archived = None
    return _Engine()


def test_a_patch_on_repl_fresh_bites_the_fresh_turn(monkeypatch):
    """The patch must land where the code that CALLS the name lives.

    ``prepare_fresh_turn`` moved to ``repl_fresh``, so the
    ``_archive_cut_history`` it calls is resolved in ``repl_fresh``'s globals.
    A test still patching ``repl._archive_cut_history`` would be applied and
    never consulted -- green, measuring nothing -- which is why
    ``tests/test_the_dashboard_gets_what_the_terminal_gets.py`` was retargeted
    and this test asserts the retarget is what makes it bite.
    """
    repl_fresh = importlib.import_module("delfin.agent.repl_fresh")
    repl = _repl()
    called = []
    monkeypatch.setattr(repl_fresh, "_archive_cut_history",
                        lambda engine, history: called.append(len(history)))
    repl.prepare_fresh_turn(_engine_over_budget(), "go on")
    assert called == [40], (
        "a patch on repl_fresh._archive_cut_history was not consulted; "
        "prepare_fresh_turn resolves the name somewhere else, so a test that "
        "patches this module measures nothing")


def test_a_patch_on_repl_still_bites_the_terminal_turn(monkeypatch):
    """``run_turn`` stayed in ``repl``, so ITS patches keep landing there.

    The other half of the pairing: retargeting every patch to the new modules
    would break the five that drive ``run_turn``, because that caller reads
    ``repl``'s globals and always did.

    The premise is asserted first. ``run_turn`` reading ``repl``'s globals is
    true on the base too, so without this line the test passes on a tree that
    has no split at all, where the property it protects (the patches the split
    could have broken still bite) cannot be broken. Red on the base with
    "the split did not happen, so there is no retarget to check".
    """
    repl = _repl()
    assert importlib.util.find_spec("delfin.agent.repl_fresh") is not None, (
        "delfin.agent.repl_fresh does not exist: the split did not happen, so "
        "there is no retarget for this test to check")
    archived = []
    monkeypatch.setattr(repl, "fresh_context_for_turn",
                        lambda *a, **k: "FRESH BLOCK")
    monkeypatch.setattr(repl, "_archive_cut_history",
                        lambda engine, history: archived.append(len(history)))

    seen = []

    class _Engine:
        messages = [{"role": "user", "content": "x" * 200}]
        session_id = ""
        token_usage = {"input": 0, "output": 0}
        context_budget = 10
        start_fresh = False
        _archived = None

        def stream_response(self, user_message, **kw):
            seen.append(user_message)
            return "ok"

    repl.run_turn(_Engine(), "typed", sink=lambda item: None, context_budget=10)
    assert seen and "FRESH BLOCK" in seen[0], (
        "run_turn did not read repl.fresh_context_for_turn; the patch that "
        "tests/test_a_harness_row_is_marked_where_it_is_written.py installs no "
        "longer reaches the call")
    assert archived == [1], (
        "run_turn did not read repl._archive_cut_history; the patches in "
        "tests/test_the_dashboard_gets_what_the_terminal_gets.py no longer "
        "reach the call")


def test_a_patch_on_repl_still_bites_the_block_reader():
    """``TerminalAgent.run`` must read the name off ``repl``, not ``repl_shell``.

    Checked on the source rather than by running a session: a session needs a
    terminal, and the property is which NAME the call resolves through. A bare
    name inside ``repl`` is the correct answer; a ``repl_shell.`` qualifier is
    the defect, because a patch on ``repl.read_block_wakeable`` would then be
    applied and never consulted.

    The premise is asserted first: on a tree with no split, the bare name is
    bare for the only reason there is, and the assertion would hold without
    saying anything about a move. Red on the base with "the split did not
    happen".
    """
    repl = _repl()
    assert importlib.util.find_spec("delfin.agent.repl_shell") is not None, (
        "delfin.agent.repl_shell does not exist: the split did not happen, so "
        "there is no moved call for this test to read")
    source = inspect.getsource(repl.TerminalAgent.run)
    assert "read_block_wakeable(" in source, (
        "TerminalAgent.run no longer reads a block; the patch point moved")
    assert "repl_shell.read_block_wakeable" not in source, (
        "TerminalAgent.run reads repl_shell's global directly, so a patch on "
        "repl.read_block_wakeable is applied but never consulted")


def test_every_patched_moved_name_is_still_a_module_global_of_repl():
    """The ratchet over the patches: they are all still patchable.

    ``monkeypatch.setattr(repl, name, ...)`` raises when the attribute does not
    exist, so a name that stopped being a ``repl`` global turns those tests
    into errors rather than silent non-tests. This asserts the property
    directly, so the reason is in the failure.

    The premise is asserted first: before the move every one of these was a
    ``repl`` global because that is where they were defined, so on the base the
    loop is a tautology. Red on the base with "the split did not happen".
    """
    repl = _repl()
    assert importlib.util.find_spec("delfin.agent.repl_fresh") is not None, (
        "delfin.agent.repl_fresh does not exist: the split did not happen, so "
        "these names are repl globals only because nothing moved them")
    for name in ("_archive_cut_history", "fresh_context_for_turn",
                 "read_block_wakeable", "prepare_fresh_turn", "run_turn"):
        assert hasattr(repl, name), (
            f"repl.{name} is gone, so monkeypatch.setattr(repl, {name!r}, ...) "
            f"now raises and the tests that use it are not testing the hook")

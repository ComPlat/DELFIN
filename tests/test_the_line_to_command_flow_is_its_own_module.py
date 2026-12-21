"""The line-to-command flow lives in its own module, and a patch still bites.

``delfin/agent/repl.py`` was 4426 lines with one 3735-line class holding the
turn, the composer, the leave machine and the dialog between them. The
line-to-command flow -- what a typed line means, the approval dialog it raises,
and the ``!cmd``/``#note`` prefixes -- moved to
``delfin/agent/repl_dialog.py`` and ``TerminalAgent`` is built from its mixin.

A move is only a move if nothing observable changed, and this file holds the
half of that claim which a reader of the diff cannot check:

1. **the section is really somewhere else** -- the module exists and the class
   is the base the REAL ``TerminalAgent`` is built from (the class
   ``delfin/agent/cli.py`` instantiates for ``delfin-agent chat``), not a
   helper assembled for the test. The assertion walks the real MRO and
   compares function OBJECTS, so a copy is caught and an unused mixin would
   not satisfy it. What this file does NOT do is spawn ``delfin-agent chat
   -p``; a subprocess test lives where the entry point is already driven, and
   claiming it here would overstate what a run of this file measures;
2. **a patch on the OLD path still bites** -- a patch reaches the code that
   RESOLVES the name, not the object the name points at. ``_is_a_note`` stays
   a name of ``delfin.agent.repl`` (the surface ratchet keeps it there; its
   single definition is ``repl_shell``'s), and the command ``#todo buy milk``
   must land in a patch on it. No test in the suite patched this name before
   this file added one -- the patch path is kept because the surface keeps
   the name, and this file is what proves it still bites. A patch that is
   applied but never consulted is green and measures nothing, so the control
   case is the same line WITHOUT the patch, which must reach the real body;
3. **no cycle, no client** -- ``repl_dialog`` imports neither ``repl`` (the
   import-time edge the cycle ratchet forbids) nor ``delfin.agent.api_client``.

Every test asserts the PREMISE first: on a tree where the module does not
exist, the first assert fails naming the split, so these tests are red on the
base by failing here and not by a collection error that takes the file out.
"""

from __future__ import annotations

import ast
import importlib
import importlib.util
import inspect
from pathlib import Path


class _Engine:
    """The parts of the engine the dispatch and the note writer touch."""

    def __init__(self, workspace: Path):
        self.workspace = str(workspace)
        self.session_id = "sess-dialog-1"
        self.messages: list = []
        self.token_usage = {"input": 0, "output": 0}
        self.context_budget = 1_000_000
        self.start_fresh = False


# --------------------------------------------------------------------------
# 1. the section is somewhere else, and it is the class's base
# --------------------------------------------------------------------------

def test_the_line_to_command_flow_lives_in_its_own_module():
    """Red on the base: ``delfin.agent.repl_dialog`` does not exist there."""
    assert importlib.util.find_spec("delfin.agent.repl_dialog") is not None, (
        "delfin.agent.repl_dialog does not exist: the line-to-command flow was "
        "not extracted from delfin/agent/repl.py")

    repl = importlib.import_module("delfin.agent.repl")
    dialog = importlib.import_module("delfin.agent.repl_dialog")
    assert issubclass(repl.TerminalAgent, dialog.TerminalAgentDialog), (
        "TerminalAgent is not built from repl_dialog's mixin: the moved "
        "methods are not the ones the agent runs")
    # The same function object, not a copy: a copy would let the two drift.
    for name in ("_handle_line", "_answer", "_answer_request", "_read_key"):
        assert getattr(repl.TerminalAgent, name) is getattr(
            dialog.TerminalAgentDialog, name), f"{name} is a second copy"


# --------------------------------------------------------------------------
# 2. a patch on the OLD path still bites where it did
# --------------------------------------------------------------------------

def test_a_patch_on_repl_still_bites_the_line_dispatch(monkeypatch, tmp_path):
    """``repl._is_a_note`` is patched; the moved dispatch must READ it.

    The patch is installed on ``delfin.agent.repl`` -- where ``_is_a_note``
    stays a pinned surface name -- while the code that calls it now lives in
    ``repl_dialog``.
    It bites only because the moved body resolves the name through ``repl``
    at CALL time (``from . import repl as _repl`` inside ``_handle_line``),
    not off its own module import: a patch reaches the module that RESOLVES
    the name, so binding it at import would leave the patch applied and never
    consulted. ``repl_dialog`` therefore has no ``_is_a_note`` global at all.

    The control case is the same line with no patch: it must reach the real
    body (``_remember``) and not the patch.
    """
    assert importlib.util.find_spec("delfin.agent.repl_dialog") is not None, (
        "delfin.agent.repl_dialog does not exist: the split did not happen, so "
        "there is no moved call for this test to reach")
    repl = importlib.import_module("delfin.agent.repl")
    shell = importlib.import_module("delfin.agent.repl_shell")
    assert repl._is_a_note is shell._is_a_note, (
        "repl._is_a_note is not repl_shell._is_a_note; a patch on one would "
        "not reach a caller that reads the other")

    seen: list[str] = []
    asked: list[str] = []

    class _Transcript:
        class theme:  # noqa: N801 - stands in for the renderer's theme
            @staticmethod
            def dim(text): return text
            @staticmethod
            def red(text): return text
            @staticmethod
            def yellow(text): return text

        def chrome(self, line, *a, **k): seen.append(str(line))

    class _Agent(repl.TerminalAgent):
        def __init__(self):           # no engine, no terminal: dispatch only
            self.transcript = _Transcript()
            self._quit = False
            self.session_title = ""
            from delfin.agent.repl import ReplOptions
            self.opts = ReplOptions(color="never")
            self.engine = _Engine(tmp_path)

        def _say_chrome(self, line, *a, **k): seen.append(str(line))

    def _patched(line: str) -> bool:
        """Records that the MOVED dispatch consulted the name, and answers."""
        asked.append(line)
        return True

    monkeypatch.setattr(repl, "_is_a_note", _patched)
    agent = _Agent()
    out = agent._handle_line("#todo buy milk")
    assert asked == ["#todo buy milk"], (
        "the patch on repl._is_a_note did not bite the moved dispatch: the "
        "call resolved another binding, so every note test that patches this "
        "name is applied and never consulted")
    assert out == "", "a handled line must not be sent to the model"


def test_without_the_patch_the_real_note_body_runs(monkeypatch, tmp_path):
    """The control case: proves the patch above was doing the work."""
    repl = importlib.import_module("delfin.agent.repl")
    calls: list[dict] = []

    class _Transcript:
        class theme:  # noqa: N801
            @staticmethod
            def dim(text): return text
            @staticmethod
            def red(text): return text

        def chrome(self, line, *a, **k): pass

    class _Agent(repl.TerminalAgent):
        def __init__(self):
            self.transcript = _Transcript()
            self._quit = False
            self.session_title = ""
            from delfin.agent.repl import ReplOptions
            self.opts = ReplOptions(color="never")
            self.engine = _Engine(tmp_path)

    from delfin.agent import memory_store
    monkeypatch.setattr(memory_store, "save_typed_memory",
                        lambda **kw: calls.append(kw))
    agent = _Agent()
    out = agent._handle_line("#todo buy milk")
    assert out == ""
    assert calls and calls[0]["text"] == "todo buy milk", (
        "the unpatched path did not reach the real note writer: the patch "
        "test above would then prove nothing about the move")


# --------------------------------------------------------------------------
# 3. no cycle, no client
# --------------------------------------------------------------------------

def test_the_new_module_imports_neither_repl_nor_the_api_client():
    """Both at import time AND inside a function.

    The surface ratchet measures import-time edges only, because a deferred
    import is the usual way to break a cycle. The task is stricter: the moved
    module imports nothing from ``api_client`` at all, and nothing from
    ``repl`` in either form -- which is why ``PUMP_TICK_S`` is DEFINED there
    rather than read back through ``repl``.
    """
    assert importlib.util.find_spec("delfin.agent.repl_dialog") is not None, (
        "delfin.agent.repl_dialog does not exist: the split did not happen")
    dialog = importlib.import_module("delfin.agent.repl_dialog")
    tree = ast.parse(Path(dialog.__file__).read_text(encoding="utf-8"))

    def _names(node):
        return [a.name for a in node.names]

    def _is_repl(node) -> bool:
        if isinstance(node, ast.ImportFrom):
            return (node.module in ("repl", "delfin.agent.repl")
                    or (node.module is None and "repl" in _names(node)))
        return any(a.name in ("repl", "delfin.agent.repl") for a in node.names)

    def _is_client(node) -> bool:
        if isinstance(node, ast.ImportFrom):
            return (node.module or "").endswith("api_client") or (
                node.module is None and "api_client" in _names(node))
        return any(a.name.endswith("api_client") for a in node.names)

    bad: list[str] = []
    # (a) the API client: nowhere, at module level or inside a function.
    for node in ast.walk(tree):
        if isinstance(node, (ast.Import, ast.ImportFrom)) and _is_client(node):
            bad.append(f"api_client import at line {node.lineno}")
    # (b) `repl`: never at import time. A deferred `from . import repl` inside
    # a function is the repl_shell precedent and is NOT an import-time edge,
    # so it is allowed there and only there -- that is what makes a patch on
    # `repl` bite a moved caller.
    for node in tree.body:
        if isinstance(node, (ast.Import, ast.ImportFrom)) and _is_repl(node):
            bad.append(f"import-time repl import at line {node.lineno}")
    assert not bad, (
        "repl_dialog must not import the API client at all, nor `repl` at "
        "import time: " + "; ".join(bad))

    # (c) the deferred one must exist: without it the patched-name claim above
    # has nothing to bite.
    deferred = [n for n in ast.walk(tree)
                if isinstance(n, ast.ImportFrom) and _is_repl(n)]
    assert deferred, (
        "repl_dialog never resolves a name through `repl`; the patches the "
        "note tests install on repl._is_a_note would then be applied and "
        "never consulted")


def test_the_moved_definition_reads_no_name_its_new_module_lacks():
    """The check a move is bound by: no global was left behind.

    A name a moved function reads but its new module does not have raises
    ``NameError`` only on the branch that reaches it. This resolves every free
    name of every moved method against the new module's real namespace.
    """
    assert importlib.util.find_spec("delfin.agent.repl_dialog") is not None, (
        "delfin.agent.repl_dialog does not exist: the split did not happen")
    import builtins
    dialog = importlib.import_module("delfin.agent.repl_dialog")
    tree = ast.parse(Path(dialog.__file__).read_text(encoding="utf-8"))
    available = set(vars(dialog)) | set(dir(builtins))
    moved = {name for name in dir(dialog.TerminalAgentDialog)}
    assert "_handle_line" in moved and "_answer_request" in moved, (
        "the moved section is not on the mixin")

    failures = []
    for node in tree.body:
        if not isinstance(node, ast.ClassDef) or node.name != "TerminalAgentDialog":
            continue
        for fn in node.body:
            if not isinstance(fn, (ast.FunctionDef, ast.AsyncFunctionDef)):
                continue
            bound = set()
            for inner in ast.walk(fn):
                if isinstance(inner, ast.arg):
                    bound.add(inner.arg)
                if isinstance(inner, ast.Name) and isinstance(
                        inner.ctx, (ast.Store, ast.Del)):
                    bound.add(inner.id)
                if isinstance(inner, (ast.FunctionDef, ast.AsyncFunctionDef,
                                      ast.ClassDef)):
                    bound.add(inner.name)
                if isinstance(inner, ast.ImportFrom):
                    for a in inner.names:
                        bound.add(a.asname or a.name)
                if isinstance(inner, ast.Import):
                    for a in inner.names:
                        bound.add(a.asname or a.name.split(".")[0])
                if isinstance(inner, ast.ExceptHandler) and inner.name:
                    bound.add(inner.name)
            loaded = {x.id for x in ast.walk(fn)
                      if isinstance(x, ast.Name) and isinstance(x.ctx, ast.Load)}
            missing = loaded - bound - available
            if missing:
                failures.append(f"{fn.name} reads {sorted(missing)}")
    assert not failures, (
        "a moved definition reads a name its new module does not have: "
        + "; ".join(failures))


def test_the_section_is_not_left_behind_as_a_second_copy():
    """A move that copies instead of moving leaves two bodies to drift apart."""
    repl = importlib.import_module("delfin.agent.repl")
    source = inspect.getsource(repl)
    for name in ("def _handle_line(", "def _answer_request(", "def _read_key("):
        assert name not in source, (
            f"{name} is still defined in repl.py: the section was copied, not "
            f"moved")

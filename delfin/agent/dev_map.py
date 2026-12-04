"""Structural map of the DELFIN agent core, behind ``delfin-dev map``.

Read-only: it parses files with :mod:`ast` and reads git history through
:mod:`delfin.agent.safe_git`; it never imports or executes the code it
maps. It exists because the five agent-core modules are enormous and the
order in which they are split has to come from a measurement rather than
from an impression.

Why this lives in ``delfin/`` and not in ``scripts/``: the document it
writes and the checks that pin that document have to reach the same
measurement, and a test cannot import a file under ``scripts/``. The
console script ``delfin-dev map`` is the entry point; the historical
``scripts/dev/map_agent_core.py`` forwards to it.

What each measurement means, because a wrong number here becomes a wrong
extraction later:

**Fan-in** counts a file when it imports the target under ANY spelling --
``import delfin.agent.api_client``, ``from delfin.agent import api_client``,
``from . import api_client as ac``, ``from delfin.agent.api_client import
X``, at module level or inside a function, in ``try``/``TYPE_CHECKING``
blocks. It is counted from the name that is *imported*, never from the
alias, because the alias is a local binding: ``from . import api_client as
ac`` imports ``api_client``. Every count is split into product (``delfin/``),
tests (``tests/``) and scripts (``scripts/``, ``tools/``), because a symbol
used by 289 tests and 5 product files is a different extraction risk from
one used by 289 product files.

Per-symbol fan-in adds *attribute* use: a file that writes ``ac.X`` or
``api_client.X`` is a consumer of ``X`` even though it never names ``X`` in
an import. This is what a plain ``from api_client import X`` count misses,
and it is the number a move has to preserve.

**Cycles.** The import graph is built twice. ``import_time`` edges are the
ones that execute when the module is first imported: statements in the
module body, including inside a module-level ``if``/``try``, but NOT inside
a function, method, class body or ``if TYPE_CHECKING`` block. ``all_edges``
adds the deferred ones. Only an import-time cycle can actually break an
import, so cycles are computed from ``import_time`` and the deferred figure
is reported beside it. Counting both together invents a cycle where a
module deliberately deferred an import to break one.

**Module-level state** is classified rather than counted: a ContextVar, a
``threading.local``, a lock, a module-level instance of a class (a
singleton other code reaches into) and a container literal are five
different things, and the last one is only mutable if something mutates it.
Mutation is decided by searching the repository for a write to that name,
and the evidence is printed.
"""
from __future__ import annotations

import argparse
import ast
import json
import os
import re
import sys
from collections import defaultdict

#: The five agent-core modules named by the decomposition brief.
DEFAULT_FILES = [
    "delfin/agent/api_client.py",
    "delfin/agent/engine.py",
    "delfin/agent/cli.py",
    "delfin/agent/repl.py",
    "delfin/agent/subagents.py",
]

#: Scanned (recursively) for importer analysis and the import graph.
#: ``scripts`` is here so development tooling shows as a caller; the
#: document says so, because a count that silently includes tooling is a
#: different number from one over the product.
SCAN_DIRS = ["delfin", "tests", "scripts", "tools"]

#: A repository file's role, by top-level directory.
PRODUCT, TESTS, SCRIPTS = "product", "tests", "scripts"


def role_of(rel_path: str) -> str:
    top = rel_path.split("/", 1)[0]
    if top == "delfin":
        return PRODUCT
    if top == "tests":
        return TESTS
    return SCRIPTS


def repo_root() -> str:
    """Repository root, from this file's location (``delfin/agent/``)."""
    return os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))


def module_name(rel_path: str) -> str:
    """delfin/agent/engine.py -> delfin.agent.engine (packages included)."""
    no_ext = rel_path[:-3] if rel_path.endswith(".py") else rel_path
    parts = no_ext.split("/")
    if parts[-1] == "__init__":
        parts = parts[:-1]
    return ".".join(parts)


# --------------------------------------------------------------------------
# ast helpers
# --------------------------------------------------------------------------

class _CallLike:
    """The dotted spelling of an expression, without quoting its arguments."""

    @staticmethod
    def name(node) -> str | None:
        if node is None:
            return None
        if isinstance(node, ast.Name):
            return node.id
        if isinstance(node, ast.Attribute):
            base = _CallLike.name(node.value)
            return f"{base}.{node.attr}" if base else node.attr
        if isinstance(node, ast.Call):
            base = _CallLike.name(node.func)
            return f"{base}(...)" if base else None
        if isinstance(node, ast.Constant):
            return repr(node.value)
        if isinstance(node, ast.Subscript):
            return _CallLike.name(node.value)
        return None

    @staticmethod
    def assignment_targets(node) -> list[ast.Name]:
        """The names a module-level assignment binds (unpacked ones too)."""
        targets = [node.target] if isinstance(node, ast.AnnAssign) else node.targets
        out: list[ast.Name] = []
        for t in targets:
            if isinstance(t, ast.Name):
                out.append(t)
            elif isinstance(t, (ast.Tuple, ast.List)):
                out.extend(e for e in t.elts if isinstance(e, ast.Name))
        return out


#: Factory calls whose result is a mutable container.
MUTABLE_CALLS = {
    "dict", "list", "set", "defaultdict", "OrderedDict", "Counter", "deque",
    "ChainMap", "WeakKeyDictionary", "WeakValueDictionary", "dict.fromkeys",
    "collections.defaultdict", "collections.OrderedDict",
    "collections.Counter", "collections.deque",
}

#: Factories that name their own kind: the classification, not the literal.
#: Matched on the LAST dotted component, because the module qualifies them
#: (`_contextvars.ContextVar(`) and qualifying them is not a different kind.
STATE_FACTORIES = {
    "ContextVar": "contextvar",
    "local": "thread-local",
    "Lock": "lock", "RLock": "lock",
    "Semaphore": "lock", "BoundedSemaphore": "lock",
}


def _container_literal(value) -> bool:
    """A dict/list/set literal or comprehension, or a mutable factory call."""
    if isinstance(value, (ast.Dict, ast.List, ast.Set, ast.DictComp,
                          ast.ListComp, ast.SetComp)):
        return True
    if isinstance(value, ast.Call):
        name = _CallLike.name(value.func) or ""
        return name.rsplit("(", 1)[0] in MUTABLE_CALLS or name in MUTABLE_CALLS
    return False


def _tuple_literal(value) -> bool:
    return isinstance(value, ast.Tuple) or (
        isinstance(value, ast.Call)
        and (_CallLike.name(value.func) or "").endswith("frozenset"))


# --------------------------------------------------------------------------
# one module
# --------------------------------------------------------------------------

class ModuleMap:
    """AST facts for one repository file."""

    def __init__(self, rel_path: str, source: str):
        self.rel = rel_path
        self.name = module_name(rel_path)
        self.role = role_of(rel_path)
        self.source = source
        # Split on "\n" only. str.splitlines() also breaks on U+2028/U+2029,
        # which api_client.py contains inside string literals: splitlines
        # then reports two more lines than wc -l, the editor and ast.lineno,
        # and every cited line after them is off by two. The parser counts
        # "\n", so this does too, and a reported `path:line` stays citable.
        self.source_lines = source.split("\n")
        if self.source_lines and self.source_lines[-1] == "":
            self.source_lines.pop()
        self.tree = ast.parse(source, filename=rel_path)
        self.symbols: list[dict] = []
        self.big_functions: list[dict] = []
        self.state: dict = {"entries": [], "counts": {}}
        self.globals_used: set[str] = set()
        #: (target module, level, {imported name -> alias|None})
        self.imports: list[tuple[str, str, dict[str, str | None]]] = []
        self._scan()

    # -- imports ----------------------------------------------------------
    def _scan(self):
        """Collect import bindings with their import-time / deferred kind.

        Import time means it runs when the module is first imported. Inside
        a function, a method, a class body or a ``TYPE_CHECKING`` block it
        does not, and such an import is exactly the tool a cycle is broken
        with -- so it is recorded separately, never folded in.
        """
        self._walk_body(self.tree.body, import_time=True)
        for node in ast.walk(self.tree):
            if isinstance(node, ast.Global):
                self.globals_used.update(node.names)

    def _walk_body(self, body, import_time: bool):
        for node in body:
            if isinstance(node, ast.Import):
                for a in node.names:
                    self.imports.append(
                        (a.name, self._level(import_time),
                         {a.name.split(".")[0]: a.asname}))
            elif isinstance(node, ast.ImportFrom):
                target = self._from_target(node)
                if target is None:
                    continue
                # The binding is the imported name; the alias only renames it
                # locally. `from . import api_client as ac` imports api_client.
                bound = {a.name: a.asname for a in node.names}
                self.imports.append((target, self._level(import_time), bound))
            elif isinstance(node, ast.If):
                # A module-level `if` still imports at import time, unless it
                # is `if TYPE_CHECKING:` -- then it never runs.
                time_here = import_time and not _is_type_checking(node.test)
                self._walk_body(node.body, time_here)
                self._walk_body(node.orelse, time_here)
            elif isinstance(node, ast.Try):
                self._walk_body(node.body, import_time)
                for handler in node.handlers:
                    self._walk_body(handler.body, import_time)
                self._walk_body(node.orelse, import_time)
                self._walk_body(node.finalbody, import_time)
            elif isinstance(node, ast.With):
                self._walk_body(node.body, import_time)
            elif isinstance(node, (ast.FunctionDef, ast.AsyncFunctionDef,
                                   ast.ClassDef)):
                # A decorator is an expression, so it cannot hold an import;
                # the body is deferred, and an import there is exactly the
                # tool a cycle is broken with, so it is recorded as deferred.
                for sub in ast.walk(node):
                    if isinstance(sub, (ast.Import, ast.ImportFrom)):
                        self._record_deferred(sub)
            else:
                self._walk_expr_for_imports(node)

    def _walk_expr_for_imports(self, node):
        for sub in ast.walk(node):
            if isinstance(sub, (ast.Import, ast.ImportFrom)):
                self._record_deferred(sub)

    def _record_deferred(self, node):
        if isinstance(node, ast.Import):
            for a in node.names:
                self.imports.append((a.name, "deferred",
                                     {a.name.split(".")[0]: a.asname}))
        else:
            target = self._from_target(node)
            if target is not None:
                self.imports.append(
                    (target, "deferred", {a.name: a.asname for a in node.names}))

    @staticmethod
    def _level(import_time: bool) -> str:
        return "import_time" if import_time else "deferred"

    def _from_target(self, node: ast.ImportFrom) -> str | None:
        if node.level:  # relative: resolve against this file's package
            pkg_parts = self.rel.split("/")[:-1]
            if node.level > 1:
                pkg_parts = pkg_parts[: len(pkg_parts) - (node.level - 1)]
            base = ".".join(pkg_parts)
            if not base:
                return node.module or None
            return f"{base}.{node.module}" if node.module else base
        return node.module or None

    # -- symbols ----------------------------------------------------------
    def collect_symbols(self) -> list[dict]:
        out: list[dict] = []
        self._symbols_from(self.tree.body, out)
        self.symbols = out
        return out

    def _symbols_from(self, body, out):
        """Top-level statements, unwrapping module-level if/try wrappers.

        ``handlers`` and ``finalbody`` are walked too: a name defined in a
        ``try``'s except handler or in a ``finally`` is a module attribute
        exactly like one defined in the ``try`` body, and leaving it out
        hides a symbol the document may cite.
        """
        for node in body:
            if isinstance(node, (ast.ClassDef, ast.FunctionDef,
                                 ast.AsyncFunctionDef)):
                out.append(self._symbol_record(node))
            elif isinstance(node, (ast.Assign, ast.AnnAssign)):
                rec = self._assign_record(node)
                if rec is not None:
                    out.append(rec)
            elif isinstance(node, (ast.If, ast.Try)):
                self._symbols_from(node.body, out)
                self._symbols_from(getattr(node, "orelse", []), out)
                for handler in getattr(node, "handlers", []):
                    self._symbols_from(handler.body, out)
                self._symbols_from(getattr(node, "finalbody", []), out)

    def _symbol_record(self, node) -> dict:
        end = getattr(node, "end_lineno", None) or node.lineno
        rec = {
            "kind": ("class" if isinstance(node, ast.ClassDef)
                     else "async_function" if isinstance(node, ast.AsyncFunctionDef)
                     else "function"),
            "name": node.name,
            "lineno": node.lineno,
            "end_lineno": end,
            "lines": end - node.lineno + 1,
            "decorators": [_CallLike.name(d) for d in node.decorator_list],
        }
        if isinstance(node, ast.ClassDef):
            rec["methods"] = [
                {"name": c.name, "lineno": c.lineno,
                 "lines": (c.end_lineno or c.lineno) - c.lineno + 1}
                for c in node.body
                if isinstance(c, (ast.FunctionDef, ast.AsyncFunctionDef))
            ]
        return rec

    def _assign_record(self, node) -> dict | None:
        names = [n.id for n in _CallLike.assignment_targets(node)]
        if not names:
            return None
        value = getattr(node, "value", None)
        return {
            "kind": "assignment",
            "name": ", ".join(names),
            "lineno": node.lineno,
            "end_lineno": node.end_lineno or node.lineno,
            "lines": (node.end_lineno or node.lineno) - node.lineno + 1,
            "decorators": [],
            "value_kind": _CallLike.name(value) if value is not None else None,
        }

    # -- module-level state -----------------------------------------------
    def collect_state(self, mutation_evidence: dict[str, list[str]],
                      reached_in: set[str] | None = None) -> dict:
        """Classify every module-level assignment of this file.

        *mutation_evidence* maps a name to the repository lines that write
        it. A container literal is a constant table when nothing writes it
        after it is declared, and runtime state when something does -- the
        difference between a lookup table and a cache, which is what an
        extraction has to preserve.
        """
        entries: list[dict] = []
        counts: dict[str, int] = defaultdict(int)
        for node in self.tree.body:
            for a in self._module_assignments(node):
                value = getattr(a, "value", None)
                targets = _CallLike.assignment_targets(a)
                for target in targets:
                    kind = _classify(target.id, value,
                                     mutation_evidence.get(target.id, []),
                                     a.lineno, self.rel,
                                     target.id in (reached_in or ()))
                    counts[kind] += 1
                    entries.append({
                        "name": target.id, "lineno": a.lineno,
                        "kind": kind,
                        "value_kind": _CallLike.name(value) if value is not None else None,
                        "mutated_at": mutation_evidence.get(target.id, []),
                    })
        for g in sorted(self.globals_used):
            counts["global-stmt"] += 1
            entries.append({"name": g, "lineno": None, "kind": "global-stmt",
                            "value_kind": "global", "mutated_at": []})
        self.state = {"entries": entries, "counts": dict(counts)}
        return self.state

    @staticmethod
    def _module_assignments(node):
        if isinstance(node, (ast.Assign, ast.AnnAssign)):
            return [node]
        if isinstance(node, (ast.If, ast.Try)):
            out = list(node.body) + list(getattr(node, "orelse", []))
            for handler in getattr(node, "handlers", []):
                out.extend(handler.body)
            out.extend(getattr(node, "finalbody", []))
            return [n for n in out if isinstance(n, (ast.Assign, ast.AnnAssign))]
        return []

def _classify(name: str, value, evidence: list[str], declared_at: int,
              rel: str, reached_in: bool = False) -> str:
    """What this module-level name IS -- decided by evidence, not by shape.

    *evidence* is every write to the bare name in the tree, as
    ``path:line``. The declaration itself is excluded, because binding a
    name is not mutating it: without that, every container looked like
    runtime state.
    """
    if value is None:
        return "annotation-only"
    kind = _contextvar_name(value)
    if kind:
        return kind
    later = [e for e in evidence if not e.endswith(":%d" % declared_at)]
    # Only a write to the SAME file makes this module's own name stateful.
    # Another module binding its own `__all__` or `_NOTES` says nothing
    # about this one's, and module-level names are not shared that way.
    same_file = [e for e in later if e.rsplit(":", 1)[0] == rel]
    if _container_literal(value):
        return "mutable-container" if same_file else "constant-table"
    if isinstance(value, ast.Call):
        factory = (_CallLike.name(value.func) or "").rsplit("(", 1)[0]
        last = factory.rsplit(".", 1)[-1]
        if last.lstrip("_")[:1].isupper() and last not in MUTABLE_CALLS:
            # A module-level instance of a class: a singleton when code
            # reaches into it or rebinds it later, a plain constant when not.
            return "singleton" if (same_file or reached_in) else "instance-constant"
    if _tuple_literal(value):
        return "constant-table"
    if name == "__all__":
        return "export-list"
    return "constant-table" if same_file else "constant"


def _contextvar_name(value):
    """The state kind a factory call names, or None."""
    if not isinstance(value, ast.Call):
        return None
    factory = (_CallLike.name(value.func) or "").rsplit("(", 1)[0]
    return STATE_FACTORIES.get(factory.rsplit(".", 1)[-1])


def _is_type_checking(test) -> bool:
    """``if TYPE_CHECKING:`` / ``if typing.TYPE_CHECKING:`` -- never runs."""
    name = _CallLike.name(test)
    return bool(name) and name.split(".")[-1] == "TYPE_CHECKING"


# --------------------------------------------------------------------------
# mutation evidence: is a module-level name ever written?
# --------------------------------------------------------------------------

_MUTATING_FORMS = (
    r"\.append\(|\.extend\(|\.update\(|\.setdefault\(|\.add\(|\.discard\(|"
    r"\.pop\(|\.popitem\(|\.clear\(|\.remove\(|\.insert\(|\.sort\(|"
    r"\.reverse\(|\.__setitem__\(|\.__delitem__\(|\.difference_update\("
)


def mutation_pattern(name: str) -> re.Pattern:
    """Regex matching a write to *name* in any of the forms the code uses."""
    n = re.escape(name)
    return re.compile(
        rf"(?:^|[^\w.]){n}\s*\[[^\]]*\]\s*(?:[-+*/|&]?=)(?!=)"        # x[k] = v
        rf"|(?:^|[^\w.]){n}\s*(?:[-+*/|&]?=)(?!=)"                    # x = v, x += v
        rf"|(?:^|[^\w.]){n}{_MUTATING_FORMS}"                          # x.append(..
        rf"|^\s*global\s+[^\n]*\b{n}\b"                                # global x
        rf"|del\s+{n}\b"                                               # del x
    )


def reach_in_names(scanned: dict[str, "ModuleMap"]) -> set[str]:
    """Names that code reaches INTO as ``X.attr``, anywhere in the tree.

    A module-level instance of a class is a singleton when other code
    dereferences it (``_doc_executor.run(..)``, ``_CACHE.clear()``) and a
    plain constant when nobody does. That is a different question from
    "is it mutated", and it is the one that makes a name hidden coupling an
    extraction has to keep.
    """
    out: set[str] = set()
    for mm in scanned.values():
        for node in ast.walk(mm.tree):
            if isinstance(node, ast.Attribute) and isinstance(node.value, ast.Name):
                out.add(node.value.id)
    return out


def attribute_mentions(scanned: dict[str, "ModuleMap"]) -> dict:
    """``(name, attribute) -> {"code": files, "doc": files}``.

    One pass over the whole tree, because a per-symbol search over 4,852
    files is 400,000 file reads. Two kinds are recorded apart, because they
    answer different questions:

    * ``code`` -- the name is used as an expression: ``ac.X(...)``,
      ``api_client.X``, ``X = args.f``. This is a consumer; a move must
      carry it.
    * ``doc`` -- the name appears only in a comment or a string, e.g.
      ``(``api_client._bash_isolation_argv``)`` in a docstring. A grep for
      the name counts these; they are not callers. Measured on this tree:
      ``_bash_isolation_argv`` has 11 product files by grep and 3 that
      actually reach it.

    The base of an attribute expression is the name being held, so
    ``api_client.X`` and ``ac.X`` land under their own base and the caller
    decides which bases hold which module.
    """
    out: dict[tuple[str, str], dict[str, set]] = defaultdict(
        lambda: {"code": set(), "doc": set()})
    for rel, mm in scanned.items():
        prose = _docstring_nodes(mm)          # once per file, not per node
        for node in ast.walk(mm.tree):
            if not (isinstance(node, ast.Attribute)
                    and isinstance(node.value, ast.Name)):
                continue
            key = (node.value.id, node.attr)
            out[key]["doc" if node in prose else "code"].add(rel)
    return {k: {kind: sorted(files) for kind, files in v.items()}
            for k, v in out.items()}


def _docstring_nodes(mm: "ModuleMap") -> set:
    """The Constant nodes that make up docstrings in *mm*.

    Every bare string statement is treated as prose, wherever it sits
    (module, class, function). A docstring is often concatenated across
    lines, so the parenthesised literal is a Constant like any other.
    """
    nodes = set()
    for node in ast.walk(mm.tree):
        body = getattr(node, "body", None)
        if not isinstance(body, list):
            continue
        for stmt in body:
            if (isinstance(stmt, ast.Expr) and isinstance(stmt.value, ast.Constant)
                    and isinstance(stmt.value.value, str)):
                nodes.add(stmt.value)
    return nodes


def _scope_nodes(node, top_level: bool = True):
    """Walk a scope, never entering a nested function, class or lambda.

    A name is only the module's when the code writing it can reach the
    module global. A local variable of the same name in a function is a
    different object, and counting it would mark a constant table as
    mutated -- which is exactly the mistake a line regex makes.
    """
    for child in ast.iter_child_nodes(node):
        yield child
        if isinstance(child, (ast.FunctionDef, ast.AsyncFunctionDef,
                              ast.ClassDef, ast.Lambda)):
            # decorators and argument defaults are evaluated HERE; the body
            # is another scope. Only the parts evaluated here are walked.
            for dec in getattr(child, "decorator_list", ()):
                yield from _scope_nodes(dec)
            for arg in _defaults_of(child):
                yield from _scope_nodes(arg)
            continue
        yield from _scope_nodes(child)


def _defaults_of(node):
    """The expressions a def/class evaluates in its ENCLOSING scope."""
    if isinstance(node, ast.Lambda):
        return list(node.args.defaults) + [d for d in node.args.kw_defaults if d]
    if isinstance(node, ast.ClassDef):
        return list(node.bases) + [k.value for k in node.keywords]
    if isinstance(node, (ast.FunctionDef, ast.AsyncFunctionDef)):
        args = node.args
        return (list(args.defaults) + [d for d in args.kw_defaults if d])
    return []


def mutation_index(scanned: dict[str, "ModuleMap"]) -> dict[str, list[str]]:
    """``name -> path:line`` of every write to that BARE module-level name.

    AST-based, deliberately. A line regex cannot tell a name's own
    declaration from a write, and it cannot tell a module-level name from a
    local variable that shares it: on this tree the first version marked
    every `NAME = ...` declaration as a mutation of NAME, which made every
    constant table look like runtime state.

    What counts as a write to the module global:

    * a Store-context Name at module level (`X = v`, `X += v`, `for X in y`,
      `del X`, an unpacking target);
    * a subscription store on it (`X[k] = v`) or a mutating method on it
      (`X.append(..)`, `X.update(..)`) ANYWHERE, including inside a
      function: `cache[k] = v` in a function mutates the module object
      without ever rebinding the name, which is precisely the runtime state
      this measurement is looking for;
    * a `global X` statement -- a promise some function rebinds the module
      global, and that rebinding is inside the function.

    A plain store (`x = v`) inside a function is a LOCAL binding and is
    never credited to the module, unless that function declared it
    `global`. Without that rule `local = 1` in any function would make the
    module's `local` look mutable.
    """
    mutators = re.compile(_MUTATING_FORMS)
    index: dict[str, list[str]] = defaultdict(list)

    def note(name: str, rel: str, line: int) -> None:
        if name and len(index[name]) < 8:
            index[name].append(f"{rel}:{line}")

    def globals_declared(scope) -> set[str]:
        return {n for sub in ast.walk(scope) if isinstance(sub, ast.Global)
                for n in sub.names}

    def visit(node, rel: str, mm) -> None:
        """Object mutation: reachable from any scope, never a rebinding.

        A node inside a bare string statement is prose, not code: a
        benchmark fixture that READS `_NOTES = "original line"` out of a
        source file with ast is not writing the module's `_NOTES`.
        """
        prose = _docstring_nodes(mm)
        for sub in ast.walk(node):
            if sub in prose:
                continue
            if isinstance(sub, ast.Subscript) and isinstance(sub.ctx, ast.Store) \
                    and isinstance(sub.value, ast.Name):
                note(sub.value.id, rel, sub.lineno)
            elif isinstance(sub, ast.Call) and isinstance(sub.func, ast.Attribute) \
                    and isinstance(sub.func.value, ast.Name) \
                    and mutators.fullmatch("." + sub.func.attr + "("):
                note(sub.func.value.id, rel, sub.lineno)

    for rel in sorted(scanned):
        mm = scanned[rel]
        # module-level plain stores are the module's own bindings
        for node in _scope_nodes(mm.tree):
            if isinstance(node, ast.Name) and isinstance(node.ctx, (ast.Store, ast.Del)):
                note(node.id, rel, node.lineno)
        visit(mm.tree, rel, mm)
        # inside a function or method: only a `global`-declared name is the
        # module's, and a subscription/method write is always object state
        for node in ast.walk(mm.tree):
            if not isinstance(node, (ast.FunctionDef, ast.AsyncFunctionDef,
                                     ast.ClassDef)):
                continue
            declared = globals_declared(node)
            if declared:
                for sub in ast.walk(node):
                    if isinstance(sub, ast.Name) \
                            and isinstance(sub.ctx, (ast.Store, ast.Del)) \
                            and sub.id in declared:
                        note(sub.id, rel, sub.lineno)
    return dict(index)


# --------------------------------------------------------------------------
# report assembly
# --------------------------------------------------------------------------

def build_report(files, repo, big_threshold, max_commits, use_git=True,
                 scan_dirs=None):
    """Measure the target files; returns the report dict (pure read-only)."""
    if scan_dirs is None:
        scan_dirs = SCAN_DIRS
    targets = []
    for rel in files:
        path = os.path.join(repo, rel)
        if not os.path.isfile(path):
            raise FileNotFoundError(rel)
        with open(path, "r", encoding="utf-8", errors="replace") as fh:
            targets.append(ModuleMap(rel, fh.read()))

    scanned: dict[str, ModuleMap] = {t.rel: t for t in targets}
    parse_errors: list[dict] = []
    for rel, mm, err in _scan_tree(repo, scan_dirs or []):
        if err is not None:
            parse_errors.append({"file": rel, "error": err})
        elif rel not in scanned:
            scanned[rel] = mm
        # A target file is already parsed above; that parse is the one with
        # its symbols collected, so the scan does not replace it.

    module_to_file = {}
    for mm in scanned.values():
        module_to_file.setdefault(mm.name, mm.rel)

    target_rels = {t.rel for t in targets}
    target_modules = {module_name(t.rel) for t in targets}

    resolved = _resolve_imports(scanned, module_to_file, target_rels)
    fan_in = resolved["fan_in"]
    edges_import_time = resolved["edges_import_time"]
    edges_all = resolved["edges_all"]

    for t in targets:
        t.collect_symbols()

    # -- state, with mutation evidence from the whole scanned tree ---------
    mutations = mutation_index(scanned)
    mentions = attribute_mentions(scanned)
    reached = reach_in_names(scanned)
    patches = {t.rel: patch_sites(scanned, t.name, module_aliases(scanned, t.name))
               for t in targets}
    for t in targets:
        t.collect_state({n: mutations.get(n, []) for n in _assigned_names(t)},
                        reached)

    # -- cycles ------------------------------------------------------------
    cycles_import_time = _cycles(edges_import_time, target_modules)
    cycles_all = _cycles(edges_all, target_modules)

    # -- big functions -----------------------------------------------------
    for t in targets:
        t.big_functions = []
        for node in ast.walk(t.tree):
            if isinstance(node, (ast.FunctionDef, ast.AsyncFunctionDef)):
                end = getattr(node, "end_lineno", None) or node.lineno
                if end - node.lineno + 1 > big_threshold:
                    t.big_functions.append({"name": node.name,
                                            "lineno": node.lineno,
                                            "lines": end - node.lineno + 1})
        t.big_functions.sort(key=lambda r: -r["lines"])

    report = {
        "schema": "delfin-core-map/2",
        "repo": "delfin",
        "big_function_threshold": big_threshold,
        "files": [_file_record(t, fan_in, scanned, mentions,
                               patches[t.rel]) for t in targets],
        "cycles": cycles_import_time,
        "cycles_all_edges": cycles_all,
        "graph_edges": {
            "import_time": sum(len(v) for v in edges_import_time.values()),
            "all": sum(len(v) for v in edges_all.values()),
            "modules": len(edges_all),
        },
        "n_modules_scanned": len(scanned),
        "scan_dirs": list(scan_dirs),
        "parse_errors": parse_errors,
    }
    if use_git:
        report["git"] = _git_stage(repo, targets, max_commits)
    else:
        report["git"] = {"enabled": False}
    return report


def _assigned_names(t: ModuleMap) -> list[str]:
    out = []
    for node in t.tree.body:
        for a in ModuleMap._module_assignments(node):
            out.extend(n.id for n in _CallLike.assignment_targets(a))
    return out


def _scan_tree(repo: str, scan_dirs):
    """Yield ``(rel, ModuleMap|None, error|None)`` for every .py under the dirs."""
    seen = set()
    for d in scan_dirs:
        base = os.path.join(repo, d)
        for root, dirs, names in os.walk(base):
            dirs[:] = [x for x in dirs if x not in {".git", "__pycache__"}]
            for n in sorted(names):
                if not n.endswith(".py"):
                    continue
                full = os.path.join(root, n)
                rel = os.path.relpath(full, repo).replace(os.sep, "/")
                if rel in seen:
                    continue
                seen.add(rel)
                try:
                    with open(full, "r", encoding="utf-8", errors="replace") as fh:
                        src = fh.read()
                    yield rel, ModuleMap(rel, src), None
                except SyntaxError as exc:
                    yield rel, None, str(exc)


def _resolve_imports(scanned: dict, module_to_file: dict, target_rels: set):
    """Fan-in by imported name, and the two import graphs.

    ``from pkg import thing`` names ``pkg``'s ``__init__`` and the
    submodule ``pkg.thing`` when one exists -- not every module under
    ``pkg``. The binding is the imported name, so an alias never hides an
    edge (the old version stored ``a.asname or a.name``, which lost every
    ``from . import api_client as ac``).
    """
    fan_in: dict[str, list[dict]] = defaultdict(list)
    edges_import_time: dict[str, set] = defaultdict(set)
    edges_all: dict[str, set] = defaultdict(set)

    for mm in scanned.values():
        for target_mod, level, bound in mm.imports:
            hits = _resolve_target(target_mod, bound, module_to_file)
            for hit in hits:
                edges_all[mm.name].add(module_name(hit))
                if level == "import_time":
                    edges_import_time[mm.name].add(module_name(hit))
                if hit in target_rels and hit != mm.rel:
                    fan_in[hit].append({"importer": mm.rel, "level": level,
                                        "names": sorted(bound),
                                        "aliases": {k: v for k, v in bound.items() if v}})
    return {"fan_in": fan_in, "edges_import_time": edges_import_time,
            "edges_all": edges_all}


def _resolve_target(target_mod: str, bound: dict, module_to_file: dict) -> set:
    hits = set()
    exact = module_to_file.get(target_mod)
    if exact:
        hits.add(exact)
    for nm in bound:
        child = module_to_file.get(f"{target_mod}.{nm}" if target_mod else nm)
        if child:
            hits.add(child)
    return hits


def attribute_use(mentions: dict, target_rel: str, aliases: set,
                  symbol: str) -> dict:
    """Files that reach *symbol* through one of *aliases*, split by kind.

    *mentions* is :func:`attribute_mentions` -- one pass over the tree.
    ``ac.X`` and ``api_client.X`` count; a bare `X` does not, and a local
    variable that happens to share the name is not counted either, because
    the match requires the module alias in front of the attribute. The
    ``doc`` half is a mention in prose, not a caller: it is reported so the
    difference from a grep is visible, never summed into the fan-in.
    """
    out: dict[str, set] = {"code": set(), "doc": set()}
    for alias in aliases:
        found = mentions.get((alias, symbol), {})
        for kind in ("code", "doc"):
            out[kind].update(rel for rel in found.get(kind, ())
                            if rel != target_rel)
    return {kind: sorted(files) for kind, files in out.items()}


def module_aliases(scanned: dict, target_name: str) -> set[str]:
    """Every name the tree binds the module *target_name* under.

    ``import delfin.agent.api_client as A`` binds A;
    ``from delfin.agent import api_client as ac`` binds ac; and
    ``from delfin.agent import api_client`` binds the last component. All
    three are names a patch call may hold the module in.
    """
    last = target_name.rsplit(".", 1)[-1]
    aliases = {last}
    for mm in scanned.values():
        for target_mod, _level, bound in mm.imports:
            for name, alias in bound.items():
                if not alias:
                    continue
                if (target_mod == target_name
                        or f"{target_mod}.{name}" == target_name):
                    aliases.add(alias)
    return aliases


def patch_sites(scanned: dict, module_name_str: str,
                aliases: set[str]) -> dict[str, list[str]]:
    """``symbol -> test files that patch it on this module``.

    A patch is the risk a move creates, and nothing else measures it. A
    compatibility re-export keeps a CALL working; it does not keep a patch
    working, because after the move the function resolves the name in its
    own module globals and the value patched into the old module is never
    read. Nothing fails -- the test simply stops testing what it says.

    Three forms are counted, all of them present on this tree:

    * a string path: ``monkeypatch.setattr("delfin.agent.api_client.X",
      ...)`` and ``mock.patch("delfin.agent.api_client.X")``;
    * an attribute patch through whatever name the test imported the
      module under: ``monkeypatch.setattr(A, "X", ...)``,
      ``mock.patch.object(ac, "X")``. The aliases are MEASURED, not
      assumed: on this tree 248 test files write ``... import api_client
      as A`` and the patch call names ``A``, so a scan that only looked
      for ``api_client`` would report a fraction of the risk;
    * a direct assignment, ``A.X = ...``, which is the same hazard without
      a patcher to restore it.
    """
    quote = "\"'"
    forms = [
        re.compile(r"[%s]%s\.(?P<sym>[A-Za-z_][A-Za-z0-9_]*)[%s]"
                   % (quote, re.escape(module_name_str), quote)),
        re.compile(r"(?:setattr|patch\.object)\(\s*(?:%s)\s*,\s*[%s]"
                   r"(?P<sym>[A-Za-z_][A-Za-z0-9_]*)[%s]"
                   % ("|".join(re.escape(a) for a in sorted(aliases)), quote, quote))
        if aliases else None,
        re.compile(r"^\s*(?:%s)\.(?P<sym>[A-Za-z_][A-Za-z0-9_]*)\s*=[^=]"
                   % "|".join(re.escape(a) for a in sorted(aliases)), re.MULTILINE)
        if aliases else None,
    ]
    out: dict[str, set] = defaultdict(set)
    for rel, mm in scanned.items():
        if not rel.startswith("tests/"):
            continue
        for pat in forms:
            if pat is None:
                continue
            for m in pat.finditer(mm.source):
                out[m.group("sym")].add(rel)
    return {k: sorted(v) for k, v in out.items()}


def _file_record(t: ModuleMap, fan_in: dict, scanned: dict,
                 mentions: dict, patches: dict) -> dict:
    entries = fan_in.get(t.rel, [])
    importers = {e["importer"] for e in entries}
    by_role = defaultdict(int)
    for imp in importers:
        by_role[role_of(imp)] += 1
    levels = defaultdict(set)
    for e in entries:
        levels[e["importer"]].add(e["level"])

    # Every name under which the tree holds this module: its own last
    # component always works (`import a.b.c` binds `a` but people write
    # `c.X` after `from pkg import c`), plus every alias a file bound when
    # it imported the module itself or a package child of that name.
    self_alias = t.name.rsplit(".", 1)[-1]
    aliases = {self_alias}
    for mm in scanned.values():
        for target_mod, _level, bound in mm.imports:
            for name, alias in bound.items():
                if alias and (target_mod == t.name
                              or f"{target_mod}.{name}" == t.name
                              or name == self_alias):
                    aliases.add(alias)

    symbol_fan_in = {}
    symbol_use = {}
    for sym in t.symbols:
        first = sym["name"].split(", ")[0]
        named = sorted({e["importer"] for e in entries if first in e["names"]})
        by_kind = {"code": [], "doc": []}
        if not first.startswith("__"):
            by_kind = attribute_use(mentions, t.rel, aliases, first)
        consumers = sorted(set(named) | set(by_kind["code"]))
        symbol_fan_in[sym["name"]] = {
            "named_import": named,
            "attribute_use": by_kind["code"],
            "mentioned_in_prose": by_kind["doc"],
            "patched_by_tests": patches.get(first, []),
            "consumers": consumers,
            "n_by_role": _count_by_role(consumers),
            "n_named_by_role": _count_by_role(named),
            "n_attribute_by_role": _count_by_role(by_kind["code"]),
            "n_prose_by_role": _count_by_role(by_kind["doc"]),
        }
        symbol_use[sym["name"]] = len(consumers)

    return {
        "path": t.rel,
        "module": t.name,
        "role": t.role,
        "n_lines": len(t.source_lines),
        "n_symbols": len(t.symbols),
        "n_classes": sum(1 for s in t.symbols if s["kind"] == "class"),
        "n_functions": sum(1 for s in t.symbols
                           if s["kind"] in ("function", "async_function")),
        "n_assignments": sum(1 for s in t.symbols if s["kind"] == "assignment"),
        "symbols": t.symbols,
        "big_functions": t.big_functions,
        "state": t.state,
        # The flat list the earlier schema published, kept because a reader
        # (and the markdown renderer) asks for it by that name. It is the
        # entries whose kind is not a constant, same selection as before.
        "mutable_state": [e for e in t.state["entries"]
                          if e["kind"] in ("mutable-container", "contextvar",
                                           "thread-local", "lock", "singleton",
                                           "global-stmt")],
        "fan_in": {
            "n_files": len(importers),
            "n_by_role": {r: by_role.get(r, 0) for r in (PRODUCT, TESTS, SCRIPTS)},
            "importers": sorted(
                ({"importer": e["importer"], "role": role_of(e["importer"]),
                  "levels": sorted(levels[e["importer"]]),
                  "names": e["names"]} for e in entries),
                key=lambda e: e["importer"]),
        },
        "symbol_fan_in": symbol_fan_in,
        "symbol_use_files": symbol_use,
        "imports_at_import_time": sorted(
            {m for (m, lvl, _bound) in t.imports if lvl == "import_time"}),
        "imports_all": sorted({m for (m, _l, _b) in t.imports}),
    }


def _count_by_role(files: list[str]) -> dict:
    out = {PRODUCT: 0, TESTS: 0, SCRIPTS: 0}
    for f in files:
        out[role_of(f)] += 1
    return out


def _cycles(edges: dict, target_modules: set) -> list[dict]:
    """Strongly connected components (of size > 1) that contain a target."""
    sccs = _tarjan_sccs(edges)
    cycles = [{"members": sorted(c),
               "contains_target": sorted(target_modules & set(c))}
              for c in sccs if len(c) > 1 and target_modules & set(c)]
    cycles.sort(key=lambda c: -len(c["members"]))
    return cycles


def _tarjan_sccs(graph):
    index_counter = [0]
    stack, lowlink, index, on_stack = [], {}, {}, set()
    out = []

    def strongconnect(v):
        work = [(v, iter(graph.get(v, ())))]
        index[v] = lowlink[v] = index_counter[0]
        index_counter[0] += 1
        stack.append(v)
        on_stack.add(v)
        while work:
            node, it = work[-1]
            advanced = False
            for w in it:
                if w not in index:
                    index[w] = lowlink[w] = index_counter[0]
                    index_counter[0] += 1
                    stack.append(w)
                    on_stack.add(w)
                    work.append((w, iter(graph.get(w, ()))))
                    advanced = True
                    break
                elif w in on_stack:
                    lowlink[node] = min(lowlink[node], index[w])
            if advanced:
                continue
            work.pop()
            if work:
                parent = work[-1][0]
                lowlink[parent] = min(lowlink[parent], lowlink[node])
            if lowlink[node] == index[node]:
                comp = []
                while True:
                    w = stack.pop()
                    on_stack.discard(w)
                    comp.append(w)
                    if w == node:
                        break
                out.append(comp)

    for v in list(graph):
        if v not in index:
            strongconnect(v)
    return out


# --------------------------------------------------------------------------
# git stage (read-only, through safe_git: no textconv, no external programs)
# --------------------------------------------------------------------------

def _git(repo, args, timeout=120.0):
    """Run one read-only git command through DELFIN's own git wrapper."""
    from delfin.agent import safe_git

    return safe_git.run(args, repo, timeout=timeout)


def git_commits_touching(repo, rel_path, max_commits):
    res = _git(repo, ["log", "--format=%H", f"-n{max_commits}", "--", rel_path])
    return res.stdout.split() if res.returncode == 0 else []


def git_hunks(repo, rel_path, max_commits):
    """[(sha, [(start, end), ...])] newest-first, from --unified=0 hunks.

    Hunk ranges are in the file's line space at that revision, so mapping
    them onto current symbol spans is approximate (hotspot ranking).
    """
    res = _git(repo, ["log", f"-n{max_commits}", "--format=%x00%H",
                      "--unified=0", "--", rel_path])
    if res.returncode != 0:
        return []
    out = []
    for chunk in res.stdout.split("\0"):
        if not chunk.strip():
            continue
        lines = chunk.splitlines()
        sha = lines[0].strip()
        ranges = []
        for ln in lines:
            m = re.match(r"@@ -(\d+)(?:,(\d+))? \+\d+(?:,\d+)? @@", ln)
            if m:
                start = int(m.group(1))
                count = int(m.group(2) or "1")
                ranges.append((start, start + max(count, 1) - 1))
        out.append((sha, ranges))
    return out


def git_dates(repo, shas):
    if not shas:
        return {}
    res = _git(repo, ["show", "-s", "--date=short", "--format=%H %ad", *shas])
    dates = {}
    if res.returncode == 0:
        for ln in res.stdout.splitlines():
            parts = ln.split(" ", 1)
            if len(parts) == 2:
                dates[parts[0]] = parts[1]
    return dates


def _git_stage(repo, targets, max_commits):
    commit_sets = {}
    hunk_map = {}
    for t in targets:
        shas = git_commits_touching(repo, t.rel, max_commits)
        commit_sets[t.rel] = set(shas)
        hunk_map[t.rel] = git_hunks(repo, t.rel, max_commits)

    pairs = []
    paths = [t.rel for t in targets]
    for i, a in enumerate(paths):
        for b in paths[i + 1:]:
            both = commit_sets[a] & commit_sets[b]
            pairs.append({
                "a": a, "b": b,
                "commits_a": len(commit_sets[a]),
                "commits_b": len(commit_sets[b]),
                "commits_both": len(both),
                "pct_of_a": round(100.0 * len(both) / len(commit_sets[a]), 1)
                             if commit_sets[a] else 0.0,
                "pct_of_b": round(100.0 * len(both) / len(commit_sets[b]), 1)
                             if commit_sets[b] else 0.0,
            })
    pairs.sort(key=lambda p: -p["commits_both"])

    per_file = {}
    for t in targets:
        per_file[t.rel] = {
            "commits": len(commit_sets[t.rel]),
            "hunks": [{"sha": sha, "ranges": ranges}
                      for sha, ranges in hunk_map[t.rel]],
        }
    return {"enabled": True, "max_commits_per_file": max_commits,
            "pairwise_commit_cochange": pairs, "per_file": per_file}


# --------------------------------------------------------------------------
# rendering
# --------------------------------------------------------------------------

def render_markdown(rep) -> str:
    import io
    buf = io.StringIO()
    w = buf.write
    w("# Agent core map (generated by delfin/dev_map.py)\n\n")
    w("Schema %s. Scan dirs: %s (%d modules).\n\n"
      % (rep["schema"], ", ".join(rep.get("scan_dirs") or ["none"]),
         rep["n_modules_scanned"]))
    w("| file | lines | symbols | classes | functions | big fns |\n")
    w("|---|---|---|---|---|---|\n")
    for f in rep["files"]:
        w("| %s | %d | %d | %d | %d | %d |\n"
          % (f["path"], f["n_lines"], f["n_symbols"], f["n_classes"],
             f["n_functions"], len(f["big_functions"])))
    w("\n## State\n\n")
    for f in rep["files"]:
        counts = f["state"]["counts"]
        w("- %s: %s\n" % (f["path"], ", ".join("%s=%d" % (k, v)
                                                for k, v in sorted(counts.items()))))
    w("\n## Symbols\n\n")
    for f in rep["files"]:
        for s in f["symbols"]:
            w("| %s | %s | %d |\n" % (s["name"], s["kind"], s["lines"]))
    w("\n## Cycles\n\nimport-time: %d, all edges: %d\n"
      % (len(rep["cycles"]), len(rep["cycles_all_edges"])))
    return buf.getvalue()


# --------------------------------------------------------------------------
# CLI
# --------------------------------------------------------------------------

def _parser() -> argparse.ArgumentParser:
    ap = argparse.ArgumentParser(
        prog="delfin-dev map",
        description="Read-only structural map of the DELFIN agent core.")
    ap.add_argument("--files", nargs="*", default=DEFAULT_FILES,
                    help="target files, repo-relative (default: agent core)")
    ap.add_argument("--repo", default=None, help="repository root (default: derived)")
    ap.add_argument("--json", default=None, metavar="PATH",
                    help="write JSON report to PATH ('-' = stdout)")
    ap.add_argument("--markdown", default=None, metavar="PATH",
                    help="write markdown report to PATH ('-' = stdout)")
    ap.add_argument("--write-docs", action="store_true",
                    help="regenerate the generated blocks of "
                         "docs/ARCHITECTURE_CORE.md from this run")
    ap.add_argument("--big-threshold", type=int, default=300)
    ap.add_argument("--max-commits", type=int, default=1500)
    ap.add_argument("--no-git", action="store_true", help="skip git stage")
    ap.add_argument("--scan-dirs", nargs="*", default=SCAN_DIRS)
    return ap


def main(argv=None) -> int:
    args = _parser().parse_args(argv)
    repo = os.path.abspath(args.repo or repo_root())
    try:
        rep = build_report(args.files, repo, args.big_threshold,
                           args.max_commits, use_git=not args.no_git,
                           scan_dirs=args.scan_dirs)
    except FileNotFoundError as exc:
        print("error: target file not found: %s" % exc, file=sys.stderr)
        return 2
    if args.write_docs:
        from delfin.agent.dev_map_docs import rewrite_document

        changed, path = rewrite_document(repo, rep)
        print(("rewrote %s" if changed else "%s already current") % path)
    text = json.dumps(rep, indent=1, sort_keys=True)
    if args.json == "-":
        print(text)
    elif args.json:
        with open(args.json, "w", encoding="utf-8") as fh:
            fh.write(text)
    md = render_markdown(rep)
    if args.markdown == "-":
        print(md)
    elif args.markdown:
        with open(args.markdown, "w", encoding="utf-8") as fh:
            fh.write(md)
    if not (args.json or args.markdown or args.write_docs):
        print("wrote nothing: pass --json and/or --markdown (use '-' for stdout)")
        return 2
    return 0

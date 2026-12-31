"""The carve parity kit: the proof every ``api_client`` carve step uses.

A carve step (ac-01 .. ac-51) moves top-level definitions out of
``delfin.agent.api_client`` (the *old* module) into one or more *new*
modules and claims that behaviour does not change. The kit turns that claim
into checks a carve cannot talk its way past:

``moved_nodes_identical``
    base commit against working tree, with module context. The base side is
    read with ``git show <base>:<path>``, never from the tree. Every top-level
    name of the old module is compared: a moved name against its new home, a
    stayed name against itself. Two definitions are the same only when their
    AST is the same AND every free name they read resolves, in its own
    module, to the same base binding: a module constant, a logger built from
    ``__name__``, an exception class. A second definition of a name in a new
    module is a different object even when its text is the same, so it is
    reported, not accepted. Module-level statements that are not definitions
    (registrations, ``if``/``try`` blocks, augmented assignments) are matched
    in order; a dropped, added, reordered or relocated one is reported. A
    class that differs names the members that differ as ``Class.method``.
    Annotation names count as read (``dataclass`` and ``get_type_hints``
    resolve them in the defining module). A name rebound at run time --
    by ``global`` or through the namespace (``globals()[n] = v``,
    ``setattr(sys.modules[...], n, v)``) -- is ``rebound``; a module-level
    snapshot of the namespace (``dir()``, ``globals()``) is reported under
    ``namespace_snapshots`` when the names of the old module bound above it
    differ from the base, since where the re-export sits decides what it
    holds.

``patch_audit``
    every patch in the tree that reaches the old or a new module, found on
    the AST of every file ``git ls-files`` lists: ``monkeypatch.setattr`` and
    ``delattr`` (object and string targets), ``setitem``, ``mock.patch``,
    ``patch.object``, ``patch.dict``, ``patch.multiple`` and plain attribute
    assignment, through every import alias of the module (``import a.b as x``,
    ``from a import b``, relative imports, ``importlib.import_module``, a
    fixture that returns the module), in positional or keyword form and
    through an alias of ``patch``. ``applies`` says whether the patch still
    reaches every lookup the same patch reached at the base: a patch on the
    old module's re-export of a moved name does NOT bite the moved code,
    and a patch on the new home does NOT bite a def that stayed in the old
    module and reads the name through its re-export; both are reported so.

``back_refs`` / ``imports_alone``
    the new module neither names the old one in an import (absolute,
    relative, ``from . import old``, ``import_module``) nor pulls it in when
    imported alone in a fresh interpreter.

``reexport_identity``
    the old module's names are the same objects as the new module's.

``module_identity_readers``
    a report, not a verdict: every place that reads the module identity a
    move changes (``__module__``/``__qualname__``, registry keys built from
    them, pickling, ``inspect.getmodule``, strings naming the old module or
    its file in Python and in packaging/config files), with file and line.
    A carve PR names each row in its notes.

What the kit does not see, stated so that a clean report is not read as
more: a module or attribute name computed at run time (``getattr`` with a
built string, ``exec``), a module object handed across files other than by
import or by a fixture in the same file, and behaviour of modules outside
the carve set beyond "their file is unchanged against the base"
(``external_changed``). A moved assignment whose value calls code
(``X = register(f)``) is compared as a definition; the call now runs when the
new module is imported, which the kit does not order against the old
module's statements: such assignments are listed under
``import_time_calls``, which does not count against ``identical``. Every
moved def gets the new module as its ``__module__``: ``repr``, pickles and
any registry keyed by ``__module__`` see the new name. That is inherent;
``module_identity_readers`` lists the places that read it, for the carve PR
to name. A patch whose target the audit cannot resolve
but whose attribute is a moved name is listed under ``undecided``, never as
biting; one whose target AND name are both unresolved is not seen.

Standard library only: the kit also runs inside ``git archive`` copies of
the tree, where no third-party package is guaranteed.
"""
from __future__ import annotations

import ast
import builtins
import copy
import json
import os
import re
import subprocess
import symtable
import sys
from dataclasses import dataclass, field
from pathlib import Path

__all__ = [
    "CARVE_SOURCE_MODULE",
    "IDENTITY_TEXT_FILES",
    "IdentityRead",
    "MAX_BYTES",
    "PatchSite",
    "back_refs",
    "imports_alone",
    "module_identity_readers",
    "module_name",
    "moved_nodes_identical",
    "patch_audit",
    "reexport_identity",
    "repo_root",
]

#: The module every carve step carves.
CARVE_SOURCE_MODULE = "delfin.agent.api_client"

#: Files above this size are listed as unreadable instead of parsed. The old
#: module itself is near 2 MB and must be parsed, so the limit sits well
#: above it.
MAX_BYTES = 8 * 1024 * 1024

#: Names whose value depends on the module that reads them. ``__name__`` is
#: not here: it is replaced by the module's dotted name before comparison,
#: so ``getLogger(__name__)`` and ``getLogger("pkg.old")`` compare equal and
#: the same call in another module does not.
_MODULE_CONTEXT = frozenset({
    "__file__", "__spec__", "__loader__", "__package__", "__path__",
    "__cached__", "__builtins__", "__doc__", "__module__", "__dict__",
    "__annotations__", "globals", "eval", "exec",
})
_BUILTINS = frozenset(dir(builtins))
_DEFS = (ast.FunctionDef, ast.AsyncFunctionDef, ast.ClassDef)
_FUNCS = (ast.FunctionDef, ast.AsyncFunctionDef)
_IMPORTS = (ast.Import, ast.ImportFrom)


# --------------------------------------------------------------------------
# paths and modules


def repo_root(start=None) -> Path:
    """The git work tree ``start`` (default: the current directory) is in."""
    out = subprocess.run(
        ["git", "rev-parse", "--show-toplevel"],
        cwd=str(start) if start is not None else None,
        capture_output=True, text=True, timeout=30,
    )
    if out.returncode != 0:
        raise RuntimeError(f"not inside a git work tree: {out.stderr.strip()}")
    return Path(out.stdout.strip())


def module_name(rel: str) -> str:
    """Dotted module name of a path relative to the import root."""
    stem = rel[:-3] if rel.endswith(".py") else rel
    parts = [p for p in stem.replace(os.sep, "/").split("/") if p]
    if parts and parts[-1] == "__init__":
        parts.pop()
    return ".".join(parts)


def _absolute(modname: str, is_package: bool, level: int, target) -> str:
    """The absolute module a (possibly relative) ``from`` import names."""
    if not level:
        return target or ""
    pkg = modname if is_package else modname.rpartition(".")[0]
    parts = pkg.split(".") if pkg else []
    if level > 1:
        parts = parts[: max(0, len(parts) - (level - 1))]
    return ".".join(p for p in (".".join(parts), target or "") if p)


def _git_show(root: Path, ref: str, rel: str):
    """``rel`` at ``ref``, or None when it does not exist there."""
    out = subprocess.run(
        ["git", "show", f"{ref}:{rel}"], cwd=str(root),
        capture_output=True, timeout=120,
    )
    if out.returncode != 0:
        return None
    return out.stdout.decode("utf-8")


def _rel(root: Path, path) -> str:
    p = Path(path)
    if not p.is_absolute():
        p = root / p
    return p.resolve().relative_to(root.resolve()).as_posix()


def _stmt_binds(stmt) -> list:
    """Names one top-level statement binds in its module."""
    if isinstance(stmt, _DEFS):
        return [stmt.name]
    if isinstance(stmt, ast.Import):
        return [a.asname or a.name.split(".")[0] for a in stmt.names]
    if isinstance(stmt, ast.ImportFrom):
        return [a.asname or a.name for a in stmt.names if a.name != "*"]
    walrus = any(isinstance(n, ast.NamedExpr) for n in ast.walk(stmt))
    if isinstance(stmt, (ast.Expr, ast.Pass)) and not walrus:
        return []
    if (isinstance(stmt, ast.Assign) and not walrus
            and all(isinstance(t, ast.Name) for t in stmt.targets)):
        return [t.id for t in stmt.targets]
    try:
        top = symtable.symtable(ast.unparse(stmt), "<stmt>", "exec")
    except SyntaxError:
        return sorted({n.id for n in ast.walk(stmt)
                       if isinstance(n, ast.Name)
                       and isinstance(n.ctx, (ast.Store, ast.Del))})
    return [s.get_name() for s in top.get_symbols()
            if s.is_assigned() or s.is_imported()]


def _is_type_checking_block(stmt) -> bool:
    if not isinstance(stmt, ast.If) or stmt.orelse:
        return False
    test = stmt.test
    name = test.id if isinstance(test, ast.Name) else (
        test.attr if isinstance(test, ast.Attribute) else "")
    return name == "TYPE_CHECKING" and all(isinstance(s, _IMPORTS) for s in stmt.body)


class _Module:
    """One parsed module of the carve set, on one side (base or tree)."""

    def __init__(self, rel: str, source: str):
        self.rel = rel
        self.name = module_name(rel)
        self.is_package = rel.endswith("__init__.py")
        self.tree = ast.parse(source, filename=rel)
        self.source = source
        self.body = self.tree.body
        self.bindings: dict = {}
        self.stars: list = []
        for i, stmt in enumerate(self.body):
            for n in _stmt_binds(stmt):
                self.bindings.setdefault(n, []).append(i)
            if isinstance(stmt, ast.ImportFrom) and any(a.name == "*" for a in stmt.names):
                self.stars.append(_absolute(self.name, self.is_package, stmt.level, stmt.module))
        self._table = None
        self._writers = None
        self.snapshots: list = []
        self._dumps: dict = {}

    @property
    def table(self):
        if self._table is None:
            self._table = symtable.symtable(self.source, self.rel, "exec")
        return self._table

    @property
    def writers(self) -> dict:
        """name -> functions that rebind it at run time: with ``global``, or
        through the module namespace (``globals()[name] = v``,
        ``setattr(sys.modules[...], name, v)``); ``"<module>"`` when the
        write runs at import time. A namespace write whose name is not a
        literal is listed under ``"*"``: it may rebind any; one whose name
        starts with a literal (``"_flag_" + n``, ``f"_flag_{n}"``) under
        ``"_flag_*"``: it may rebind any name with that prefix."""
        if self._writers is None:
            out: dict = {}
            stack = [(c, c.get_name()) for c in self.table.get_children()]
            while stack:
                tab, qual = stack.pop()
                if tab.get_type() == "function":
                    for s in tab.get_symbols():
                        if s.is_declared_global() and s.is_assigned():
                            out.setdefault(s.get_name(), set()).add(qual)
                stack.extend((c, f"{qual}.{c.get_name()}") for c in tab.get_children())
            self.snapshots = []
            for name, qual, node in _namespace_uses(self.tree):
                if name is None:
                    if not qual:
                        self.snapshots.append(node)
                    continue
                out.setdefault(name, set()).add(qual or "<module>")
            self._writers = {k: sorted(v) for k, v in out.items()}
        return self._writers

    def writers_of(self, name: str, run_time: bool = False):
        """Writers of ``name``, the wildcard ones (``"*"``, ``"prefix*"``)
        included; None when none. ``run_time`` leaves out the import-time
        (``"<module>"``) writes."""
        w = set(self.writers.get(name, ()))
        for k, v in self.writers.items():
            if k.endswith("*") and name.startswith(k[:-1]):
                w |= set(v)
        if run_time:
            w.discard("<module>")
        return sorted(w) or None

    def is_effect(self, i: int) -> bool:
        """Is top-level statement ``i`` a non-definition statement?"""
        s = self.body[i]
        if isinstance(s, _DEFS + _IMPORTS + (ast.Pass,)):
            return False
        if isinstance(s, ast.Expr) and isinstance(s.value, ast.Constant):
            return False
        if isinstance(s, ast.Assign) and all(
                isinstance(t, ast.Name) or (isinstance(t, (ast.Tuple, ast.List))
                                            and all(isinstance(e, ast.Name) for e in t.elts))
                for t in s.targets):
            return False
        if isinstance(s, ast.AnnAssign) and isinstance(s.target, ast.Name):
            return False
        return not _is_type_checking_block(s)

    def dump(self, node) -> str:
        """Structure of ``node``: relative imports made absolute, every read
        of ``__name__`` replaced by this module's name."""
        key = id(node)
        if key in self._dumps:
            return self._dumps[key][1]
        work = node
        if any(isinstance(n, ast.ImportFrom) and n.level for n in ast.walk(node)):
            work = copy.deepcopy(node)
            for n in ast.walk(work):
                if isinstance(n, ast.ImportFrom) and n.level:
                    n.module = _absolute(self.name, self.is_package, n.level, n.module)
                    n.level = 0
        text = ast.dump(work, include_attributes=False)
        if "__name__" not in self.bindings:
            text = text.replace(ast.dump(ast.Name(id="__name__", ctx=ast.Load())),
                                ast.dump(ast.Constant(value=self.name)))
        self._dumps[key] = (node, text)
        return text

    def child_table(self, parent, node):
        kind = "class" if isinstance(node, ast.ClassDef) else "function"
        hits = [c for c in parent.get_children()
                if c.get_name() == node.name and c.get_type() == kind
                and c.get_lineno() == node.lineno]
        return hits[0] if len(hits) == 1 else None


_NS_MUTATORS = frozenset({"update", "setdefault", "pop", "popitem", "clear",
                          "__setitem__", "__delitem__"})


def _is_namespace(e) -> bool:
    """``globals()``, ``sys.modules[...]`` or its ``__dict__``/``vars()``."""
    if isinstance(e, ast.Call) and isinstance(e.func, ast.Name):
        if e.func.id == "globals" and not e.args:
            return True
        if e.func.id == "vars" and len(e.args) == 1:
            return _is_namespace(e.args[0])
    if isinstance(e, ast.Attribute) and e.attr == "__dict__":
        return _is_namespace(e.value)
    return (isinstance(e, ast.Subscript) and isinstance(e.value, ast.Attribute)
            and e.value.attr == "modules" and isinstance(e.value.value, ast.Name)
            and e.value.value.id == "sys")


def _const_str(e):
    """The literal name ``e`` writes, ``"prefix*"`` for a name built on a
    literal prefix, ``"*"`` for any other computed name."""
    if isinstance(e, ast.Constant) and isinstance(e.value, str):
        return e.value
    head = e.left if isinstance(e, ast.BinOp) and isinstance(e.op, ast.Add) else (
        e.values[0] if isinstance(e, ast.JoinedStr) and e.values else None)
    if isinstance(head, ast.Constant) and isinstance(head.value, str) and head.value:
        return head.value + "*"
    return "*"


def _namespace_uses(tree):
    """(name, enclosing def, node) for every write into a module namespace
    (name ``"*"`` when it is not a literal), and (None, enclosing def, node)
    for every snapshot of one (``globals()``, ``dir()``, ``vars()``,
    ``locals()`` called without arguments); enclosing def "" is module
    level. A snapshot at module level sees only what is bound above it.
    The namespace a write goes through is not a snapshot."""
    out = []
    owned: set = set()

    def own(e):
        owned.update(id(n) for n in ast.walk(e))

    def visit(node, qual, stmt):
        for c in ast.iter_child_nodes(node):
            q = qual
            if isinstance(c, _DEFS):
                q = f"{qual}.{c.name}" if qual else c.name
            elif isinstance(c, ast.Lambda):
                q = qual or "<lambda>"
            top = c if stmt is None and isinstance(c, ast.stmt) else stmt
            if isinstance(c, ast.Subscript) and isinstance(c.ctx, (ast.Store, ast.Del)) \
                    and _is_namespace(c.value):
                out.append((_const_str(c.slice), qual, c))
                own(c.value)
            elif isinstance(c, ast.Call):
                f = c.func
                if isinstance(f, ast.Attribute) and f.attr in _NS_MUTATORS and _is_namespace(f.value):
                    one = f.attr in ("setdefault", "pop", "__setitem__", "__delitem__")
                    out.append((_const_str(c.args[0]) if one and c.args else "*", qual, c))
                    own(f.value)
                elif isinstance(f, ast.Name) and f.id in ("setattr", "delattr") \
                        and len(c.args) >= 2 and _is_namespace(c.args[0]):
                    out.append((_const_str(c.args[1]), qual, c))
                    own(c.args[0])
                elif isinstance(f, ast.Name) and f.id in ("globals", "dir", "vars", "locals") \
                        and not c.args and id(c) not in owned:
                    out.append((None, qual, top if top is not None else c))
            visit(c, q, top)
    visit(tree, "", None)
    return out


def _loads(nodes) -> set:
    """Every name read in ``nodes``; an over-approximation of the module
    lookups (a local name read here resolves the same way on both sides)."""
    out = set()
    for node in nodes:
        if node is None:
            continue
        for n in ast.walk(node):
            if isinstance(n, ast.Name) and isinstance(n.ctx, ast.Load):
                out.add(n.id)
    return out


def _module_scope_exprs(node) -> list:
    """The parts of a def or class evaluated in the module's scope."""
    exprs = list(node.decorator_list)
    if isinstance(node, ast.ClassDef):
        exprs += node.bases + [k.value for k in node.keywords]
        return exprs
    a = node.args
    exprs += a.defaults + [d for d in a.kw_defaults if d is not None]
    for arg in a.posonlyargs + a.args + a.kwonlyargs + [a.vararg, a.kwarg]:
        if arg is not None and arg.annotation is not None:
            exprs.append(arg.annotation)
    if node.returns is not None:
        exprs.append(node.returns)
    return exprs


def _table_globals(tab) -> set:
    out = set()
    stack = [tab]
    while stack:
        t = stack.pop()
        for s in t.get_symbols():
            if s.is_global() and (s.is_referenced() or s.is_assigned()):
                out.add(s.get_name())
        stack.extend(t.get_children())
    return out


def _annotations(node) -> list:
    """Every annotation inside ``node``. Under ``from __future__ import
    annotations`` the symbol table does not list their names, yet
    ``dataclass`` (``ClassVar``, ``InitVar``) and ``get_type_hints`` resolve
    them in the defining module."""
    out = []
    for n in ast.walk(node):
        if isinstance(n, ast.AnnAssign):
            out.append(n.annotation)
        elif isinstance(n, ast.arg) and n.annotation is not None:
            out.append(n.annotation)
        elif isinstance(n, _FUNCS) and n.returns is not None:
            out.append(n.returns)
    return out


def _def_free(mod: _Module, node, parent_table) -> set:
    names = _loads(_module_scope_exprs(node)) | _loads(_annotations(node))
    tab = mod.child_table(parent_table, node) if parent_table is not None else None
    names |= _table_globals(tab) if tab is not None else _loads([node])
    return names


# --------------------------------------------------------------------------
# base-vs-tree compare


@dataclass(frozen=True)
class _B:
    """What one name resolves to on one side."""

    kind: str       # site | method | ext | extmod | builtin | modctx | unbound
    module: str
    name: str


def _short(node, limit=90) -> str:
    text = " ".join(ast.unparse(node).split())
    return text if len(text) <= limit else text[: limit - 3] + "..."


def _lcs(a: list, b: list) -> list:
    """Index pairs of a longest common subsequence of ``a`` and ``b``."""
    n, m = len(a), len(b)
    dp = [[0] * (m + 1) for _ in range(n + 1)]
    for i in range(n - 1, -1, -1):
        for j in range(m - 1, -1, -1):
            dp[i][j] = dp[i + 1][j + 1] + 1 if a[i] == b[j] else max(dp[i + 1][j], dp[i][j + 1])
    pairs, i, j = [], 0, 0
    while i < n and j < m:
        if a[i] == b[j]:
            pairs.append((i, j))
            i, j = i + 1, j + 1
        elif dp[i + 1][j] >= dp[i][j + 1]:
            i += 1
        else:
            j += 1
    return pairs


class _Compare:
    def __init__(self, base: dict, tree: dict, old: str, new: list, moved: set):
        self.mods = {"base": base, "tree": tree}
        self.old = old
        self.new = set(new)
        self.moved = moved                          # top-level names
        self.memo: dict = {}
        self.stack: dict = {}
        self.prov: dict = {}
        self.ext: set = set()

    # resolution ---------------------------------------------------------
    def resolve(self, side: str, modname: str, name: str, seen=frozenset()) -> _B:
        mod = self.mods[side].get(modname)
        if mod is None:
            self.ext.add(modname)
            return _B("ext", modname, name)
        idxs = mod.bindings.get(name)
        if not idxs:
            for star in mod.stars:
                smod = self.mods[side].get(star)
                if smod is not None and (star, name) not in seen and name in smod.bindings:
                    return self.resolve(side, star, name, seen | {(modname, name)})
            if mod.stars:
                for star in mod.stars:
                    self.ext.add(star)
                return _B("ext", "*" + ",".join(mod.stars), name)
            if name in _MODULE_CONTEXT:
                return _B("modctx", modname, name)
            if name in _BUILTINS:
                return _B("builtin", "", name)
            return _B("unbound", "", name)
        if len(idxs) == 1:
            stmt = mod.body[idxs[0]]
            if isinstance(stmt, ast.ImportFrom):
                alias = [a for a in stmt.names if (a.asname or a.name) == name][-1]
                target = _absolute(mod.name, mod.is_package, stmt.level, stmt.module)
                if target in self.mods[side] and (target, alias.name) not in seen:
                    return self.resolve(side, target, alias.name, seen | {(modname, name)})
                self.ext.add(target)
                return _B("ext", target, alias.name)
            if isinstance(stmt, ast.Import):
                alias = [a for a in stmt.names
                         if (a.asname or a.name.split(".")[0]) == name][-1]
                self.ext.add(alias.name)
                return _B("extmod", alias.name, "as" if alias.asname else "")
        return _B("site", modname, name)

    def _site_parts(self, side: str, b: _B):
        mod = self.mods[side][b.module]
        if b.kind == "method":
            cls, _, member = b.name.partition(".")
            cnode = mod.body[mod.bindings[cls][0]]
            stmts = [s for s in cnode.body if member in _stmt_binds(s)]
            ctab = mod.child_table(mod.table, cnode)
            free = set()
            for s in stmts:
                free |= _def_free(mod, s, ctab) if isinstance(s, _FUNCS) else _loads([s])
            return mod, stmts, free
        idxs = mod.bindings[b.name]
        stmts = [mod.body[i] for i in idxs]
        if len(stmts) == 1 and isinstance(stmts[0], _DEFS):
            free = _def_free(mod, stmts[0], mod.table)
        else:
            free = _loads(stmts)
        if "__name__" not in mod.bindings:
            free.discard("__name__")
        return mod, stmts, free

    # equivalence --------------------------------------------------------
    def check(self, b: _B, t: _B) -> list:
        """Reasons ``b`` (base) and ``t`` (tree) differ; [] when they are
        the same binding.

        Co-inductive over cycles: a pair already being compared is assumed
        equal. A failure always travels up to this call (``_cmp`` returns
        on the first differing name), so the equal results reached under
        that assumption are kept only when this call comes out equal."""
        self.prov = {}
        reasons = self._eq(b, t)
        if not reasons:
            self.memo.update(dict.fromkeys(self.prov, []))
        self.prov = {}
        return reasons

    def _eq(self, b: _B, t: _B) -> list:
        key = (b, t)
        if key in self.memo:
            return self.memo[key]
        if key in self.stack or key in self.prov:
            return []
        self.stack[key] = True
        try:
            reasons = self._cmp(b, t)
        finally:
            del self.stack[key]
        if reasons:
            self.memo[key] = reasons
        else:
            self.prov[key] = True
        return reasons

    def _cmp(self, b: _B, t: _B):
        if b.kind != t.kind or (b.kind not in ("site", "method") and b != t):
            if b.kind == "modctx" and t.kind == "modctx":
                return [f"reads {b.name} of {t.module}, the base read it of {b.module}"]
            return [f"base: {self._describe(b)}; tree: {self._describe(t)}"]
        if b.kind not in ("site", "method"):
            return []
        top = b.name.partition(".")[0]
        if not (b.module == t.module
                or (top in self.moved and b.module == self.old and t.module in self.new)):
            return [f"{b.name} is bound in {t.module}, the base binds it in {b.module}: "
                    "moved but not listed, or a second definition (a different object)"]
        bm, bs, bfree = self._site_parts("base", b)
        tm, ts, tfree = self._site_parts("tree", t)
        bd = [bm.dump(s) for s in bs]
        td = [tm.dump(s) for s in ts]
        if bd != td:
            if (len(bs) == len(ts) == 1 and isinstance(bs[0], ast.ClassDef)
                    and isinstance(ts[0], ast.ClassDef)):
                return [f"class {b.name} differs in "
                        + ", ".join(_class_member_diff(bm, bs[0], tm, ts[0]))]
            return [f"definition of {b.name} differs"]
        if b.kind == "site" and bm.writers_of(b.name) != tm.writers_of(t.name):
            return [f"{b.name} is rebound at run time by {tm.writers_of(t.name)}, "
                    f"in the base by {bm.writers_of(b.name)}"]
        if bfree != tfree:
            return [f"{b.name} reads other names: base {sorted(bfree - tfree)}, "
                    f"tree {sorted(tfree - bfree)}"]
        for n in sorted(bfree):
            r = self._eq(self.resolve("base", b.module, n), self.resolve("tree", t.module, n))
            if r:
                return [f"{n}: {x}" for x in r[:3]]
        return []

    @staticmethod
    def _describe(x: _B) -> str:
        if x.kind == "ext":
            return f"{x.module}.{x.name} (imported)"
        if x.kind == "extmod":
            return f"module {x.module}"
        if x.kind in ("builtin", "unbound"):
            return f"{x.kind} {x.name}"
        return f"{x.kind} {x.name} in {x.module}"


def _class_member_diff(bm, bnode, tm, tnode) -> list:
    def members(mod, node):
        out: dict = {}
        for i, s in enumerate(node.body):
            names = _stmt_binds(s) or [f"<statement {i}>"]
            for n in names:
                out.setdefault(f"{node.name}.{n}", []).append(mod.dump(s))
        head = copy.copy(node)
        head.body = []
        out[f"{node.name}.<header>"] = [mod.dump(head)]
        return out
    a, b = members(bm, bnode), members(tm, tnode)
    return sorted(k for k in set(a) | set(b) if a.get(k) != b.get(k)) or [bnode.name]


def moved_nodes_identical(base_ref, old_path, new_paths, names, cwd=None, stayed=True):
    """Compare the old module at ``base_ref`` with the working tree.

    ``old_path`` is the carved module, ``new_paths`` the modules the names
    moved to (files that existed at the base take part on both sides);
    ``names`` the moved top-level names. A ``Class.method`` key is compared
    on its own as well as with its class. With ``stayed`` (the default)
    every other top-level name of the old module is compared with itself.

    Returns a report whose ``identical`` is True only when no name differs,
    nothing is missing, duplicated, dropped, rebound or reordered, no
    carve-set module snapshots its namespace at module level, and no
    module outside the carve set that the compared code reads has changed.
    ``import_time_calls`` is listed beside it, not counted.
    """
    root = Path(cwd).resolve() if cwd is not None else repo_root()
    old_rel = _rel(root, old_path)
    new_rels = [_rel(root, p) for p in new_paths]
    rels = list(dict.fromkeys([old_rel] + new_rels))
    base, tree = {}, {}
    for rel in rels:
        src = _git_show(root, base_ref, rel)
        if src is not None:
            base[module_name(rel)] = _Module(rel, src)
        p = root / rel
        if p.exists():
            tree[module_name(rel)] = _Module(rel, p.read_text(encoding="utf-8"))
    old = module_name(old_rel)
    if old not in base:
        raise RuntimeError(f"{old_rel} does not exist at {base_ref}")
    new_names = [module_name(r) for r in new_rels if r != old_rel]
    keys = list(dict.fromkeys(names))
    moved = {k.partition(".")[0] for k in keys}
    cmp = _Compare(base, tree, old, new_names, moved)
    report = {
        "identical": True, "names": {}, "missing": [], "duplicated": [],
        "dropped_names": [], "dropped_imports": [], "rebound": [],
        "statements": {"dropped": [], "added": [], "reordered": [],
                       "relocated": [], "context": []},
        "external_changed": [], "namespace_snapshots": [], "import_time_calls": [],
    }
    old_limit = sys.getrecursionlimit()
    sys.setrecursionlimit(max(old_limit, 100_000))
    try:
        _compare_moved(cmp, report, base, tree, old, new_names, keys, moved)
        if stayed:
            _compare_stayed(cmp, report, base, tree, moved)
        _compare_statements(cmp, report, base, tree, moved)
        if keys:
            _namespace_and_calls(report, base, tree, old, new_names, moved)
    finally:
        sys.setrecursionlimit(old_limit)
    _external_changed(report, root, base_ref, cmp.ext, set(base) | set(tree))
    report["identical"] = not (
        report["missing"] or report["duplicated"] or report["dropped_names"]
        or report["namespace_snapshots"]
        or report["dropped_imports"] or report["rebound"]
        or report["external_changed"]
        or any(report["statements"].values())
        or any(not v["identical"] for v in report["names"].values()))
    return report


def _bound_above(mod, stmt) -> set:
    """Names the top-level statements above ``stmt`` bind in ``mod``."""
    i = next(j for j, s in enumerate(mod.body) if s is stmt)
    return {n for s in mod.body[:i] for n in _stmt_binds(s)}


def _namespace_and_calls(report, base, tree, old, new_names, moved):
    """A module-level namespace snapshot in a carve-set module sees only
    the names bound above it, so where the re-export import sits decides
    what it holds. A snapshot is counted unless the same statement in the
    base old module had the same names of the old module bound above it.
    A moved assignment whose value calls code runs that call when the new
    module is imported, at a point the kit does not order against the old
    module's statements: listed under ``import_time_calls``, not counted --
    read "identical" with it."""
    bold = base[old]
    bold.writers  # fills bold.snapshots
    known = set(bold.bindings)
    at_base = {ast.dump(s): _bound_above(bold, s) & known for s in bold.snapshots}
    for name in [old] + list(new_names):
        mod = tree.get(name)
        if mod is None:
            continue
        mod.writers  # fills mod.snapshots
        for snap in mod.snapshots:
            here = _bound_above(mod, snap) & known
            then = at_base.get(ast.dump(snap))
            if then == here:
                continue
            why = ("not in the base old module" if then is None else
                   f"sees {sorted(here - then)} more, {sorted(then - here)} less than at the base")
            report["namespace_snapshots"].append(f"{mod.rel}:{snap.lineno} {_short(snap)} ({why})")
        if name == old:
            continue
        for s in mod.body:
            if isinstance(s, (ast.Assign, ast.AnnAssign, ast.AugAssign)) \
                    and set(_stmt_binds(s)) & moved \
                    and any(isinstance(n, ast.Call) for n in ast.walk(s)):
                report["import_time_calls"].append(f"{mod.rel}:{s.lineno} {_short(s)}")


def _moved_home(tree: dict, new_names: list, top: str):
    homes = [n for n in new_names if n in tree and any(
        not isinstance(tree[n].body[i], _IMPORTS) for i in tree[n].bindings.get(top, []))]
    return homes


def _compare_moved(cmp, report, base, tree, old, new_names, keys, moved):
    bold = base[old]
    for key in keys:
        top, _, member = key.partition(".")
        if top not in bold.bindings:
            report["missing"].append(f"{key}: not in the base {old}")
            continue
        homes = _moved_home(tree, new_names, top)
        if not homes:
            report["missing"].append(f"{key}: no new module defines {top}")
            continue
        if len(homes) > 1:
            report["duplicated"].append(f"{top}: defined in {', '.join(homes)}")
            continue
        told = tree.get(old)
        if told is not None and any(not isinstance(told.body[i], _IMPORTS)
                                    for i in told.bindings.get(top, [])):
            report["duplicated"].append(
                f"{top}: {old} still binds it beside {homes[0]} (a copy, not a re-export)")
        if told is None or top not in told.bindings:
            if f"{old}.{top} (moved, not re-exported)" not in report["dropped_names"]:
                report["dropped_names"].append(f"{old}.{top} (moved, not re-exported)")
        else:
            for mod in tree.values():
                # an import-time write in a new module runs before the old
                # module's re-export binds, so only the old module's own
                # import-time writes leave the re-export stale
                w = mod.writers_of(top, run_time=mod.name != old)
                if w and f"{top}:" not in " ".join(report["rebound"]):
                    report["rebound"].append(
                        f"{top}: rebound at run time by {mod.name}.{w}; "
                        f"the re-export in {old} goes stale")
        keys_here = [top] + ([key] if member else [])
        for k in keys_here:
            if k in report["names"]:
                continue
            if "." in k:
                cls = bold.body[bold.bindings[top][0]]
                if not isinstance(cls, ast.ClassDef) or not any(
                        k.partition(".")[2] in _stmt_binds(s) for s in cls.body):
                    report["missing"].append(f"{k}: no such member in the base")
                    continue
                b, t = _B("method", old, k), _B("method", homes[0], k)
                tcls = tree[homes[0]].body[tree[homes[0]].bindings[top][0]]
                if not isinstance(tcls, ast.ClassDef) or not any(
                        k.partition(".")[2] in _stmt_binds(s) for s in tcls.body):
                    report["missing"].append(f"{k}: no such member in {homes[0]}")
                    continue
            else:
                b, t = cmp.resolve("base", old, top), _B("site", homes[0], top)
            reasons = cmp.check(b, t)
            report["names"][k] = {"identical": not reasons, "where": f"moved to {homes[0]}",
                                  "reasons": reasons}


def _compare_stayed(cmp, report, base, tree, moved):
    for modname, bmod in base.items():
        tmod = tree.get(modname)
        for name in bmod.bindings:
            if modname == cmp.old and name in moved:
                continue
            key = name if modname == cmp.old else f"{modname}:{name}"
            if tmod is None or name not in tmod.bindings:
                report["dropped_names"].append(f"{modname}.{name}")
                continue
            reasons = cmp.check(cmp.resolve("base", modname, name),
                                cmp.resolve("tree", modname, name))
            report["names"][key] = {"identical": not reasons, "where": "stayed",
                                    "reasons": reasons}
        if tmod is not None:
            have = {item for s in tmod.body for item in _import_items(tmod, s)}
            for s in bmod.body:
                lost = [i for i in _import_items(bmod, s) if i not in have]
                if lost:
                    report["dropped_imports"].append(
                        f"{bmod.rel}:{s.lineno} {_short(s)} -- lost {lost}")


def _import_items(mod, s) -> list:
    """What one top-level import loads and binds, absolute: two spellings
    of the same import (merged, split, reordered) are the same items."""
    if isinstance(s, ast.Import):
        return [("import", a.name, a.asname) for a in s.names]
    if isinstance(s, ast.ImportFrom):
        base = _absolute(mod.name, mod.is_package, s.level, s.module)
        return [("from", base, a.name, a.asname) for a in s.names]
    return []


def _compare_statements(cmp, report, base, tree, moved):
    st = report["statements"]
    expected: dict = {}
    for modname, bmod in base.items():
        for i, s in enumerate(bmod.body):
            if not bmod.is_effect(i):
                continue
            binds = set(_stmt_binds(s))
            dest = modname
            if binds and binds <= moved:
                homes = {h for n in binds for h in _moved_home(tree, sorted(cmp.new), n)}
                if len(homes) == 1:
                    dest = homes.pop()
            expected.setdefault(dest, []).append((bmod, s, bmod.dump(s)))
    actual = {m: [(t, s, t.dump(s)) for i, s in enumerate(t.body) if t.is_effect(i)]
              for m, t in tree.items()}
    for modname in sorted(set(expected) | set(actual)):
        exp, act = expected.get(modname, []), actual.get(modname, [])
        pairs = _lcs([d for _, _, d in exp], [d for _, _, d in act])
        me, ma = {i for i, _ in pairs}, {j for _, j in pairs}
        for i, j in pairs:
            bmod, bs, _ = exp[i]
            tmod, ts, _ = act[j]
            for n in sorted(_loads([bs]) - {"__name__"}):
                r = cmp.check(cmp.resolve("base", bmod.name, n), cmp.resolve("tree", tmod.name, n))
                if r:
                    st["context"].append(f"{bmod.rel}:{bs.lineno} {_short(bs)} -- {n}: {r[0]}")
                    break
        act_unmatched = {act[j][2] for j in range(len(act)) if j not in ma}
        other = {d for m, rows in actual.items() if m != modname for _, _, d in rows}
        for i, (bmod, bs, d) in enumerate(exp):
            if i in me:
                continue
            where = f"{bmod.rel}:{bs.lineno} {_short(bs)}"
            if d in act_unmatched:
                st["reordered"].append(where)
            elif d in other:
                st["relocated"].append(where)
            else:
                st["dropped"].append(where)
        exp_d = {d for _, _, d in exp}
        for j, (tmod, ts, d) in enumerate(act):
            if j not in ma and d not in exp_d:
                st["added"].append(f"{tmod.rel}:{ts.lineno} {_short(ts)}")


def _external_changed(report, root, base_ref, ext: set, carve: set):
    files = []
    for name in sorted(m for m in ext if m and m not in carve and not m.startswith("*")):
        parts = name.split(".")
        for i in range(len(parts), 0, -1):
            stem = "/".join(parts[:i])
            hit = [p for p in (f"{stem}.py", f"{stem}/__init__.py") if (root / p).exists()]
            if hit:
                files.append(hit[0])
                break
    files = sorted(set(files))
    for i in range(0, len(files), 200):
        out = subprocess.run(["git", "diff", "--name-only", base_ref, "--", *files[i:i + 200]],
                             cwd=str(root), capture_output=True, text=True, timeout=120)
        if out.returncode != 0:
            report["external_changed"].append(f"git diff failed: {out.stderr.strip()[:200]}")
            return
        report["external_changed"] += [ln for ln in out.stdout.splitlines() if ln]


# --------------------------------------------------------------------------
# patch audit


@dataclass
class PatchSite:
    """One patch the audit found, where it is, and whether it bites."""

    kind: str          # setattr | delattr | setitem | patch | patch.object | ...
    file: str
    line: int
    module: str        # the tracked module the patch reaches ("?" when unresolved)
    name: str          # the top-level name of that module the patch touches
    path: str          # "" for the module's own binding; else the attribute path
    via: str           # the alias or spelling the target was written with
    computed: bool
    applies: object    # True | False | None (undecided)
    note: str = ""


@dataclass
class _Ctx:
    old: str
    new: list
    tracked: list
    moved: set
    reexported: set
    moved_reads: set
    tree_bind: dict = field(default_factory=dict)   # module -> {name: [kinds]}
    stayed_readers: dict = field(default_factory=dict)  # re-exported name -> old defs reading it


def _tracked_prefix(dotted: str, tracked: list):
    for m in sorted(tracked, key=len, reverse=True):
        if dotted == m:
            return m, []
        if dotted.startswith(m + "."):
            return m, dotted[len(m) + 1:].split(".")
    return None


class _FileAudit:
    def __init__(self, rel: str, tree, ctx: _Ctx):
        self.rel, self.tree, self.ctx = rel, tree, ctx
        self.mod = module_name(rel)
        self.is_pkg = rel.endswith("__init__.py")
        self.aliases: dict = {}
        self.parents = None
        self.consts: dict = {}
        self.sites: list = []

    def collect_aliases(self):
        al = self.aliases
        for n in ast.walk(self.tree):
            if isinstance(n, ast.Import):
                for a in n.names:
                    if a.asname:
                        al.setdefault(a.asname, set()).add(a.name)
                    else:
                        first = a.name.split(".")[0]
                        al.setdefault(first, set()).add(first)
            elif isinstance(n, ast.ImportFrom):
                base = _absolute(self.mod, self.is_pkg, n.level, n.module)
                for a in n.names:
                    if a.name != "*":
                        al.setdefault(a.asname or a.name, set()).add(
                            f"{base}.{a.name}" if base else a.name)
        assigns = [n for n in ast.walk(self.tree) if isinstance(n, ast.Assign)]
        fixtures = [n for n in ast.walk(self.tree) if isinstance(n, _FUNCS)
                    and any("fixture" in ast.unparse(d) for d in n.decorator_list)]
        for _ in range(3):
            for n in assigns:
                vals = self.expand(n.value)
                for t in n.targets:
                    if isinstance(t, ast.Name) and vals:
                        al.setdefault(t.id, set()).update(vals)
            for f in fixtures:
                for r in ast.walk(f):
                    if isinstance(r, (ast.Return, ast.Yield)) and r.value is not None:
                        vals = self.expand(r.value)
                        if vals:
                            al.setdefault(f.name, set()).update(vals)
        for n in self.tree.body:
            if isinstance(n, ast.Assign) and len(n.targets) == 1 and isinstance(n.targets[0], ast.Name):
                self.consts[n.targets[0].id] = n.value

    def expand(self, e) -> set:
        if isinstance(e, ast.Name):
            return set(self.aliases.get(e.id, ()))
        if isinstance(e, ast.Attribute):
            return {f"{d}.{e.attr}" for d in self.expand(e.value)}
        if isinstance(e, ast.Call) and e.args:
            a0 = e.args[0]
            fn = self.expand(e.func)
            if "importlib.import_module" in fn and isinstance(a0, ast.Constant) \
                    and isinstance(a0.value, str) and not a0.value.startswith("."):
                return {a0.value}
            if isinstance(e.func, ast.Name) and e.func.id == "vars" and len(e.args) == 1:
                return {f"{d}.__dict__" for d in self.expand(a0)}
        if isinstance(e, ast.Subscript) and "sys.modules" in self.expand(e.value):
            s = e.slice
            if isinstance(s, ast.Constant) and isinstance(s.value, str):
                return {s.value}
        return set()

    def via(self, e) -> str:
        n = e
        while isinstance(n, ast.Attribute):
            n = n.value
        return n.id if isinstance(n, ast.Name) else ast.unparse(e)[:40]

    # literal names behind a computed attribute ---------------------------
    def _parent_map(self):
        if self.parents is None:
            self.parents = {}
            for p in ast.walk(self.tree):
                for c in ast.iter_child_nodes(p):
                    self.parents[c] = p
        return self.parents

    def _strs(self, e, depth=0):
        if depth > 4 or e is None:
            return None
        if isinstance(e, ast.Constant) and isinstance(e.value, str):
            return [e.value]
        if isinstance(e, (ast.List, ast.Tuple, ast.Set)):
            out = []
            for x in e.elts:
                v = self._strs(x, depth + 1)
                if v is None:
                    return None
                out += v
            return out
        if isinstance(e, ast.Dict):
            return self._strs(ast.List(elts=[k for k in e.keys if k is not None]), depth + 1)
        if isinstance(e, ast.Name) and e.id in self.consts:
            return self._strs(self.consts[e.id], depth + 1)
        if isinstance(e, ast.Call) and isinstance(e.func, ast.Name) and e.func.id in (
                "sorted", "list", "tuple", "set", "frozenset") and len(e.args) == 1:
            return self._strs(e.args[0], depth + 1)
        return None

    @staticmethod
    def _rows(e):
        if isinstance(e, (ast.List, ast.Tuple, ast.Set)):
            return list(e.elts)
        return None

    def _column(self, rows, k, width):
        out = []
        for r in rows:
            if isinstance(r, ast.Call) and r.args and "param" in ast.unparse(r.func):
                r = ast.Tuple(elts=list(r.args)) if width > 1 else r.args[0]
            if width > 1:
                if not isinstance(r, (ast.Tuple, ast.List)) or len(r.elts) != width:
                    return None
                r = r.elts[k]
            v = self._strs(r)
            if v is None or len(v) != 1:
                return None
            out += v
        return out

    def literal_names(self, e, at):
        v = self._strs(e)
        if v is not None and not isinstance(e, ast.Name):
            return v
        if not isinstance(e, ast.Name):
            return None
        name = e.id
        parents = self._parent_map()
        node = at
        while node in parents:
            node = parents[node]
            targets = []
            if isinstance(node, (ast.For, ast.AsyncFor)):
                targets = [(node.target, node.iter)]
            elif isinstance(node, (ast.ListComp, ast.SetComp, ast.GeneratorExp, ast.DictComp)):
                targets = [(g.target, g.iter) for g in node.generators]
            for tgt, it in targets:
                if isinstance(tgt, ast.Name) and tgt.id == name:
                    return self._strs(it)
                if isinstance(tgt, ast.Tuple):
                    ids = [x.id if isinstance(x, ast.Name) else None for x in tgt.elts]
                    if name in ids:
                        rows = self._rows(it if not isinstance(it, ast.Name)
                                          else self.consts.get(it.id))
                        return None if rows is None else self._column(
                            rows, ids.index(name), len(ids))
            if isinstance(node, _FUNCS):
                for d in node.decorator_list:
                    if isinstance(d, ast.Call) and len(d.args) >= 2 and \
                            ast.unparse(d.func).endswith("parametrize"):
                        spec = self._strs(d.args[0])
                        if spec and len(spec) == 1:
                            argn = [x.strip() for x in spec[0].split(",")]
                            if name in argn:
                                rows = self._rows(d.args[1])
                                if rows is None:
                                    return None
                                return self._column(rows, argn.index(name), len(argn))
                for s in ast.walk(node):
                    if isinstance(s, ast.Assign) and any(
                            isinstance(t, ast.Name) and t.id == name for t in s.targets):
                        return self._strs(s.value)
        if name in self.consts:
            return self._strs(self.consts[name])
        return None

    def row_targets(self, kind, node, target, name_arg) -> bool:
        """``for owner, name in ((mod_a, "x"), (mod_b, "y")): setattr(owner,
        name, ...)``: target and name read row by row from the loop's
        literal rows. True when the call was handled that way."""
        if not isinstance(target, ast.Name) or self.expand(target):
            return False
        parents = self._parent_map()
        loop = node
        while loop in parents:
            loop = parents[loop]
            if isinstance(loop, (ast.For, ast.AsyncFor)) and isinstance(loop.target, ast.Tuple):
                ids = [x.id if isinstance(x, ast.Name) else None for x in loop.target.elts]
                if target.id in ids:
                    break
        else:
            return False
        it = loop.iter
        rows = self._rows(self.consts.get(it.id) if isinstance(it, ast.Name) else it)
        if rows is None or not all(isinstance(r, (ast.Tuple, ast.List))
                                   and len(r.elts) == len(ids) for r in rows):
            return False
        for r in rows:
            row = dict(zip(ids, r.elts))
            nexpr = row.get(name_arg.id, name_arg) if isinstance(name_arg, ast.Name) else name_arg
            names = self._strs(nexpr)
            texpr = row[target.id]
            self.add(kind, node, self.expand(texpr), names, self.via(texpr), True)
        return True

    # sites -----------------------------------------------------------------
    def add(self, kind, node, dotted_set, names, via, computed, keys=False):
        """One site per (tracked target, name). ``dotted_set``: dotted
        paths of the patched object; ``names``: attribute names on it, or
        None when they could not be read."""
        hit = False
        for dotted in sorted(dotted_set):
            loc = _tracked_prefix(dotted, self.ctx.tracked)
            if loc is None:
                continue
            hit = True
            module, rest = loc
            if rest and rest[-1] == "__dict__":
                rest = rest[:-1]
            if names is None:
                self.sites.append(PatchSite(kind, self.rel, node.lineno, module,
                                            "?" if not rest else rest[0],
                                            ".".join(rest[1:]), via, True, None,
                                            "computed attribute name not resolved"))
                continue
            for nm in names:
                top, path = (nm, "") if not rest else (rest[0], ".".join(rest[1:] + [nm]))
                applies, note = _applies(self.ctx, module, top, path)
                self.sites.append(PatchSite(kind, self.rel, node.lineno, module, top, path,
                                            via, computed, applies, note))
        if not hit and names and not dotted_set:
            for nm in names:
                if nm in self.ctx.moved:
                    self.sites.append(PatchSite(
                        kind, self.rel, node.lineno, "?", nm, "", via, computed, None,
                        "target not resolved to a module; the attribute is a moved name"))

    def string_target(self, kind, node, text, computed=False):
        obj, _, attr = text.rpartition(".")
        if obj:
            self.add(kind, node, {obj}, [attr], "string", computed)

    def name_arg(self, node, arg):
        names = self.literal_names(arg, node)
        return names, not (isinstance(arg, ast.Constant) and isinstance(arg.value, str))

    def run(self):
        self.collect_aliases()
        for node in ast.walk(self.tree):
            if isinstance(node, ast.Call):
                self.call(node)
            elif isinstance(node, (ast.Assign, ast.AugAssign, ast.AnnAssign, ast.Delete)):
                targets = node.targets if isinstance(node, (ast.Assign, ast.Delete)) else [node.target]
                kind = "del" if isinstance(node, ast.Delete) else "assign"
                for t in targets:
                    if isinstance(t, ast.Attribute):
                        self.add(kind, node, self.expand(t.value), [t.attr], self.via(t), False)
        return self.sites

    _KW_ORDER = {"setattr": ("target", "name", "value"), "delattr": ("target", "name"),
                 "setitem": ("dic", "name", "value"), "delitem": ("dic", "name"),
                 "patch": ("target",), "object": ("target", "attribute"),
                 "dict": ("in_dict", "values"), "multiple": ("target",)}

    def _is_mock_patch(self, e) -> bool:
        """``patch``, ``mock.patch`` or any alias of ``unittest.mock.patch``."""
        if isinstance(e, ast.Attribute) and e.attr == "patch" or \
                isinstance(e, ast.Name) and e.id == "patch":
            return True
        return any(d == "mock.patch" or d.endswith(".mock.patch") for d in self.expand(e))

    def call(self, node):
        f = node.func
        fname = f.attr if isinstance(f, ast.Attribute) else (f.id if isinstance(f, ast.Name) else "")
        if fname not in self._KW_ORDER and self._is_mock_patch(f):
            fname = "patch"
        kw = {k.arg: k.value for k in node.keywords if k.arg}
        args = list(node.args)
        for i, key in enumerate(self._KW_ORDER.get(fname, ())):
            if i < len(args):
                continue
            if key not in kw:
                break
            args.append(kw[key])
        a0 = args[0] if args else None
        a0s = a0.value if isinstance(a0, ast.Constant) and isinstance(a0.value, str) else None
        if fname in ("setattr", "delattr"):
            if a0s is not None and isinstance(f, ast.Attribute) and (
                    fname == "delattr" and len(args) == 1
                    or fname == "setattr" and (len(args) == 2 or len(args) == 1 and "value" in kw)):
                self.string_target(fname, node, a0s)
            elif len(args) >= 2 and not self.row_targets(fname, node, a0, args[1]):
                names, computed = self.name_arg(node, args[1])
                self.add(fname, node, self.expand(a0), names, self.via(a0), computed)
            return
        if fname in ("setitem", "delitem") and isinstance(f, ast.Attribute) and len(args) >= 2:
            names, computed = self.name_arg(node, args[1])
            self.add(fname, node, self.expand(a0), names, self.via(a0), computed)
            return
        if fname == "patch" and a0s is not None:
            self.string_target("patch", node, a0s)
            return
        if isinstance(f, ast.Attribute) and fname in ("object", "dict", "multiple"):
            owner = f.value
            oname = owner.attr if isinstance(owner, ast.Attribute) else (
                owner.id if isinstance(owner, ast.Name) else "")
            if a0 is None or oname != "patch" and not self._is_mock_patch(owner):
                return
            kind = f"patch.{fname}"
            target = {a0s} if a0s is not None else self.expand(a0)
            via = "string" if a0s is not None else self.via(a0)
            if fname == "object" and len(args) >= 2:
                if self.row_targets(kind, node, a0, args[1]):
                    return
                names, computed = self.name_arg(node, args[1])
                self.add(kind, node, target, names, via, computed)
            elif fname == "multiple":
                spread = any(k.arg is None for k in node.keywords)
                self.add(kind, node, target,
                         None if spread else [k.arg for k in node.keywords
                                              if k.arg and k.arg not in _MULTIPLE_OPTIONS],
                         via, spread)
            elif fname == "dict":
                ns = {d[: -len(".__dict__")] for d in target if d.endswith(".__dict__")}
                if ns:
                    keys = [] if len(args) < 2 else (
                        self._strs(args[1]) if isinstance(args[1], ast.Dict) else None)
                    # a ``**`` spread names unknown keys; ``clear`` empties
                    # the whole namespace for the patch's lifetime
                    clear = args[2] if len(args) >= 3 else kw.get("clear")
                    if any(k.arg is None for k in node.keywords) or clear is not None and not (
                            isinstance(clear, ast.Constant) and not clear.value):
                        keys = None
                    if keys is not None:
                        keys = keys + [k.arg for k in node.keywords
                                       if k.arg and k.arg not in ("in_dict", "values", "clear")]
                    self.add(kind, node, ns, keys, via, keys is None)
                obj = {d for d in target if not d.endswith(".__dict__")}
                if obj:
                    # the dict object itself is changed in place: "[]" is
                    # its item path, so the patch is judged as an in-place one
                    self.add(kind, node, obj, ["[]"], via, False)


#: ``patch.multiple`` keywords that are options, not patched names.
_MULTIPLE_OPTIONS = frozenset({"target", "spec", "create", "spec_set", "autospec",
                               "new_callable"})


def _applies(ctx: _Ctx, module: str, top: str, path: str):
    binds = ctx.tree_bind.get(module, {})
    if path:
        homes = [m for m, b in ctx.tree_bind.items() if "def" in b.get(top, ())]
        if top not in binds:
            return False, f"{module} has no {top}: the patch raises"
        if len(homes) > 1:
            return False, f"{top} is defined in {', '.join(homes)}: copies, not one object"
        return True, "in place on the one object"
    if module == ctx.old:
        if top in ctx.moved or top in ctx.reexported:
            return False, f"{module}.{top} is a re-export: moved code reads it in its new module"
        if top not in binds:
            return False, f"{module} has no {top}: the patch raises"
        if top in ctx.moved_reads:
            return False, f"moved code reads {top} in its new module, not in {module}"
        return True, "unaffected: stays in the old module, moved code does not read it"
    if top in binds:
        readers = ctx.stayed_readers.get(top)
        if readers:
            return False, (f"{ctx.old} reads {top} through its re-export (in "
                           f"{', '.join(readers)}): the patch misses it")
        return True, f"moved code reads {top} in {module}"
    return False, f"{module} has no {top}"


def _git_py_files(root: Path) -> list:
    return _git_files(root, "*.py")


def _git_files(root: Path, *patterns) -> list:
    """Tracked and untracked-but-not-ignored files matching ``patterns``."""
    out = subprocess.run(
        ["git", "ls-files", "-z", "--cached", "--others", "--exclude-standard", "--", *patterns],
        cwd=str(root), capture_output=True, timeout=120)
    if out.returncode != 0:
        raise RuntimeError(f"git ls-files failed: {out.stderr.decode(errors='replace')}")
    return sorted({p for p in out.stdout.decode("utf-8", "replace").split("\0") if p})


def _module_file(root: Path, name: str):
    stem = name.replace(".", "/")
    for p in (f"{stem}.py", f"{stem}/__init__.py"):
        if (root / p).exists():
            return p
    return None


def patch_audit(repo, old_module, new_modules, names, *, max_bytes=MAX_BYTES):
    """Every patch in the tree that reaches ``old_module`` or a new module.

    Returns ``{"sites", "by_alias", "not_biting", "undecided", "unpatched",
    "unreadable", "walked", "parsed"}``. ``not_biting`` holds the sites whose
    ``applies`` is False; ``undecided`` those the audit could not decide
    (computed names it could not read, targets it could not resolve);
    ``unpatched`` the moved names no site touches; ``unreadable`` every file
    the audit could not parse, with the reason -- none is skipped silently.
    """
    root = Path(repo).resolve()
    if isinstance(new_modules, str):
        new_modules = [new_modules]
    tracked = [old_module] + list(new_modules)
    moved = {n.partition(".")[0] for n in names}
    tree_bind: dict = {}
    reexported, moved_reads, stayed_readers = set(), set(), {}
    for m in tracked:
        rel = _module_file(root, m)
        if rel is None:
            continue
        mod = _Module(rel, (root / rel).read_text(encoding="utf-8"))
        tree_bind[m] = {n: {"import" if isinstance(mod.body[i], _IMPORTS) else "def"
                            for i in idx} for n, idx in mod.bindings.items()}
        if m == old_module:
            for n, idx in mod.bindings.items():
                for i in idx:
                    s = mod.body[i]
                    if isinstance(s, ast.ImportFrom) and _absolute(
                            mod.name, mod.is_package, s.level, s.module) in new_modules:
                        reexported.add(n)
            # defs that stayed read a re-export at call time through the old
            # module's binding, which a patch on the new home does not touch
            for s in mod.body:
                if isinstance(s, _DEFS) and s.name not in moved:
                    for n in _def_free(mod, s, mod.table) & reexported:
                        stayed_readers.setdefault(n, set()).add(s.name)
        else:
            for n in moved:
                idx = mod.bindings.get(n, [])
                if len(idx) == 1 and isinstance(mod.body[idx[0]], _DEFS):
                    moved_reads |= _def_free(mod, mod.body[idx[0]], mod.table)
                elif idx:
                    moved_reads |= _loads([mod.body[i] for i in idx])
    ctx = _Ctx(old_module, list(new_modules), tracked, moved, reexported,
               moved_reads, tree_bind,
               {n: sorted(v) for n, v in stayed_readers.items()})
    needles = [m.rpartition(".")[2] for m in tracked] + sorted(moved)
    sites, unreadable = [], []
    files = _git_py_files(root)
    parsed = 0
    for rel in files:
        path = root / rel
        try:
            size = path.stat().st_size
            if size > max_bytes:
                unreadable.append({"file": rel, "reason": f"{size} bytes, over {max_bytes}"})
                continue
            text = path.read_bytes().decode("utf-8")
        except (OSError, UnicodeDecodeError) as exc:
            unreadable.append({"file": rel, "reason": f"{type(exc).__name__}: {exc}"})
            continue
        if not any(n in text for n in needles):
            continue
        try:
            tree = ast.parse(text, filename=rel)
        except (SyntaxError, ValueError) as exc:
            unreadable.append({"file": rel, "reason": f"{type(exc).__name__}: {exc}"})
            continue
        parsed += 1
        sites += _FileAudit(rel, tree, ctx).run()
    by_alias: dict = {}
    for s in sites:
        by_alias[s.via] = by_alias.get(s.via, 0) + 1
    touched = {s.name for s in sites}
    return {
        "sites": sites,
        "by_alias": dict(sorted(by_alias.items(), key=lambda kv: -kv[1])),
        "not_biting": [s for s in sites if s.applies is False],
        "undecided": [s for s in sites if s.applies is None],
        "unpatched": sorted(n for n in moved if n not in touched),
        "unreadable": unreadable,
        "walked": len(files),
        "parsed": parsed,
    }


# --------------------------------------------------------------------------
# module identity


@dataclass
class IdentityRead:
    """One place that reads the module identity a carve changes."""

    kind: str   # dunder_module | dunder_qualname | registry_key | pickle |
                # getmodule | dotted_string | module_string | path_string
    file: str
    line: int
    text: str        # the source line
    mentions: bool   # the statement names the old module or a moved name


#: Text files read for string references to the old module: packaging
#: (``pyproject.toml`` entry points, ``setup.cfg``), registries and configs.
#: Documentation (``.md``, ``.rst``) does not change behaviour and is not read.
IDENTITY_TEXT_FILES = ("*.toml", "*.cfg", "*.ini", "*.yaml", "*.yml", "*.json",
                       "*.txt", "*.conf", "MANIFEST.in")

#: Modules that serialise an object by its ``__module__`` and ``__qualname__``.
_PICKLERS = frozenset({"pickle", "_pickle", "cPickle", "copyreg", "dill", "cloudpickle",
                       "shelve", "joblib"})
#: ``inspect`` calls whose answer is the defining module or its file.
_GETMODULE = frozenset({"getmodule", "getfile", "getsourcefile", "getabsfile",
                        "getmodulename"})


def _identity_strings(old_module: str, names) -> list:
    """(kind, compiled pattern) for string references to ``old_module``."""
    dotted = re.escape(old_module)
    tail = "(?:" + "|".join(re.escape(n) for n in sorted(names)) + ")" if names else r"[A-Za-z_]\w*"
    path = re.escape(old_module.replace(".", "/"))
    return [
        ("dotted_string", re.compile(rf"(?<![\w.]){dotted}[.:]{tail}(?!\w)")),
        ("module_string", re.compile(rf"(?<![\w.]){dotted}(?![\w.:])")),
        ("path_string", re.compile(rf"(?<![\w/]){path}(?:\.py|/__init__\.py)(?!\w)")),
    ]


def _identity_in_python(rel: str, tree, lines, patterns, old_module, moved) -> list:
    rows = []
    aliases: dict = {}      # local name -> dotted module or module.attr
    for n in ast.walk(tree):
        if isinstance(n, ast.Import):
            for a in n.names:
                aliases[a.asname or a.name.split(".")[0]] = a.name if a.asname else a.name.split(".")[0]
        elif isinstance(n, ast.ImportFrom) and n.module and not n.level:
            for a in n.names:
                aliases[a.asname or a.name] = f"{n.module}.{a.name}"

    def dotted(e) -> str:
        if isinstance(e, ast.Name):
            return aliases.get(e.id, e.id)
        if isinstance(e, ast.Attribute):
            head = dotted(e.value)
            return f"{head}.{e.attr}" if head else ""
        return ""

    watch = set(moved) | {old_module.rpartition(".")[2]} | {
        a for a, d in aliases.items() if d == old_module or d.startswith(old_module + ".")}

    def add(kind, node, idents):
        text = " ".join(lines[node.lineno - 1].split())[:90] if node.lineno <= len(lines) else ""
        rows.append(IdentityRead(kind, rel, node.lineno, text, bool(idents & watch)))

    def dunder(n):
        if isinstance(n, ast.Attribute) and isinstance(n.ctx, ast.Load) \
                and n.attr in ("__module__", "__qualname__"):
            return n.attr
        if isinstance(n, ast.Call) and isinstance(n.func, ast.Name) and n.func.id in (
                "getattr", "hasattr") and len(n.args) >= 2 and isinstance(n.args[1], ast.Constant) \
                and n.args[1].value in ("__module__", "__qualname__"):
            return n.args[1].value
        return None

    def visit(stmt):
        """Rows of one innermost statement (nested statements are visited
        on their own, so a def's body does not repeat at the def line)."""
        found = set()
        nodes = []
        stack = [c for c in ast.iter_child_nodes(stmt) if not isinstance(c, ast.stmt)]
        while stack:
            n = stack.pop()
            nodes.append(n)
            stack.extend(c for c in ast.iter_child_nodes(n) if not isinstance(c, ast.stmt))
        idents = {n.id for n in nodes if isinstance(n, ast.Name)} | {
            n.attr for n in nodes if isinstance(n, ast.Attribute)}
        if isinstance(stmt, _DEFS):
            idents.add(stmt.name)
        if isinstance(stmt, _FUNCS) and stmt.name in ("__reduce__", "__reduce_ex__"):
            add("pickle", stmt, idents)
            found.add("pickle")
        reads = {d for d in map(dunder, nodes) if d}
        names = any(isinstance(n, ast.Attribute) and n.attr in ("__name__", "__qualname__")
                    for n in nodes)
        if "__module__" in reads and names:
            add("registry_key", stmt, idents)
        else:
            for d in sorted(reads):
                add(f"dunder_{d[2:-2]}", stmt, idents)
        # a bare string statement (a docstring) changes nothing
        doc = stmt.value if isinstance(stmt, ast.Expr) else None
        for n in nodes:
            if isinstance(n, ast.Call):
                d = dotted(n.func)
                head, _, attr = d.rpartition(".")
                if "pickle" not in found and (head.split(".")[0] in _PICKLERS):
                    add("pickle", n, idents)
                    found.add("pickle")
                elif head == "inspect" and attr in _GETMODULE:
                    add("getmodule", n, idents)
            elif isinstance(n, ast.Constant) and isinstance(n.value, str) and n is not doc:
                for kind, pat in patterns:
                    if pat.search(n.value):
                        add(kind, n, idents | {old_module.rpartition(".")[2]})
                        break

    for n in ast.walk(tree):
        if isinstance(n, ast.stmt):
            visit(n)
    return rows


def module_identity_readers(repo, old_module=CARVE_SOURCE_MODULE, names=(), *,
                            max_bytes=MAX_BYTES):
    """Every place in the tree that reads the module identity a carve changes.

    A moved def answers ``__module__`` and ``__qualname__`` with its new
    module: ``repr``, pickles, ``inspect.getmodule``, registries keyed by
    ``f"{fn.__module__}.{fn.__name__}"`` and string references to
    ``old_module.<name>`` or to its file see the move. That is inherent; the
    carve PR names each row it found in its notes. In Python files: reads of
    ``__module__``/``__qualname__`` (``registry_key`` when the statement
    also reads a ``__name__``), pickling (``pickle``, ``copyreg``, ``dill``,
    ``__reduce__``), ``inspect.getmodule`` and its kin, and string constants
    naming the old module; in the text files of ``IDENTITY_TEXT_FILES``:
    the same strings. ``names`` narrows ``dotted_string`` to the moved
    names; the other kinds are generic, since a registry need not name the
    module whose functions it keys. ``mentioning`` holds the rows whose
    statement names the old module (or an alias of it) or a moved name:
    read those first, the rest for registries. A logger built from ``__name__`` is
    compared by ``moved_nodes_identical`` already.
    """
    root = Path(repo).resolve()
    moved = {n.partition(".")[0] for n in names}
    patterns = _identity_strings(old_module, moved)
    needles = ("__module__", "__qualname__", "__reduce", "inspect", old_module,
               old_module.replace(".", "/")) + tuple(_PICKLERS)
    rows, unreadable, parsed = [], [], 0
    py = _git_py_files(root)
    text_files = _git_files(root, *IDENTITY_TEXT_FILES)
    for rel in py + text_files:
        path = root / rel
        try:
            size = path.stat().st_size
            if size > max_bytes:
                unreadable.append({"file": rel, "reason": f"{size} bytes, over {max_bytes}"})
                continue
            text = path.read_bytes().decode("utf-8")
        except (OSError, UnicodeDecodeError) as exc:
            unreadable.append({"file": rel, "reason": f"{type(exc).__name__}: {exc}"})
            continue
        if not any(n in text for n in needles):
            continue
        if not rel.endswith(".py"):
            for i, line in enumerate(text.splitlines(), 1):
                for kind, pat in patterns:
                    if pat.search(line):
                        rows.append(IdentityRead(kind, rel, i, " ".join(line.split())[:90], True))
                        break
            continue
        try:
            tree = ast.parse(text, filename=rel)
        except (SyntaxError, ValueError) as exc:
            unreadable.append({"file": rel, "reason": f"{type(exc).__name__}: {exc}"})
            continue
        parsed += 1
        rows += _identity_in_python(rel, tree, text.splitlines(), patterns, old_module, moved)
    rows.sort(key=lambda r: (r.file, r.line, r.kind))
    by_kind: dict = {}
    for r in rows:
        by_kind[r.kind] = by_kind.get(r.kind, 0) + 1
    return {"rows": rows, "by_kind": dict(sorted(by_kind.items())),
            "mentioning": [r for r in rows if r.mentions], "unreadable": unreadable,
            "walked": len(py) + len(text_files), "parsed": parsed}


# --------------------------------------------------------------------------
# imports


def back_refs(new_path, old_module, root=None) -> list:
    """Every import in ``new_path`` that names ``old_module``.

    Exact module match: ``old`` itself or a submodule of it, never a module
    that merely starts with the same letters. Relative imports are made
    absolute from the file's own place. An import inside a function is a
    back-reference too (``deferred``: it runs at call time)."""
    path = Path(new_path).resolve()
    root = Path(root).resolve() if root is not None else repo_root(path.parent)
    rel = path.relative_to(root).as_posix()
    me, is_pkg = module_name(rel), rel.endswith("__init__.py")
    tree = ast.parse(path.read_text(encoding="utf-8"), filename=rel)
    top = {id(s) for s in tree.body}

    def hits(name):
        return name == old_module or name.startswith(old_module + ".")
    out = []
    for n in ast.walk(tree):
        found = []
        if isinstance(n, ast.Import):
            found = [a.name for a in n.names if hits(a.name)]
        elif isinstance(n, ast.ImportFrom):
            base = _absolute(me, is_pkg, n.level, n.module)
            if hits(base):
                found = [base]
            else:
                found = [f"{base}.{a.name}" for a in n.names if hits(f"{base}.{a.name}")]
        elif isinstance(n, ast.Call) and n.args and isinstance(n.args[0], ast.Constant) \
                and isinstance(n.args[0].value, str) and ast.unparse(n.func).endswith(
                    ("import_module", "__import__")):
            found = [n.args[0].value] if hits(n.args[0].value) else []
        for f in found:
            out.append({"line": n.lineno, "module": f, "deferred": id(n) not in top,
                         "text": _short(n)})
    return sorted(out, key=lambda r: (r["line"], r["module"]))


def _child(code: str, paths: list, cwd: Path, env):
    full = f"import sys\nsys.path[:0] = {json.dumps([str(p) for p in paths])}\n" + code
    return subprocess.run([sys.executable, "-I", "-c", full], cwd=str(cwd),
                          capture_output=True, text=True, timeout=300,
                          env=env if env is not None else None)


def imports_alone(module, old_module=CARVE_SOURCE_MODULE, extra_sys_path=None,
                  cwd=None, env=None):
    """Import ``module`` in a fresh interpreter (``-I``: no inherited
    ``PYTHONPATH``, no current directory on the path); report which
    ``old_module`` modules it pulled in. ``extra_sys_path`` entries come
    first on the path, the repository root after them.

    ``back_refs`` lists what importing ``module`` added; ``via_parent``
    what its parent packages had already imported, so a package
    ``__init__`` that imports the old module is named, not blamed on the
    carved module."""
    root = Path(cwd).resolve() if cwd is not None else repo_root()
    paths = [Path(p).resolve() for p in (extra_sys_path or [])] + [root]
    code = (
        "import importlib, json\n"
        f"MOD, OLD = {module!r}, {old_module!r}\n"
        "def old(s):\n"
        "    return sorted(x for x in s if x == OLD or x.startswith(OLD + '.'))\n"
        "parent = MOD.rpartition('.')[0]\n"
        "if parent:\n"
        "    importlib.import_module(parent)\n"
        "before = set(sys.modules)\n"
        "m = importlib.import_module(MOD)\n"
        "print(json.dumps({'file': getattr(m, '__file__', None),\n"
        "                  'via_parent': old(before),\n"
        "                  'pulled': old(set(sys.modules) - before)}))\n"
    )
    out = _child(code, paths, root, env)
    if out.returncode != 0:
        return {"ok": False, "back_refs": [], "via_parent": [], "file": None,
                "stderr": out.stderr[-2000:]}
    payload = json.loads(out.stdout.strip().splitlines()[-1])
    return {"ok": True, "back_refs": payload["pulled"], "via_parent": payload["via_parent"],
            "file": payload["file"], "stderr": ""}


def reexport_identity(old_module, new_modules, names, extra_sys_path=None, cwd=None, env=None):
    """Every moved name is the SAME object in the old module and in the new
    module that defines it, measured in a fresh interpreter.

    A copy is a different object: it drifts the moment one side is edited,
    and a patch of one never reaches the other."""
    if isinstance(new_modules, str):
        new_modules = [new_modules]
    root = Path(cwd).resolve() if cwd is not None else repo_root()
    paths = [Path(p).resolve() for p in (extra_sys_path or [])] + [root]
    code = (
        "import importlib, json\n"
        f"OLD, NEW, NAMES = {old_module!r}, {list(new_modules)!r}, {list(names)!r}\n"
        "old = importlib.import_module(OLD)\n"
        "new = [importlib.import_module(n) for n in NEW]\n"
        "miss = object()\n"
        "rep = {}\n"
        "for name in NAMES:\n"
        "    top, _, member = name.partition('.')\n"
        "    o = getattr(old, top, miss)\n"
        "    homes = [n for n, m in zip(NEW, new) if getattr(m, top, miss) is not miss]\n"
        "    objs = [getattr(m, top) for m in new if getattr(m, top, miss) is not miss]\n"
        "    same = o is not miss and bool(objs) and all(x is o for x in objs)\n"
        "    if same and member:\n"
        "        same = getattr(o, member, miss) is not miss\n"
        "    rep[name] = {'identical': same, 'old_missing': o is miss, 'homes': homes}\n"
        "print(json.dumps(rep))\n"
    )
    out = _child(code, paths, root, env)
    if out.returncode != 0:
        return {"identical": False, "names": {}, "stderr": out.stderr[-2000:]}
    rep = json.loads(out.stdout.strip().splitlines()[-1])
    return {"identical": bool(rep) and all(v["identical"] for v in rep.values())
            or not names, "names": rep, "stderr": ""}

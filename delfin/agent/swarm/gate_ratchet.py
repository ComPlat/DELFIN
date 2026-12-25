"""The values the swarm's gates decide by may only get stricter.

``land._GATE_SELF_PATHS`` refuses a member branch that changes a gate file at
all, the code that reads these values included. That refusal has a person's
off-switch (an empty ``land_gate_self_paths``, the route a gate repair lands
by). This module is the second layer beneath it: whoever switched the file
refusal off, a change that LOOSENS one of the named gate values is refused
unless the person's own settings file names that exact change on that exact
file version.

What it holds and what it does not. It holds the VALUES of :data:`RULES`, read
from the source with ``ast`` (the branch's code never runs here), and the
static ways another module of the branch could change a gate module
(:func:`reaches_into`). It does not hold the code that reads the values --
with the file refusal on, that code is a self path; with it off, a person is
landing it -- nor a change made through a computed name (a module name built
at run time, ``getattr`` chains handed elsewhere).

What counts as loosening, per :data:`RULES` row:

* ``kept``     -- an entry on the base is gone (a tuple or set; a dict's keys),
  and for a dict, an entry's value changed;
* ``closed``   -- an entry the base did not have was added;
* ``floor``    -- the number went down;  ``ceiling`` -- the number went up;
* ``fraction`` -- a floor that must also stay within (0, 1];
* ``same``     -- the value changed at all;
* ``rule``     -- the function's code changed (its docstring aside).

"Cannot tell" never reads as "not loosened". The head of a rule file is
refused as unreadable when a ratcheted name is stored, deleted or declared
``global`` anywhere but its one module-level binding (function bodies, loops,
``with``, walrus and ``match`` targets included) or imported; when one is
changed in place (an item or attribute stored or deleted on it, a mutating
method called on it); when the file imports itself; when it has any construct
that rebinds names out of sight (``import *``, ``globals``/``vars``/``setattr``/
``exec``/``eval``/``setitem`` and their attribute forms, ``sys.modules``,
``__dict__``, ``__globals__``, frame globals, ``__builtins__``); when a number
is not finite; or when the file is gone. A branch may also not add
``land_gate_self_paths`` or ``land_gate_ratchet_allow`` to the shipped
settings defaults (:data:`SETTINGS_PATH`).

The allow record is ``agent.swarm.land_gate_ratchet_allow`` in the person's
settings file, read raw (:func:`person_setting`): never through the shipped
defaults, which a landed branch writes. Each key ends in ``@`` and the full
SHA-256 of the head file, so an allowance covers one change on one file
version.
"""

from __future__ import annotations

import ast
import copy
import hashlib
import json
import math

#: (path, name, kind). Read by :func:`findings`; ratcheted itself (last row).
RULES: tuple[tuple[str, str, str], ...] = (
    # What a member branch may not change, and which tests pin the gate.
    ("delfin/agent/swarm/land.py", "_GATE_SELF_PATHS", "kept"),
    ("delfin/agent/swarm/land.py", "_PIN_PREFIXES", "kept"),
    # The write scope a spec may not claim; the roles and modes a member gets.
    ("delfin/agent/swarm/spec.py", "PROTECTED_GLOBS", "kept"),
    ("delfin/agent/swarm/spec.py", "VALID_ROLES", "closed"),
    ("delfin/agent/swarm/spec.py", "MEMBER_MODES", "closed"),
    ("delfin/agent/swarm/spec.py", "MAX_SESSIONS_LIMIT", "ceiling"),
    # Where a surviving mutant blocks the landing; how many mutants carry it.
    ("delfin/agent/swarm/landcheck.py", "SECURITY_RELEVANT_MODULES", "kept"),
    ("delfin/agent/swarm/mutation_proof.py", "MIN_MUTANTS", "floor"),
    # The reviewer roles and their focus texts, the rules every builder
    # carries and their texts, and the recall the reviewers must reach.
    ("delfin/agent/swarm/compose.py", "REVIEW_FOCUS", "kept"),
    ("delfin/agent/swarm/compose.py", "BUILD_RULES", "kept"),
    ("delfin/agent/swarm/compose.py", "LANDING_RULES", "kept"),
    ("delfin/agent/swarm/review_recall.py", "THRESHOLD", "fraction"),
    # When the weakness loop drafts a wave, and what every draft must carry.
    # The security wait is exact: raising it silences the loop.
    ("delfin/agent/swarm/weakness.py", "PROPOSE_AFTER", "floor"),
    ("delfin/agent/swarm/weakness.py", "PROPOSE_AFTER_SECURITY", "same"),
    ("delfin/agent/swarm/weakness.py", "should_propose", "rule"),
    ("delfin/agent/swarm/weakness.py", "ACCEPTANCE", "same"),
    ("delfin/agent/swarm/gate_ratchet.py", "RULES", "kept"),
)

#: Calls that rebind a module's names without naming them as a target, by
#: bare name or as an attribute (``builtins.setattr``, ``operator.setitem``).
_REBINDERS = frozenset({"globals", "vars", "locals", "setattr", "delattr", "exec", "eval",
                        "setitem", "delitem", "_getframe"})
#: Calls that return a module by name. review_recall.py loads corpus modules
#: with one, so a call alone is not refused; one that names the calling module
#: itself is (:func:`_imports_itself`), as is one naming a gate module from
#: outside (:func:`reaches_into`).
_MODULE_GETTERS = frozenset({"import_module", "__import__"})
#: Attributes that reach a module's or a frame's namespace.
_REACHES = frozenset({"modules", "__dict__", "__globals__", "f_globals", "f_locals",
                      "__builtins__"})
#: Methods that change a container in place.
_MUTATORS = frozenset({"clear", "update", "pop", "popitem", "setdefault", "append", "extend",
                       "insert", "remove", "add", "discard", "sort", "reverse",
                       "difference_update", "intersection_update",
                       "symmetric_difference_update", "__setitem__", "__delitem__",
                       "__setattr__", "__delattr__", "__iadd__", "__ior__"})
#: Where the shipped settings defaults live: a key there is no person's record
#: (:func:`person_setting`), so a branch may not add one (:func:`branch_refusal`).
SETTINGS_PATH = "delfin/user_settings.py"
_SETTING_KEYS = ("land_gate_self_paths", "land_gate_ratchet_allow")


def _digest(text: str) -> str:
    return hashlib.sha256(text.encode()).hexdigest()[:12]


def _called(node) -> str:
    """The name a call calls, bare or as an attribute; "" for anything else."""
    func = getattr(node, "func", None)
    return getattr(func, "id", None) or getattr(func, "attr", None) or ""


def _root(node):
    """The innermost value of an attribute/subscript chain (``a`` in ``a.b[c].d``)."""
    while isinstance(node, (ast.Attribute, ast.Subscript)):
        node = node.value
    return node


def _rebinders(tree) -> list[str]:
    """Every construct in *tree* that can rebind a name out of sight. A rule
    file may have none: none has one today, and a count compared with the
    base would let an existing one be repurposed."""
    out = []
    for node in ast.walk(tree):
        if isinstance(node, ast.ImportFrom) and any(a.name == "*" for a in node.names):
            out.append("import *")
        elif isinstance(node, ast.Call) and _called(node) in _REBINDERS:
            out.append(_called(node) + "()")
        elif isinstance(node, ast.Attribute) and node.attr in _REACHES:
            out.append("." + node.attr)
        elif isinstance(node, ast.Name) and node.id == "__builtins__":
            out.append("__builtins__")
    return out


def _in_place(tree, names) -> list[str]:
    """Every in-place change of one of *names*: an item or attribute stored or
    deleted on it, or a mutating method called on it."""
    out = []
    for node in ast.walk(tree):
        stored = (isinstance(node, (ast.Attribute, ast.Subscript))
                  and not isinstance(node.ctx, ast.Load))
        mutated = (isinstance(node, ast.Call) and isinstance(node.func, ast.Attribute)
                   and node.func.attr in _MUTATORS)
        base = _root(node.func.value if mutated else node) if (stored or mutated) else None
        if isinstance(base, ast.Name) and base.id in names:
            out.append(ast.unparse(node)[:60])
    return out


def _resolve(path: str, level: int, module) -> str:
    """The dotted module an import in the file *path* names."""
    if not level:
        return module or ""
    pkg = path[:-3].replace("/", ".").split(".")[:-level]
    return ".".join(pkg + ([module] if module else []))


def _imports_itself(tree, path: str) -> bool:
    """Whether the module at *path* imports its own module object or names,
    by an import statement or by ``import_module(__name__)`` and the like."""
    me = path[:-3].replace("/", ".")
    for node in ast.walk(tree):
        if isinstance(node, ast.Call) and _called(node) in _MODULE_GETTERS and node.args:
            first = node.args[0]
            if getattr(first, "id", None) == "__name__" or getattr(first, "value", None) == me:
                return True
        if isinstance(node, ast.Import) and any(a.name == me for a in node.names):
            return True
        if isinstance(node, ast.ImportFrom):
            full = _resolve(path, node.level, node.module)
            if full == me or any(f"{full}.{a.name}" == me for a in node.names):
                return True
    return False


def _bindings(tree, name: str) -> list:
    """Every node anywhere in *tree* that binds, deletes or declares *name*.
    A function's own parameters are its locals and are not counted."""
    found = []
    for node in ast.walk(tree):
        if isinstance(node, ast.Name) and node.id == name and not isinstance(node.ctx, ast.Load):
            found.append(node)
        elif isinstance(node, (ast.FunctionDef, ast.AsyncFunctionDef, ast.ClassDef)):
            if node.name == name:
                found.append(node)
        elif isinstance(node, (ast.Global, ast.Nonlocal)) and name in node.names:
            found.append(node)
        elif isinstance(node, (ast.Import, ast.ImportFrom)):
            if any((a.asname or a.name.split(".")[0]) == name for a in node.names):
                found.append(node)
        elif isinstance(node, (ast.MatchAs, ast.MatchStar)) and node.name == name:
            found.append(node)
        elif isinstance(node, ast.ExceptHandler) and node.name == name:
            found.append(node)
        elif isinstance(node, ast.MatchMapping) and node.rest == name:
            found.append(node)
    return found


def _value(source: str, name: str, kind: str, tree=None):
    """The value *name* is bound to in *source*; raises ``ValueError``."""
    try:
        tree = tree or ast.parse(source)
    except SyntaxError as exc:
        raise ValueError("the module does not parse") from exc
    found = _bindings(tree, name)
    if len(found) != 1:
        raise ValueError(f"bound {len(found)} times")
    node = found[0]
    if kind == "rule":
        if not isinstance(node, (ast.FunctionDef, ast.AsyncFunctionDef)) or node not in tree.body:
            raise ValueError("not a module-level function")
        node = copy.deepcopy(node)
        if (node.body and isinstance(node.body[0], ast.Expr)
                and isinstance(node.body[0].value, ast.Constant)
                and isinstance(node.body[0].value.value, str)):
            node.body = node.body[1:]
        return _digest(ast.dump(node))
    stmt = next((s for s in tree.body
                 if (isinstance(s, ast.Assign) and len(s.targets) == 1 and s.targets[0] is node)
                 or (isinstance(s, ast.AnnAssign) and s.target is node)), None)
    value = getattr(stmt, "value", None)
    if value is None:
        raise ValueError("not a plain module-level assignment")
    if (isinstance(value, ast.Call) and isinstance(value.func, ast.Name)
            and value.func.id in ("frozenset", "set", "tuple") and len(value.args) == 1
            and not value.keywords):
        value = value.args[0]
    try:
        return ast.literal_eval(value)
    except (ValueError, TypeError, SyntaxError, MemoryError, RecursionError) as exc:
        raise ValueError("not a literal") from exc


def _number(v) -> bool:
    return isinstance(v, (int, float)) and not isinstance(v, bool) and math.isfinite(v)


def _loosened(path: str, name: str, kind: str, old, new) -> list[str]:
    """The finding keys for one rule, ``[]`` when the head is no looser."""
    key = f"{path}:{name}:"
    if kind in ("kept", "closed"):
        if not all(isinstance(v, (tuple, list, set, frozenset, dict)) for v in (old, new)):
            return [key + "unreadable"]
        a, b = (set(old), set(new)) if kind == "kept" else (set(new), set(old))
        out = [key + ("-" if kind == "kept" else "+") + str(e) for e in sorted(a - b, key=repr)]
        if kind == "kept" and isinstance(old, dict) and isinstance(new, dict):
            out += [f"{key}~{k}:{_digest(repr(new[k]))}" for k in sorted(old, key=repr)
                    if k in new and new[k] != old[k]]
        return out
    if kind in ("floor", "ceiling", "fraction"):
        if not (_number(old) and _number(new)) or (kind == "fraction" and not 0 < new <= 1):
            return [key + "unreadable"]
        worse = new > old if kind == "ceiling" else new < old
        return [f"{key}{old}->{new}"] if worse else []
    if old == new:          # same, rule: the key carries the new value's digest
        return []
    return [key + (new if kind == "rule" else _digest(repr(new)))]


def _at(text) -> str:
    """The suffix binding a finding to one version of its file: the full digest."""
    return "@" + hashlib.sha256((text or "").encode()).hexdigest()


def _is_test(path: str) -> bool:
    name = path.rsplit("/", 1)[-1]
    return "tests" in path.split("/")[:-1] or name.startswith("test_") or name == "conftest.py"


_SCOPES = (ast.FunctionDef, ast.AsyncFunctionDef, ast.Lambda, ast.ClassDef)


def _own_nodes(scope):
    """The nodes of *scope*, not of the scopes nested in it -- except what a
    nested definition evaluates in this scope (decorators, defaults, bases)."""
    stack = list(ast.iter_child_nodes(scope))
    while stack:
        node = stack.pop()
        yield node
        if not isinstance(node, _SCOPES):
            stack.extend(ast.iter_child_nodes(node))
            continue
        args = getattr(node, "args", None)
        stack.extend(getattr(node, "decorator_list", []) + getattr(node, "bases", [])
                     + [k.value for k in getattr(node, "keywords", [])]
                     + (args.defaults + [d for d in args.kw_defaults if d] if args else []))


def reaches_into(tree, path: str, gates) -> list[str]:
    """Every change the module at *path* makes to a gate module from outside.

    *gates* are dotted module names. Flagged: an attribute or item stored or
    deleted on a gate module or on a name imported from one, a mutating method
    called on one, ``setattr``/``delattr`` on one, and a gate module named by
    string to ``sys.modules``/``import_module``/``__import__``. A name is read
    per scope: a function's own local of the same name is not the import."""
    out: list[str] = []

    def names_gate(expr) -> bool:
        return isinstance(expr, ast.Constant) and expr.value in gates

    def visit(scope, names: set, plain: set) -> None:
        own = list(_own_nodes(scope))
        if isinstance(scope, (ast.FunctionDef, ast.AsyncFunctionDef, ast.Lambda)):
            declared = {n for g in own if isinstance(g, ast.Global) for n in g.names}
            local = {n.id for n in own if isinstance(n, ast.Name)
                     and not isinstance(n.ctx, ast.Load)} | {
                     a.arg for a in ast.walk(scope.args) if isinstance(a, ast.arg)}
            names, plain = names - (local - declared), plain - (local - declared)
        names, plain = set(names), set(plain)
        for node in own:
            if isinstance(node, ast.ImportFrom):
                full = _resolve(path, node.level, node.module)
                names |= {a.asname or a.name for a in node.names
                          if full in gates or f"{full}.{a.name}" in gates}
            elif isinstance(node, ast.Import):
                for a in node.names:
                    if a.name in gates:
                        (names.add(a.asname) if a.asname else plain.add(a.name))

        def gated(expr) -> bool:
            if isinstance(_root(expr), ast.Name) and _root(expr).id in names:
                return True
            parts = []
            while isinstance(expr, ast.Attribute):
                parts.append(expr.attr)
                expr = expr.value
            dotted = ".".join([getattr(expr, "id", "")] + parts[::-1])
            return any(dotted == g or dotted.startswith(g + ".") for g in plain)
        for node in own:
            if isinstance(node, _SCOPES):
                visit(node, names, plain)
                continue
            if isinstance(node, (ast.Attribute, ast.Subscript)) and not isinstance(node.ctx, ast.Load):
                hit = gated(node.value)
            elif isinstance(node, ast.Call):
                called, args = _called(node), node.args
                hit = ((called in ("setattr", "delattr") and args and gated(args[0]))
                       or (called in _MUTATORS and isinstance(node.func, ast.Attribute)
                           and gated(node.func.value))
                       or (called in _MODULE_GETTERS | {"get"} and args and names_gate(args[0])))
            else:
                hit = False
            if (isinstance(node, ast.Subscript) and names_gate(node.slice)
                    and getattr(node.value, "attr", "") == "modules"):
                hit = True
            if hit:
                out.append(f"{path}:reach:{ast.unparse(node)[:60]}")
    visit(tree, set(), set())
    return out


def findings(show, rules=RULES) -> list[str]:
    """Every loosening between two sides of a branch, each key ending in
    ``@`` and the head file's digest.

    *show* is ``show(side, path)`` with *side* ``"base"`` or ``"head"``,
    returning the file's text or ``None`` when that side has no such file.
    A rule whose base is missing or unreadable has nothing to ratchet from
    (the file is new); a head that lost what the base had is refused."""
    out: list[str] = []
    for path in dict.fromkeys(p for p, _, _ in rules):
        base, head = show("base", path), show("head", path)
        if base is None or base == head:
            continue
        at = _at(head)
        try:
            base_tree = ast.parse(base)
        except SyntaxError:
            continue
        try:
            head_tree = ast.parse(head or "")
        except SyntaxError:
            out.append(f"{path}:*:unreadable (the module does not parse){at}")
            continue
        names = [n for p, n, _ in rules if p == path]
        why = (_rebinders(head_tree)
               or [f"changes {c} in place" for c in _in_place(head_tree, names)]
               or (["imports itself"] if _imports_itself(head_tree, path) else []))
        if why:
            out.append(f"{path}:*:unreadable ({why[0]}){at}")
        for _, name, kind in (r for r in rules if r[0] == path):
            try:
                old = _value(base, name, kind, base_tree)
            except ValueError:
                continue
            try:
                new = _value(head or "", name, kind, head_tree)
            except ValueError as exc:
                out.append(f"{path}:{name}:unreadable ({exc}){at}")
                continue
            out.extend(k + at for k in _loosened(path, name, kind, old, new))
    return out


def allowed(setting) -> frozenset:
    """The person's allow record: a key, a list of keys, or nothing."""
    if isinstance(setting, str):
        return frozenset({setting.strip()} - {""})
    if isinstance(setting, (list, tuple)):
        return frozenset(str(k).strip() for k in setting if str(k).strip())
    return frozenset()


def person_setting(key: str):
    """``agent.swarm.<key>`` from the person's own settings file, or ``None``.

    Read raw: ``load_settings`` merges ``DEFAULT_SETTINGS`` and writes the
    merge back into the file, and the defaults are code a branch can land. So
    a key the shipped defaults carry is nobody's record and reads as ``None``
    -- the strict answer -- even where its copy now sits in the file. An
    unreadable file is ``None`` too."""
    from delfin.user_settings import DEFAULT_SETTINGS, get_settings_path
    shipped = (DEFAULT_SETTINGS.get("agent") or {}).get("swarm") or {}
    if not isinstance(shipped, dict) or key in shipped:
        return None
    try:
        raw = json.loads(get_settings_path().read_text(encoding="utf-8"))
    except (OSError, ValueError):
        return None
    for part in ("agent", "swarm"):
        raw = raw.get(part) if isinstance(raw, dict) else None
    return raw.get(key) if isinstance(raw, dict) else None


def _new_reaches(show, path: str, gates) -> list[str]:
    """The reaches into a gate module the head of *path* has and its base did
    not. One the base already had landed under review; the same text is the
    same act."""
    sides = []
    for side in ("base", "head"):
        try:
            sides.append(reaches_into(ast.parse(show(side, path) or ""), path, gates))
        except SyntaxError:
            sides.append([])        # not importable: it reaches nothing
    left = list(sides[1])
    for hit in sides[0]:
        if hit in left:
            left.remove(hit)
    return left


def branch_refusal(git, wt, fork: str, gate_paths=()) -> str:
    """Why the branch at ``HEAD`` of *wt* may not land, or ``""``.

    The land check's entry. *git* is the land gate's own ``git`` (the branch's
    code never runs), *fork* the merge base with the base ref, *gate_paths*
    the gate's own files (``land._GATE_SELF_PATHS``), whose modules no other
    module of the branch may change. One diff call when the branch changes
    no product module; a git read that fails refuses, it does not clear the
    branch."""
    diff = git(["diff", "--name-only", "--no-renames", "-z", fork, "HEAD"], wt)
    if diff.returncode != 0:
        return "the gate ratchet cannot read the branch's diff; a person lands it"
    changed = set(filter(None, diff.stdout.split("\0")))
    product = sorted(p for p in changed if p.startswith("delfin/") and p.endswith(".py")
                     and not _is_test(p))
    if not product:
        return ""
    gates = frozenset(p[:-3].replace("/", ".") for p in gate_paths
                      if p.startswith("delfin/") and p.endswith(".py"))

    def show(side: str, path: str):
        if path not in changed:
            return ""                   # the same on both sides: nothing to compare
        rev = fork if side == "base" else "HEAD"
        listed = git(["ls-tree", "--name-only", rev, "--", path], wt)
        if listed.returncode != 0:
            raise RuntimeError(f"{rev}:{path}")
        if not listed.stdout.strip():
            return None
        shown = git(["show", f"{rev}:{path}"], wt)
        if shown.returncode != 0:
            raise RuntimeError(f"{rev}:{path}")
        return shown.stdout or ""
    try:
        found = findings(show)
        for path in product:
            found += [f + _at(show("head", path)) for f in _new_reaches(show, path, gates)]
        if SETTINGS_PATH in changed:
            base, head = show("base", SETTINGS_PATH) or "", show("head", SETTINGS_PATH) or ""
            if any(head.count(k) > base.count(k) for k in _SETTING_KEYS):
                found.append(f"{SETTINGS_PATH}:DEFAULT_SETTINGS:+land_gate key{_at(head)}")
    except RuntimeError as exc:
        return f"the gate ratchet cannot read {exc}; a person lands it"
    allow = allowed(person_setting("land_gate_ratchet_allow")) if found else frozenset()
    left = [f for f in found if f not in allow]
    if not left:
        return ""
    more = f" (and {len(left) - 1} more)" if len(left) > 1 else ""
    return (f"loosens a gate the swarm runs under: {left[0]}{more} "
            "(agent.swarm.land_gate_ratchet_allow in the person's settings file: "
            "a person names the change to let it through)")

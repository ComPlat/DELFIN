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
landing it -- nor a change made through a name computed at run time (a
module name built from parts, a gate module returned by a function call or
passed as an argument to code that is no gate module).

What counts as loosening, per :data:`RULES` row:

* ``kept``     -- an entry on the base is gone (a tuple or set; a dict's keys),
  and for a dict, an entry's value changed;
* ``closed``   -- an entry the base did not have was added;
* ``floor``    -- the number went down;  ``ceiling`` -- the number went up;
* ``fraction`` -- a floor that must also stay within (0, 1];
* ``same``     -- the value changed at all (a value that is no literal, such
  as a table of records, is compared by its syntax tree, comments aside);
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
``land_gate_self_paths`` or ``land_gate_ratchet_allow`` as a string constant
to the module of the shipped settings defaults (:data:`SETTINGS_PATH`).

Beside the modules: a file that is no Python module may not gain a gate name
(:func:`data_findings`), and the size budget (:func:`file_findings`) may not
rise; a row it gains records debt that was already there or a move, measured
here (:func:`_budget_findings`).

Every ``agent.swarm`` key the gate decides by, the allow record
``land_gate_ratchet_allow`` among them, is read from the person's own settings
file by a path built here (:func:`person_file`), raw (:func:`person_swarm`):
never through ``user_settings``' path or its shipped defaults, which are code
a landed branch writes. Each allow key ends in ``@`` and the full SHA-256 of
the head file, so an allowance covers one change on one file version.
"""

from __future__ import annotations

import ast
import copy
import hashlib
import json
import math
import re
from pathlib import Path

#: The size budget's test (:data:`RULES`) and its fixture (:func:`file_findings`).
BUDGET_TEST = "tests/test_no_agent_module_grows_past_its_budget.py"
BUDGET_PATH = "tests/fixtures/module_size_budget.txt"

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
    # The question put to a reviewer, how often one model is asked again, and
    # the longest diff a reviewer is shown; whose family may review whose.
    ("delfin/agent/swarm/land.py", "REVIEW_SYSTEM", "same"),
    ("delfin/agent/swarm/land.py", "REVIEW_ATTEMPTS", "ceiling"),
    ("delfin/agent/swarm/land.py", "MAX_REVIEW_DIFF", "ceiling"),
    ("delfin/agent/model_families.py", "MODEL_FAMILY", "kept"),
    # Where a held provider key may go, and the one send that checks it
    # (RT-47): the harness runs main, so a landed endpoint IS the host a key
    # is handed to. The two gateway URLs the member client reads in
    # model_capabilities are the table's, through one pinned reader.
    ("delfin/agent/credentialed_http.py", "ENDPOINTS", "same"),
    ("delfin/agent/credentialed_http.py", "send", "rule"),
    ("delfin/agent/credentialed_http.py", "refusal", "rule"),
    ("delfin/agent/credentialed_http.py", "owners", "rule"),
    ("delfin/agent/credentialed_http.py", "person_routes", "rule"),
    ("delfin/agent/credentialed_http.py", "held_values", "rule"),
    ("delfin/agent/credentialed_http.py", "_guarded_opener", "rule"),
    ("delfin/agent/credentialed_http.py", "_HANDLERS", "same"),
    ("delfin/agent/credentialed_http.py", "MIN_HELD", "ceiling"),
    ("delfin/agent/credentialed_http.py", "_TLS", "same"),
    ("delfin/agent/credentialed_http.py", "_PROXIES", "same"),
    ("delfin/agent/credentialed_http.py", "_DIRECTOR", "same"),
    ("delfin/agent/credentialed_http.py", "_PROXY", "same"),
    ("delfin/agent/credentialed_http.py", "_HTTPS", "same"),
    ("delfin/agent/credentialed_http.py", "_REQUEST", "same"),
    ("delfin/agent/credentialed_http.py", "Refused", "rule"),
    ("delfin/agent/credentialed_http.py", "held_names", "rule"),
    # Where the member chat client's key goes: api_client reads base_url('kit').
    ("delfin/agent/provider_table.py", "record", "rule"),
    ("delfin/agent/provider_table.py", "base_url", "rule"),
    ("delfin/agent/provider_table.py", "canonical", "rule"),
    ("delfin/agent/provider_table.py", "_HELD_IDS", "same"),
    ("delfin/agent/credentialed_http.py", "_under", "rule"),
    ("delfin/agent/credentialed_http.py", "endpoint", "rule"),
    ("delfin/agent/credentialed_http.py", "key_name", "rule"),
    ("delfin/agent/credentialed_http.py", "header", "rule"),
    ("delfin/agent/model_capabilities.py", "_KIT_BASE_URL", "same"),
    ("delfin/agent/model_capabilities.py", "_BLABLADOR_BASE_URL", "same"),
    ("delfin/agent/model_capabilities.py", "_held_endpoint", "rule"),
    # The signer identity a landed branch's commits must carry, when the
    # person's settings name none (``land.identity_email``), and the git call
    # it reads ``git config`` through.
    ("delfin/agent/swarm/job.py", "git_identity", "rule"),
    ("delfin/agent/swarm/job.py", "_git", "rule"),
    # The size budget's own test: its limits, what it leaves out, and the code
    # that reads the fixture and measures the tree (:func:`file_findings`
    # holds the fixture's rows).
    ("tests/test_no_agent_module_grows_past_its_budget.py", "MODULE_LIMIT", "ceiling"),
    ("tests/test_no_agent_module_grows_past_its_budget.py", "FUNCTION_LIMIT", "ceiling"),
    ("tests/test_no_agent_module_grows_past_its_budget.py", "SLACK", "ceiling"),
    ("tests/test_no_agent_module_grows_past_its_budget.py", "EXCLUDED_PREFIXES", "closed"),
    ("tests/test_no_agent_module_grows_past_its_budget.py", "_lines", "rule"),
    ("tests/test_no_agent_module_grows_past_its_budget.py", "measure", "rule"),
    ("tests/test_no_agent_module_grows_past_its_budget.py", "parse", "rule"),
    ("tests/test_no_agent_module_grows_past_its_budget.py", "compare", "rule"),
    ("tests/test_no_agent_module_grows_past_its_budget.py", "_rows_for", "rule"),
    ("tests/test_no_agent_module_grows_past_its_budget.py",
     "test_the_agent_framework_stays_within_its_budget", "rule"),
    ("tests/test_no_agent_module_grows_past_its_budget.py",
     "test_the_dashboard_stays_within_its_budget", "rule"),
    ("tests/test_no_agent_module_grows_past_its_budget.py",
     "test_the_manta_constructor_stays_within_its_budget", "rule"),
    ("delfin/agent/swarm/gate_ratchet.py", "RULES", "kept"),
    ("delfin/agent/swarm/gate_ratchet.py", "GATE_NAMES", "kept"),
)

#: The settings keys (``agent.swarm.*``) and environment variables the gate
#: files read a gate value from. Outside the gate files a module has no reason
#: to spell one: a module that does can write it into the person's settings
#: file or ``os.environ`` at run time, where the gate reads it as the person's
#: own choice (:func:`reaches_into`). Kept whole by a test that reads every
#: such lookup in the gate files.
GATE_NAMES: tuple[str, ...] = (
    "land_gate_self_paths", "land_gate_ratchet_allow", "land_forbidden_paths",
    "land_check_budget_s", "land_base", "git_identity", "github_repo",
    "test_python", "opi_python", "test_env_by_repo",
    "review_base_url", "review_key_name", "review_corpus",
    "DELFIN_REVIEW_CALIBRATION_MAX_AGE_S", "DELFIN_REVIEW_TIMEOUT_S",
    "DELFIN_REVIEW_MAX_TOKENS", "DELFIN_LAND_ONLY",
    # Read through wave.settings() and the cage: what a member's cage hides,
    # what a realrun is granted, whose keys members draw, where runs live.
    "realrun_grants", "deny_patterns", "branch_cage_hide", "branch_code", "key_pool",
    "waves_root", "DELFIN_CAGE_HIDE", "hide_ops", "operator_dirs",
)
#: What a module outside the tests needs only to skip a test module that
#: imports it: ``pytest.skip(..., allow_module_level=True)``,
#: ``importorskip``, or raising ``SkipTest``/``Skipped`` at import. A product
#: module that gains one can hide a suite that pins the gate (:func:`reaches_into`).
_SKIPPERS = frozenset({"SkipTest", "Skipped", "importorskip", "allow_module_level"})
#: Non-Python files the gate decides by. The size budget may not rise or gain
#: a row; the shipped review corpus may not lose or change a scored case, nor
#: its scoring rule (:func:`file_findings`).
CORPUS_PATH = "delfin/agent/swarm/review_corpus.tar.gz"
#: The most a corpus archive may unpack to; past it the archive is unreadable.
CORPUS_MAX_BYTES = 64 << 20
#: The most members a corpus archive may hold (the shipped one has 49).
CORPUS_MAX_MEMBERS = 4096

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
        first = _root(node.args[0]) if mutated and _unbound(node) else None
        if any(isinstance(b, ast.Name) and b.id in names for b in (base, first)):
            out.append(ast.unparse(node)[:60])
    return out


#: Types whose methods, called unbound, change their first argument in place
#: (``dict.__setitem__(X, k, v)``, ``object.__setattr__(X, a, v)``).
_TYPES = frozenset({"dict", "list", "set", "object", "type", "bytearray"})


def _unbound(call) -> bool:
    """Whether *call* is a mutating method called with the changed object as its
    first argument: a dunder (``X.__class__.__setitem__``) or a type's method."""
    func = call.func
    return bool(call.args) and isinstance(func, ast.Attribute) and func.attr in _MUTATORS and (
        func.attr.startswith("__") or getattr(_root(func.value), "id", None) in _TYPES)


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
        if (not isinstance(node, (ast.FunctionDef, ast.AsyncFunctionDef, ast.ClassDef))
                or node not in tree.body):
            raise ValueError("not a module-level function or class")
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
        if kind == "same":      # a table of records: its code is the value
            return _Tree(_digest(ast.dump(value)))
        raise ValueError("not a literal") from exc


class _Tree(str):
    """The syntax-tree digest a non-literal ``same`` value is compared by. Its
    own type, so no literal (a string spelling the digest) ever equals it."""

    def __eq__(self, other) -> bool:
        return type(other) is _Tree and str.__eq__(self, other)

    def __ne__(self, other) -> bool:
        return not self.__eq__(other)

    __hash__ = str.__hash__

    def __repr__(self) -> str:
        return f"_Tree({str.__repr__(self)})"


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


def _const(expr):
    """The string a constant expression is, or None."""
    value = getattr(expr, "value", None) if isinstance(expr, ast.Constant) else None
    return value if isinstance(value, str) else None


def _absolute(path: str, name: str, package) -> str:
    """The module ``import_module(name, package)`` loads from the file *path*."""
    if not name.startswith("."):
        return name
    pkg = _const(package) or (path[:-3].replace("/", ".").rsplit(".", 1)[0]
                              if getattr(package, "id", None) == "__package__" else "")
    dots = len(name) - len(name.lstrip("."))
    parts = pkg.split(".")[:len(pkg.split(".")) - (dots - 1)] if pkg else []
    return ".".join(parts + ([name.lstrip(".")] if name.lstrip(".") else []))


def reaches_into(tree, path: str, gates) -> list[str]:
    """Every change the module at *path* makes to a gate module from outside.

    *gates* are dotted module names. Every expression is resolved to the
    dotted name it stands for: through imports (a package's too, so
    ``swarm.compose`` and ``delfin.agent.swarm.compose`` are compose), through
    names and ``self.``-style attributes assigned from one (``c2 = compose``,
    ``for m in (compose,)``, ``with ... as m``), and through ``getattr``,
    ``vars``, ``__dict__``, ``sys.modules`` and ``import_module`` (relative
    names resolved). Flagged when the result is a gate module or inside one:
    an attribute or item stored or deleted, a mutating method called,
    ``setattr``/``delattr``/``setitem``/``delitem`` on it, and a gate module
    loaded by string. A name is read per scope: a function's own local or
    parameter of the same name is not the import unless declared ``global``.

    A gate module used as a VALUE is a reach too: an expression that resolves
    exactly to one may stand only as the base of an attribute access or as the
    first argument of ``getattr``/``hasattr``/``isinstance``. As a container
    element, an assigned value, a default, a call argument, a branch of
    ``if``/``else`` or ``or``/``and``, or a return value, it leaves where this
    check can follow it. So does any new ``exec``/``eval``/``compile`` call,
    and, outside the gate files, any string constant that names a gate
    module, dotted or as its file path: such a name can replace the module
    in ``sys.modules``. Outside the gate files, a string constant or keyword
    that is one of :data:`GATE_NAMES` is a reach too (it can write a gate
    setting or variable at run time), and so is any of :data:`_SKIPPERS`
    (it can skip a suite that imports the module).
    """
    out: list[str] = []
    attr_alias: dict = {}
    parent = {c: p for p in ast.walk(tree) for c in ast.iter_child_nodes(p)}
    named = set() if path[:-3].replace("/", ".") in gates else (   # a gate file lists the others
        set(gates) | {g.replace(".", "/") + ".py" for g in gates} | set(GATE_NAMES))
    skippers = _SKIPPERS if named else frozenset()

    def escapes(node, dotted) -> bool:
        """Whether *node*, which resolves to *dotted*, is a gate module used as
        a value rather than as the base of an attribute or a lookup."""
        if dotted not in gates or not isinstance(getattr(node, "ctx", None), ast.Load):
            return False
        up = parent.get(node)
        if isinstance(up, ast.Attribute) and up.value is node:
            return False
        return not (isinstance(up, ast.Call) and up.args and up.args[0] is node
                    and _called(up) in ("getattr", "hasattr", "isinstance"))

    def touches(dotted) -> bool:
        return bool(dotted) and any(dotted == g or dotted.startswith(g + ".")
                                    for g in gates)

    def visit(scope, inherited: dict, emit: bool) -> None:
        own = list(_own_nodes(scope))
        names = dict(inherited)
        if isinstance(scope, (ast.FunctionDef, ast.AsyncFunctionDef, ast.Lambda)):
            declared = {n for g in own if isinstance(g, ast.Global) for n in g.names}
            local = {n.id for n in own if isinstance(n, ast.Name)
                     and not isinstance(n.ctx, ast.Load)} | {
                     a.arg for a in ast.walk(scope.args) if isinstance(a, ast.arg)}
            for name in local - declared:
                names.pop(name, None)
        for node in own:
            if isinstance(node, ast.Import):
                for a in node.names:
                    names[a.asname or a.name.split(".")[0]] = a.name if a.asname else a.name.split(".")[0]
            elif isinstance(node, ast.ImportFrom):
                full = _resolve(path, node.level, node.module)
                names.update({a.asname or a.name: f"{full}.{a.name}" for a in node.names
                              if a.name != "*"})

        def resolve(e):
            if isinstance(e, ast.Name):
                return names.get(e.id)
            if isinstance(e, ast.Attribute):
                if ast.unparse(e) in attr_alias:
                    return attr_alias[ast.unparse(e)]
                r = resolve(e.value)
                return f"{r}.{e.attr}" if r else None
            if isinstance(e, ast.Subscript):
                if getattr(e.value, "attr", "") == "modules" and _const(e.slice):
                    return _const(e.slice)
                r = resolve(e.value)
                return f"{r}[]" if r else None
            if isinstance(e, ast.Call) and e.args:
                called, a = _called(e), e.args
                if called == "getattr":
                    r = resolve(a[0])
                    return f"{r}.{_const(a[1]) if len(a) > 1 and _const(a[1]) else '?'}" if r else None
                if called == "vars":
                    r = resolve(a[0])
                    return f"{r}.__dict__" if r else None
                if called in _MODULE_GETTERS and _const(a[0]):
                    pkg = a[1] if len(a) > 1 else next(
                        (k.value for k in e.keywords if k.arg == "package"), None)
                    return _absolute(path, _const(a[0]), pkg)
                if (called == "get" and getattr(getattr(e.func, "value", None), "attr", "") == "modules"
                        and _const(a[0])):
                    return _const(a[0])
            return None

        for _ in range(3):          # aliases of aliases
            for node in own:
                pairs = []
                if isinstance(node, (ast.Assign, ast.AnnAssign, ast.NamedExpr)) and node.value:
                    pairs = [(t, node.value) for t in
                             (node.targets if isinstance(node, ast.Assign) else [node.target])]
                elif isinstance(node, (ast.For, ast.AsyncFor, ast.comprehension)):
                    items = node.iter.elts if isinstance(node.iter, (ast.Tuple, ast.List, ast.Set)) else []
                    pairs = [(node.target, v) for v in items]
                    if touches(resolve(node.iter)):
                        names[getattr(node.target, "id", "")] = f"{resolve(node.iter)}[]"
                elif isinstance(node, ast.withitem) and node.optional_vars is not None:
                    pairs = [(node.optional_vars, node.context_expr)]
                for target, value in pairs:
                    r = resolve(value)
                    if not touches(r) and not any(g.startswith(f"{r}.") for g in gates if r):
                        continue
                    if isinstance(target, ast.Name):
                        names[target.id] = r
                    elif isinstance(target, ast.Attribute):
                        attr_alias[ast.unparse(target)] = r
        for node in own:
            if isinstance(node, _SCOPES):
                visit(node, names, emit)
                continue
            if isinstance(node, (ast.Attribute, ast.Subscript)) and not isinstance(node.ctx, ast.Load):
                base = resolve(node.value)  # the container stored into, never the alias itself
                hit = touches(base) or (isinstance(node, ast.Attribute) and base is not None
                                        and touches(f"{base}.{node.attr}"))
            elif isinstance(node, ast.Call):
                called, args = _called(node), node.args
                hit = ((called in ("setattr", "delattr", "setitem", "delitem") and args
                        and (touches(resolve(args[0])) or touches(
                            f"{resolve(args[0])}.{_const(args[1])}" if len(args) > 1
                            and resolve(args[0]) and _const(args[1]) else None)))
                       or (called in _MUTATORS and isinstance(node.func, ast.Attribute)
                           and touches(resolve(node.func.value)))
                       or (_unbound(node) and touches(resolve(node.args[0])))
                       or ((called in _MODULE_GETTERS or called == "get") and touches(resolve(node)))
                       or (called in ("exec", "eval", "compile")
                           and (isinstance(node.func, ast.Name)
                                or resolve(getattr(node.func, "value", None)) == "builtins")))
            else:
                hit = isinstance(node, ast.Subscript) and getattr(node.value, "attr", "") == "modules" \
                    and touches(resolve(node))
            if isinstance(node, ast.Constant) and (node.value in named or (
                    node.value in skippers and (node.value != "Skipped" or _called(parent.get(node))
                                                == "getattr"))):   # "Skipped" is a UI label too
                hit = True                                 # sys.modules[...] = fake, **{"allow_module_level": 1}
            elif isinstance(node, ast.alias) and node.name.rsplit(".", 1)[-1] in skippers:
                hit = True                                 # from unittest import SkipTest as S
            elif (skippers and isinstance(node, ast.Attribute) and node.attr == "Exception"
                  and (getattr(node.value, "attr", None) or getattr(node.value, "id", None)) == "skip"):
                hit = True                                 # raise pytest.skip.Exception(msg, True, True)
            elif isinstance(node, ast.keyword) and (node.arg in named or node.arg in skippers):
                hit = True                                 # dict(land_base=...), skip(allow_module_level=)
            elif (getattr(node, "id", None) or getattr(node, "attr", None)) in skippers:
                hit = True                                 # raise SkipTest / pytest.importorskip
            elif isinstance(node, (ast.Name, ast.Attribute)) and escapes(node, resolve(node)):
                hit, node = True, parent.get(node, node)    # name the use, not the bare name
            if hit and emit:
                out.append(f"{path}:reach:{ast.unparse(node)[:60]}")
    visit(tree, {}, False)          # first pass: the attribute aliases (self.m = compose)
    visit(tree, {}, True)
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


#: The person's settings file, beside the home directory's ``.delfin``. Named
#: here, not taken from ``user_settings.get_settings_path``: that is code a
#: branch can land, and a path it returned would be the record the gate obeys.
SETTINGS_FILE = ".delfin_settings.json"


def person_file() -> Path:
    """Where the person's own settings file is: ``~/.delfin_settings.json``."""
    return Path.home() / SETTINGS_FILE


def person_swarm() -> dict:
    """``agent.swarm`` of the person's own settings file, read raw.

    Every key the gate decides by is read here (``land._swarm_settings``, the
    :data:`GATE_NAMES` keys of ``wave.settings``, the cage's settings), never
    through ``load_settings``: that merges ``DEFAULT_SETTINGS`` and writes the
    merge back into the file, and the defaults are code a branch can land. So
    a key the shipped defaults carry is nobody's record and is left out --
    its strict in-code default applies -- even where its copy now sits in
    the file. An unreadable file, or shipped defaults that cannot be read,
    is ``{}``: no record at all."""
    try:
        from delfin.user_settings import DEFAULT_SETTINGS
        shipped = (DEFAULT_SETTINGS.get("agent") or {}).get("swarm") or {}
        raw = json.loads(person_file().read_text(encoding="utf-8"))
    except Exception:  # fail-closed: no record is the strict answer for every key
        return {}
    for part in ("agent", "swarm"):
        raw = raw.get(part) if isinstance(raw, dict) else None
    if not isinstance(raw, dict) or not isinstance(shipped, dict):
        return {}
    return {k: v for k, v in raw.items() if k not in shipped}


def person_setting(key: str):
    """``agent.swarm.<key>`` from the person's own file (:func:`person_swarm`),
    or ``None``."""
    return person_swarm().get(key)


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


def _setting_keys(source: str, keys=_SETTING_KEYS) -> int:
    """How many string constants in *source* are exactly one of *keys*, and
    keywords named so: implicit concatenation is one constant to the parser,
    a comment none."""
    try:
        tree = ast.parse(source)
    except SyntaxError:
        return 0                    # not importable: it ships no default
    return sum(_const(n) in keys for n in ast.walk(tree) if isinstance(n, ast.Constant)) + sum(
        n.arg in keys for n in ast.walk(tree) if isinstance(n, ast.keyword))


def _budget_rows(text: str) -> dict:
    """``{(kind, name): lines}`` of the size budget; a malformed row is skipped
    (the budget's own test refuses it)."""
    rows = {}
    for line in (text or "").splitlines():
        cols = line.split("\t")
        if len(cols) == 3 and cols[1].isdigit() and not line.startswith("#"):
            rows[(cols[0], cols[2])] = int(cols[1])
    return rows


def _gunzip(data: bytes, limit: int) -> bytes:
    """*data* unpacked, every gzip member of it; ``ValueError`` past *limit*
    bytes, before more than that is held."""
    import zlib
    out, rest = bytearray(), data
    while rest.strip(b"\0"):       # gzip allows zero padding after a member
        unpack = zlib.decompressobj(wbits=31)
        out += unpack.decompress(rest, limit + 1 - len(out))
        if len(out) > limit:
            raise ValueError(f"unpacks past {limit} bytes")
        if not unpack.eof:
            raise ValueError("not a corpus archive (truncated)")
        rest = unpack.unused_data
    return bytes(out)


def corpus_files(data: bytes, limit: int = CORPUS_MAX_BYTES,
                 members: int = CORPUS_MAX_MEMBERS) -> dict:
    """The regular files of a corpus archive by base name (the last of a name
    wins), as the review gate reads it; ``ValueError`` when the archive does
    not open, unpacks past *limit* (the tar stream as a whole, so a header is
    bounded too, and each file as it would be read, so a sparse one is) or
    holds more than *members* entries."""
    import io
    import tarfile
    import zlib
    out, total = {}, 0
    try:
        # The tar stream: the files, one header block and one extended-header
        # block per member, and the end-of-archive record.
        raw = _gunzip(data, limit + 1024 * members + 10240)
        with tarfile.open(fileobj=io.BytesIO(raw), mode="r:") as tar:
            for count, member in enumerate(tar, 1):     # one header at a time
                if count > members:
                    raise ValueError(f"more than {members} members")
                if member.isfile():
                    total += member.size
                    if total > limit:
                        raise ValueError(f"unpacks past {limit} bytes")
                    out[member.name.rsplit("/", 1)[-1]] = tar.extractfile(member).read()
    except (tarfile.TarError, OSError, EOFError, zlib.error) as exc:
        raise ValueError(f"not a corpus archive ({exc.__class__.__name__})") from exc
    return out


def _corpus_rows(data: bytes) -> dict:
    """A digest per scored case (the case and its two files) and of the
    scoring rule; ``ValueError`` when the corpus cannot be read."""
    files = corpus_files(data)
    try:
        man = json.loads(files["manifest.json"])
        rows = {"scoring": _digest(json.dumps(man.get("scoring"), sort_keys=True))}
        for case in man["cases"]:
            blob = json.dumps(case, sort_keys=True).encode() + b"".join(
                files.get(case.get(k), b"\0missing") for k in ("diff", "brief"))
            rows[str(case["id"])] = hashlib.sha256(blob).hexdigest()[:12]
    except (KeyError, TypeError, ValueError, AttributeError) as exc:
        raise ValueError(f"no readable manifest ({exc.__class__.__name__})") from exc
    return rows


def _size(source, name: str):
    """The lines of one size-budget item in *source*, measured the way the
    budget's test measures (``_lines`` and its qualname walk), or ``None``
    when *source* has no such item. *name* is a module path, or
    ``path::qualname`` for a function; the last function of that qualname
    counts, as in the test."""
    if source is None:
        return None
    if "::" not in name:
        text = source.lstrip("\n")
        return text.count("\n") + (0 if text.endswith("\n") or not text else 1)
    try:
        tree = ast.parse(source)
    except SyntaxError:
        return None
    qual, found = name.split("::", 1)[1], []

    def walk(node, prefix: str) -> None:
        for child in ast.iter_child_nodes(node):
            if isinstance(child, (ast.FunctionDef, ast.AsyncFunctionDef, ast.ClassDef)):
                if not isinstance(child, ast.ClassDef) and prefix + child.name == qual:
                    found.append(child.end_lineno - child.lineno + 1)
                walk(child, prefix + child.name + ".")
            else:
                walk(child, prefix)
    walk(tree, "")
    return found[-1] if found else None


def _budget_findings(show, base_text: str, head_text: str) -> list[str]:
    """The size-budget rows a branch may not write. A raised row is one. An
    added row is ready only when it records debt that was already there (the
    item exists at the fork and at the head, no larger at the head than at the
    fork, and the ceiling no higher than its size at the fork), or when it is a
    move: the item is new, and its ceiling fits in the lines the same diff
    freed by lowering or removing rows of the same kind. Sizes are measured
    here; the branch's own ``measure`` never runs."""
    base, head = _budget_rows(base_text), _budget_rows(head_text)
    freed = {"module": 0, "function": 0}
    for (kind, name), n in base.items():
        freed[kind] = freed.get(kind, 0) + max(n - head.get((kind, name), 0), 0)
    out, at = [], _at(head_text)
    for (kind, name), n in sorted(head.items()):
        was = base.get((kind, name))
        if was is not None:
            if n > was:
                out.append(f"{BUDGET_PATH}:{kind}:{name}:{was}->{n}{at}")
            continue
        path = name.split("::", 1)[0]
        fork, now = _size(show("base", path), name), _size(show("head", path), name)
        if fork is not None:
            ok = now is not None and now <= fork and n <= fork       # debt recorded
        else:
            ok = n <= freed.get(kind, 0)                            # a move
            freed[kind] = freed.get(kind, 0) - n if ok else freed.get(kind, 0)
        if not ok:
            out.append(f"{BUDGET_PATH}:{kind}:{name}:+{n}{at}")
    return out


#: Trees no product module reads a file from (:func:`data_findings`).
_UNREAD_TREES = ("tests/", "docs/")
#: A whole-word gate name in a file's bytes (:func:`data_findings`).
_GATE_NAME_RE = re.compile(rb"(?<![A-Za-z0-9_])(" + b"|".join(
    re.escape(n.encode()) for n in sorted(GATE_NAMES, key=len, reverse=True)) + rb")(?![A-Za-z0-9_])")


def data_findings(show_bytes, changed) -> list[str]:
    """A file that is no Python module and gains a gate name (:data:`GATE_NAMES`).

    A module outside the gate files may not spell one (:func:`reaches_into`);
    a data file a module reads and merges into the person's settings
    (``save_settings(json.load(...))``), or a script that exports the
    variable, spells it for that module. Counted per name, whole words, in the
    bytes of each side: a name the base already had as often is no finding.
    The suites' fixtures and the documentation are not counted: they name the
    settings to describe them (3 of the last 60 merged land PRs added such a
    mention there, none elsewhere). NOT HELD, so: a module that merges a file
    from one of them, which a few product modules read."""
    out = []
    for path in sorted(p for p in changed if not p.endswith(".py") and p != CORPUS_PATH
                       and not p.startswith(_UNREAD_TREES)):
        head = show_bytes("head", path)
        if not head:
            continue
        base = show_bytes("base", path) or b""
        was = {}
        for m in _GATE_NAME_RE.finditer(base):
            was[m.group(1)] = was.get(m.group(1), 0) + 1
        now = {}
        for m in _GATE_NAME_RE.finditer(head):
            now[m.group(1)] = now.get(m.group(1), 0) + 1
        out += [f"{path}:+{name.decode()}{_at_bytes(head)}" for name in sorted(now)
                if now[name] > was.get(name, 0)]
    return out


def _at_bytes(data: bytes) -> str:
    return "@" + hashlib.sha256(data or b"").hexdigest()


def file_findings(show, show_bytes, changed, read=None) -> list[str]:
    """The loosenings in the non-Python files the gate decides by: a size
    budget row raised or added (:func:`_budget_findings`, sizes read through
    *read*, which reads a side's file changed or not), a scored corpus case or
    the scoring rule removed or changed. Each key ends in the head file's
    digest."""
    out = []
    text = show("base", BUDGET_PATH) if BUDGET_PATH in changed else None
    if text is not None:                # a budget new on the branch has nothing to rise from
        out += _budget_findings(read or show, text, show("head", BUDGET_PATH) or "")
    if CORPUS_PATH in changed:
        base, head = show_bytes("base", CORPUS_PATH), show_bytes("head", CORPUS_PATH)
        at = _at_bytes(head)
        try:
            old = _corpus_rows(base) if base else None
        except ValueError:
            old = None                  # nothing to ratchet from
        if old is not None:
            try:
                new = _corpus_rows(head or b"")
            except ValueError as exc:
                return out + [f"{CORPUS_PATH}:*:unreadable ({exc}){at}"]
            out += [f"{CORPUS_PATH}:{k}:" + ("-" if k not in new else "~" + new[k]) + at
                    for k in sorted(old) if new.get(k) != old[k]]
    return out


#: The one module that may spell a credential header anew: the send that
#: checks where a held key goes (``credentialed_http.send``, RT-47).
SENDER_PATHS = ("delfin/agent/credentialed_http.py",)


def _spends(source) -> int:
    """How many string constants in *source* name a credential header or its
    scheme (``Authorization``, ``x-api-key``, ``Bearer ...``), f-string parts
    included: a module that gains one builds a keyed request of its own,
    around the send that checks the URL."""
    try:
        tree = ast.parse(source or "")
    except SyntaxError:
        return 0                    # not importable: it sends nothing
    words = [(_const(n) or "").strip().lower() for n in ast.walk(tree)
             if isinstance(n, ast.Constant)]
    return sum(w in ("authorization", "x-api-key") or w.startswith("bearer") for w in words)


#: The process-wide transport modules: an attribute bound on one of them
#: (``socket.create_connection = ...``, ``ssl.create_default_context = ...``)
#: reaches every request of the process, the checked send's included.
TRANSPORT_MODULES = frozenset({"socket", "ssl", "http.client", "urllib.request"})


def _patches(source) -> int:
    """How many attributes or items of a transport module *source* binds by
    name: any store or delete (``=``, ``+=``, a tuple target, ``for``/``with
    ... as``, ``del``) and any ``setattr``/``delattr``/``__setattr__``/
    ``__delattr__`` call (``builtins.setattr``, ``object.__setattr__``) whose
    object resolves statically to one of :data:`TRANSPORT_MODULES` -- through
    the module's imports, ``m = ssl``, ``getattr`` with a constant,
    ``vars(m)``/``m.__dict__``, ``sys.modules[...]``,
    ``importlib.import_module(...)`` or ``__import__(...)``. A module that gains
    one patches what every send stands on. Code built at run time (``exec``,
    ``compile``, ``ctypes``) is not read here."""
    try:
        tree = ast.parse(source or "")
    except SyntaxError:
        return 0                    # not importable: it patches nothing
    names = {"__import__": "__import__", "vars": "vars", "getattr": "getattr"}
    for node in ast.walk(tree):
        if isinstance(node, ast.Import):
            for a in node.names:
                names[a.asname or a.name.split(".")[0]] = a.name if a.asname else a.name.split(".")[0]
        elif isinstance(node, ast.ImportFrom) and node.module and not node.level:
            for a in node.names:
                names[a.asname or a.name] = f"{node.module}.{a.name}"

    def dotted(expr) -> str:
        """The module path *expr* names statically, or "": a name bound by
        an import or by ``m = <module>``, an attribute of one, ``getattr``
        with a constant, ``vars``/``__dict__``, ``sys.modules[<const>]``,
        ``importlib.import_module(<const>)`` and ``__import__(<const>)``."""
        if isinstance(expr, ast.Name):
            return names.get(expr.id, "")
        if isinstance(expr, ast.Attribute):
            head = dotted(expr.value)
            return "" if not head else head if expr.attr == "__dict__" else f"{head}.{expr.attr}"
        if isinstance(expr, ast.Subscript):
            head, key = dotted(expr.value), _const(expr.slice)
            return (key if head == "sys.modules" else f"{head}.{key}") if head and key else ""
        if isinstance(expr, ast.Call) and expr.args:
            fn, first = dotted(expr.func) or getattr(expr.func, "id", ""), expr.args[0]
            if fn in ("__import__", "importlib.import_module"):
                return _const(first) or ""
            if fn == "vars":
                return dotted(first)
            if fn == "getattr" and len(expr.args) > 1 and _const(expr.args[1]):
                return f"{dotted(first)}.{_const(expr.args[1])}" if dotted(first) else ""
        return ""

    def module_of(expr) -> bool:
        path = dotted(expr)
        return any(path == m or path.startswith(m + ".") for m in TRANSPORT_MODULES)

    for node in ast.walk(tree):     # ``m = ssl``: an alias like an import's
        if (isinstance(node, ast.Assign) and len(node.targets) == 1
                and isinstance(node.targets[0], ast.Name) and module_of(node.value)):
            names[node.targets[0].id] = dotted(node.value)
    count = 0
    for node in ast.walk(tree):
        # Every bound or deleted attribute or item: ``=``, ``+=``, tuple
        # targets, ``for``/``with ... as``, ``del``.
        if (isinstance(node, (ast.Attribute, ast.Subscript))
                and isinstance(node.ctx, (ast.Store, ast.Del))):
            count += module_of(node.value)
        elif isinstance(node, ast.Call) and node.args:
            fn = node.func.attr if isinstance(node.func, ast.Attribute) else getattr(node.func, "id", "")
            if fn in ("setattr", "delattr", "__setattr__", "__delattr__"):
                count += module_of(node.args[0])
    return count


def branch_refusal(git, wt, fork: str, gate_paths=()) -> str:
    """Why the branch at ``HEAD`` of *wt* may not land, or ``""``.

    The land check's entry. *git* is the land gate's own ``git`` (the branch's
    code never runs), *fork* the merge base with the base ref, *gate_paths*
    the gate's own files (``land._GATE_SELF_PATHS``), whose modules no other
    module of the branch may change. One diff call when the branch changes
    no rule file and no product module; a git read that fails refuses, it
    does not clear the branch."""
    diff = git(["diff", "--name-only", "--no-renames", "-z", fork, "HEAD"], wt)
    if diff.returncode != 0:
        return "the gate ratchet cannot read the branch's diff; a person lands it"
    changed = set(filter(None, diff.stdout.split("\0")))
    # Every module of the product: delfin/ holds no test suite (tests/ does),
    # and a module named test_*.py there is product code (test_runner.py).
    product = sorted(p for p in changed if p.startswith("delfin/") and p.endswith(".py"))
    # The modules whose values are ratcheted are gate modules too, self path
    # or not: a value held in its own file must not be changed from outside.
    gates = frozenset(p[:-3].replace("/", ".") for p in (*gate_paths, *(r[0] for r in RULES))
                      if p.startswith("delfin/") and p.endswith(".py"))

    def show(side: str, path: str, whole: bool = False, **kw):
        if path not in changed and not whole:
            return ""                   # the same on both sides: nothing to compare
        rev = fork if side == "base" else "HEAD"
        listed = git(["ls-tree", "--name-only", rev, "--", path], wt)
        if listed.returncode != 0:
            raise RuntimeError(f"{rev}:{path}")
        if not listed.stdout.strip():
            return None
        shown = git(["show", f"{rev}:{path}"], wt, **kw)
        if shown.returncode != 0:
            raise RuntimeError(f"{rev}:{path}")
        return shown.stdout or ""
    try:
        found = findings(show)
        if SETTINGS_PATH in changed:
            base, head = show("base", SETTINGS_PATH) or "", show("head", SETTINGS_PATH) or ""
            if _setting_keys(head) > _setting_keys(base):
                found.append(f"{SETTINGS_PATH}:DEFAULT_SETTINGS:+land_gate key{_at(head)}")
            # No shipped default under agent.swarm at all: every key there is
            # one the gate may read, and the defaults are code a branch lands.
            if _setting_keys(head, ("swarm",)) > _setting_keys(base, ("swarm",)):
                found.append(f"{SETTINGS_PATH}:DEFAULT_SETTINGS:+agent.swarm{_at(head)}")
        for path in product:
            found += [f + _at(show("head", path)) for f in _new_reaches(show, path, gates)]
            if path not in SENDER_PATHS and _spends(show("head", path)) > _spends(show("base", path)):
                found.append(f"{path}:+credential header{_at(show('head', path))}")
            if _patches(show("head", path)) > _patches(show("base", path)):
                found.append(f"{path}:+transport patch{_at(show('head', path))}")
        show_bytes = lambda side, path: show(side, path, text=False)  # noqa: E731
        found += (file_findings(show, show_bytes, changed,
                                lambda side, path: show(side, path, whole=True))
                  + data_findings(show_bytes, changed))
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

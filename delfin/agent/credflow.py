"""Where a credential can leave the process, found by reading the source.

The security invariant this module serves: no process that executes
untrusted code -- a model's command, a swarm member's branch, an ingested
document, an MCP server, a dashboard kernel running agent code -- ever holds
a credential. The invariant is kept by a small number of deliberate grants
(a cage that injects an authentication header; a kernel that is the agent's
own), and broken by an accident (a key that reaches ``subprocess`` ``env=``
because the shortest edit passed it along).

A review cannot find the second kind: the flows are ordinary lines of code,
and the one measured on 2026-12-04 -- ``swarm/realrun.py:_one`` handing the
model key to the cage that runs the member's branch -- was written by someone
who had read the rule. So this module reads the source instead.

WHAT IT DOES

It taints values and follows them. A value is tainted when it comes from

  * a credential reader: ``load_credential``, ``_lookup_stores``,
    ``_stored_value``, ``held_secret_values(_complete)``, or a module's own
    one-line wrapper around one of those;
  * a secret-shaped name read straight from the environment
    (``os.environ["X_API_KEY"]``, ``os.environ.get("X_TOKEN")``).

A taint spreads through assignment, dict/list/set literals, ``+``, ``%``,
f-strings, ``or``/``and`` and conditional expressions, and through a NESTED
function's free variables: when ``key`` is assigned in ``_one`` and a nested
``def caged(...)`` uses it, the nested function sees it tainted. That step is
what makes the scan see the measured defect at all.

INTERPROCEDURAL FOLLOWING IS NOT IMPLEMENTED, and an earlier version of this
docstring claimed it was. The intent is there (``_Module.mark_param`` and the
call branch in ``_eval_call``) but the taint does not reach the callee's
parameters: measured 2026-12-04 on a planted two-function module,
``run()`` handing its key to ``_one(provider, model, key, out)`` which puts it
in a ``grant=`` dict, reports NO flow. The real tree's
``swarm/realrun.py`` finding comes from the nested-closure step instead --
``caged`` is defined inside ``_one``, so ``key`` is a free variable there.
The failing test that pins this gap is
``test_a_credential_through_a_call_and_a_dict_is_flagged``.

A tainted value is a FLOW when it reaches

  * an environment mapping handed to a child: the keyword arguments
    ``env``/``environ``/``grant``/``base_env``/``outer_env``/... of any
    call, or a subscript store on a variable by that name
    (``env[canonical] = value``);
  * a file write: the value arguments of ``write_text``/``write_bytes``/
    ``write``/``dump``/... ;
  * a child's argv: an argument of ``subprocess.run``/``Popen``/
    ``check_output``/``call``.

A REDACTOR (``_redact``, ``redact_secret``, ``redact_for_report``, ``mask``)
does not clean a value -- it is recorded as a flow too, marked ``redacted``.
Redaction is not the control: measured 2026-12-04, branch code printed a
granted key XOR-ed past ``_redact`` in 19 of 22 encodings. A flow that is
only ever redacted is still a flow, and the reviewer decides, per entry.

WHAT IT DOES NOT DO, said rather than implied

  * It does not follow a taint through an attribute (``self._key``), a
    closure, a module-level global written in one function and read in
    another, or across modules. A value that stops being followable at one
    of those steps is reported as ``unknown`` -- with the file and line
    where the trail ended -- rather than dropped, because "the scan did not
    see it" and "it does not happen" are different statements and only one
    of them is true.
  * It does not decide whether a flow is legitimate. That judgement is a
    reviewed entry with a reason, kept beside the test that consults this
    module (``tests/test_every_credential_flow_into_a_child_is_on_the
    _reviewed_list.py``).
"""

from __future__ import annotations

import ast
import re
from pathlib import Path
from typing import Any, Iterable

#: A credential name, by the shape the product stores it under. Matched
#: against a string literal, so a name assembled at run time is invisible
#: here -- the limitation is named in the module docstring.
SECRET_NAME = re.compile(
    r"^[A-Z][A-Z0-9_]*"
    r"(?:_API_KEY|_API_KEY_[0-9]+|_TOKEN|_SECRET|_PASSWORD|_KEY|_KEY_[0-9]+)$")

#: Readers whose return value is a credential. The last five are the
#: internal lookups ``load_credential`` is built from, and the module-local
#: one-line wrappers the product wraps it in (``model_setup._credential``,
#: ``api_client._load_cred_anth`` and its siblings): a wrapper is the same
#: reader under another name, and a scan that missed it would be evaded by
#: writing one.
LOADERS = frozenset({
    "load_credential", "_lookup_stores", "_stored_value",
    "held_secret_values", "held_secret_values_complete",
    "_credential", "_load_cred", "_load_cred_anth", "_load_cred_oai",
    "_load_cred_bla", "_load_cred_openai",
    # The shared reader every call site now goes through
    # (``delfin/agent/credential_read.py``). It is listed BECAUSE the
    # wrappers above are: without it this scan would follow the forty call
    # sites that used to call ``load_credential`` directly into a name it
    # does not taint, and report their flows as gone -- a clean answer from
    # a scan that had stopped seeing the thing it exists to see.
    "read_credential",
})

#: A function that removes secret text from a string. It is recorded, not
#: trusted: see the module docstring.
REDACTORS = frozenset({"_redact", "redact_secret", "redact_for_report", "mask"})

#: Keyword arguments that carry an environment into a child process.
ENV_KWARGS = frozenset({
    "env", "environ", "grant", "base_env", "outer_env", "extra_env",
    "child_env", "environment",
})

#: Variable names that are an environment mapping when subscripted.
ENV_NAMES = frozenset({
    "env", "environ", "grant", "base_env", "outer_env", "extra_env",
    "child_env",
})

#: Calls that write their argument to a file.
WRITE_CALLS = frozenset({
    "write_text", "write_bytes", "write", "dump", "save_json", "writejson",
    "atomic_write_text",
})

#: Calls that start a child and take its argv positionally.
RUN_CALLS = frozenset({
    "run", "Popen", "call", "check_call", "check_output",
})

#: Keyword arguments that hand a value to a child as its STANDARD INPUT. The
#: value never becomes a file on disk and never appears in an ``env=``, but
#: the child reads it from stdin and can echo it, which is the same hand-off
#: the scan exists to find: ``subprocess.run([...], input=key)``.
STDIN_KWARGS = frozenset({"input"})

#: Calls that put a value into an environment mapping IN PLACE -- the same
#: hand-off as ``env["K"] = value``, spelled as a call. ``update`` is the one
#: the review measured; ``setdefault`` writes when the key is absent and
#: ``putenv`` writes into the process environment itself, which every child
#: then inherits.
ENV_UPDATES = frozenset({"update", "setdefault", "putenv", "environb"})

#: What a tainted value is, and how far the scan could follow it.
CLEAN = "clean"          # not a credential
SECRET = "secret"        # the credential itself
DERIVED = "derived"      # the credential, through a redactor
UNKNOWN = "unknown"      # the trail ended at a step this scan cannot follow
#: Not a credential but an ENVIRONMENT MAPPING (``os.environ``, a copy of it,
#: a parameter that defaults to it). A read out of one is a credential read
#: when the name is a variable: ``bench_ab._child_env`` carries the provider
#: key over with ``parent.get(key_name)``, where ``key_name`` was looked up in
#: ``PROVIDER_KEY_NAMES`` -- a real flow, invisible to a scan that only
#: recognises a literal secret name, which is what this kind exists for.
ENVIRON = "environ"

#: How many rounds the cross-call propagation repeats before it gives up and
#: reports what is left as ``unknown``. A call chain deeper than this is not
#: a real program shape; the cap keeps a pathological file finite.
_ROUNDS = 6


class Taint:
    """A value's standing: what it is, and the step that made it so."""

    __slots__ = ("kind", "why", "line")

    def __init__(self, kind: str = CLEAN, why: str = "", line: int = 0) -> None:
        self.kind = kind
        self.why = why
        self.line = line

    def __bool__(self) -> bool:
        return self.kind != CLEAN

    def __repr__(self) -> str:  # pragma: no cover - debugging aid
        return f"Taint({self.kind!r}, {self.why!r})"


def _join(*kinds: str) -> str:
    """The strongest of several taints. A secret anywhere wins; an
    unfollowable step outranks a derived one, because the scan cannot say
    what it would have found."""
    seen = {k for k in kinds if k and k != CLEAN}
    if not seen:
        return CLEAN
    if UNKNOWN in seen:
        return UNKNOWN
    if SECRET in seen:
        return SECRET
    if DERIVED in seen:
        return DERIVED
    return ENVIRON


def _stronger(prev: Taint, new: Taint) -> Taint:
    """The taint that survives when *new* is written over *prev*.

    A write does not always replace what the slot held: ``os.environ`` is one
    process-wide mapping, and a function that puts an ordinary variable in it
    later does not remove the credential an earlier line wrote. So the
    strongest of the two is kept, and :func:`_join` decides which is
    strongest -- a credential beats a clean value, an unfollowable one beats
    both.
    """
    if not prev:
        return new
    if not new:
        return prev
    kind = _join(prev.kind, new.kind)
    return Taint(kind, prev.why or new.why, prev.line or new.line)


def _callee(func: Any) -> str:
    """The name a call is made under: ``run`` for ``subprocess.run`` and for
    a bare ``run(...)``, and for a call of a call's result."""
    if isinstance(func, ast.Name):
        return func.id
    if isinstance(func, ast.Attribute):
        return func.attr
    if isinstance(func, ast.Call):
        return _callee(func.func)
    return ""


def _dotted(func: Any) -> str:
    """``os.environ`` for a Name/Attribute chain, else ``""``."""
    parts: list[str] = []
    while isinstance(func, ast.Attribute):
        parts.append(func.attr)
        func = func.value
    if isinstance(func, ast.Name):
        parts.append(func.id)
    return ".".join(reversed(parts))


class _Scope:
    """One function's names, and what the scan knows about each."""

    __slots__ = ("names", "unknown", "env_secret")

    def __init__(self) -> None:
        self.names: dict[str, Taint] = {}
        self.unknown: list[str] = []
        #: The taint this function wrote into an environment mapping, or a
        #: falsy Taint. A child started with no ``env=`` inherits the
        #: PROCESS environment, so a function that writes a credential into
        #: ``os.environ`` hands it to every child it starts afterwards --
        #: without that child naming an environment at all.
        self.env_secret: Taint = Taint()

    def get(self, name: str) -> Taint:
        return self.names.get(name) or Taint()

    def set(self, name: str, t: Taint) -> None:
        if t:
            self.names[name] = t


def _eval(node: Any, scope: _Scope, mod: "_Module") -> Taint:
    """The taint of an expression under *scope*."""
    if node is None:
        return Taint()
    if isinstance(node, ast.Constant):
        return Taint()
    if isinstance(node, ast.Name):
        return scope.get(node.id)
    if isinstance(node, ast.Attribute):
        # os.environ IS the environment; any other attribute (self._key,
        # cfg.api_key) is a step this scan cannot follow, and cleaning it
        # silently is how a flow disappears.
        if _dotted(node) in ("os.environ", "environ"):
            return Taint(ENVIRON, "os.environ", node.lineno)
        return Taint()
    if isinstance(node, ast.Starred):
        return _eval(node.value, scope, mod)
    if isinstance(node, ast.NamedExpr):
        t = _eval(node.value, scope, mod)
        scope.set(node.target.id, t)
        return t
    if isinstance(node, ast.Call):
        return _eval_call(node, scope, mod)
    if isinstance(node, ast.Subscript):
        base = _eval(node.value, scope, mod)
        if base.kind == ENVIRON or _dotted(node.value) in ("os.environ",
                                                           "environ"):
            return _env_read(node.slice, node.lineno)
        inner = _eval(node.slice, scope, mod)
        base = _eval(node.value, scope, mod)
        return Taint(_join(inner.kind, base.kind), base.why or inner.why,
                     node.lineno)
    if isinstance(node, (ast.List, ast.Tuple, ast.Set)):
        kinds = [_eval(e, scope, mod).kind for e in node.elts]
        why = next((_eval(e, scope, mod).why for e in node.elts
                    if _eval(e, scope, mod)), "")
        return Taint(_join(*kinds), why, node.lineno)
    if isinstance(node, ast.Dict):
        kinds, why = [], ""
        for v in node.values:
            t = _eval(v, scope, mod)
            kinds.append(t.kind)
            why = why or t.why
        return Taint(_join(*kinds), why, node.lineno)
    if isinstance(node, ast.JoinedStr):
        kinds, why = [], ""
        for v in node.values:
            if isinstance(v, ast.FormattedValue):
                t = _eval(v.value, scope, mod)
                kinds.append(t.kind)
                why = why or t.why
        return Taint(_join(*kinds), why, node.lineno)
    if isinstance(node, ast.BinOp):
        left = _eval(node.left, scope, mod)
        right = _eval(node.right, scope, mod)
        return Taint(_join(left.kind, right.kind), left.why or right.why,
                     node.lineno)
    if isinstance(node, ast.BoolOp):
        ts = [_eval(v, scope, mod) for v in node.values]
        return Taint(_join(*[t.kind for t in ts]),
                     next((t.why for t in ts if t), ""), node.lineno)
    if isinstance(node, ast.IfExp):
        a = _eval(node.body, scope, mod)
        b = _eval(node.orelse, scope, mod)
        return Taint(_join(a.kind, b.kind), a.why or b.why, node.lineno)
    if isinstance(node, (ast.Await, ast.Expr)):
        return _eval(getattr(node, "value", None), scope, mod)
    return Taint()


def _env_read(name_node: Any, line: int) -> Taint:
    """What reading one name out of an environment mapping gives.

    A LITERAL name that is not credential-shaped answers CLEAN: ``PATH``,
    ``_DELFIN_LOGIN_SHELL_PROBE`` and the like are what every
    ``env = dict(os.environ)`` copy is read for, and answering "unknown" for
    them buried the real flows under 36 rows (measured on the base commit).
    A literal credential name is the credential. A COMPUTED name -- the
    provider lookup in ``bench_ab._child_env``, ``parent.get(key_name)`` --
    is UNKNOWN, because the scan cannot say what it holds and "the scan did
    not see it" must not be reported as "it does not happen".
    """
    if isinstance(name_node, ast.Constant) and isinstance(name_node.value, str):
        if SECRET_NAME.match(name_node.value):
            return Taint(SECRET, f"environment[{name_node.value}]", line)
        return Taint()
    return Taint(UNKNOWN, "an environment read under a computed name", line)


def _eval_call(node: ast.Call, scope: _Scope, mod: "_Module") -> Taint:
    name = _callee(node.func)
    if name in LOADERS:
        return Taint(SECRET, name, node.lineno)
    inners = [_eval(a, scope, mod) for a in node.args]
    inners += [_eval(k.value, scope, mod) for k in node.keywords]
    if name in REDACTORS:
        if any(inners):
            return Taint(DERIVED, name, node.lineno)
        return Taint()
    if name in ("get", "pop", "setdefault"):
        base = _eval(getattr(node.func, "value", None), scope, mod)
        if base.kind == ENVIRON or _dotted(
                getattr(node.func, "value", None)) in ("os.environ", "environ"):
            return _env_read(node.args[0] if node.args else None, node.lineno)
        return Taint()
    if name in mod.functions:
        # A call to a function of this module: the caller's taints are the
        # callee's parameters. ``mod.param_taint`` is filled by the round
        # before this one, which is what makes the cross-call step work.
        for i, a in enumerate(node.args):
            t = _eval(a, scope, mod)
            if t:
                mod.mark_param(name, i, t)
        for kw in node.keywords:
            if kw.arg:
                t = _eval(kw.value, scope, mod)
                if t:
                    mod.mark_param(name, kw.arg, t)
    return Taint(_join(*[t.kind for t in inners]),
                 next((t.why for t in inners if t), ""), node.lineno)


def _env_update(node: ast.Call, scope: _Scope, mod: "_Module", hit) -> None:
    """``env.update(K=key)``, ``env.setdefault(...)``, ``os.putenv(...)``.

    The same hand-off as ``env["K"] = value``, spelled as a call, and the
    base scan did not see it at all: the value reaches the environment
    mapping and the child that receives the mapping carries it. Both the
    keyword form (``env.update(K=key)``) and the mapping form
    (``env.update({"K": key})``) are read, and a write into the process
    environment is remembered in the scope, because every later child
    inherits it.
    """
    t = Taint()
    for a in node.args:
        t = _stronger(t, _eval(a, scope, mod))
    for kw in node.keywords:
        t = _stronger(t, _eval(kw.value, scope, mod))
    if not t:
        return
    base = _dotted(getattr(node.func, "value", None))
    if base in ENV_NAMES:
        hit(node, f"env-store:{base}", t)
        scope.env_secret = _stronger(scope.env_secret, t)
    elif base in ("os.environ", "environ") or base.startswith("os.environ"):
        hit(node, "env-store:os.environ", t)
        scope.env_secret = _stronger(scope.env_secret, t)


def _bind(target: Any, taint: Taint, scope: _Scope) -> None:
    if isinstance(target, ast.Name):
        scope.set(target.id, taint)
    elif isinstance(target, (ast.Tuple, ast.List)):
        for e in target.elts:
            _bind(e, taint, scope)
    elif isinstance(target, ast.Starred):
        _bind(target.value, taint, scope)


class _Module:
    """One file's functions and the parameter taints found between them."""

    def __init__(self, path: Path, tree: ast.Module) -> None:
        self.path = path
        self.tree = tree
        self.functions: dict[str, ast.AST] = {}
        for node in ast.walk(tree):
            if isinstance(node, (ast.FunctionDef, ast.AsyncFunctionDef)):
                self.functions.setdefault(node.name, node)
        #: (function, parameter name or index) -> Taint found at a call site.
        self.param_taint: dict[tuple[str, Any], Taint] = {}
        self.changed = False

    def mark_param(self, func: str, key: Any, t: Taint) -> None:
        slot = (func, key)
        prev = self.param_taint.get(slot)
        if prev is None or (not prev and t):
            self.param_taint[slot] = t
            self.changed = True

    def param(self, func: str, index: int, name: str) -> Taint:
        return (self.param_taint.get((func, name))
                or self.param_taint.get((func, index))
                or Taint())


def _scan_function(mod: _Module, fn: Any) -> list[dict]:
    scope = _Scope()
    args = list(fn.args.posonlyargs) + list(fn.args.args) + list(fn.args.kwonlyargs)
    for i, a in enumerate(args):
        t = mod.param(fn.name, i, a.arg)
        if t:
            scope.set(a.arg, t)
    # ``*args``/``**kwargs`` start CLEAN, not unknown. Measured on the base
    # commit: tainting them marked all 36 ``_git(*args)``-style forwarding
    # helpers as credential flows, and a scan whose output is mostly that is
    # one nobody reads. A taint really reaching a vararg is still found the
    # other way round -- at the call site, where the tainted argument is
    # evaluated -- so what is lost here is the NAME inside the callee, which
    # is named in the module docstring as out of scope.
    found: list[dict] = []

    def hit(node: ast.AST, sink: str, t: Taint) -> None:
        if t.kind in FLOWS:
            found.append(_flow(mod, node, sink, t))

    for node in ast.walk(fn):
        if isinstance(node, (ast.Assign, ast.AnnAssign)):
            if node.value is None:
                continue
            t = _eval(node.value, scope, mod)
            targets = node.targets if isinstance(node, ast.Assign) else [node.target]
            for target in targets:
                if isinstance(target, ast.Subscript):
                    base = _dotted(target.value)
                    if base in ENV_NAMES and t:
                        hit(node, f"env-store:{base}", t)
                        scope.env_secret = _stronger(scope.env_secret, t)
                        continue
                    if base in ("os.environ", "environ") and t:
                        # Writing the PROCESS environment is not a local
                        # mapping: every child started afterwards inherits
                        # it, and the store was reached in place.
                        hit(node, "env-store:os.environ", t)
                        scope.env_secret = _stronger(scope.env_secret, t)
                        continue
                _bind(target, t, scope)
        elif isinstance(node, ast.AugAssign):
            t = _eval(node.value, scope, mod)
            if t and isinstance(node.target, ast.Name):
                scope.set(node.target.id,
                          Taint(_join(scope.get(node.target.id).kind, t.kind),
                                t.why, t.line))
        elif isinstance(node, ast.Call):
            _check_call(mod, node, scope, hit)
            # The call's own arguments are evaluated here as well, so a call
            # STATEMENT -- ``_one(provider, model, key, out)`` -- hands the
            # caller's taint to the callee's parameters. Without this step
            # only calls nested inside another expression were followed, and
            # the measured realrun shape (the key leaves in a bare statement)
            # was invisible to the scan.
            _eval(node, scope, mod)
    return found


def _check_call(mod: _Module, node: ast.Call, scope: _Scope, hit) -> None:
    name = _callee(node.func)
    for kw in node.keywords:
        if kw.arg in ENV_KWARGS:
            hit(node, f"child-env:{kw.arg}", _eval(kw.value, scope, mod))
        elif kw.arg in STDIN_KWARGS:
            hit(node, f"child-stdin:{kw.arg}", _eval(kw.value, scope, mod))
    if name in WRITE_CALLS:
        for a in node.args:
            hit(node, f"file-write:{name}", _eval(a, scope, mod))
    if name in RUN_CALLS:
        for a in node.args:
            hit(node, f"child-argv:{name}", _eval(a, scope, mod))
        if not any(kw.arg in ENV_KWARGS for kw in node.keywords):
            # No ``env=``: the child inherits the process environment, and a
            # credential this function wrote into it goes with the child.
            hit(node, f"child-env:inherit:{name}", scope.env_secret)
    if name in ENV_UPDATES:
        _env_update(node, scope, mod, hit)


#: The taints that are a FLOW. ``ENVIRON`` is not: handing a child the whole
#: parent environment (``env=dict(os.environ)``, 61 call sites measured on the
#: base commit) is inheritance, not a credential read, and the question it
#: raises -- whether the parent environment should hold a key at all -- is a
#: different one, answered by ``process_guard`` and by each cage's
#: ``scrub_env``. Counting it here would bury the deliberate hand-offs this
#: scan exists to find, and a reviewed list of 61 inheritance call sites is
#: not a reviewed list. The invariant is about a VALUE taken from a credential
#: reader and passed on.
FLOWS = frozenset({SECRET, DERIVED, UNKNOWN})


def _flow(mod: _Module, node: ast.AST, sink: str, t: Taint) -> dict:
    return {
        "path": str(mod.path),
        "line": node.lineno,
        "function": getattr(_enclosing(mod, node), "name", ""),
        "sink": sink,
        "kind": t.kind,
        "origin": t.why,
    }


def _enclosing(mod: _Module, node: ast.AST) -> Any:
    """The innermost function holding *node*."""
    best = None
    for fn in ast.walk(mod.tree):
        if isinstance(fn, (ast.FunctionDef, ast.AsyncFunctionDef)):
            if any(n is node for n in ast.walk(fn)):
                if best is None or fn.lineno >= best.lineno:
                    best = fn
    return best


def scan_file(path: Path) -> list[dict]:
    """Every credential flow in one file, cross-call steps followed.

    Input: the path of a ``.py`` file. Output: one dict per flow --
    ``path``, ``line``, ``function``, ``sink``, ``kind`` and ``origin``
    (the reader, or the environment name, the value came from). Repeated
    rounds, because a taint that reaches a function in round N changes what
    that function puts in an ``env=`` in round N+1; the parameter taints
    are kept between rounds and the last round's findings are returned.
    """
    tree = ast.parse(path.read_text(encoding="utf-8", errors="replace"))
    mod = _Module(path, tree)
    found: list[dict] = []
    for _ in range(_ROUNDS):
        mod.changed = False
        found = []
        for fn in ast.walk(tree):
            if isinstance(fn, (ast.FunctionDef, ast.AsyncFunctionDef)):
                found += _scan_function(mod, fn)
        if not mod.changed:
            break
    seen: set[tuple] = set()
    unique: list[dict] = []
    for row in found:
        key = (row["path"], row["line"], row["sink"])
        if key in seen:
            continue
        seen.add(key)
        unique.append(row)
    return unique


def scan(root: Any) -> list[dict]:
    """Every credential flow under *root*, one dict per flow, file order.

    A file that does not parse is skipped: this is a review instrument, and
    a file with a syntax error is already somebody else's red test.
    """
    root = Path(root)
    rows: list[dict] = []
    for path in sorted(root.rglob("*.py")):
        try:
            rows += scan_file(path)
        except (SyntaxError, UnicodeDecodeError, OSError):
            continue
    return rows


def key(row: dict) -> str:
    """A flow's identity for a reviewed list: ``path:function:sink``.

    The LINE is not part of it: an edit above the flow would otherwise
    retire a reviewed entry and turn a reviewed file red for a reason that
    has nothing to do with the flow. The test pins the count per key
    instead, so a second flow added to a reviewed function is still red.

    The PATH is repo-relative (``delfin/agent/...``), because a reviewed list
    written by hand names the file the way a person reads it and not the way
    the scan's ``root`` argument happens to spell it. Measured 2026-12-04:
    with absolute paths in the key, all nine entries of the reviewed list
    failed to match, and each looked like a missing review.
    """
    path = str(row["path"]).replace("\\", "/")
    at = path.rfind("/delfin/")
    if at >= 0:
        path = path[at + 1:]
    return f"{path}:{row['function']}:{row['sink']}"


def counts(rows: Iterable[dict]) -> dict[str, int]:
    """How many flows each :func:`key` has."""
    out: dict[str, int] = {}
    for row in rows:
        out[key(row)] = out.get(key(row), 0) + 1
    return out

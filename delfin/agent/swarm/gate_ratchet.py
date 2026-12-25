"""The values the swarm's gates decide by may only get stricter.

``land._GATE_SELF_PATHS`` refuses a member branch that changes a gate file at
all, the code that reads these values included. That refusal has a person's
off-switch (an empty ``land_gate_self_paths``, the route a gate repair lands
by). This module is the second layer beneath it: whoever switched the file
refusal off, a change that LOOSENS one of the named gate values is refused
unless the person's own settings file names that exact change on that exact
file version.

What it holds and what it does not. It holds the VALUES of :data:`RULES`, read
from the source with ``ast`` (the branch's code never runs here). It does not
hold the code that reads them -- with the file refusal on, that code is a self
path; with it off, a person is landing it -- nor a value changed at run time
from a module that is not a gate file.

What counts as loosening, per :data:`RULES` row:

* ``kept``     -- an entry on the base is gone (a tuple or set; a dict's keys),
  and for a dict, an entry's value changed;
* ``closed``   -- an entry the base did not have was added;
* ``floor``    -- the number went down;  ``ceiling`` -- the number went up;
* ``fraction`` -- a floor that must also stay within (0, 1];
* ``same``     -- the value changed at all;
* ``rule``     -- the function's code changed (its docstring aside).

"Cannot tell" never reads as "not loosened". The head is refused as unreadable
when a ratcheted name is stored, deleted or declared ``global`` anywhere but its
one module-level binding (function bodies, loops, ``with``, walrus and ``match``
targets included), when it is imported, when the file gains a construct that
rebinds names out of sight (``import *``, ``globals``/``vars``/``setattr``/
``exec``/``eval``/``__import__``, ``sys.modules``, ``__dict__``), when a number
is not finite, or when the file is gone.

The allow record is ``agent.swarm.land_gate_ratchet_allow`` in the person's
settings file, read raw (:func:`person_setting`): never through the shipped
defaults, which a landed branch writes. Each key ends in ``@`` and the head
file's digest, so an allowance covers one change on one file version.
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

#: Calls that rebind a module's names without naming them as a target.
_REBINDERS = frozenset({"globals", "vars", "setattr", "delattr", "exec", "eval",
                        "__import__", "locals"})


def _digest(text: str) -> str:
    return hashlib.sha256(text.encode()).hexdigest()[:12]


def _rebinders(tree) -> list[str]:
    """Every construct in *tree* that can rebind a name out of sight, as a
    comparable string; the head may not have one the base did not."""
    out = []
    for node in ast.walk(tree):
        if isinstance(node, ast.ImportFrom) and any(a.name == "*" for a in node.names):
            out.append("import *")
        elif (isinstance(node, ast.Call) and isinstance(node.func, ast.Name)
              and node.func.id in _REBINDERS):
            out.append(node.func.id + "()")
        elif isinstance(node, ast.Attribute) and node.attr in ("modules", "__dict__"):
            out.append("." + node.attr)
    return sorted(out)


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
        at = "@" + _digest(head or "")
        try:
            base_tree = ast.parse(base)
        except SyntaxError:
            continue
        try:
            head_tree = ast.parse(head or "")
        except SyntaxError:
            out.append(f"{path}:*:unreadable (the module does not parse){at}")
            continue
        new_rebinders = list(_rebinders(head_tree))
        for r in _rebinders(base_tree):
            if r in new_rebinders:
                new_rebinders.remove(r)
        if new_rebinders:
            out.append(f"{path}:*:unreadable (adds {new_rebinders[0]}){at}")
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


def branch_refusal(git, wt, fork: str) -> str:
    """Why the branch at ``HEAD`` of *wt* may not land, or ``""``.

    The land check's entry. *git* is the land gate's own ``git`` (the branch's
    code never runs), *fork* the merge base with the base ref. One diff call
    when no rule file changed; a git read that fails refuses, it does not
    clear the branch."""
    paths = sorted({p for p, _, _ in RULES})
    diff = git(["diff", "--name-only", "--no-renames", fork, "HEAD", "--", *paths], wt)
    if diff.returncode != 0:
        return "the gate ratchet cannot read the branch's diff; a person lands it"
    changed = set(diff.stdout.split())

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

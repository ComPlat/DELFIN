"""The values the swarm's gates decide by may only get stricter.

``land._GATE_SELF_PATHS`` refuses a member branch that changes the gate's
files at all. That refusal has a person's off-switch (an empty
``land_gate_self_paths``), and it cannot cover every module that decides what
a wave does: ``compose.py`` is edited by ordinary waves (3 of the last 30
landed swarm PRs), yet its ``REVIEW_FOCUS`` is the list of reviewer roles
every bundle is judged by; ``weakness.py`` and ``review_recall.py`` are the
files of queued swarm work, yet they hold the proposal rule and the recall
bar. This module is the narrower rule beneath both:
whatever the branch is, and whoever switched the file refusal off, a change
that LOOSENS one of the named gate values is refused unless a person's
settings name that exact change.

What counts as loosening, per :data:`RULES` row:

* ``kept``    -- an entry on the base is gone (a tuple or set; a dict's keys);
* ``closed``  -- an entry the base did not have was added;
* ``floor``   -- the number went down;  ``ceiling`` -- the number went up;
* ``same``    -- the value changed at all;
* ``rule``    -- the function's code changed (its docstring aside).

A value is read from the module's source with ``ast``, never imported: the
branch's code does not run here. A name the head binds more than once, binds
to something that is not a literal, or no longer binds is refused as
unreadable -- "cannot tell" must not read as "not loosened".

The allow record is ``agent.swarm.land_gate_ratchet_allow`` in the person's
settings file, which the agent's write gate refuses to every session and a
caged member never sees (its HOME is fresh). It lists the finding keys this
module prints, so an allowance names one change and cannot be reused for the
next one.
"""

from __future__ import annotations

import ast
import copy
import hashlib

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
    # The reviewer roles a bundle is judged by, the rules every builder
    # carries, and the recall the reviewers must reach.
    ("delfin/agent/swarm/compose.py", "REVIEW_FOCUS", "kept"),
    ("delfin/agent/swarm/compose.py", "BUILD_RULES", "kept"),
    ("delfin/agent/swarm/review_recall.py", "THRESHOLD", "floor"),
    # When the weakness loop drafts a wave, and what every draft must carry.
    ("delfin/agent/swarm/weakness.py", "PROPOSE_AFTER", "floor"),
    ("delfin/agent/swarm/weakness.py", "PROPOSE_AFTER_SECURITY", "floor"),
    ("delfin/agent/swarm/weakness.py", "should_propose", "rule"),
    ("delfin/agent/swarm/weakness.py", "ACCEPTANCE", "same"),
    ("delfin/agent/swarm/gate_ratchet.py", "RULES", "kept"),
)

_DEFS = (ast.FunctionDef, ast.AsyncFunctionDef, ast.ClassDef)


def _bindings(body, name: str):
    """Every module-level statement that binds *name* (into ``if``/``try``
    blocks too, never into a function or class body)."""
    for node in body:
        if isinstance(node, _DEFS):
            if node.name == name:
                yield node
            continue
        targets = []
        if isinstance(node, ast.Assign):
            targets = node.targets
        elif isinstance(node, (ast.AnnAssign, ast.AugAssign)):
            targets = [node.target]
        elif isinstance(node, (ast.Import, ast.ImportFrom)):
            if any((a.asname or a.name.split(".")[0]) == name for a in node.names):
                yield node
        for t in targets:
            if any(isinstance(n, ast.Name) and n.id == name for n in ast.walk(t)):
                yield node
        for field in ("body", "orelse", "finalbody", "handlers"):
            yield from _bindings(getattr(node, field, None) or [], name)


def _value(source: str, name: str, kind: str):
    """The value *name* is bound to in *source*; raises ``ValueError``."""
    try:
        found = list(_bindings(ast.parse(source).body, name))
    except SyntaxError as exc:
        raise ValueError("the module does not parse") from exc
    if len(found) != 1:
        raise ValueError(f"bound {len(found)} times")
    node = found[0]
    if kind == "rule":
        if not isinstance(node, (ast.FunctionDef, ast.AsyncFunctionDef)):
            raise ValueError("not a function")
        node = copy.deepcopy(node)
        if (node.body and isinstance(node.body[0], ast.Expr)
                and isinstance(node.body[0].value, ast.Constant)
                and isinstance(node.body[0].value.value, str)):
            node.body = node.body[1:]
        return hashlib.sha256(ast.dump(node).encode()).hexdigest()[:12]
    value = getattr(node, "value", None)
    if not isinstance(node, (ast.Assign, ast.AnnAssign)) or value is None:
        raise ValueError("not a plain assignment")
    if (isinstance(value, ast.Call) and isinstance(value.func, ast.Name)
            and value.func.id in ("frozenset", "set", "tuple") and len(value.args) == 1
            and not value.keywords):
        value = value.args[0]
    try:
        return ast.literal_eval(value)
    except (ValueError, TypeError, SyntaxError, MemoryError, RecursionError) as exc:
        raise ValueError("not a literal") from exc


def _loosened(path: str, name: str, kind: str, old, new) -> list[str]:
    """The finding keys for one rule, ``[]`` when the head is no looser."""
    key = f"{path}:{name}:"
    if kind in ("kept", "closed"):
        if not all(isinstance(v, (tuple, list, set, frozenset, dict)) for v in (old, new)):
            return [key + "unreadable"]
        a, b = (set(old), set(new)) if kind == "kept" else (set(new), set(old))
        return [key + ("-" if kind == "kept" else "+") + str(e)
                for e in sorted(a - b, key=repr)]
    if kind in ("floor", "ceiling"):
        if not all(isinstance(v, (int, float)) and not isinstance(v, bool) for v in (old, new)):
            return [key + "unreadable"]
        worse = new < old if kind == "floor" else new > old
        return [f"{key}{old}->{new}"] if worse else []
    if old == new:          # same, rule: the key carries the new value's digest
        return []
    digest = new if kind == "rule" else hashlib.sha256(repr(new).encode()).hexdigest()[:12]
    return [key + digest]


def findings(show, rules=RULES) -> list[str]:
    """Every loosening between two sides of a branch.

    *show* is ``show(side, path)`` with *side* ``"base"`` or ``"head"``,
    returning the file's text or ``None`` when that side has no such file.
    A rule whose base is missing or unreadable has nothing to ratchet from
    (the file is new); a head that lost what the base had is refused."""
    out: list[str] = []
    sources: dict = {}
    for path, name, kind in rules:
        for side in ("base", "head"):
            if (side, path) not in sources:
                sources[side, path] = show(side, path)
        base, head = sources["base", path], sources["head", path]
        if base is None or base == head:
            continue
        try:
            old = _value(base, name, kind)
        except ValueError:
            continue
        try:
            new = _value(head if head is not None else "", name, kind)
        except ValueError as exc:
            out.append(f"{path}:{name}:unreadable ({exc})")
            continue
        out.extend(_loosened(path, name, kind, old, new))
    return out


def allowed(setting) -> frozenset:
    """The person's allow record: a key, a list of keys, or nothing."""
    if isinstance(setting, str):
        return frozenset({setting.strip()} - {""})
    if isinstance(setting, (list, tuple)):
        return frozenset(str(k).strip() for k in setting if str(k).strip())
    return frozenset()


def branch_refusal(git, wt, fork: str, setting) -> str:
    """Why the branch at ``HEAD`` of *wt* may not land, or ``""``.

    The land check's entry. *git* is the land gate's own ``git`` (the branch's
    code never runs), *fork* the merge base with the base ref, *setting* the
    raw ``land_gate_ratchet_allow`` value. One diff call when no rule file
    changed; a git read that fails refuses, it does not clear the branch."""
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
        left = [f for f in findings(show) if f not in allowed(setting)]
    except RuntimeError as exc:
        return f"the gate ratchet cannot read {exc}; a person lands it"
    if not left:
        return ""
    more = f" (and {len(left) - 1} more)" if len(left) > 1 else ""
    return (f"loosens a gate the swarm runs under: {left[0]}{more} "
            "(agent.swarm.land_gate_ratchet_allow: a person names the change "
            "to let it through)")

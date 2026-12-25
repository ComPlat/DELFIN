"""The bounded-wait ``flock`` acquire loop is built once, in
``delfin.agent.file_lock``.

Three modules grew the same loop (``endpoint_gate._FileLock``,
``daily_quota._FileLock``, ``audit_snapshot._acquire``); the sweep of
2026-12-24 lifted it into ``file_lock.flock_with_deadline``. Copies drift
(had already: one line ran over the width the other kept, poll intervals
differed), so this file walks ``delfin/`` with ``ast`` and fails when the
loop shape appears anywhere outside the owner.

The shape it looks for is the mechanism, not any use of ``flock``: a
non-blocking ``flock`` inside a ``while`` whose ``except`` handler checks
``time.monotonic()`` -- a bounded retry. Single-try ``LOCK_NB`` guards
(watch, rundir, server_record, ...) refuse on busy and carry no deadline;
plain blocking ``flock`` calls wait forever by design. Neither matches,
and neither should: they are different contracts.

The allow-list below holds the owner plus the KEEP sites the package
brief names -- each deadline-loop copy whose *give-up policy* is its own
(proceed unlocked under a lease, raise site-specific swarm text, write a
pid and refuse the dashboard). A new entry needs such a reason, not just
a wish to pass.
"""
from __future__ import annotations

import ast
from pathlib import Path

REPO = Path(__file__).resolve().parent.parent
DELFIN = REPO / "delfin"

OWNER = "agent/file_lock.py::flock_with_deadline"

#: Every place outside the owner that may still carry the loop, with the
#: reason it keeps its own. Keys are "relative/path.py::function".
ALLOWED = {
    "agent/bash_jobs.py::cross_process_lock":
        "give-up action is its own policy: proceed UNLOCKED under a lease "
        "and record the timeout (test_a_lock_that_gave_up_says_so.py); the "
        "helper's bool contract cannot express it",
    "agent/swarm/land_base.py::__enter__":
        "raises swarm-specific 'NOT measured' RuntimeError naming the guard "
        "floor; KEEP per the x-one-place brief",
    "dashboard/git_write.py::dashboard_git_write_lock":
        "writes the holder pid into the file and raises a user-facing "
        "RuntimeError; KEEP per the x-one-place brief",
}

#: The three lifts this package made. On a tree without the merge they are
#: the copies the walk finds -- naming them here is what makes the failure
#: message say WHICH consolidation is missing.
LIFTED = {
    "agent/endpoint_gate.py::__enter__",
    "agent/daily_quota.py::__enter__",
    "agent/audit_snapshot.py::_acquire",
}


def _flock_with_deadline_functions(tree: ast.Module) -> set[str]:
    """Top-level or nested function names whose body contains the loop:
    a ``flock`` call inside a ``try`` whose ``except`` handler also reads
    ``time.monotonic()`` (the deadline check) -- inside a ``while``."""
    found: set[str] = set()
    for node in ast.walk(tree):
        if not isinstance(node, (ast.FunctionDef, ast.AsyncFunctionDef)):
            continue
        for loop in ast.walk(node):
            if not isinstance(loop, ast.While):
                continue
            for trial in ast.walk(loop):
                if not isinstance(trial, ast.Try):
                    continue
                for handler in trial.handlers:
                    flocks = any(
                        isinstance(call, ast.Call)
                        and isinstance(call.func, ast.Attribute)
                        and call.func.attr == "flock"
                        for call in ast.walk(trial))
                    clock = any(
                        isinstance(call, ast.Call)
                        and isinstance(call.func, ast.Attribute)
                        and call.func.attr == "monotonic"
                        for call in ast.walk(handler))
                    if flocks and clock:
                        found.add(node.name)
    return found


def _walk(root: Path) -> set[str]:
    """Every "relpath::function" in ``root`` that carries the loop."""
    hits: set[str] = set()
    for path in sorted(root.rglob("*.py")):
        try:
            tree = ast.parse(path.read_text(encoding="utf-8"))
        except (SyntaxError, UnicodeDecodeError, OSError):
            continue
        rel = str(path.relative_to(root))
        for name in _flock_with_deadline_functions(tree):
            hits.add(f"{rel}::{name}")
    return hits


def test_the_owner_module_defines_the_loop():
    """Red on a tree before the merge: ``file_lock`` is not there yet.

    The owner must actually hold the mechanism -- an empty new module
    would not count as one place.
    """
    src = DELFIN / "agent" / "file_lock.py"
    assert src.is_file(), "the owner module delfin/agent/file_lock.py is gone"
    tree = ast.parse(src.read_text(encoding="utf-8"))
    names = {n.name for n in ast.walk(tree)
             if isinstance(n, (ast.FunctionDef, ast.AsyncFunctionDef))}
    assert "flock_with_deadline" in names
    assert OWNER in _walk(DELFIN), "the owner itself no longer carries the loop"


def test_the_loop_applies_only_in_the_owner_and_the_kept_sites():
    """Red on origin/main: endpoint_gate, daily_quota and audit_snapshot
    each carry their own copy of the loop."""
    found = _walk(DELFIN)
    unexpected = found - {OWNER} - set(ALLOWED)
    assert not unexpected, (
        "flock-with-deadline loop outside its owner: "
        + ", ".join(sorted(unexpected))
        + (" -- the three listed are exactly the copies this package "
           "merged into file_lock" if unexpected & LIFTED else ""))


def test_every_kept_site_still_carries_the_loop():
    """An allow-list row whose copy is gone (merged, renamed, split) is
    dead weight that would silently approve the next copy under that
    name: each row must still name a function the walk finds."""
    stale = set(ALLOWED) - _walk(DELFIN)
    assert not stale, ("allow-list rows name no loop any more; remove "
                       "them: " + ", ".join(sorted(stale)))


def test_a_new_copy_is_caught_by_construction():
    """The walk can fail: a seeded copy in a tree of its own IS found.

    Without this, an instrument that matched nothing would pass
    ``test_the_loop_applies_only_in_the_owner_and_the_kept_sites``
    forever (same guard the duplication census puts on itself).
    """
    seeded = 'import time\nimport fcntl\n\n\ndef my_lock(fd):\n'
    seeded += '    deadline = time.monotonic() + 5\n'
    seeded += '    while True:\n'
    seeded += '        try:\n'
    seeded += '            fcntl.flock(fd, fcntl.LOCK_EX | fcntl.LOCK_NB)\n'
    seeded += '            return True\n'
    seeded += '        except OSError:\n'
    seeded += '            if time.monotonic() >= deadline:\n'
    seeded += '                return False\n'
    seeded += '            time.sleep(0.02)\n'
    probe = _flock_with_deadline_functions(ast.parse(seeded))
    assert probe == {"my_lock"}, "the walk cannot see a copy it is looking for"


def test_a_single_try_guard_is_not_the_mechanism():
    """The shape test refuses is the bounded RETRY, not ``flock`` itself:
    the KEEP single-try guards (watch, rundir, server_record) must not
    match, or the allow-list would have to grow with every refuse-on-busy
    file."""
    one_try = 'import fcntl\n\n\ndef guard(fd):\n'
    one_try += '    try:\n'
    one_try += '        fcntl.flock(fd, fcntl.LOCK_EX | fcntl.LOCK_NB)\n'
    one_try += '    except OSError:\n'
    one_try += '        return False\n'
    one_try += '    return True\n'
    assert _flock_with_deadline_functions(ast.parse(one_try)) == set()
    blocking = 'import fcntl\n\n\ndef wait(fd):\n'
    blocking += '    fcntl.flock(fd, fcntl.LOCK_EX)\n'
    assert _flock_with_deadline_functions(ast.parse(blocking)) == set()


def test_the_three_uses_go_through_the_owner():
    """Red before the merge: each former copy module now CALLS the owner.

    Not a substring — an actual call node to ``flock_with_deadline`` or
    ``flock_blocking`` (or the owner's ``DeadlineLock``, which the gate
    and the quota share instead of a twin class each) inside the lock
    function of each module, so a mention in a docstring proves nothing.
    """
    wanted = {"flock_with_deadline", "flock_blocking", "DeadlineLock"}
    callers = {
        "agent/endpoint_gate.py": "_FileLock",
        "agent/daily_quota.py": "_FileLock",
        "agent/audit_snapshot.py": "_acquire",
    }
    for rel, func in callers.items():
        tree = ast.parse((DELFIN / rel).read_text(encoding="utf-8"))
        node = next((n for n in ast.walk(tree)
                     if isinstance(n, ast.FunctionDef) and n.name == func),
                    None)
        assert node is not None, f"{rel} lost its {func}"
        calls = {c.func.attr for c in ast.walk(node)
                 if isinstance(c, ast.Call)
                 and isinstance(c.func, ast.Attribute)}
        assert calls & wanted, (
            f"{rel}::{func} does not call the owner "
            f"(calls seen: {sorted(calls)})")

"""The safe stale-lock break — rename aside, re-check, put back what a fresh
holder took — lives in ONE function: ``delfin.agent.lock_break.break_stale_lock``.

Three lock kinds (bash job leases, agent-session locks, git ``index.lock``)
legitimately disagree about WHEN a lock is stale — lease age, pid liveness,
lsof — those criteria stay per kind. What must not be copied is the BREAK
STEP: a hand-rolled removal that judges first and unlinks by path afterwards
deletes whatever happens to sit at the path when it runs, including a lock a
live process (or another breaker) claimed a moment ago. That is how the git
index.lock bug worked: a stale judgement, then ``unlink()`` by path.

Two AST rules over ``delfin/``:

* a call that removes a file whose name says it is a lock
  (``lock_path.unlink()``, ``os.unlink(...lock...)``) may appear only in the
  owner module — every other kind reaches removal through the owner;
* the rename-aside + link-back combination (the break step's two syscalls)
  appears in one file only: ``lock_break.py``.

Red on the base tree by the first rule: ``delfin/dashboard/git_write.py``
unlinked ``lock_path`` straight after its (fail-open) judgement.
"""
from __future__ import annotations

import ast
from pathlib import Path

REPO = Path(__file__).resolve().parent.parent
OWNER = "delfin/agent/lock_break.py"

#: Files outside the owner that may still touch a lock file, each with its
#: reason for staying separate (from the package brief / open work).
ALLOWED = {
    "delfin/agent/lock_break.py":
        "the owner: the break step",
    "delfin/agent/bash_jobs.py":
        "the job lease's own release (its holder unlinks its own lease)",
    "delfin/agent/session_store.py":
        "session writer locks: broken by pid liveness, then re-claimed via "
        "link(); wave q-dedup-atomic-writers owns this file's next round",
}


def _removes_a_named_lock(node: ast.AST) -> bool:
    """``x.unlink()`` / ``os.unlink(x)`` / ``os.remove(x)`` where x names a lock."""
    if not isinstance(node, ast.Call):
        return False
    fn = node.func
    name = fn.attr if isinstance(fn, ast.Attribute) else getattr(fn, "id", "")
    if name not in ("unlink", "remove"):
        return False
    if name == "unlink" and not node.args:
        # method form: x.unlink() — judge the receiver
        recv = ast.unparse(fn.value) if isinstance(fn, ast.Attribute) else ""
        return "lock" in recv.lower()
    if node.args:
        return "lock" in ast.unparse(node.args[0]).lower()
    return False


def _violations(path: Path) -> list[str]:
    try:
        tree = ast.parse(path.read_text(encoding="utf-8"))
    except (SyntaxError, UnicodeDecodeError):
        return []
    out = []
    renames = links = 0
    for node in ast.walk(tree):
        if _removes_a_named_lock(node):
            out.append(f"{path.relative_to(REPO)}:{node.lineno} removes a "
                       f"lock-named file: {ast.unparse(node)}")
        if isinstance(node, ast.Call):
            fn = node.func
            fname = fn.attr if isinstance(fn, ast.Attribute) else getattr(fn, "id", "")
            if fname == "rename":
                renames += 1
            elif fname == "link":
                links += 1
    if renames and links and path.relative_to(REPO).as_posix() != OWNER:
        out.append(f"{path.relative_to(REPO)} combines os.rename and os.link: "
                   "the safe break step's two syscalls — call "
                   "lock_break.break_stale_lock instead")
    return out


def test_no_second_copy_of_the_lock_removal_appears():
    found: list[str] = []
    for path in sorted((REPO / "delfin").rglob("*.py")):
        rel = path.relative_to(REPO).as_posix()
        if rel in ALLOWED:
            continue
        found.extend(_violations(path))
    assert not found, (
        "the safe lock-break step must live only in "
        f"lock_break.break_stale_lock:\n" + "\n".join(found))


def test_the_owner_still_holds_the_step():
    """The guard above means something only if the owner really has both
    syscalls — a future refactor that empties it would silently make rule 2
    vacuous."""
    src = (REPO / OWNER).read_text(encoding="utf-8")
    tree = ast.parse(src)
    funcs = {n.name: n for n in ast.walk(tree)
             if isinstance(n, ast.FunctionDef)}
    assert "break_stale_lock" in funcs, "the owner lost its entry point"
    calls = {ast.unparse(n.func) for n in ast.walk(tree) if isinstance(n, ast.Call)}
    assert "os.rename" in calls and "os.link" in calls, sorted(calls)
    assert "unlink" in " ".join(calls), "owner never removes anything"


# ---------------------------------------------------------------------------
# The lease, the step's first caller, breaks exactly as before (green on
# main and here): moving the step into a shared function must not change
# which stale leases it takes.
# ---------------------------------------------------------------------------

def _aged(path: Path, seconds: float) -> None:
    import os
    import time
    then = time.time() - seconds
    os.utime(path, (then, then))


def test_a_stale_empty_lease_is_still_broken(tmp_path):
    """A lease created with O_EXCL and never written (its writer died in
    between) is torn content judged by age; the break must take it, not
    put it back and spin until the deadline."""
    import time

    from delfin.agent import bash_jobs as BJ
    lease = tmp_path / "registry.json.lease"
    lease.write_text("", encoding="utf-8")
    _aged(lease, BJ._LEASE_S * 2)
    got = BJ._take_lease(lease, time.monotonic() + 2.0)
    assert got is not None, "a stale empty lease blocked the registry"
    assert got[0] == lease and got[1] in lease.read_text(encoding="utf-8")


def test_a_stale_written_lease_is_still_broken(tmp_path):
    import json
    import time

    from delfin.agent import bash_jobs as BJ
    lease = tmp_path / "registry.json.lease"
    lease.write_text(json.dumps({"host": "elsewhere", "boot": "", "pid": 1,
                                 "ts": time.time() - BJ._LEASE_S * 2,
                                 "nonce": "old"}), encoding="utf-8")
    _aged(lease, BJ._LEASE_S * 2)
    got = BJ._take_lease(lease, time.monotonic() + 2.0)
    assert got is not None and got[1] != "old"
    assert json.loads(lease.read_text(encoding="utf-8"))["nonce"] == got[1]
    assert not list(tmp_path.glob("*.broken-*")), "the aside copy was left"

"""The daemon pid lock lives in ``delfin/agent/pid_lock.py`` — once.

``bug_watcher`` used to carry a byte-identical copy of ``_pid_alive`` +
``acquire_pid_lock`` + ``release_pid_lock``, and both copies shared the
same two defects: a check-then-write race (two simultaneous starts both
won) and a bare-pid liveness check that a recycled pid survives forever.
Two copies of one mechanism drift, and here they did not even drift —
they were the same bug twice. ``scheduler_daemon`` already delegates to
``job_monitor.acquire_pid_lock``; the lock itself is in ``pid_lock.py``
and ``job_monitor`` delegates to it. This test is the ratchet that keeps
the mechanism that way.

The rule, read from the syntax tree of every file under ``delfin/``:

* a module may DEFINE one of the mechanism names
  (``acquire_pid_lock``, ``release_pid_lock``, ``_pid_alive``,
  ``_judge_pid_lock``, ``pid_lock_running``, ``pid_lock_pid``) only if it
  is the owner ``delfin/agent/pid_lock.py``, or a listed KEEP site, or
  a pure delegation — a body that calls the owner's function and contains
  no reimplementation fingerprint of its own (no ``kill``, no ``unlink``,
  no ``read_text``/``write_text``, no ``json`` — the exact calls that make
  up the claim, the judge and the release);
* no file may call ``<mod>._pid_alive`` on a daemon module: every reader
  of a pid lock judges through ``pid_lock.pid_lock_running`` /
  ``_judge_pid_lock``, so acquire, release and status cannot disagree.

What this deliberately does NOT catch: liveness probes of OTHER records
(flock locks, hidden-process probes, stop sweeps) — those are KEEP SEPARATE
sites in the allow-list or under different names, each judged by its own
module's rule.
"""
from __future__ import annotations

import ast
from pathlib import Path

REPO = Path(__file__).resolve().parent.parent
ROOT = REPO / "delfin"
OWNER = ROOT / "agent" / "pid_lock.py"

#: Names that make up the mechanism: the claim, the release, the liveness
#: question, and the single judge every reader shares.
MECHANISM = {
    "acquire_pid_lock", "release_pid_lock", "_pid_alive",
    "_judge_pid_lock", "pid_lock_running", "pid_lock_pid",
}

#: Files allowed to define a mechanism name outside the owner, with the
#: reason each one is NOT this mechanism's copy.
ALLOW = {
    ROOT / "agent" / "session_store.py":
        "KEEP SEPARATE: acquire_session_lock is the per-SESSION writer "
        "lock (different mechanism, being changed by wave "
        "q-dedup-atomic-writers); its _pid_alive serves that lock's "
        "handover records, not the daemon pid files.",
    ROOT / "agent" / "bash_jobs.py":
        "KEEP SEPARATE: the background-job registry judges its OWN records "
        "(pid + start ticks stored in the registry), not a pid lock file; "
        "_pid_alive there takes the ticks from the caller.",
    ROOT / "agent" / "swarm" / "landing_state.py":
        "KEEP SEPARATE: _pid_alive(marker) reads a wave marker file and "
        "judges it through swarm.wave.alive — the swarm's own mechanism.",
}

#: The calls that make the mechanism what it is. A same-named function
#: outside the owner that contains one of these is a reimplementation,
#: not a delegation.
_REIMPLEMENTATION_MARKS = ("kill", "unlink", "read_text", "write_text",
                           "json")


def _module_files():
    for path in sorted(ROOT.rglob("*.py")):
        if "__pycache__" not in path.parts:
            yield path


def _definitions(path: Path) -> list[ast.FunctionDef]:
    try:
        tree = ast.parse(path.read_text(encoding="utf-8"))
    except (SyntaxError, UnicodeDecodeError):     # pragma: no cover
        return []
    return [n for n in ast.walk(tree)
            if isinstance(n, (ast.FunctionDef, ast.AsyncFunctionDef))
            and n.name in MECHANISM]


def _delegating(fn: ast.FunctionDef) -> bool:
    """True when ``fn`` merely calls the owner's mechanism and implements
    none of it itself."""
    body = ast.dump(fn)
    calls_owner = any(isinstance(c.func, ast.Attribute)
                      and c.func.attr in MECHANISM
                      for c in ast.walk(fn) if isinstance(c, ast.Call))
    return calls_owner and not any(mark in body for mark in
                                   _REIMPLEMENTATION_MARKS)


def test_no_copy_of_the_pid_lock_is_defined_outside_the_owner():
    offenders: list[str] = []
    for path in _module_files():
        if path == OWNER:
            continue
        for fn in _definitions(path):
            if path in ALLOW:
                continue
            if not _delegating(fn):
                offenders.append(
                    f"{path.relative_to(REPO)}:{fn.lineno} defines "
                    f"{fn.name} — a copy of the pid lock. Owner: "
                    "delfin/agent/pid_lock.py::acquire_pid_lock; "
                    "delegates like scheduler_daemon, or add a "
                    "keep-separate reason to ALLOW (a DIFFERENT "
                    "mechanism only).")
    assert not offenders, "\n".join(offenders)


def test_the_allow_list_reasons_name_keep_separate_mechanisms():
    """An allow-list entry is a claim about a DIFFERENT mechanism; a blank
    or reasonless entry is how a copy gets smuggled in.

    The other side of the same rule: the two daemon shims must NOT be in
    the allow-list — they are the mechanism's USERS, and their module
    functions must be pure delegations. RED ON MAIN: bug_watcher's own
    copy of acquire/release implements the lock itself (kill/write_text/
    exists), so its shim fails the delegation check there.
    """
    for path, reason in ALLOW.items():
        assert path.exists(), f"allow-list names a missing file: {path}"
        assert len(reason) > 30 and "KEEP SEPARATE" in reason, (
            f"{path}: an allow-list reason must name the different "
            "mechanism, not just permit the file")
    for shim_name in ("job_monitor.py", "bug_watcher.py", "scheduler_daemon.py"):
        shim = ROOT / "agent" / shim_name
        assert shim not in ALLOW, (
            f"{shim_name} is the lock's user, not a keep-separate "
            "mechanism — it must delegate to the owner")
        defs = {fn.name: fn for fn in _definitions(shim)
                if fn.name in MECHANISM}
        assert defs, f"{shim_name} lost its pid-lock entry point"
        for fn in defs.values():
            assert _delegating(fn), (
                f"{shim_name}:{fn.lineno} {fn.name} implements part of "
                "the pid lock instead of delegating to its owner")


def test_no_reader_judges_a_daemon_pid_through_a_bare_liveness_helper():
    """``_jm._pid_alive`` was the side door: ``daemon_status`` used it to
    judge the pid file WITHOUT the identity, and disagreed with
    ``acquire_pid_lock`` about whether the daemon ran. Every reader goes
    through ``pid_lock_running`` / ``_judge_pid_lock`` now."""
    offenders: list[str] = []
    for path in _module_files():
        try:
            tree = ast.parse(path.read_text(encoding="utf-8"))
        except (SyntaxError, UnicodeDecodeError):     # pragma: no cover
            continue
        for node in ast.walk(tree):
            if (isinstance(node, ast.Attribute)
                    and node.attr == "_pid_alive"
                    and isinstance(node.value, ast.Name)
                    and node.value.id in ("_jm", "_bw", "job_monitor",
                                          "bug_watcher")):
                offenders.append(
                    f"{path.relative_to(REPO)}:{node.lineno} reads "
                    f"{node.value.id}._pid_alive — judge a daemon pid "
                    "lock through pid_lock.pid_lock_running instead")
    assert not offenders, "\n".join(offenders)

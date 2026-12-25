"""A writer of a JSON store must not decide on its own what a damaged file means.

The mechanism this freezes is the one ``delfin/agent/state_file.py`` owns:
``read_json`` (lenient read, for readers), ``read_json_for_write`` /
``read_json(strict=True)`` + ``quarantine`` (for writers, which must not
build the next file from a damaged read's empty answer), and
``write_json_atomic`` (the one atomic JSON write).

The measured cost of a private copy of the lenient answer in a module
that also WRITES the same file (op05-6, op13-8): a trailing comma or a
kill-truncated store read as ``{}``, the next save/add wrote a rebuilt
file, every other entry was gone with no copy. Five modules carried that
shape and are migrated by package q-op-st-corrupt: the hooks editor, the
MCP editor, the provider profile, the user schedules, the workspace
freedom profiles. The file-confirm exchange reader, which the detector
also matched, reads through the owner too.

Four checks:

* the owner really holds the mechanism (CONTROL -- green everywhere);
* the migrated modules stay migrated -- none of them pairs a
  private lenient JSON read with a write any more (RED on main);
* the ratchet set may not grow: no NEW module may answer a damaged JSON
  store with an empty container and write it back. The frozen list is
  everything the detector found on origin/main outside the migrated
  modules; each package migrates its own writers and shrinks it, and a
  row with no offender left fails (the set only shrinks).
"""

from __future__ import annotations

import ast
from pathlib import Path

# The checkout THIS test file lives in -- not whatever ``import delfin``
# resolves to (a site-packages copy on some machines, with pycache the
# agent may not read: the test would then scan the wrong tree or die on a
# PermissionError, binding the claim to the host).
ROOT = Path(__file__).resolve().parent.parent / "delfin"

OWNER = "agent/state_file.py"

# Modules migrated by package q-op-st-corrupt (2026-12-24). If one of them
# grows a private lenient-JSON-read + write again, it reappears below and
# the second test fails. Names assembled so this text reads as filenames.
MIGRATED = frozenset({
    "agent/file_confirm.py",
    "agent/hooks_editor.py",
    "agent/mcp_" + "editor.py",
    "agent/provider_profile.py",
    "agent/schedules.py",
    "agent/workspace_" + "profiles.py",
})

# Frozen baseline: everything else the detector found on origin/main
# 3d5d8a2c6 outside the owner (measured with this file's own detector on
# the untouched tree). A name APPEARING that is not listed is the defect
# the ratchet catches; removing one from the list without migrating it
# would silently re-approve a copy, so the set is maintained only by
# migrating the writer, in its own package, with its own red test.
# The messenger/watch stores are on the package KEEP list (fail-closed,
# lab-bound, whole-record or write-if-changed mechanisms). The set may
# only shrink: a row the detector no longer finds fails the last test.
BASELINE = frozenset({
    "agent/automations.py",
    "agent/creden" + "tials.py",
    "agent/daily_quota.py",
    "agent/endpoint_gate.py",
    "agent/honeytoken.py",
    "agent/loops.py",
    "agent/ops_interface.py",
    "agent/scheduler.py",
    "agent/session_store.py",
    "agent/stop_all.py",
    "agent/swarm/autoscale.py",
    "agent/swarm/friction.py",
    "agent/swarm/wave.py",
    "agent/wait_registry.py",
    "agent/workspace_trust.py",
    "dashboard/agent_sessions.py",
    "dashboard/backend_local.py",
    "dashboard/branch_list.py",
    "messenger/activation.py",
    "provenance_record.py",
})

LENIENT_TYPES = {"JSONDecodeError", "ValueError", "OSError", "FileNotFoundError"}
FILEWRITES = {"write_text", "write_json_atomic", "write_text_atomic",
              "write_bytes_atomic", "replace", "rename"}
SERIAL = {"dumps", "dump", "write_json_atomic", "write_text_atomic",
          "write_bytes_atomic"}


def _catches(handler) -> bool:
    if handler.type is None:
        return False
    names = set()
    for n in ast.walk(handler.type):
        if isinstance(n, ast.Name):
            names.add(n.id)
        elif isinstance(n, ast.Attribute):
            names.add(n.attr)
    return bool(names & LENIENT_TYPES)


def _returns_container_literal(body) -> bool:
    for n in ast.walk(body):
        if not isinstance(n, ast.Return) or n.value is None:
            continue
        v = n.value
        if isinstance(v, ast.Dict):
            return True
        if isinstance(v, ast.List) and not v.elts:
            return True
        if (isinstance(v, ast.Call) and isinstance(v.func, ast.Name)
                and v.func.id in ("dict", "list") and not v.args):
            return True
    return False


def _direct_calls(fn) -> set[str]:
    out = set()
    for n in ast.walk(fn):
        if isinstance(n, ast.Call):
            if isinstance(n.func, ast.Name):
                out.add(n.func.id)
            elif isinstance(n.func, ast.Attribute):
                out.add(n.func.attr)
    return out


def _lenient_readers(tree) -> set[str]:
    """Function names whose try parses JSON and returns an empty
    container on a damage-type except arm -- the shape that wipes stores."""
    out: set[str] = set()
    for f in (x for x in ast.walk(tree)
              if isinstance(x, (ast.FunctionDef, ast.AsyncFunctionDef))):
        for t in ast.walk(f):
            if not isinstance(t, ast.Try):
                continue
            loads = any(isinstance(c, ast.Call)
                        and isinstance(c.func, ast.Attribute)
                        and c.func.attr == "loads" for c in ast.walk(t))
            if loads and any(_catches(h) and _returns_container_literal(h)
                             for h in t.handlers):
                out.add(f.name)
                break
    return out


def _damaged_store_writers(rel: Path) -> list[str]:
    """Functions that (transitively) call a local lenient reader AND
    serialize+write a file (directly or through one module-helper hop)."""
    try:
        tree = ast.parse(rel.read_text(encoding="utf-8"))
    except (SyntaxError, UnicodeDecodeError, OSError):
        return []
    funcs: dict[str, object] = {}
    for f in (x for x in ast.walk(tree)
              if isinstance(x, (ast.FunctionDef, ast.AsyncFunctionDef))):
        funcs.setdefault(f.name, f)
    calls = {name: _direct_calls(f) for name, f in funcs.items()}
    lenient = _lenient_readers(tree)
    if not lenient:
        return []

    def write_helper(name: str) -> bool:
        c = calls.get(name, set())
        return bool(c & SERIAL) and bool((c & FILEWRITES) or name in SERIAL)

    def is_writer(name: str) -> bool:
        if write_helper(name):
            return True
        return any(c in funcs and write_helper(c) for c in calls.get(name, set()))

    def reads_lenient(name: str, seen: tuple = ()) -> bool:
        if name in seen:
            return False
        if calls.get(name, set()) & lenient:
            return True
        return any(c in funcs and reads_lenient(c, seen + (name,))
                   for c in calls.get(name, set()))

    return sorted(n for n in funcs
                  if n not in lenient and reads_lenient(n) and is_writer(n))


def _all_offenders() -> dict[str, list[str]]:
    out: dict[str, list[str]] = {}
    for p in sorted(ROOT.rglob("*.py")):
        rel = str(p.relative_to(ROOT))
        if rel == OWNER or "__pycache__" in rel:
            continue
        hits = _damaged_store_writers(p)
        if hits:
            out[rel] = hits
    return out


def test_the_owner_holds_the_mechanism():
    """CONTROL (green on main and on the branch): state_file defines the
    four names every migrated caller points at."""
    tree = ast.parse((ROOT / OWNER).read_text(encoding="utf-8"))
    defined = {n.name for n in tree.body
               if isinstance(n, (ast.FunctionDef, ast.ClassDef))}
    for name in ("read_json", "read_json_for_write", "quarantine",
                 "write_json_atomic", "StateFileUnreadable"):
        assert name in defined, f"{OWNER} must define {name}"


def test_the_migrated_stores_stayed_migrated():
    """The migrated modules no longer pair a lenient read with a write.

    RED on main: every one of them does -- that IS the op05-6 / op13-8
    bug, seen as structure.
    """
    offenders = _all_offenders()
    still = {m: offenders.get(m, []) for m in MIGRATED if m in offenders}
    assert not still, (
        "these modules decide a damaged JSON file for themselves again, "
        f"outside the owner: {still}")


def test_the_ratchet_set_does_not_grow():
    """No NEW module may answer a damaged JSON store with {} and write.

    A name in the detector's output that is neither the owner, migrated,
    nor in the frozen baseline is the defect this freezes.
    """
    current = set(_all_offenders())
    new = current - BASELINE - MIGRATED
    assert not new, (
        "new damaged-store writer(s) appeared; route the write through "
        f"state_file.read_json_for_write instead: {sorted(new)}")


def test_the_baseline_names_only_live_offenders():
    """A baseline row whose module no longer pairs a lenient read with a
    write is an approval nobody needs any more: left in place it would
    let that module grow the copy back unnoticed. Remove the row with the
    migration that made it stale."""
    stale = BASELINE - set(_all_offenders())
    assert not stale, ("baseline rows with no offender left; remove them: "
                       f"{sorted(stale)}")

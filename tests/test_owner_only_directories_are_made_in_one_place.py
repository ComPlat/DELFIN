"""Owner-only directory creation lives in ``state_paths.ensure_dir``.

The mechanism: a function that CREATES a directory and ``chmod``s that
same target to 0o700 ("mkdir + chmod 0700"). Hand-rolled copies of it
drift: ``mkdir(mode=)`` applies only to a fresh directory, the chmod is
sometimes skipped, sometimes bare-raising, sometimes swallowing errors,
and none of the copies tightened ``~/.delfin`` above them. The owner —
``delfin.agent.state_paths.ensure_dir`` / ``ensure_dir_strict`` — does
all of that once; the wave moved five writers onto it (window_state,
turn_record, kept_agent_sessions, trash_paths, benchmark).

These checks keep it that way:

* the pair idiom may not appear in a file outside the allow-list (a new
  copy fails here, with its file and function named);
* the allow-list is EXACTLY the measured debt set — an entry whose copy
  has since been merged fails too, so the list shrinks with the work and
  cannot rot;
* the five moved files stay merged: none of them may show the pair idiom
  OR a creation that carries mode 0o700 directly (the window_state shape,
  which the pair scan alone would miss), and each still reaches the
  owner through an import.

The allow-list below holds each pre-existing copy the package q-op-pa-
ensure was NOT allowed to touch (HANDS OFF files and sites owned by other
sessions), one line each with its reason. Deviation, stated: the sweep's
KEEP list did not exhaust the measured population — the extra files are
here because a one-place test that fails on another package's debt
would keep CI red over files this change may not open.

The scan FAILS CLOSED: a file in delfin/ that cannot be read or parsed
aborts the check instead of passing silently (files on the repository's
own secret deny-list are skipped — those are unreadable by design).
"""

from __future__ import annotations

import ast
from pathlib import Path

import pytest

REPO = Path(__file__).resolve().parent.parent
TARGET = REPO / "delfin"

OWNER = "delfin/agent/state_paths.py"

#: file -> reason this copy may exist (measured on the branch; each is a
#: debt another session owns or a KEEP site with a different mechanism).
ALLOWED = {
    # KEEP sites named by the sweep, with the mechanism that keeps them:
    "delfin/agent/service/rundir.py":
        "ensure_runtime_dir: tmux rule, refuses symlink/other-owner dirs",
    "delfin/agent/cli_gate.py":
        "write_state: bare chmod whose error result the hook reads",
    "delfin/agent/approval_code.py":
        "ensure_codes_dir: returns None on failure (None-result contract)",
    "delfin/agent/memory_store.py":
        "_private_dir: per-level chmod loop, documented idiom",
    "delfin/cli_voila.py":
        "_secure_cache_dir: XDG cache outside ~/.delfin",
    # Pre-existing copies outside this package's file set (measured
    # 2026-12-25; each merges when its own owner session does):
    "delfin/agent/change_journal.py":
        "wave q-dedup-atomic-writers' file (HANDS OFF here)",
    "delfin/agent/pending_changes.py":
        "wave q-dedup-atomic-writers' file (HANDS OFF here)",
    "delfin/dashboard/session.py":
        "wave q-dedup-atomic-writers' file (HANDS OFF here)",
    "delfin/agent/where.py": "open PR #1472's file",
    "delfin/agent/swarm/job.py": "open PR #1472's file",
    "delfin/agent/change_requests.py": "pre-existing, not this package's site",
    "delfin/agent/checkpoints.py": "pre-existing, not this package's site",
    "delfin/agent/code_mode.py": "pre-existing, not this package's site",
    "delfin/agent/credentials.py": "secret store, its own hardening path",
    "delfin/agent/exchange.py": "pre-existing, not this package's site",
    "delfin/agent/file_confirm.py": "pre-existing, not this package's site",
    "delfin/agent/friction_report.py": "pre-existing, not this package's site",
    "delfin/agent/knowledge_share.py": "pre-existing, not this package's site",
    "delfin/agent/schedules.py": "pre-existing, not this package's site",
    "delfin/agent/terminal_confirm.py": "pre-existing, not this package's site",
    "delfin/agent/trust_store.py": "pre-existing, not this package's site",
    "delfin/agent/workspace_profiles.py": "pre-existing, not this package's site",
    "delfin/dashboard_job.py": "pre-existing, not this package's site",
    "delfin/lab/store.py": "pre-existing, not this package's site",
    "delfin/messenger/pairing.py": "pre-existing, not this package's site",
    "delfin/messenger/rootless.py": "pre-existing, not this package's site",
}

#: The five writers this package moved onto the owner. They must show
#: NEITHER the pair idiom nor a mode=0o700 creation, and must reach the
#: owner by import.
MOVED = (
    "delfin/dashboard/window_state.py",
    "delfin/dashboard/turn_record.py",
    "delfin/dashboard/kept_agent_sessions.py",
    "delfin/agent/trash_paths.py",
    "delfin/agent/benchmark.py",
)


def _create_target(n: ast.Call) -> str | None:
    """The created path of a mkdir/makedirs call, as source text."""
    f = n.func
    if not isinstance(f, ast.Attribute):
        return None
    if f.attr == "mkdir":
        callee = f.value
        if isinstance(callee, ast.Name) and callee.id == "os":
            return ast.unparse(n.args[0]) if n.args else None
        return ast.unparse(callee)
    if f.attr == "makedirs" and n.args:
        return ast.unparse(n.args[0])
    return None


def _call_name(n: ast.Call) -> str:
    return (n.func.attr if isinstance(n.func, ast.Attribute)
            else getattr(n.func, "id", ""))


def _mode_is_700(n: ast.Call) -> bool:
    if any(isinstance(a, ast.Constant) and a.value == 0o700 for a in n.args):
        return True
    return any(k.arg == "mode" and isinstance(k.value, ast.Constant)
               and k.value.value == 0o700 for k in n.keywords)


def _copies_in(tree: ast.AST) -> list[tuple[str, str]]:
    """(function, rule) for every copy of the mechanism in one module.

    rule "b": creates target X AND chmods X to 0700 in the same function.
    rule "a" (moved-file guard only): a creation that carries mode 0700.
    """
    pairs, mode_creations = [], []
    for fn in ast.walk(tree):
        if not isinstance(fn, (ast.FunctionDef, ast.AsyncFunctionDef)):
            continue
        made, chmodded, created700 = set(), set(), set()
        for n in ast.walk(fn):
            if not isinstance(n, ast.Call):
                continue
            name = _call_name(n)
            is700 = _mode_is_700(n)
            if name in ("mkdir", "makedirs"):
                t = _create_target(n)
                if t:
                    made.add(t)
                    # os.mkdir(name, 0o700, dir_fd=fd) is a link-safe
                    # mkdirat ensure_dir cannot express (trash_paths'
                    # make_day/drop_dir); it is not the moved mechanism.
                    if is700 and not any(k.arg == "dir_fd"
                                         for k in n.keywords):
                        created700.add(t)
            if name == "chmod" and is700 and n.args:
                callee = getattr(n.func, "value", None)
                if (isinstance(callee, ast.Name)
                        and callee.id not in ("os", "state_paths")):
                    chmodded.add(ast.unparse(callee))     # X.chmod(0o700)
                else:
                    chmodded.add(ast.unparse(n.args[0]))  # os.chmod(X, 0o700)
        if made & chmodded:
            pairs.append((fn.name, "b"))
        if created700:
            mode_creations.append((fn.name, "a"))
    return pairs, mode_creations


def _scan(root: Path):
    """(copies per module, modules the scan could not read).

    Fails closed: an unreadable or unparsable module raises rather than
    being skipped — except the repository's own secret-deny-list names,
    which the sandbox hides by design (their readability differs between
    a working tree and a plain extraction, so they are reported as
    skipped rather than passed or failed)."""
    out: dict[str, tuple[list, list]] = {}
    skipped: set[str] = set()
    for path in sorted(root.rglob("*.py")):
        rel = path.relative_to(REPO).as_posix()
        try:
            text = path.read_text(encoding="utf-8")
        except PermissionError as exc:
            # The repository's own secret deny-list hides a few names from
            # every agent sandbox (credentials.*, *.key, .env*, *.pem).
            # That is by design, not an anomaly: only THOSE names may be
            # skipped, and only on a permission refusal. Any other module
            # that cannot be read fails the check closed.
            from fnmatch import fnmatch
            name = rel.rsplit("/", 1)[-1]
            if not any(fnmatch(name, g) for g in
                       ("credentials.*", "*.key", ".env*", "*.pem")):
                raise AssertionError(
                    f"one-place scan could not read {rel} ({exc}); the "
                    "check must not pass over a module it cannot see") from exc
            skipped.add(rel)
            continue
        except OSError as exc:
            raise AssertionError(
                f"one-place scan could not read {rel} ({exc}); the check "
                "must not pass over a module it cannot see") from exc
        try:
            tree = ast.parse(text)
        except SyntaxError as exc:
            raise AssertionError(
                f"one-place scan could not parse {rel}: {exc}") from exc
        pairs, mode700 = _copies_in(tree)
        if pairs:
            out[rel] = (pairs, mode700)
    return out, skipped


def test_the_pair_idiom_appears_nowhere_outside_the_allow_list():
    found, _skipped = _scan(TARGET)
    offenders = sorted(f for f in found if f not in ALLOWED)
    assert not offenders, (
        "mkdir + chmod 0700 outside the owner (use state_paths.ensure_dir "
        "/ ensure_dir_strict instead): "
        + "; ".join(
            "%s::%s" % (f, fn) for f in offenders
            for (fn, _rule) in found[f][0]))


def test_the_allow_list_matches_the_measured_population_exactly():
    found, skipped = _scan(TARGET)
    stale = sorted(f for f in ALLOWED if f not in found and f not in skipped)
    assert not stale, (
        "allow-list entries whose copy no longer exists — merged work "
        "must be deleted from the list here: " + ", ".join(stale))
    # RED ON MAIN: the five moved writers still hand-roll the pair idiom
    # there (benchmark.py's write_run, trash_paths' state dir, ...), so
    # the measured population includes them; on the branch they are
    # merged into state_paths.ensure_dir/ensure_dir_strict and the
    # population no longer carries any MOVED file.
    merged_again = sorted(f for f in found if f in MOVED)
    assert not merged_again, (
        "moved writers still hand-roll owner-only creation — call the "
        "owner instead: " + ", ".join(merged_again))


@pytest.mark.parametrize("rel", MOVED)
def test_a_moved_writer_stays_merged(rel):
    path = REPO / rel
    tree = ast.parse(path.read_text(encoding="utf-8"))
    pairs, mode700 = _copies_in(tree)
    assert not pairs and not mode700, (
        f"{rel} hand-rolls owner-only creation again "
        f"(pair: {pairs}, mode-0700 creation: {mode700}) — call the "
        "owner instead")
    text = path.read_text(encoding="utf-8")
    assert ("ensure_dir" in text and "state_paths" in text), (
        f"{rel} no longer reaches state_paths.ensure_dir at all")


def test_the_owner_still_owns_both_variants():
    tree = ast.parse((REPO / OWNER).read_text(encoding="utf-8"))
    defs = {n.name for n in ast.walk(tree)
            if isinstance(n, ast.FunctionDef)}
    assert {"ensure_dir", "ensure_dir_strict", "_chmod",
            "_tighten_state_root_above"} <= defs, (
        "the owner's pair split is gone; callers moved onto it would "
        "silently lose the raising contract")

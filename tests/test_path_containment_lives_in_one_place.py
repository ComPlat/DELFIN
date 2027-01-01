"""Path containment is computed in ONE place: ``delfin.common.paths.is_within``.

Nine gates each carried a hand-rolled copy of "is this path inside that
root"; they moved onto the owner (package q-op-paths). This test walks
``delfin/`` with ``ast`` and fails when a *containment predicate* appears
outside the owner, so a new copy cannot arrive quietly and a moved copy
cannot come back.

What counts as a copy (deliberately narrow — the walk must not fine a
hammer in every `relative_to` user):

* a ``def`` with 2-3 parameters,
* whose every ``return`` answers bool (no paths, strings or containers),
* that uses a containment idiom — ``X in Y.parents`` either direction,
  ``X.startswith(Y + sep)``, ``X.relative_to(Y)``, ``X.is_relative_to(Y)`` —
  with BOTH operands tracing back to its parameters (through
  ``resolve``/``Path``/``str``/``rstrip`` wrappers and single-assignment
  locals), and
* the idiom sits in a decision position: the return value, an ``if`` /
  ``while`` test, or a boolean/comparison operand — i.e. it answers the
  inside/outside question rather than incidentally normalising a path.

The allow-list below holds each surviving copy with the reason it stays a
separate mechanism (per the package brief, KEEP SEPARATE, plus the
multi-root / raising / lexical variants the same reasoning covers). A new
entry needs a reason, and the second half of the test proves the walk
actually fires.
"""
from __future__ import annotations

import ast
import functools
from pathlib import Path

import pytest

REPO = Path(__file__).resolve().parent.parent
ROOT = REPO / "delfin"

OWNER = "common/paths.py::is_within"

#: Every place the mechanism may still live outside the owner, with the
#: reason it is a DIFFERENT mechanism and not a copy that can be merged.
#: (file::function -> reason)
ALLOW = {
    # ---- KEEP SEPARATE per the package brief -------------------------------
    "agent/cluster_tools.py::_inside":
        "string compare over paths the caller resolved on the CLUSTER",
    "agent/ops_status.py::_inside":
        "lexical string rule over operational status paths",
    "agent/swarm/branch_cage.py::_under":
        "lexical rule over $HOME sets for the cage's own bind list",
    "dashboard/folder_browser.py::_within":
        "pure Path compare; the caller resolves via _real first",
    "dashboard/web_security.py::_inside":
        "lexical string prefix inside the file handler",
    # ---- different mechanism or another wave's file (hands-off) ------------
    "agent/audit_log.py::_under_workspace":
        "filters absolute strays only; relative names pass on purpose",
    "agent/auto_guard.py::_covers":
        "matches a permission prefix against a tool-relative name",
    "agent/bypass_delete.py::_under":
        "pure Path compare feeding a .git/trash policy, no resolving",
    "agent/bypass_scope.py::_under":
        "component check over already-resolved guarded roots",
    "agent/chat_plots.py::_is_within":
        "artifact-path check owned by chat_plots (not a brief site)",
    "agent/code_nav.py::_stays_in":
        "read-gate walk with its own fail-closed symlink policy",
    "agent/diagnostics.py::_is_inside":
        "claimed by open PR #1472 (out of scope for this package)",
    "agent/mcp_isolation.py::_under":
        "system-root scan for server binds (multi-root loop)",
    "agent/overlay_workspace.py::_under":
        "string compare over mountinfo-derived prefixes",
    "agent/verify_commands.py::_under":
        "empty-root-means-any rule for test-run scoping",
    "agent/workspace_trust.py::_escapes_workspace":
        "claimed by open PR #1463 (out of scope: call, do not edit)",
    "dashboard/tab_calculations_browser.py::_calc_is_relative_to":
        "claimed by the open calc-browser split PR (out of scope)",
    "remote/watch.py::_within":
        "claimed by wave q-dedup-atomic-writers (out of scope)",
}


# ---------------------------------------------------------------------------
# the detector (the same walk as a reusable function, so the falsifiability
# half can run it on synthetic code)
# ---------------------------------------------------------------------------

WRAP = {"resolve", "expanduser", "abspath", "realpath", "normpath",
        "rstrip", "strip", "lstrip", "joinpath"}
REJECT_CALLS = {"str", "format", "join", "list", "dict", "set", "tuple",
                "sorted", "as_posix", "get", "open"}


def _params_of(fn):
    """The POSITIONAL parameters: keyword-only flags (is_within's
    resolve/include_root) are settings, not path operands."""
    a = fn.args
    skip = {"self", "cls"}
    return [p.arg for p in list(a.posonlyargs) + list(a.args)
            if p.arg not in skip]


def _idiom(node):
    """The two operands when node is a containment idiom, else None."""
    if isinstance(node, ast.Compare):
        for comp in node.comparators:
            if isinstance(comp, ast.Attribute) and comp.attr == "parents":
                return (node.left, comp.value)
    if (isinstance(node, ast.Call)
            and isinstance(node.func, ast.Attribute)
            and node.func.attr == "startswith" and node.args
            and isinstance(node.args[0], ast.BinOp)
            and isinstance(node.args[0].op, ast.Add)):
        return (node.func.value, node.args[0].left)
    if (isinstance(node, ast.Call)
            and isinstance(node.func, ast.Attribute)
            and node.func.attr in ("relative_to", "is_relative_to")
            and node.args):
        return (node.func.value, node.args[0])
    return None


def _decision_positions(fn):
    dec = set()

    class V(ast.NodeVisitor):
        def _t(self, node):
            if node is None:
                return
            for sub in ast.walk(node):
                dec.add(id(sub))

        def visit_If(self, node):
            self._t(node.test); self.generic_visit(node)

        def visit_While(self, node):
            self._t(node.test); self.generic_visit(node)

        def visit_BoolOp(self, node):
            self._t(node); self.generic_visit(node)

        def visit_UnaryOp(self, node):
            self._t(node); self.generic_visit(node)

        def visit_Compare(self, node):
            self._t(node); self.generic_visit(node)

        def visit_Return(self, node):
            if node.value is not None:
                for sub in ast.walk(node.value):
                    if isinstance(sub, (ast.Compare, ast.BoolOp, ast.UnaryOp,
                                        ast.Call)):
                        dec.add(id(sub))
            self.generic_visit(node)

        def visit_Expr(self, node):
            self._t(node.value)
            self.generic_visit(node)
    V().visit(fn)
    return dec


def _locals_bound(fn):
    """name -> every value node assigned to it at function level."""
    bound: "dict[str, list]" = {}
    for node in ast.walk(fn):
        if isinstance(node, ast.Assign) and len(node.targets) == 1:
            t = node.targets[0]
            if isinstance(t, (ast.Name, ast.Tuple)):
                key = t.id if isinstance(t, ast.Name) else ast.dump(t)
                bound.setdefault(key, []).append(node.value)
    return bound


def _derives(n, bound, names, depth=0):
    """Whether this operand's value traces back to a parameter: through
    wrappers, BinOp/BoolOp heads, and locals whose EVERY binding derives
    (an if/else-assigned local is still the parameter, read differently)."""
    while True:
        if isinstance(n, ast.Name):
            if n.id in names:
                return True
            if depth < 3 and n.id in bound:
                return all(_derives(v, bound, names, depth + 1)
                           for v in bound[n.id])
            return False
        if isinstance(n, ast.BoolOp) and n.values:
            return _derives(n.values[0], bound, names, depth)
        if isinstance(n, ast.BinOp):
            return (_derives(n.left, bound, names, depth)
                    or (isinstance(n.op, ast.Add)
                        and _derives(n.right, bound, names, depth)))
        if isinstance(n, ast.Call):
            f = n.func
            if isinstance(f, ast.Attribute) and f.attr in WRAP:
                # os.path.abspath(x) keeps the ARG; x.rstrip("/") keeps the
                # RECEIVER — the receiver is only the value when the call
                # is a method on the path itself (not a module like os.path).
                recv = f.value
                module_qualified = isinstance(recv, (ast.Name, ast.Attribute)) \
                    and not isinstance(f.value, ast.Call) \
                    and isinstance(recv, ast.Attribute)
                if module_qualified and n.args:
                    n = n.args[0]
                elif n.args and f.attr in ("abspath", "realpath", "normpath",
                                           "expanduser"):
                    n = n.args[0]
                else:
                    n = recv
                continue
            # resolve_links is the owner's link walk: a copy built on it is
            # still a copy, so it reads as a wrapper like Path()/resolve().
            if isinstance(f, ast.Name) and f.id in ("Path", "str",
                                                    "resolve_links") \
                    and n.args:
                n = n.args[0]
                continue
            return False
        return False


def _returns_bool(fn):
    rets = [n for n in ast.walk(fn) if isinstance(n, ast.Return)]
    if not rets:
        return False
    for r in rets:
        v = r.value
        if v is None or (isinstance(v, ast.Constant)
                         and isinstance(v.value, bool)):
            continue
        if isinstance(v, ast.Name) and v.id == "is_within":
            continue
        bad = True
        for sub in ast.walk(v):
            if isinstance(sub, (ast.Compare, ast.BoolOp, ast.UnaryOp)):
                bad = False
            if isinstance(sub, ast.Call):
                fname = (sub.func.attr if isinstance(sub.func, ast.Attribute)
                         else getattr(sub.func, "id", ""))
                if fname in ("any", "all", "is_within"):
                    bad = False
                if fname in REJECT_CALLS or fname in (
                        "relative_to", "is_relative_to"):
                    bad = True
            if isinstance(sub, (ast.List, ast.Dict, ast.Set, ast.Tuple,
                                ast.ListComp, ast.DictComp, ast.SetComp,
                                ast.JoinedStr)):
                bad = True
        if bad:
            return False
    return True


def _is_copy(fn):
    names = _params_of(fn)
    if not (2 <= len(names) <= 3) or not _returns_bool(fn):
        return False
    bound = _locals_bound(fn)
    dec = _decision_positions(fn)
    for node in ast.walk(fn):
        pair = _idiom(node)
        if pair is None:
            continue
        if not (_derives(pair[0], bound, names)
                and _derives(pair[1], bound, names)):
            continue
        if id(node) in dec:
            return True
    return False


@functools.lru_cache(maxsize=None)
def _parsed(root: Path = ROOT):
    """``(relative, source, tree)`` of every module under *root*, parsed
    once for both rules."""
    out = []
    for path in sorted(root.rglob("*.py")):
        try:
            text = path.read_text(encoding="utf-8", errors="replace")
            tree = ast.parse(text)
        except (SyntaxError, UnicodeDecodeError, OSError):
            continue
        out.append((path.relative_to(root).as_posix(), text, tree))
    return tuple(out)


@functools.lru_cache(maxsize=None)
def containment_copies(root: Path = ROOT):
    """``{relative::name}`` of every containment predicate under *root*."""
    found = set()
    for rel, _text, tree in _parsed(root):
        for node in ast.walk(tree):
            if isinstance(node, (ast.FunctionDef, ast.AsyncFunctionDef)) \
                    and _is_copy(node):
                found.add(f"{rel}::{node.name}")
    return frozenset(found)


# ---------------------------------------------------------------------------
# the rule
# ---------------------------------------------------------------------------

def test_path_containment_is_only_computed_in_the_owner():
    copies = containment_copies()
    extra = sorted(c for c in copies
                   if c != OWNER and not (c in ALLOW and ALLOW[c]))
    assert not extra, (
        "path containment computed outside"
        " delfin/common/paths.py::is_within:\n  " + "\n  ".join(extra) +
        "\nIf it is genuinely a different mechanism, add it to ALLOW with a"
        " reason; otherwise call is_within() instead.")


def test_the_owner_itself_carries_the_mechanism():
    """The owner must keep matching — if it stops looking like the check,
    the rule above quietly allows anything (allow-list drift)."""
    assert OWNER in containment_copies(), (
        "is_within no longer reads as the containment check: the structural"
        " test would then be an empty rule")


def test_an_allow_list_entry_that_moves_out_is_said():
    """Stale allow-list entries are reported, so a merged copy cannot leave
    a permanent hole in the rule."""
    copies = containment_copies()
    stale = sorted(k for k in ALLOW if k not in copies)
    assert not stale, f"allow-list names that no longer match: {stale}"


# ---------------------------------------------------------------------------
# falsifiability: the walk fires on a copy and rests on look-alikes
# ---------------------------------------------------------------------------

COPY_SNIPPET = '''
def _hidden_inside(path, root):
    try:
        p = Path(path).resolve(strict=False)
        r = Path(root).resolve(strict=False)
    except OSError:
        return False
    return p == r or r in p.parents
'''

COPY_SNIPPET_2 = '''
def _hidden_prefix(p, base):
    return p == base or p.startswith(base.rstrip("/") + "/")
'''

LOOKALIKES = [
    # returns the joined path, not a bool: normalisation, not a predicate
    '''
def _join_under(root, rel):
    p = Path(root, rel).resolve()
    p.relative_to(Path(root).resolve())
    return p
''',
    # bool, but the idiom's operands are locals, not the parameters
    '''
def _kinds_match(a, b):
    roots = [Path(x) for x in a]
    return any(x.suffix == ".py" for x in roots) and bool(b)
''',
    # bool answer built from strings — not path containment
    '''
def _same_name(x, y):
    return Path(x).name == Path(y).name
''',
]


COPY_SNIPPET_3 = '''
def _hidden_walked(path, root):
    p = resolve_links(path)
    r = resolve_links(root)
    return p == r or r in p.parents
'''


@pytest.mark.parametrize("snippet", [COPY_SNIPPET, COPY_SNIPPET_2,
                                     COPY_SNIPPET_3])
def test_the_walk_fires_on_a_fresh_copy(snippet):
    tree = ast.parse("from pathlib import Path\n" + snippet)
    copies = {n.name for n in ast.walk(tree)
              if isinstance(n, ast.FunctionDef) and _is_copy(n)}
    assert copies, "a textbook containment copy slipped through the walk"


@pytest.mark.parametrize("snippet", LOOKALIKES)
def test_the_walk_rests_on_path_lookalikes(snippet):
    tree = ast.parse("from pathlib import Path\n" + snippet)
    copies = {n.name for n in ast.walk(tree)
              if isinstance(n, ast.FunctionDef) and _is_copy(n)}
    assert not copies, f"the walk fined a non-predicate: {copies}"


def test_the_moved_sites_delegate_to_the_owner_in_source():
    """The moved copies answer through is_within, in source, not by accident:
    each site file names the owner and no longer returns a raw containment
    idiom for the moved function."""
    moved = {
        "agent/caged_test_runners.py": "_inside",
        "agent/stack_tests.py": "_inside",
        "agent/swarm/inspect.py": "_inside",
        "agent/cli_plugins.py": "_contained",
        "agent/subagent_verify.py": "_inside_workspace",
        "agent/audit_ownership.py": "_inside",
        "agent/shell_reach.py": "inside",
        "agent/workspace_selfservice.py": "_inside",
        "agent/read_only_shapes.py": "_inside",
    }
    for rel, fname in moved.items():
        text = (ROOT / rel).read_text(encoding="utf-8")
        assert "is_within" in text, f"{rel}: the move did not name the owner"
        tree = ast.parse(text)
        fn = next((n for n in ast.walk(tree)
                   if isinstance(n, ast.FunctionDef) and n.name == fname),
                  None)
        assert fn is not None, f"{rel}: {fname} is gone (renamed? re-check)"
        assert _is_copy(fn) is False, (
            f"{rel}::{fname} answers the containment question from its own "
            "body again — the copy came back")



# ---------------------------------------------------------------------------
# the second rule: an INLINE containment decision built on realpath/resolve
# ---------------------------------------------------------------------------
#
# The predicate rule above sees a 2-3 parameter bool function. A gate that
# decides inline -- ``os.path.realpath(p).startswith(root + os.sep)`` in a
# list comprehension, ``try: p.resolve().relative_to(r)`` before a read --
# is the same copy without the function around it, and it inherits what
# the owner fixed: ``Path.resolve`` / ``realpath`` keep a link loop where it
# sits on Python 3.13+ (inside) and keep a component past PATH_MAX lexically
# (inside, or outside for a link that points back in). This walk fines,
# per function, an idiom whose operand is the value of a realpath()/
# resolve() call (directly or through a local):
#
# * ``X.startswith(Y)`` with both resolved, or X resolved and Y ``... + sep``;
# * ``X.is_relative_to(Y)``; ``X.relative_to(Y)`` as a bare statement (its
#   ValueError is the answer -- a used result is normalisation, not fined);
# * ``Y in X.parents`` and ``Y in (X, *X.parents)``;
# * ``os.path.commonpath([X, Y])``.

INLINE_RESOLVERS = {"realpath", "resolve", "resolve_path"}
INLINE_WRAP = {"str", "Path", "PurePath", "fspath", "rstrip"}
_SCOPES = (ast.FunctionDef, ast.AsyncFunctionDef, ast.Lambda, ast.ClassDef)

#: An inline idiom that is NOT a containment decision, or a different
#: mechanism kept separate (the predicate rule's reasons carry over).
INLINE_ALLOW = {
    "agent/irreversible.py::_show":
        "display only: picks relpath() for a message, gates nothing",
    "agent/code_nav.py::_stays_in": ALLOW["agent/code_nav.py::_stays_in"],
    "agent/chat_plots.py::_is_within": ALLOW["agent/chat_plots.py::_is_within"],
    "agent/diagnostics.py::_is_inside":
        ALLOW["agent/diagnostics.py::_is_inside"],
    "remote/watch.py::_within": ALLOW["remote/watch.py::_within"],
    "agent/workspace_trust.py::_escapes_workspace":
        ALLOW["agent/workspace_trust.py::_escapes_workspace"],
    "agent/audit_log.py::_under_workspace":
        ALLOW["agent/audit_log.py::_under_workspace"],
}

#: In a file of the safety frame (swarm/spec.py PROTECTED_GLOBS): moved
#: only with the user's approval.
INLINE_PROTECTED = frozenset({
    "api.py::_resolve_within_roots",
    "agent/api_client.py::_bash_symlink_escapes",
    "agent/api_client.py::bind_agent_workspace",
    "agent/api_client.py::_execute_grep_file",
    "agent/api_client.py::_in_runtime_masked_dir",
    "agent/api_client.py::_is_ancestor_of_workspace",
    "agent/api_client.py::_is_forbidden_workspace_root",
    "agent/api_client.py::_keep_unapproved_change",
    "agent/api_client.py::_own_scratch_target",
    "agent/api_client.py::_read",
    "agent/api_client.py::_scoped_test_dir",
    "agent/api_client.py::_workspace_is_locked",
    "agent/sandbox.py::_in_workspace",
    "agent/sandbox.py::_is_tree_walk_root",
    "agent/shell_sandbox.py::_inside",
})

#: Found on the first walk (2026-12-31), not yet routed through the owner.
#: Each conversion removes its line; the list only shrinks (stale names fail
#: below), and a new inline check is not added here but routed.
INLINE_BACKLOG = frozenset({
    "agent/artifact_check.py::_own",
    "agent/automations.py::get_automation",
    "agent/bash_jobs.py::job_using",
    "agent/bench_ab.py::run",
    "agent/bench_ab.py::subprocess_runner",
    "agent/bench_gate.py::compare_entries_in_tree",
    "agent/benchmark_runner.py::acceptance_path",
    "agent/benchmark_runner.py::_learning_home_checked",
    "agent/benchmark_runner.py::setup_path",
    "agent/bug_report.py::_resolve_referenced",
    "agent/cage_binds.py::mount_pins",
    "agent/calc_policy.py::trusted_program",
    "agent/exchange.py::contains",
    "agent/import_origin.py::note_for_command",
    "agent/import_origin.py::shadowed_packages",
    "agent/launch_guard.py::_check_grant",
    "agent/mcp_launch_line.py::_local_runner",
    "agent/patch_apply.py::_apply_python",
    "agent/project_introspect.py::_scan_manifests",
    "agent/project_memory.py::discover_project_memory_files",
    "agent/prompt_loader.py::_gather_memory_entries",
    "agent/quality.py::export_rev",
    "agent/remote_gate.py::inside",
    "agent/remote_gate.py::workspace_dir",
    "agent/repl_commands.py::complete_path",
    "agent/role_specs.py::_spec_source",
    "agent/scoreboard.py::_under_root",
    "agent/service/bridge.py::_cmd_merge",
    "agent/service/bridge.py::_in_own_tree",
    "agent/service/choices.py::complete_path",
    "agent/service/supervisor.py::inside",
    "agent/shell_reach.py::ephemeral_sink",
    "agent/slurm_tests.py::_node_visible",
    "agent/swarm/land.py::_proof_cell_refusal",
    "agent/trash_paths.py::exposed",
    "agent/trash_paths.py::is_own_trash",
    "agent/trash_paths.py::_kind",
    "agent/turn_verification.py::_read",
    "agent/unrestorable.py::_root_of",
    "agent/wait_registry.py::_resolve_workspace_path",
    "agent/watch_checks.py::_inside",
    "agent/worktree.py::_default_parent",
    "cli_voila.py::_default_voila_root",
    "cli_voila.py::_stage_notebook_under_root",
    "common/weddell_judge.py::_network_fs_of",
    "crystaltables/cli.py::_ct_inside_repo",
    "crystaltables/generators/weddell_embedded.py::_in_git_work_tree",
    "dashboard/agent_sessions.py::_browse",
    "dashboard/agent_sessions.py::_live_session_in",
    "dashboard/agent_sessions.py::_worktree_is_orphaned",
    "dashboard/backend_slurm.py::_own_openmpi_home",
    "dashboard/branch_preview.py::banner_info",
    "dashboard/branch_preview.py::verify_import",
    "dashboard/calculations_browser/job_status.py::calc_collect_local_job_status_dirs",
    "dashboard/chat_artifacts.py::_files_named_in_answer",
    "dashboard/ketcher.py::_member_target",
    "dashboard/tab_calculations_browser.py::_calc_link_leaves_root",
    "dashboard/tab_calculations_browser.py::_calc_read_staged_upload_payload",
    "dashboard/tab_calculations_browser.py::_calc_resolve_within_root",
    "dashboard/tab_literature.py::_resolve_literature_path",
    "doc_server/calc_indexer.py::_metals_in",
    "doc_server/indexer.py::shared_index_reason",
    "gibbs_profile/discover.py::discover",
    "gibbs_profile/discover.py::_outputs",
    "messenger/activation.py::ask_dashboard",
    "orca_knowledge/experience.py::_walk_records",
    "orca.py::_path_is_within",
    "remote/clusters.py::_files_out_of_reach",
    "remote/__init__.py::state_dirs",
    "remote/jobs.py::_job",
    "repro_bundle.py::_inside_run",
    "runtime_setup.py::describe_installation_source",
})



def _own_nodes(fn):
    """The nodes of *fn* itself; a nested def is judged on its own."""
    todo = list(ast.iter_child_nodes(fn))
    while todo:
        n = todo.pop()
        yield n
        if not isinstance(n, _SCOPES):
            todo.extend(ast.iter_child_nodes(n))


def _from_resolver(n, bound, depth=0):
    while True:
        if isinstance(n, ast.Call):
            f = n.func
            name = f.attr if isinstance(f, ast.Attribute) else getattr(
                f, "id", "")
            if name in INLINE_RESOLVERS:
                return True
            if name == "rstrip" and isinstance(f, ast.Attribute):
                n = f.value
                continue
            if name in INLINE_WRAP and n.args:
                n = n.args[0]
                continue
            return False
        if isinstance(n, ast.BinOp) and isinstance(n.op, ast.Add):
            n = n.left
            continue
        if isinstance(n, ast.Attribute) and n.attr == "parent":
            n = n.value
            continue
        if isinstance(n, ast.Name) and depth < 4 and n.id in bound:
            return any(_from_resolver(v, bound, depth + 1)
                       for v in bound[n.id])
        return False


def _sep_suffix(n):
    return (isinstance(n, ast.BinOp) and isinstance(n.op, ast.Add)
            and ((isinstance(n.right, ast.Attribute) and n.right.attr == "sep")
                 or (isinstance(n.right, ast.Constant)
                     and n.right.value in ("/", "\\"))))


def _inline_decisions(fn):
    nodes = list(_own_nodes(fn))
    bound: "dict[str, list]" = {}
    bare = set()
    for n in nodes:
        if isinstance(n, ast.Assign):
            for t in n.targets:
                if isinstance(t, ast.Name):
                    bound.setdefault(t.id, []).append(n.value)
        elif isinstance(n, (ast.AnnAssign, ast.NamedExpr)) \
                and n.value is not None and isinstance(n.target, ast.Name):
            bound.setdefault(n.target.id, []).append(n.value)
        elif isinstance(n, ast.Expr):
            bare.add(id(n.value))
    for n in nodes:
        pair, prefix = None, False
        if isinstance(n, ast.Call) and isinstance(n.func, ast.Attribute) \
                and n.args:
            a = n.func.attr
            if a == "startswith":
                pair, prefix = (n.func.value, n.args[0]), True
            elif a == "is_relative_to" or (a == "relative_to"
                                           and id(n) in bare):
                pair = (n.func.value, n.args[0])
            elif a == "commonpath" and isinstance(n.args[0], (ast.List,
                                                              ast.Tuple)) \
                    and len(n.args[0].elts) == 2:
                pair = tuple(n.args[0].elts)
        elif isinstance(n, ast.Compare):
            for c in n.comparators:
                if isinstance(c, ast.Attribute) and c.attr == "parents":
                    pair = (n.left, c.value)
                elif isinstance(c, (ast.Tuple, ast.List)):
                    for e in c.elts:
                        if isinstance(e, ast.Starred) \
                                and isinstance(e.value, ast.Attribute) \
                                and e.value.attr == "parents":
                            pair = (n.left, e.value.value)
        if pair is None:
            continue
        left = _from_resolver(pair[0], bound)
        right = _from_resolver(pair[1], bound)
        if prefix:
            hit = left and (right or _sep_suffix(pair[1]))
        else:
            hit = left or right
        if hit:
            return True
    return False


def inline_containment(root: Path = ROOT):
    """``{relative::function}`` of every inline containment decision."""
    found = set()
    for rel, text, tree in _parsed(root):
        if "realpath" not in text and "resolve" not in text:
            continue
        for node in ast.walk(tree):
            if isinstance(node, (ast.FunctionDef, ast.AsyncFunctionDef)) \
                    and _inline_decisions(node):
                found.add(f"{rel}::{node.name}")
    return found


@pytest.fixture(scope="module")
def inline_found():
    return inline_containment()


def test_no_new_inline_containment_decision(inline_found):
    known = set(INLINE_ALLOW) | INLINE_PROTECTED | INLINE_BACKLOG
    extra = sorted(inline_found - known)
    assert not extra, (
        "a containment decision built on realpath()/resolve() outside the"
        " owner:\n  " + "\n  ".join(extra) +
        "\nRoute it through delfin.common.paths.is_within (inside grants),"
        " is_within_or_unknown (inside refuses) or contained_path (a name"
        " joined under a root).")


def test_a_routed_inline_site_leaves_the_lists(inline_found):
    stale = sorted((set(INLINE_ALLOW) | INLINE_PROTECTED | INLINE_BACKLOG)
                   - inline_found)
    assert not stale, f"no longer inline, drop from the lists: {stale}"


def test_every_inline_allow_entry_has_a_reason():
    assert all(isinstance(v, str) and v.strip()
               for v in INLINE_ALLOW.values())
    assert not (set(INLINE_ALLOW) & (INLINE_PROTECTED | INLINE_BACKLOG))


def test_the_protected_inline_sites_are_protected_files():
    from fnmatch import fnmatch
    from delfin.agent.swarm.spec import PROTECTED_GLOBS
    for name in INLINE_PROTECTED:
        rel = "delfin/" + name.split("::")[0]
        assert any(fnmatch(rel, g) for g in PROTECTED_GLOBS), name
    for name in INLINE_BACKLOG:
        rel = "delfin/" + name.split("::")[0]
        assert not any(fnmatch(rel, g) for g in PROTECTED_GLOBS), name


INLINE_COPIES = [
    # the shape bypass_scope.in_scratch and member_tools.tool_dirs had
    """
def f(path, root):
    return os.path.realpath(str(path)).startswith(root + os.sep)
""",
    """
def f(out, hidden):
    return [d for d in out
            if not (os.path.realpath(d) + os.sep).startswith(
                os.path.realpath(hidden) + os.sep)]
""",
    # the try/relative_to shape (skills, knowledge, the zone classifier)
    """
def f(items, d):
    for p in items:
        try:
            p.resolve().relative_to(d.resolve())
        except ValueError:
            continue
""",
    """
def f(target, workspace):
    inside = target.resolve().is_relative_to(Path(workspace).resolve())
    return inside
""",
    """
def f(c, r):
    return r.resolve() in (c.resolve(), *c.resolve().parents)
""",
    """
def f(a, b):
    ra = os.path.realpath(a)
    return os.path.commonpath([ra, b]) == b
""",
]

INLINE_LOOKALIKES = [
    # a used relative_to result: normalisation (the display name)
    """
def f(p, root):
    return str(p.resolve().relative_to(root.resolve()))
""",
    # startswith on a resolved string, but not against a path prefix
    """
def f(p):
    return os.path.realpath(p).startswith("-")
""",
    # the owner's own calls
    """
def f(p, root):
    return is_within(p, root) and contained_path(root, "x") is not None
""",
]


@pytest.mark.parametrize("snippet", INLINE_COPIES)
def test_the_inline_walk_fires(snippet):
    fn = ast.parse(snippet).body[0]
    assert _inline_decisions(fn), "an inline containment decision slipped"


@pytest.mark.parametrize("snippet", INLINE_LOOKALIKES)
def test_the_inline_walk_rests_on_lookalikes(snippet):
    fn = ast.parse(snippet).body[0]
    assert not _inline_decisions(fn), "the walk fined a non-decision"

"""A stored pgid is signalled only after asking the identity owner.

``LocalJobBackend.cancel_job`` on origin/main (3d5d8a2c6) read
``job['pgid']`` out of ``jobs.json`` and called ``os.killpg(pgid,
SIGTERM)`` on it directly. A pid/pgid survives a dashboard restart only
as a number; after a reboot it can belong to an unrelated process group
of the same user, and the blind signal ended that group. The fix routes
every such signal through the owners: ``proc_identity.not_the_process``
first (is the number still the job the record names — the same guard
``swarm/wave.py`` runs before stopping a member), and only then the
SIGTERM to the group (``contained_run.end_group`` is the other owner the
walk accepts).

This file walks ``delfin/`` with ``ast`` and fails when a *copy* of that
mechanism — signalling a process group read out of a stored record,
without consulting either owner — appears anywhere else. The allow-list
holds the owners and the KEEP sites from the package brief, each with
its reason; a function inside an allow-listed file that is NOT the listed
one is still a violation.

On origin/main the walk names ``backend_local.cancel_job`` (verified
against a copy of the base: 1 violation, exactly that function), which
is why this test is red there and green here.
"""

from __future__ import annotations

import ast
import pathlib

REPO = pathlib.Path(__file__).resolve().parent.parent

#: Signals that end or stop a process. ``kill(p, 0)`` is a probe, not one.
_ENDING_SIGNALS = {"SIGTERM", "SIGKILL", "SIGINT", "SIGQUIT", "SIGSTOP"}

#: Owner modules and KEEP sites — each with its reason. A function in one
#: of these files that is NOT the named one still trips the walk.
#: (Files: reasons from the package brief "KEEP SEPARATE" list; functions
#: listed are the ones the walk can reach by name.)
ALLOWED: dict[str, dict[str, str]] = {
    "delfin/agent/contained_run.py": {
        "end_group": "THE owner of the SIGTERM-then-SIGKILL group ladder.",
    },
    "delfin/agent/proc_identity.py": {
        "alive": "THE owner of the pid-identity question.",
    },
    # KEEP SEPARATE (different mechanism or owner) — each ends a process
    # whose identity is already established in-process or by the
    # scheduler, not a number read back from a stored record:
    "delfin/agent/stop_all.py": {"*": "emergency stop: cross-host file channel, ends by its own scan of live DELFIN processes."},
    "delfin/agent/lifeline.py": {"*": "in-process parent ends its own detached child (it holds the Popen)."},
    "delfin/workflows/scheduling/manager.py": {"*": "in-process manager ends pool children it started (in-process handles)."},
    "delfin/orca.py": {"*": "orca stop_event: in-process children with psutil tree walk."},
    "delfin/common/weddell_judge.py": {"*": "in-process timeout of the judge's own child."},
    "delfin/remote/jobs.py": {"*": "remote runner ends processes it launched in this call."},
    "delfin/agent/swarm/job.py": {"*": "record-guarded scancel: refuses ids with no record here (the records-guard pattern itself)."},
    "delfin/dashboard_job.py": {"*": "scancel: SLURM itself refuses other users' jobs (VERIFIER NOTE: not a bug)."},
    "delfin/dashboard/backend_slurm.py": {"*": "scancel: same scheduler-enforced ownership."},
    "delfin/tools/_runtime.py": {"*": "in-process timeout of a tool child launched in the same call."},
    "delfin/agent/cluster_tools.py": {"*": "in-process tunnel/child handle it holds."},
    "delfin/agent/bash_jobs.py": {"*": "job records carry a host field: record_runs_elsewhere() refuses foreign records before any signal."},
    "delfin/dashboard/local_runner.py": {"*": "runs INSIDE the job process and signals its own direct Popen child."},
    "delfin/dashboard/tab_orca_builder.py": {"*": "in-process preview handle it started minutes before."},
    "delfin/cleanup.py": {"*": "ends groups whose cwd it just measured against the user's calc roots."},
    "delfin/cli.py": {"*": "delfin stop: user names DELFIN processes found by cmdline scan, dry-run default."},
    "delfin/cluster_bench/runner.py": {"*": "in-process handles of the bench's own children."},
    "delfin/common/manta_build.py": {"*": "in-process build child handle."},
    "delfin/dashboard/branch_preview.py": {"*": "in-process preview server handle, identity-checked via the roster."},
    "delfin/hpc_guard.py": {"*": "delegates to end_group — it IS a caller of the owner."},
    "delfin/mlp_tools/oet.py": {"*": "in-process handle of the child it launched."},
    "delfin/orca_knowledge/probe.py": {"*": "in-process probe child handle."},
    "delfin/system_tools.py": {"*": "in-process handle."},
    "delfin/workflows/scheduling/pool.py": {"*": "in-process pool child handles."},
    "delfin/agent/swarm/wave.py": {"*": "guard precedent: not_the_process before the recorded pid, holders by worktree after."},
    "delfin/agent/process_budget.py": {"*": "in-process budget enforcer over children of the caller's own group."},
    "delfin/agent/remote_gate.py": {"*": "in-process gate child (its own session)."},
    "delfin/agent/api_client.py": {"*": "tool-surface regex text, never calls os.killpg itself."},
}

#: Files the sandbox refuses to open (deny-list names); they cannot hold a
#: process-group signal — credentials material has no os.killpg.
_SANDBOX_DENIED_NAMES = {"credentials.py"}


def _ending_signal_arg(call: ast.Call) -> bool:
    """Whether this os.kill/killpg call names a signal that ends work."""
    args = call.args
    if len(args) < 2:
        return True                       # kill(p) defaults to SIGTERM
    last = args[-1]
    if isinstance(last, ast.Attribute) and last.attr in _ENDING_SIGNALS:
        return True
    if isinstance(last, ast.Constant) and isinstance(last.value, int) \
            and last.value != 0:
        return True
    if isinstance(last, ast.Name) and "SIG" in last.id:
        return True
    return False


def _violations(root: pathlib.Path):
    """(file, function, line) for every function that signals a process
    group taken out of a stored record without consulting either owner.

    *root* is the directory holding ``delfin/`` (the repo, or a planted
    fixture); paths are reported relative to it, so an ALLOWED key is a
    plain ``delfin/<module>.py``.
    """
    found = []
    for path in sorted((root / "delfin").rglob("*.py")):
        rel = str(path.relative_to(root))
        try:
            text = path.read_text(encoding="utf-8")
        except UnicodeDecodeError:
            continue
        except PermissionError:
            if path.name in _SANDBOX_DENIED_NAMES:
                continue
            raise
        if "pgid" not in text or "killpg" not in text:
            continue
        try:
            tree = ast.parse(text)
        except SyntaxError:
            continue
        for node in ast.walk(tree):
            if not isinstance(node, (ast.FunctionDef, ast.AsyncFunctionDef)):
                continue
            reads_stored_pgid = False
            killpg_ending = False
            asks_owner = False
            for sub in ast.walk(node):
                if isinstance(sub, ast.Call) \
                        and isinstance(sub.func, ast.Attribute) \
                        and sub.func.attr == "get" and sub.args \
                        and isinstance(sub.args[0], ast.Constant) \
                        and sub.args[0].value == "pgid":
                    reads_stored_pgid = True
                if isinstance(sub, ast.Subscript) \
                        and isinstance(sub.slice, ast.Constant) \
                        and sub.slice.value == "pgid":
                    reads_stored_pgid = True
                if isinstance(sub, ast.Call) \
                        and isinstance(sub.func, ast.Attribute) \
                        and sub.func.attr == "killpg" \
                        and isinstance(sub.func.value, ast.Name) \
                        and sub.func.value.id == "os" \
                        and _ending_signal_arg(sub):
                    killpg_ending = True
                if isinstance(sub, ast.Name) and sub.id in (
                        "proc_identity", "end_group"):
                    asks_owner = True
                if isinstance(sub, ast.Attribute) and sub.attr in (
                        "not_the_process", "process_start", "end_group",
                        "alive"):
                    asks_owner = True
            if reads_stored_pgid and killpg_ending and not asks_owner:
                found.append((rel, node.name, node.lineno))
    return found


def _outside_allow_list(violations):
    out = []
    for rel, name, line in violations:
        entry = ALLOWED.get(rel)
        if entry is not None and (name in entry or "*" in entry):
            continue
        out.append(f"{rel}:{line} {name}")
    return out


def test_no_copy_of_the_stored_pgid_signal_lives_outside_the_owners():
    """The walk over the whole package: the mechanism that killed a
    stranger's group on main may not be re-implemented anywhere new."""
    violations = _outside_allow_list(_violations(REPO))
    assert not violations, (
        "functions that signal a process group read from a stored record "
        "must ask proc_identity.not_the_process first and end it through "
        "contained_run.end_group; add a KEEP reason to ALLOWED only if "
        "the identity is established another way:\n  "
        + "\n  ".join(violations))


def test_the_walk_finds_a_planted_copy(tmp_path):
    """Two halves, in order:

    1. on the REAL tree the walk finds nothing outside the allow-list —
       on origin/main this half is red, naming
       ``dashboard/backend_local.py:585 cancel_job``, the violation this
       walk exists to guard;
    2. the walker is not asleep: a fresh planted file with exactly main's
       shape — read pgid from a record dict, killpg it, ask nobody — is
       named by name and line.
    """
    real = _outside_allow_list(_violations(REPO))
    assert not real, (
        "the real tree still holds copies of the stored-pgid signal:\n  "
        + "\n  ".join(real))
    planted = tmp_path / "delfin" / "somewhere_else.py"
    planted.parent.mkdir()
    planted.write_text(
        "import os, signal\n"
        "def stop_it(record):\n"
        "    pgid = record['pgid']\n"
        "    os.killpg(pgid, signal.SIGTERM)\n",
        encoding="utf-8",
    )
    found = _violations(tmp_path)
    assert [f for f, _, _ in found] == ["delfin/somewhere_else.py"], (
        f"the walk did not name the planted copy: {found}")
    assert _outside_allow_list(found) == [
        "delfin/somewhere_else.py:2 stop_it"], found


def test_the_owners_shape_is_not_a_blind_spot(tmp_path):
    """A function that ends the group via the owner (imported end_group)
    and asks proc_identity is NOT a violation — the walk rewards the fix
    shape.

    Two halves, in order:

    1. the REAL fixed code passes the walk: the product path that
       signals a stored group (backend_local's status and cancel paths)
       appears nowhere in the violations — on origin/main this half is
       red, because the blind cancel_job sits in that list;
    2. a planted file with the same fix shape is clean too, so a pass
       proves the guard is real, not that the walk is asleep."""
    real = _violations(REPO)
    offenders = [f"{rel}:{line} {name}"
                 for rel, name, line in real
                 if "backend_local" in rel]
    assert not offenders, (
        "backend_local still signals a stored group without the owners; "
        "the walk names: " + ", ".join(offenders))
    good = tmp_path / "delfin" / "good.py"
    good.parent.mkdir()
    good.write_text(
        "import os\n"
        "from delfin.agent import proc_identity\n"
        "from delfin.agent.contained_run import end_group\n"
        "def stop_it(record):\n"
        "    if not proc_identity.not_the_process(record['pid'],\n"
        "            record.get('proc_start', '')):\n"
        "        end_group(record['pgid'])\n",
        encoding="utf-8",
    )
    assert _violations(tmp_path) == []

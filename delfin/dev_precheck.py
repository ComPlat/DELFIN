"""``delfin-dev precheck``: run what CI runs, locally, before a push.

A pull request can pass its own tests and still fail CI on a check that
lives elsewhere in the tree or in the pipeline itself. This module answers
that from one command, on the current tree. It READS CI's definitions
instead of copying them -- a list in this file that duplicates a list in
``.github/workflows/ci.yml`` is the drift this module exists to remove:

  - the fast suite's shard command, its shard count, its ``PYTEST_ADDOPTS``
    and its ``PYTHONPATH``, and the ruff selection, are read out of
    ``ci.yml``; ``--shard N`` runs CI's own command with CI's own
    environment, so the pytest plugin (``.github/ci/shard_plugin.py``) -- not
    a file list built here -- decides which test files shard N runs,
    test-order leaks between files included;
  - the shard plan (which test file runs in which shard) is CI's own
    ``.github/ci/ci_shards.plan()`` over ``test-durations.json``, and the
    ONE report a local shard writes is checked against CI's own per-shard
    contract -- the plan over the universe that run collected, its digest,
    and the files CI assigns to that shard -- so a complete shard is a pass
    (``ci_shards.verify`` is the ACROSS-shard aggregator and stays where CI
    runs it);
  - the repo-wide invariant set comes from the ONE derivation,
    :func:`delfin.agent.pre_pr_check.whole_tree_guard_tests` -- the same
    function the swarm lander's test duty calls, so the two cannot select
    different sets;
  - every job in ``ci.yml`` is either run here or named: the ones this
    machine cannot run (another interpreter, a container runtime, a
    toolchain, the reference environment) are reported with their name, and
    a diff that touches the tests such a job gates is refused with that name
    rather than covered by silence;
- collection is run twice in separate processes and the node ids diffed:
  the shard identity check, which fails when a parametrized test id
  carries a wall clock (gzip header time) and the shards then collect
  different suites;
- a WARNING list for the CodeQL ``py/clear-text-logging`` shape (a text
  built from a call whose name says secret/token/password/credential,
  reaching a ``print``, a log record or a JSON document -- an attribute call
  such as ``log.info(get_token())`` included), which is a stand-in and so
  never fails the run.

Plus the changed-file pin mapping and the TUI protocol regeneration that
were already here.
"""
from __future__ import annotations

import argparse
import ast
import contextlib
import json
import os
import re
import subprocess
import sys
import tempfile
from collections import Counter
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]

#: The ONE whole-tree guard derivation, imported rather than copied: the
#: precheck and the swarm lander read the same function, so the two cannot
#: select different sets. Read as a module so a test that patches the
#: derivation patches it for both callers.
from delfin.agent import pre_pr_check as _whole_tree_guards

#: Files the TUI protocol pin watches. When one changes, precheck
#: regenerates the TypeScript from the Python definition and compares.
PROTOCOL_PIN = "tui/test/protocol/generated.test.ts"

#: Files that hold the wire protocol still: schema regeneration, and the
#: breaking-change pin. A change to protocol.py runs both.
PROTOCOL_PINS = {
    PROTOCOL_PIN,
    "tests/test_the_protocol_schema_is_pinned_and_a_breaking_change_bumps_"
    "the_version.py",
}

#: One table: a changed path pattern (fnmatch) -> the pin test files that
#: guard what it controls. A change in a listed path runs these pins even
#: though the PR's own tests pass.
PIN_MAP: list[tuple[str, set[str]]] = [
    # A tool schema lives next to the dispatch that runs it; both the
    # executor-dispatch pin and the tool-surface registry read
    # delfin/agent/api_client.py.
    ("delfin/agent/api_client.py", {
        "tests/test_a_tool_reaches_the_function_behind_it.py",
        "tests/test_the_tool_surface_is_exercised.py",
    }),
    # The dashboard's tool catalogue feeds the same registry.
    ("delfin/api.py", {
        "tests/test_the_tool_surface_is_exercised.py",
    }),
    # pyproject's entry points and the console-script modules the bash
    # gate must ask for; both pins read [project.scripts].
    ("pyproject.toml", {
        "tests/test_functional_contracts.py",
        "tests/test_an_acting_delfin_command_is_asked.py",
    }),
    # The wire protocol between the TUI and the agent service.
    ("delfin/agent/service/protocol.py", PROTOCOL_PINS),
    # The agent writes user state with a sanitized child environment.
    ("delfin/agent/terminal_confirm.py",
     {"tests/test_a_child_process_writes_into_no_real_home.py"}),
    # The licence tables REUSE reads, and the guard that keeps ORCA
    # output out of the tree.
    ("REUSE.toml", {
        "tests/test_every_file_has_a_licence_by_reuse.py",
        "tests/test_license_guard.py",
    }),
    ("LICENSES/*", {
        "tests/test_every_file_has_a_licence_by_reuse.py",
        "tests/test_license_guard.py",
    }),
    ("LICENSE_GUARD.md", {"tests/test_license_guard.py"}),
    # The launcher package and the checksums CI verifies.
    ("tools/windows-launcher/*",
     {"tests/test_windows_launcher.py"}),
]

#: No ruff selection lives here: :func:`ci_ruff_argv` reads the one CI's
#: lint job names out of the workflow. A constant here was a copy that could
#: drift, and drift in the gate is what this module removes.


def changed_files(rev_range: str = "origin/main...HEAD",
                  repo: Path = REPO) -> list[str]:
    """Files the branch changed, as ``git diff --name-only`` lists them."""
    from delfin.agent.safe_git import run as safe_git_run

    out = safe_git_run(
        ["diff", "--name-only", rev_range],
        repo, timeout=30.0,
    )
    if out.returncode != 0:
        raise SystemExit(
            f"git diff {rev_range} failed: {out.stderr.strip()}"
        )
    return [line for line in out.stdout.splitlines() if line]


def select_pins(changed: list[str]) -> set[str]:
    """Union of the pin test files guarding the changed paths."""
    import fnmatch

    pins: set[str] = set()
    for path in changed:
        if path.startswith("tests/") and path.endswith(".py"):
            pins.add(path)
        for pattern, guarded in PIN_MAP:
            if fnmatch.fnmatch(path, pattern):
                pins |= guarded
    return pins


# ---------------------------------------------------------------------------
# The TypeScript protocol generator, in Python.
#
# Identical to tui/scripts/gen-protocol.ts: same tsType/fields/map rules,
# same header lines, same order of parts. A test compares its output with
# the committed tui/src/protocol/generated.ts, so the two cannot drift.

HEADER = [
    "// Generated by tui/scripts/gen-protocol.ts from delfin/agent/service/protocol.py.",
    "// Do not edit: run `bun scripts/gen-protocol.ts` after changing the Python side.",
    "",
]


def _ts_type(schema: dict) -> str:
    if "const" in schema:
        return json.dumps(schema["const"])
    kind = schema.get("type")
    if kind == "string":
        return "string"
    if kind in ("integer", "number"):
        return "number"
    if kind == "boolean":
        return "boolean"
    if kind == "object":
        return "Record<string, unknown>"
    if kind == "array":
        return _ts_type(schema.get("items") or {}) + "[]"
    return "unknown"


def _fields(schema: dict, indent: str = "  ") -> str:
    required = set(schema.get("required") or [])
    lines = []
    for name, field in (schema.get("properties") or {}).items():
        if name in required:
            lines.append(f'{indent}{json.dumps(name)}: {_ts_type(field)}')
        else:
            # An optional field may also come as null: Python sends None
            # for one it has no value for (a session's title).
            lines.append(
                f'{indent}{json.dumps(name)}?: {_ts_type(field)} | null'
            )
    return "\n".join(lines)


def _type_name(dotted: str, suffix: str) -> str:
    words = dotted.replace("-", "_").replace(".", "_").split("_")
    return "".join(w[:1].upper() + w[1:] for w in words) + suffix


def _map(name: str, entries: dict, suffix: str) -> list[str]:
    out = []
    for key, schema in entries.items():
        body = _fields(schema)
        interface = f"export interface {_type_name(key, suffix)} {{"
        out.append(f"{interface}\n{body}\n}}" if body
                   else f"export interface {_type_name(key, suffix)} {{}}")
    inner = "\n".join(
        f'  {json.dumps(key)}: {_type_name(key, suffix)}'
        for key in entries
    )
    out.append(f"export interface {name} {{\n{inner}\n}}")
    return out


def generate_protocol_text(schema: dict) -> str:
    """The content of tui/src/protocol/generated.ts, from the schema."""
    errors = sorted(schema["errors"].items(), key=lambda kv: kv[1],
                    reverse=True)
    parts = [
        *HEADER,
        f'export const PROTOCOL_VERSION = {int(schema["protocolVersion"])}',
        "",
        f'export const DURABLE_EVENTS: ReadonlySet<string> = new Set('
        f'{json.dumps(schema["durableEvents"], separators=(",", ":"))})',
        "",
        "export const ERRORS = {",
        *[f"  {name}: {code}," for name, code in errors],
        "} as const",
        "",
        *_map("WorkerRequests", schema["requests"], "Params"),
        *_map("WorkerResults", schema["results"], "Result"),
        *_map("WorkerEvents", schema["events"], "Event"),
        *_map("ServiceRequests", schema["service"]["requests"], "Params"),
        *_map("ServiceResults", schema["service"]["results"], "Result"),
        *_map("ServiceEvents", schema["service"]["events"], "Event"),
        "export interface SessionSummary {\n"
        f'{_fields(schema["service"]["sessionSummary"])}\n}}',
        "",
        "export interface AttentionItem {\n"
        f'{_fields(schema["service"]["attentionItem"])}\n}}',
        "",
        "/** Every event a window can receive: a session's own, and the "
        "service's. */",
        "export type AnyEvent = WorkerEvents[keyof WorkerEvents] | "
        "ServiceEvents[keyof ServiceEvents]",
        "",
        "/** Requests a window sends: the service's, and a session's "
        "(with sessionId). */",
        "export type Requests = ServiceRequests & {",
        "  [M in keyof WorkerRequests]: WorkerRequests[M] & "
        "{ sessionId: string }",
        "}",
        "export type Results = ServiceResults & WorkerResults",
        "",
    ]
    return "\n".join(parts)


def load_protocol_schema(python_exe: str | None = None) -> dict:
    """Run ``python -m delfin.agent.service.protocol`` and parse the JSON."""
    exe = python_exe or sys.executable
    run = subprocess.run(
        [exe, "-m", "delfin.agent.service.protocol"],
        cwd=REPO, capture_output=True, text=True,
    )
    if run.returncode != 0:
        raise SystemExit(run.stderr.strip())
    return json.loads(run.stdout)


# ---------------------------------------------------------------------------
# CI's own definitions, read rather than copied.
#
# Every function here answers a question from the files CI itself runs:
# .github/workflows/ci.yml, .github/ci/ci_shards.py, test-durations.json. A
# constant in this module that restates one of those answers is the drift
# this section exists to prevent.


def _ci_workflow(path: Path = REPO / ".github" / "workflows" / "ci.yml"
                 ) -> dict:
    """``ci.yml`` as a mapping. Fail closed: unreadable is an error."""
    from delfin.agent.verify_recipe import _yaml_safe_load

    try:
        text = path.read_text(encoding="utf-8")
    except OSError as exc:
        raise SystemExit(f"cannot read {path}: {exc}")
    data = _yaml_safe_load(text)
    if not isinstance(data, dict) or not isinstance(data.get("jobs"), dict):
        raise SystemExit(
            f"{path} does not parse as a workflow with jobs; refusing to "
            "guess what CI runs")
    return data


def _run_commands(job: dict) -> list[str]:
    """Every shell command in a job's ``run:`` steps, in order."""
    from delfin.agent.verify_recipe import _commands_from_run

    out: list[str] = []
    for step in job.get("steps") or []:
        run = step.get("run") if isinstance(step, dict) else None
        if isinstance(run, str) and run.strip():
            out.extend(_commands_from_run(run))
    return out


def ci_shard_count(workflow: dict | None = None) -> int:
    """How many shards ``ci.yml``'s ``test-shard`` matrix names."""
    jobs = (workflow or _ci_workflow()).get("jobs") or {}
    matrix = (((jobs.get("test-shard") or {}).get("strategy") or {})
              .get("matrix") or {})
    shards = matrix.get("shard")
    if not isinstance(shards, list) or not shards:
        raise SystemExit(
            "ci.yml's test-shard job names no shard matrix; refusing to "
            "guess a shard count")
    return len(shards)


def ci_fast_suite_command(workflow: dict | None = None) -> str:
    """The command CI runs for one shard of the fast suite."""
    return _ci_pytest_step(workflow)["run"].strip()


def _ci_pytest_step(workflow: dict | None = None) -> dict:
    """The one ``test-shard`` step that runs pytest, as a step mapping.

    The command AND its environment are read from this step, so ``--shard``
    reproduces CI's invocation from one place. A shard that ran the command
    but not the ``PYTEST_ADDOPTS`` that loads the plugin would run a
    different file set under the same name -- measured 2026-12-07 on the
    pre-fix tree: shard 1 selected 592 files locally against CI's 398, with
    151 in common.
    """
    job = (workflow or _ci_workflow()).get("jobs", {}).get("test-shard") or {}
    for step in job.get("steps") or []:
        run = step.get("run") if isinstance(step, dict) else None
        if isinstance(run, str) and run.strip() and \
                run.strip().split()[0].endswith("pytest"):
            return step
    raise SystemExit(
        "ci.yml's test-shard job runs no pytest step; refusing to guess "
        "what the fast suite is")


def _workflow_argv(command: str) -> list[str]:
    """CI's command as argv, quoting honoured.

    A bare ``str.split()`` breaks on any argument a value in quotes holds a
    space in: CI runs ``pytest -q -m "not slow" ...``, and splitting on
    whitespace hands pytest ``not`` as the ``-m`` value and ``slow`` as a
    free positional, so the run collects a suite CI never runs and the
    shard identity check fails on the difference (measured 2026-12-06:
    ``ERROR: file or directory not found: slow`` and 50 shard failures).
    ``shlex.split`` keeps ``"not slow"`` one argument, the way the shell
    CI runs it does.
    """
    import shlex

    return shlex.split(command)


def ci_ruff_argv(workflow: dict | None = None) -> list[str]:
    """CI's ruff invocation, as argv (the ``ruff`` head included).

    Split with :func:`_workflow_argv`, the same shell-quoting split the
    fast-suite command uses: a ``str.split()`` here would break on any quoted
    value CI's lint line grows (it broke ``-m "not slow"`` for pytest),
    silently handing ruff a selection that is not the one the workflow
    spells. Two splitters for two commands CI writes the same way is the
    drift this module exists to remove.
    """
    job = (workflow or _ci_workflow()).get("jobs", {}).get("lint") or {}
    for command in _run_commands(job):
        argv = _workflow_argv(command)
        if argv and argv[0].endswith("ruff"):
            return argv
    raise SystemExit(
        "ci.yml's lint job runs no ruff command; refusing to guess the "
        "gated selection")


def _ci_shards_module():
    """``.github/ci/ci_shards.py`` loaded by path.

    It is CI's module, not a package, and it must not be imported into the
    product's namespace as if it were one. One loader, so the plan and the
    report verification below read the same code CI does.
    """
    import importlib.util

    path = REPO / ".github" / "ci" / "ci_shards.py"
    spec = importlib.util.spec_from_file_location("_delfin_ci_shards", path)
    if spec is None or spec.loader is None:
        raise SystemExit(f"cannot load CI's shard plan from {path}")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module



def ci_shard_environment(shard: int, shards: int, report_dir: Path,
                         workflow: dict | None = None) -> dict[str, str]:
    """The environment CI runs shard ``shard`` of ``shards`` with.

    Read from the workflow's pytest step (:func:`_ci_pytest_step`), with the
    two matrix values CI substitutes for: ``--shard=K/N`` and the report
    directory. ``PYTHONPATH`` gains the repository's ``.github/ci``, which is
    where ``-p shard_plugin`` is found -- CI puts it there through
    ``${{ github.workspace }}/.github/ci``.

    This is the whole difference between a shard and the suite: a run with
    CI's command but none of this environment runs EVERY file, under the name
    of one shard (measured 2026-12-07 on the pre-fix tree: 592 files selected
    for shard 1 against CI's 398, 151 in common).
    """
    import os

    step = _ci_pytest_step(workflow)
    env = {k: str(v) for k, v in (step.get("env") or {}).items()}

    def substituted(value: str) -> str:
        # CI's own expressions, substituted; anything left is a value this
        # check cannot interpret, and guessing it would run a different shard
        # than the one asked for.
        return (value.replace("${{ matrix.shard }}", str(shard))
                     .replace("${{ strategy.job-total }}", str(shards))
                     .replace("${{ github.workspace }}", str(REPO)))

    env = {k: substituted(v) for k, v in env.items()}
    addopts = env.get("PYTEST_ADDOPTS", "")
    if "--shard" not in addopts:
        raise SystemExit(
            "ci.yml's fast-suite step carries no --shard in PYTEST_ADDOPTS; "
            "refusing to run a shard by a mechanism CI does not use")
    leftover = [v for v in env.values() if "${{" in v]
    if leftover:
        raise SystemExit(
            f"ci.yml's fast-suite step carries {leftover[0]!r}, which this "
            "check cannot substitute; refusing to run a shard CI would not")
    # CI writes the report into the workspace root; here it goes where the
    # caller asked. The option is named in CI's own string, so the rewrite is
    # of the value only.
    words = []
    for word in env["PYTEST_ADDOPTS"].split():
        words.append(f"--shard-report={report_dir}" if word.startswith(
            "--shard-report=") else word)
    env["PYTEST_ADDOPTS"] = " ".join(words)
    # ``-p shard_plugin`` is found on PYTHONPATH; CI names the directory, and
    # it is added again only if CI's own line does not already carry it.
    pythonpath = [p for p in env.get("PYTHONPATH", "").split(os.pathsep) if p]
    ci_dir = str(REPO / ".github" / "ci")
    if ci_dir not in {str(Path(p).resolve()) for p in pythonpath}:
        pythonpath.append(ci_dir)
    env["PYTHONPATH"] = os.pathsep.join(pythonpath)
    return env


def derived_invariant_tests() -> list[str]:
    """The repo-wide invariant suites -- the ONE derivation, called here.

    An invariant suite is one that does not test a module: it scans the tree,
    so any change can break it while no import and no diff line names it. The
    question is answered by
    :func:`delfin.agent.pre_pr_check.whole_tree_guard_tests`, which unions the
    AST rule, the repository's naming convention and the hand-kept floor.
    This function exists as the precheck's reading of that answer (the
    repository root, ``SystemExit`` on an unreadable tree); the swarm lander
    reads the same function for its own worktree, so the two select the same
    set and neither can drift from the other.

    Why derived and not listed (measured 2026-12-06): the hand list of 7
    names plus the ``test_every_*`` glob leaves 208 scanners out, and
    ``tests/test_a_child_process_writes_into_no_real_home.py`` -- the
    invariant a bundle shipped without running -- is one of them.

    Empty is an ERROR, never a clean scan: a derivation that finds nothing
    has read nothing, and reporting "0 invariants" as a pass would be the
    silent-empty-answer failure this check exists to prevent.

    Measured 2026-12-07 on this tree: 3,708 tracked ``tests/*.py`` files, 252
    selected; re-measured on the merged tree 2026-12-08: 3,824 tracked
    ``tests/*.py`` files, 276 selected (the AST rule and the convention
    together select 273; the floor adds the three suites neither rule sees).
    """
    try:
        found = _whole_tree_guards.whole_tree_guard_tests(str(REPO))
    except RuntimeError as exc:
        raise SystemExit(f"{exc} (the invariant derivation cannot run and "
                         "must not report clean)")
    if not found:
        # This repository has 255 of them; zero means the derivation read the
        # wrong tree, and running nothing as "no invariants" is the silent
        # empty answer this check exists to prevent.
        raise SystemExit(
            f"the invariant derivation selected no test under {REPO}, which "
            "means it read the wrong tree; refusing to report a clean scan")
    return found


def collected_node_ids(python_exe: str | None = None,
                       command: str | None = None) -> list[str]:
    """The node ids one ``--collect-only`` process collects, sorted.

    ``command`` is CI's fast-suite command (read from the workflow); its
    args are reused with ``--collect-only`` so local collection selects
    exactly what CI collects, ``-m`` deselection and timeout flags included.
    """
    argv = _workflow_argv(command or ci_fast_suite_command())
    # CI's command already carries `-q`; adding a second one means
    # ``-qq`` (verbosity -2), which suppresses the per-test ``node id``
    # lines this check diffs -- measured 2026-12-06: 61,119 ids collected,
    # zero with ``::`` after a second ``-q``, and the identity check
    # refused on an empty half instead of comparing two. ``--collect-only``
    # is the only switch added to the verbosity CI already spells.
    argv += ["--collect-only", "-p", "no:cacheprovider"]
    # scratch/ holds throwaway review copies of whole test suites; the
    # repository's suite is tests/, and a copy of another tree under
    # scratch/ gets collected otherwise -- 10,878 import errors, measured
    # 2026-12-06. `norecursedirs` in the pytest config is the alternative,
    # but CI's own command does not carry it, so the exclusion is named here
    # where the collection is built, once.
    argv += ["--ignore=scratch"]
    run = subprocess.run([python_exe or sys.executable, "-m", *argv],
                         cwd=REPO, capture_output=True, text=True)
    if run.returncode not in (0, 5):      # 5: nothing collected
        raise SystemExit("collection failed; refusing to diff halves of a "
                         f"broken run:\n{run.stderr.strip()[-2000:]}")
    ids = [line.strip() for line in run.stdout.splitlines() if "::" in line]
    if not ids:
        raise SystemExit("collection returned no node ids; refusing to "
                         "treat that as agreement between two runs")
    return sorted(ids)


def collection_identity(python_exe: str | None = None,
                        command: str | None = None) -> list[str]:
    """Collect twice in SEPARATE processes; the node ids that differ.

    This is the check CI's aggregator enforces across shards: every shard
    must collect the same suite, because each shard collects the whole suite
    and runs its assigned files. A test id built at import time from
    something that moves -- ``gzip``'s header clock was the measured case --
    gives each process its own id, so the shards disagree and the required
    check fails while every shard is individually green.

    Empty list means the two processes agreed. Any difference is returned
    for the caller to report; an empty COLLECTION is an error above, never
    agreement.
    """
    first = collected_node_ids(python_exe, command)
    second = collected_node_ids(python_exe, command)
    # Fail closed on an EMPTY collection here too, not only inside
    # ``collected_node_ids``: this function's answer is "[] means the two
    # runs agreed", so an empty pair would read as agreement between two
    # processes that collected nothing. Measured 2026-12-07: the test for
    # this asserted ``== []``, which cannot fail, and a mutant that deletes
    # the refusal survived it.
    if not first or not second:
        raise SystemExit(
            "collection returned no node ids; refusing to treat two empty "
            "collections as agreement")
    if first == second:
        return []
    difference = sorted(set(first) ^ set(second))
    return difference


#: Names whose RETURN VALUE must not reach a log, a print or a serialisation
#: in clear text. This is the local stand-in for CodeQL's
#: ``py/clear-text-logging-sensitive-data`` query, which follows the value;
#: an AST cannot, so the name is the signal -- and that is why this check is
#: a WARNING list and never a failure.
_SECRET_NAME = re.compile(r"secret|token|password|credential", re.IGNORECASE)

#: Calls that put their argument in front of a reader: stdout, a log record,
#: a JSON document. ``write`` is here for a file a log is written to.
_LOG_SINKS = frozenset({
    "print", "dumps", "info", "debug", "warning", "error", "exception",
    "critical", "log", "write",
})


def _flagged_call_names(node: ast.AST) -> list[str]:
    """Calls named like a secret whose value reaches ``node``, innermost sink first.

    The descent stops at a nested LOG SINK: for
    ``print(json.dumps(read_token()))`` the value is already in a string at
    ``dumps``, and that call is reported on its own pass, so ``print`` must
    not report the same site again (measured 2026-12-07: reporting the
    nested call from both passes said one site was two).
    """
    found: list[str] = []
    if isinstance(node, ast.Call):
        # The argument itself may BE the call: ``print(get_token())``.
        name = (getattr(node.func, "attr", None)
                or getattr(node.func, "id", None) or "")
        if name in _LOG_SINKS:
            return found            # reported by its own pass, not here
        if name and _SECRET_NAME.search(name):
            found.append(name)
    for child in ast.iter_child_nodes(node):
        found.extend(_flagged_call_names(child))
    return found


def clear_text_logging_warnings(root: Path | None = None) -> list[str]:
    """``path:line: what`` for each suspected clear-text secret log.

    The shape: a call to a log/print/serialise sink whose argument subtree
    calls a function whose NAME says secret/token/password/credential.

    A WARNING list, deliberately: the name is a heuristic. On this tree the
    six sites it finds are all false positives -- ``credentials_path()``
    returns a path, ``_refuse_insecure_no_token()`` returns a refusal,
    ``token_hex()`` writes a file -- and a check that failed on them would
    be turned off within a day. CodeQL keeps the value-following question;
    this answers the cheap question locally and says so.
    """
    base = root or REPO
    warnings: list[str] = []
    for path in sorted(base.rglob("*.py")):
        rel = path.relative_to(base).as_posix()
        # Copies of a tree this check does not own: ``tests/`` is the suite,
        # ``env/`` and ``literature/`` are data, and ``scratch/`` and the
        # hidden dot-directories hold review copies of other trees (measured
        # 2026-12-07: 4 of the 10 warnings came from ``scratch/base-pck`` and
        # ``.delfin-trash``). A copy is reported against the file it copies.
        if rel.startswith(("tests/", "env/", "literature/")) or any(
                part.startswith(".") for part in rel.split("/")[:-1]) or \
                rel.startswith("scratch/"):
            continue
        try:
            tree = ast.parse(path.read_text(encoding="utf-8",
                                            errors="replace"))
        except SyntaxError:
            continue
        for node in ast.walk(tree):
            if not isinstance(node, ast.Call):
                continue
            # The sink is the last name of the call: ``print``, or the method
            # of ``log.info(...)``/``logger.warning(...)``/``json.dumps(...)``.
            # Reading only a bare name dropped every attribute call, so
            # ``log.info(get_token())`` was never flagged (measured
            # 2026-12-07; the sites visible on this tree are attribute-free,
            # so the miss had been invisible).
            sink = getattr(node.func, "attr", None) or getattr(
                node.func, "id", None) or ""
            if sink not in _LOG_SINKS:
                continue
            for argument in node.args:
                for name in _flagged_call_names(argument):
                    warnings.append(
                        f"{rel}:{node.lineno}: {sink}() carries the "
                        f"result of {name}() in clear text")
    return warnings


def _ci_python_versions(workflow: dict | None = None) -> dict[str, str]:
    """The Python version each CI job sets up, as ``job -> version``."""
    jobs = (workflow or _ci_workflow()).get("jobs") or {}
    out: dict[str, str] = {}
    for key, job in jobs.items():
        for step in (job or {}).get("steps") or []:
            uses = str((step or {}).get("uses") or "")
            if "setup-python" not in uses:
                continue
            version = str(((step or {}).get("with") or {})
                          .get("python-version") or "")
            if version:
                out[key] = version
    return out


def interpreter_refusal(workflow: dict | None = None,
                        version: tuple[int, int] | None = None,
                        exe: str | None = None) -> str:
    """``""`` when the measuring interpreter is CI's, else why it is refused.

    CI's required check (``test``) is only reached when every shard ran, and
    the shards run one interpreter: the version the ``test-shard`` job sets
    up. A local run on another version measures a different environment --
    the package admits two (``pyproject.toml``), production runs one -- so a
    green run there would be read as a pass for a check it never touched.
    The version is read from the workflow, not from a constant here.

    ``exe`` is the interpreter that MEASURES -- ``precheck --python`` or this
    process -- and that is the version this refusal must judge: reading
    ``sys.version_info`` made the message advise "rerun with --python" while
    the rerun still read this process's own version, so the advice could not
    clear its own refusal (measured 2026-12-08). A version that cannot be
    read is REFUSED, not assumed to be CI's: an unknown interpreter is not
    CI's on trust.
    """
    wanted = _ci_python_versions(workflow).get("test-shard", "")
    if not wanted:
        raise SystemExit(
            "ci.yml's test-shard job names no Python version; refusing to "
            "guess which interpreter CI's required check runs on")
    have = version
    if have is None and exe:
        have = interpreter_version(exe)
        if have is None:
            return (f"cannot read the Python version of {exe}, so it cannot "
                    f"be shown to be the {wanted} CI's test-shard job runs; "
                    "a suite result there is not a result for CI")
    if have is None:
        have = sys.version_info[:2]
    if f"{have[0]}.{have[1]}" != wanted:
        return (f"this precheck runs on Python {have[0]}.{have[1]} and CI's "
                f"test-shard job runs {wanted}; a suite result here is not a "
                f"result for CI -- rerun with --python pointing at a {wanted} "
                "interpreter, or expect the shard's verdict to differ")
    return ""


def interpreter_version(exe: str) -> tuple[int, int] | None:
    """``(major, minor)`` of the interpreter ``exe``, or None when unreadable.

    The probe is the shipped one,
    :func:`delfin.agent.project_introspect._python_version`, reused rather
    than written again: it is DELFIN's "which version is this interpreter"
    call, and a second copy would drift from it. This process is answered
    without starting a child.
    """
    import shutil

    from delfin.agent import project_introspect as _introspect

    path = shutil.which(exe) or exe
    try:
        if Path(path).resolve() == Path(sys.executable).resolve():
            return sys.version_info[:2]
    except OSError:
        return None
    parts = (_introspect._python_version(Path(path)) or "").split(".")
    if len(parts) < 2:
        return None
    try:
        return (int(parts[0]), int(parts[1]))
    except ValueError:
        return None


# ---------------------------------------------------------------------------
# Every CI job: run here, or refused by name.


#: The CI jobs this command reproduces, and the check that reproduces each:
#: the job key in ``ci.yml`` -> the ``precheck`` step that runs it. A job that
#: is here is measured by a local run; a job that is not must be refused by
#: name (:func:`uncovered_ci_jobs`), never passed over in silence.
COVERED_CI_JOBS = {
    "test": "the shard reports + the pull request's hygiene",
    "test-shard": "--shard N, with CI's own plugin and environment",
    "lint": "ruff with CI's own selection",
}


def _job_runs_on_nightly(job: dict) -> bool:
    """True when the job's ``if:`` makes it a scheduled/dispatch-only job.

    A nightly job is not a check a pull request has to pass, so a precheck
    that does not run it is not covering less than CI does. Read from the
    workflow's own ``if:``, so a job that stops being nightly stops being
    skipped here the same day.
    """
    condition = str(job.get("if") or "")
    return "schedule" in condition or "workflow_dispatch" in condition


def _gated_test_files(job: dict) -> set[str]:
    """The ``tests/...`` paths a job's pytest command names, globs expanded.

    CI runs these through a shell, which expands a family such as
    ``tests/test_opi_*.py`` before pytest sees it; an unexpanded glob is not a
    path and would never match a diff. The trees are expanded the same way --
    against the working tree, as the shell does -- rather than from a git
    listing, so this stays a pure reading of the workflow.
    """
    import glob
    import shlex

    found: set[str] = set()
    for command in _run_commands(job):
        for word in shlex.split(command):
            if not word.startswith("tests/"):
                continue
            if any(c in word for c in "*?["):
                found |= {Path(p).relative_to(REPO).as_posix()
                          for p in glob.glob(str(REPO / word))}
            else:
                found.add(word)
    return found


def uncovered_ci_jobs(changed: list[str], workflow: dict | None = None
                      ) -> list[str]:
    """The CI jobs this command cannot reproduce, as ``job: why`` lines.

    Three outcomes per job, and no fourth:

    * it is in :data:`COVERED_CI_JOBS` -- ``precheck`` runs it;
    * it is nightly-only (``if:`` names ``schedule``/``workflow_dispatch``),
      which no pull request has to pass -- reported, not required;
    * otherwise it is a job this machine cannot stand up (a container
      runtime, the ``[orca]`` extra on another interpreter, the conda
      toolchains, the pinned reference environment). It is reported with its
      name, and it becomes a FAILURE when the diff touches a test the job
      names: that is the case where a green local run would be read as
      coverage the run never had.

    An empty result means every job was accounted for.
    """
    jobs = (workflow or _ci_workflow()).get("jobs") or {}
    out: list[str] = []
    for key, job in jobs.items():
        if key in COVERED_CI_JOBS:
            continue
        if _job_runs_on_nightly(job or {}):
            continue
        gated = _gated_test_files(job or {})
        touched = sorted(t for t in gated if t in set(changed))
        name = (job or {}).get("name") or key
        if touched:
            out.append(
                f"{key} ({name}): this diff changes a test that job gates "
                f"({touched[0]}), and this command cannot run that job")
    return out


def _ci_jobs_not_run_here(workflow: dict | None = None) -> list[str]:
    """Every CI job this command does not run, one line each, for the report."""
    wf = workflow or _ci_workflow()
    versions = _ci_python_versions(wf)
    out: list[str] = []
    for key, job in (wf.get("jobs") or {}).items():
        if key in COVERED_CI_JOBS:
            continue
        name = (job or {}).get("name") or key
        python = f" on Python {versions[key]}" if key in versions else ""
        if _job_runs_on_nightly(job or {}):
            out.append(f"{key} ({name}): nightly only, no pull request runs it")
        else:
            out.append(f"{key} ({name}){python}: not run here (needs this "
                       "job's own environment); refused if the diff reaches "
                       "a test it gates")
    return out


def _single_shard_problems(module, report_dir: Path, shard: int) -> list[str]:
    """What is wrong with ONE shard's report; empty when it verified.

    CI's ``verify`` answers for the whole matrix: it wants one directory per
    shard under a root and refuses a root holding a single shard's report
    ("expected 6 shard reports, found 0" measured 2026-12-10 against the
    report the real plugin writes). A local ``--shard N`` has exactly one
    report, laid out flat in ``--shard-report``'s directory, so the checks
    that do not compare shards with each other are applied to that one
    report -- through CI's own ``_read_report``, so the report format is not
    parsed a second time here.

    Refuses (never passes) when the report is unreadable or incomplete: the
    plugin writes ``meta.json`` only at session end, so a killed run leaves
    a directory that cannot verify and this says so.
    """
    if not report_dir.is_dir():
        return [f"{report_dir}: no report directory; the shard wrote nothing"]
    problems: list[str] = []
    report = module._read_report(report_dir, problems)
    if report is None:
        return problems or [f"{report_dir}: unreadable shard report"]
    if report["shard"] != shard:
        problems.append(f"the report is for shard {report['shard']}, "
                        f"not shard {shard}")
    if report["exitstatus"] != 0:
        problems.append(f"pytest exit status {report['exitstatus']}")
    if not report["selected"]:
        problems.append("the shard selected no test")
    if not report["universe"]:
        problems.append("the shard collected nothing (empty universe)")
    dup = [n for n, c in Counter(report["ran"]).items() if c > 1]
    if dup:
        problems.append(f"{len(dup)} test(s) ran twice, e.g. {dup[0]}")
    sel, ran = set(report["selected"]), set(report["ran"])
    if sel - ran:
        problems.append(f"{len(sel - ran)} selected test(s) did not finish, "
                        f"e.g. {sorted(sel - ran)[0]}")
    if ran - sel:
        problems.append(f"{len(ran - sel)} test(s) ran that were not "
                        f"selected, e.g. {sorted(ran - sel)[0]}")
    if ran - set(report["universe"]):
        problems.append(f"{len(ran - set(report['universe']))} test(s) are "
                        "not in the collected suite")
    return problems


def _run_ci_shard(shard: int, exe: str, report_dir: Path,
                  failures: list[str]) -> bool:
    """Run shard ``shard`` the way CI does; True when the report verified.

    The command, the environment and the selector all come from the workflow:
    CI's pytest line, CI's ``PYTEST_ADDOPTS`` with the matrix values
    substituted, ``.github/ci`` on ``PYTHONPATH`` for ``-p shard_plugin``.
    The plugin then deselects every file outside the shard at collection
    time, so the files that DO run are CI's choice and the leaks between them
    are the leaks CI has.

    After the run, the report the plugin wrote is checked against CI's own
    PER-SHARD contract (:func:`_single_shard_problems`) -- this
    shard's id, the split CI's workflow names, a plan digest that is CI's
    plan over the universe the run itself collected, exactly the files CI
    assigns to this shard, every one of them finished, pytest exit 0. A run
    whose report cannot be checked is a FAILURE, never a pass: the plugin
    writes ``meta.json`` only at session end, so a killed run leaves nothing
    to check and says so.

    ``ci_shards.verify`` is deliberately NOT used here: it is the
    ACROSS-shard aggregator, it wants the N report directories CI downloads,
    and it answers "expected N shard reports, found 0" for the one directory
    a local shard writes (measured 2026-12-08 on this tree: a complete,
    verified-by-contract report was reported as a failure, so every
    ``--shard`` run failed after its shard had passed).
    """
    shards = ci_shard_count()
    if not 1 <= shard <= shards:
        raise SystemExit(
            f"--shard {shard} is outside 1..{shards}, the count ci.yml names")
    command = ci_fast_suite_command()
    argv = _workflow_argv(command)
    if argv[0].endswith("pytest"):
        argv = [exe, "-m", *argv]
    env = {**os.environ, **ci_shard_environment(shard, shards, report_dir)}
    print(f"shard {shard}/{shards}: $ {' '.join(argv)}")
    print(f"  PYTEST_ADDOPTS={env['PYTEST_ADDOPTS']}")
    run = subprocess.run(argv, cwd=REPO, env=env)
    if run.returncode != 0:
        failures.append(f"shard {shard} of the fast suite")
    module = _ci_shards_module()
    # ONE shard has one flat report; CI's ``verify`` is for the whole matrix
    # (it wants one directory per shard and answers "expected N shard
    # reports, found 0" for a single flat one -- measured 2026-12-10).
    problems = _single_shard_problems(module, report_dir, shard)
    if problems:
        print(f"the shard's report does not check out: {problems[0]}",
              file=sys.stderr)
        failures.append(f"shard {shard} report")
        return False
    selected = report_dir / "selected.txt"
    print(f"shard {shard}/{shards}: "
          f"{len(selected.read_text(encoding='utf-8').splitlines())} tests "
          "selected by CI's own plugin, report checked against CI's plan")
    return True


def _run_pr_hygiene(diff: str, failures: list[str], exe: str | None = None) -> None:
    """CI's ``pr_hygiene.py`` over this diff.

    CI runs it on the pull request's commits with the description in
    ``PR_BODY``; locally the same script runs over ``--diff``, and the
    description is the caller's environment if it set one. Its exit status is
    the verdict, exactly as in CI: this reads the script's own answer rather
    than re-implementing its rules, so a rule added there is enforced here the
    same day.

    The child gets ``PR_BODY`` plus what it needs to FIND ``git``: the script
    shells out to git, and handing it ``PR_BODY`` alone left ``PATH`` unset, so
    the lookup fell to CPython's confstr fallback. That fallback HAPPENS to
    work on this host (measured 2026-12-08: the pre-fix tree passed with
    ``PATH`` removed from the caller too), which is not the same as being
    right -- a child that cannot find ``git`` cannot run this check at all, and
    whether it can is then a property of the interpreter rather than of the
    environment the caller handed it. ``PATH`` (the caller's, or the standard
    search path) and ``SYSTEMROOT`` (Windows needs it to start a process at
    all) are the two kept besides the body.

    The interpreter is the one this run measures with (``--python``), and an
    unobtainable one is a NAMED failure rather than an exception out of the
    entry point: with ``sys.executable`` empty the pre-fix tree raised
    ``PermissionError: [Errno 13] Permission denied: ''`` out of this
    function (measured 2026-12-08), which is a crash of the whole precheck
    rather than a failure of its hygiene step.
    """
    script = REPO / ".github" / "ci" / "pr_hygiene.py"
    interpreter = exe or sys.executable
    if not interpreter or not Path(interpreter).exists():
        print(f"cannot run CI's pr_hygiene.py: no interpreter at "
              f"{interpreter!r}", file=sys.stderr)
        failures.append("pull request hygiene (CI's pr_hygiene.py)")
        return
    kept = {k: v for k, v in os.environ.items()
            if k in ("PR_BODY", "PATH", "SYSTEMROOT")}
    kept.setdefault("PATH", os.defpath)
    run = subprocess.run(
        [interpreter, str(script), "--range", diff], cwd=REPO,
        capture_output=True, text=True, env=kept)
    sys.stdout.write(run.stdout)
    sys.stderr.write(run.stderr)
    if run.returncode != 0:
        failures.append("pull request hygiene (CI's pr_hygiene.py)")


# ---------------------------------------------------------------------------
# The precheck command itself.


def _precheck_parser() -> "argparse.ArgumentParser":
    """The ``delfin-dev precheck`` argument parser, built without running.

    ``precheck`` itself spends the parse and then runs the checks, so a test
    that wants only "does the command accept this option" has no way to ask
    through ``precheck``: an unknown option and an accepted one are both
    reachable only after the parse. Those tests reached for ``--help`` to stop
    early, but argparse answers ``--help`` BEFORE it validates anything else,
    so ``["--shard", "1", "--help"]`` exits 0 on a tree with no ``--shard``
    -- the assertion could not fail (measured 2026-12-07, land test duty).
    This function is the parse alone; ``precheck`` uses it and so may a test.
    """
    import argparse

    parser = argparse.ArgumentParser(
        prog="delfin-dev precheck",
        description="Run what CI runs, locally: the repo-wide invariant "
                    "suites (derived by AST), the shard collection identity "
                    "check, one fast-suite shard, ruff with CI's selection, "
                    "a clear-text-logging warning list, and the changed "
                    "files' pins.",
        add_help=False,
    )
    parser.add_argument(
        "--diff", default="origin/main...HEAD",
        help="git revision range to diff (default origin/main...HEAD)",
    )
    parser.add_argument(
        "--python", default=None,
        help="interpreter for the pytest runs (default sys.executable)",
    )
    parser.add_argument(
        "--skip-ruff", action="store_true",
        help="skip the ruff gated-selection check",
    )
    parser.add_argument(
        "--shard", type=int, default=None, metavar="N",
        help="run CI's shard N of the fast suite (1..the count ci.yml "
             "names). Without it, only the changed files' pins run.",
    )
    parser.add_argument(
        "--skip-invariants", action="store_true",
        help="skip the derived invariant suites (276 files measured on "
             "2026-12-08 -- the run prints the current count; CI runs them "
             "on every push)",
    )
    parser.add_argument(
        "--skip-collection", action="store_true",
        help="skip collecting the suite twice (that is two ~100 s runs)",
    )
    return parser


def precheck(argv: list[str]) -> int:
    """Run what CI runs, on the current tree: the derived invariant suites,
    the collection identity check, one shard of the fast suite (or the
    changed files' pins), ruff with CI's own selection, the clear-text
    warnings, and the protocol regeneration. Exit non-zero on any failure."""
    parser = _precheck_parser()
    # argparse answers --help while it parses, so the parser the command uses
    # carries it; _precheck_parser builds it without, for a caller that wants
    # the parse alone (a test asking "does this option exist").
    parser.add_argument("-h", "--help", action="help",
                        help="show this help message and exit")
    args = parser.parse_args(argv)
    # A full precheck (the invariant suites, the two whole-suite collections,
    # a CI shard) starts under ONE host-wide admission -- the load light, then
    # a test slot: ``run_admission``, the call the swarm lander's test duty
    # makes too. It decides when the checks start, never which. A pins-only
    # run of a few files is targeted, and goes straight on.
    # A host that never admits the run (ROT, or every slot held, for hours)
    # ends it UNRUN with its own exit status: an infra wait, not a failure.
    from delfin.agent.swarm.run_admission import (
        INFRA_WAIT_EXIT, AdmissionTimeout, admitted_test_run)
    full = (not args.skip_invariants or not args.skip_collection
            or args.shard is not None)
    try:
        with (admitted_test_run("delfin-dev precheck") if full
              else contextlib.nullcontext()):
            return _precheck_checks(args)
    except AdmissionTimeout as exc:
        print(f"precheck NOT RUN: {exc}", file=sys.stderr)
        return INFRA_WAIT_EXIT


def _precheck_checks(args: "argparse.Namespace") -> int:
    """The checks of :func:`precheck`, on its parsed arguments."""
    changed = changed_files(args.diff)
    pins = select_pins(changed)
    # A deleted test file is still in the diff, but pytest cannot run it. A
    # branch that legitimately removes a test would otherwise fail precheck on
    # "file or directory not found" rather than on anything it measured.
    pins = {p for p in pins if (REPO / p).is_file()}
    # The other side of the wire is a `.test.ts`, run by `bun test` in tui.yml.
    # `select_pins` is right to name it -- that is what a caller wants to know
    # -- but it cannot be an argv entry for `python -m pytest`: pytest answers
    # "not found: ...generated.test.ts" and precheck reports "pytest pins", so
    # every protocol.py change was red for a pin it could never collect, and
    # the Python pin never ran. The filter is here, where the file is about to
    # be run, for the same reason as the deleted-file filter above.
    unrunnable = {p for p in pins if not p.endswith(".py")}
    pins = pins - unrunnable
    print(f"changed files: {len(changed)}; pin test files: {len(pins)}")
    for skipped in sorted(unrunnable):
        print(f"not a pytest file, left to its own runner: {skipped}")

    failures: list[str] = []
    exe = args.python or sys.executable

    # (0) Which interpreter. CI's required check runs one version, and the
    # result of a run on another is not a result for that check. Judged on
    # ``exe`` -- the interpreter every subprocess of this run uses -- so the
    # advice "rerun with --python" is one the rerun can satisfy.
    refusal = interpreter_refusal(exe=exe)
    if refusal:
        print(f"interpreter: {refusal}", file=sys.stderr)
        failures.append("interpreter")

    # (1) The repo-wide invariant suites, derived rather than listed. These
    # are the tests a diff can break without naming: they scan the tree.
    if not args.skip_invariants:
        invariants = derived_invariant_tests()
        print(f"invariant suites (derived by AST): {len(invariants)}")
        run = subprocess.run(
            [exe, "-m", "pytest", "-q", "-p", "no:cacheprovider",
             *invariants], cwd=REPO)
        if run.returncode != 0:
            failures.append("invariant suites")

    # (2) The shard identity check: two collections in separate processes
    # must produce the same node ids, or the shards divide one suite that
    # does not exist as a single thing.
    if not args.skip_collection:
        disagree = collection_identity(exe)
        if disagree:
            print(f"collection is not stable across processes: "
                  f"{len(disagree)} node id(s) differ, e.g. {disagree[0]}",
                  file=sys.stderr)
            failures.append("collection identity")
        else:
            print("collection is identical in two separate processes")

    # (3) One shard of CI's fast suite -- CI's own mechanism, not a file list
    # of ours: CI's command, CI's environment, CI's plugin deciding which
    # files run. A file list built here was measured wrong twice (the
    # ``tests/*.py`` glob misses ``tests/agent_dryrun/`` and carries 16
    # helpers; shard 1 overlapped CI's in 151 of 592 files).
    if args.shard is not None:
        report_dir = Path(tempfile.mkdtemp(prefix="delfin-precheck-shard-"))
        if _run_ci_shard(args.shard, exe, report_dir, failures):
            # CI's ``test`` job runs this beside the shards, so a verified
            # shard is where the local run reaches it too.
            _run_pr_hygiene(args.diff, failures, exe)

    for line in _ci_jobs_not_run_here():
        print(f"ci job not run here: {line}")
    for line in uncovered_ci_jobs(changed):
        print(f"ci job NOT COVERED: {line}", file=sys.stderr)
        failures.append(f"CI job this command cannot run: {line.split(' ')[0]}")
    if pins:
        pytest = [exe, "-m", "pytest", "-q", *sorted(pins)]
        print("$", " ".join(pytest))
        run = subprocess.run(pytest, cwd=REPO)
        if run.returncode != 0:
            failures.append("pytest pins")

    # (4) ruff, with the selection CI's lint job names -- read from the
    # workflow, so a rule added there is enforced here the same day.
    if not args.skip_ruff:
        ci_argv = ci_ruff_argv()
        ruff = [exe, "-m", ci_argv[0], *ci_argv[1:]]
        print("$", " ".join(ruff))
        run = subprocess.run(ruff, cwd=REPO, capture_output=True, text=True)
        sys.stdout.write(run.stdout)
        sys.stderr.write(run.stderr)
        if run.returncode != 0:
            failures.append("ruff with CI's selection")

    # (5) The clear-text-logging stand-in: a WARNING list by design.
    for warning in clear_text_logging_warnings():
        print(f"warning: {warning}")

    protocol_paths = [p for p in changed
                      if p == "delfin/agent/service/protocol.py"]
    if protocol_paths:
        schema = load_protocol_schema()
        text = generate_protocol_text(schema)
        committed = (REPO / "tui" / "src" / "protocol" / "generated.ts"
                     ).read_text(encoding="utf-8")
        if text == committed:
            print("tui/src/protocol/generated.ts matches the Python "
                  "definition")
        else:
            print("tui/src/protocol/generated.ts is stale: regenerate it "
                  "with `bun scripts/gen-protocol.ts` from the `tui` "
                  "directory",
                  file=sys.stderr)
            failures.append("TUI protocol regeneration")

    if failures:
        print("precheck FAILED: " + "; ".join(failures))
        return 1
    print("precheck OK")
    return 0

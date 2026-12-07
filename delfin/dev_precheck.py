"""``delfin-dev precheck``: run what CI runs, locally, before a push.

A pull request can pass its own tests and still fail CI on a check that
lives elsewhere in the tree or in the pipeline itself. This module answers
that from one command, on the current tree. It READS CI's definitions
instead of copying them -- a list in this file that duplicates a list in
``.github/workflows/ci.yml`` is the drift this module exists to remove:

- the fast suite's shard command and shard count, and the ruff selection,
  are read out of ``ci.yml``;
- the shard plan (which test file runs in which shard) is CI's own
  ``.github/ci/ci_shards.plan()`` over ``test-durations.json``;
- the repo-wide invariant set is DERIVED by AST, not listed by hand:
  every test that enumerates ``tests/`` or ``delfin/`` (see
  :func:`delfin.agent.pre_pr_check._scan_areas`), which is the set whose
  hand-written form was measured incomplete (a bundle shipped without
  ``tests/test_a_child_process_writes_into_no_real_home.py``);
- collection is run twice in separate processes and the node ids diffed:
  the shard identity check, which fails when a parametrized test id
  carries a wall clock (gzip header time) and the shards then collect
  different suites;
- a WARNING list for the CodeQL ``py/clear-text-logging`` shape (a text
  built from a call whose name says secret/token/password/credential,
  reaching ``print``/a log/``json.dumps``), which is a stand-in and so
  never fails the run.

Plus the changed-file pin mapping and the TUI protocol regeneration that
were already here.
"""
from __future__ import annotations

import ast
import json
import re
import subprocess
import sys
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]

#: Files the TUI protocol pin watches. When one changes, precheck
#: regenerates the TypeScript from the Python definition and compares.
PROTOCOL_PIN = "tui/test/protocol/generated.test.ts"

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
    ("delfin/agent/service/protocol.py", {PROTOCOL_PIN}),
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
    job = (workflow or _ci_workflow()).get("jobs", {}).get("test-shard") or {}
    for command in _run_commands(job):
        if command.split()[0].endswith("pytest"):
            return command
    raise SystemExit(
        "ci.yml's test-shard job runs no pytest command; refusing to guess "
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
    """CI's ruff invocation, as argv (the ``ruff`` head included)."""
    job = (workflow or _ci_workflow()).get("jobs", {}).get("lint") or {}
    for command in _run_commands(job):
        argv = command.split()
        if argv and argv[0].endswith("ruff"):
            return argv
    raise SystemExit(
        "ci.yml's lint job runs no ruff command; refusing to guess the "
        "gated selection")


def ci_shard_plan(files: set[str], shards: int) -> dict[str, int]:
    """CI's own file -> shard assignment for ``files``.

    ``.github/ci/ci_shards.py`` is loaded by path: it is CI's module, not a
    package, and it must not be imported into the product's namespace as if
    it were one.
    """
    import importlib.util

    path = REPO / ".github" / "ci" / "ci_shards.py"
    spec = importlib.util.spec_from_file_location("_delfin_ci_shards", path)
    if spec is None or spec.loader is None:
        raise SystemExit(f"cannot load CI's shard plan from {path}")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    try:
        durations = module.load_durations()
    except (OSError, KeyError, ValueError) as exc:
        raise SystemExit(
            f"cannot read CI's test-durations.json ({exc}); the shard plan "
            "cannot be computed locally")
    return module.plan(files, durations, shards)


#: Where pytest is told to collect. One directory, so the list is the
#: repository's suite and not whatever a shell glob expands to.
_TEST_ROOT = REPO / "tests"

#: The repository's naming convention for a whole-tree guard: a module whose
#: name carries one of these is in the invariant set even when it reads the
#: tree through a helper the AST rule cannot follow (measured: 150 of the
#: named guards have no inline glob).
_NAMED_INVARIANT_PATTERNS = (
    "invariant", "every_", "no_", "ledger", "unmounted", "personal",
    "docstring",
)


def derived_invariant_tests() -> list[str]:
    """The repo-wide invariant suites, DERIVED from the tests' own AST.

    An invariant suite is one that does not test a module -- it scans the
    tree, so any change can break it while no import and no diff line names
    it. The question "does this test scan ``tests/`` or ``delfin/``?" is
    answered by :func:`delfin.agent.pre_pr_check._scan_areas`, the same
    single place the selection uses, so there is one derivation and not two.

    The derivation is a UNION of two rules, because neither alone is the set
    (measured 2026-12-06, wave w203/lci-a3): the AST rule names the modules
    that scan the tree from their own source; the repository's naming
    convention (``invariant``, ``every_``, ``no_``, ``ledger``, ``unmounted``,
    ``personal``, ``docstring``) adds the guards that read the tree through a
    helper, which no AST of the caller can see -- 150 of the named guards had
    no inline glob. Both halves answer the same question "does this test
    guard the tree as a whole", so they extend this one derivation instead
    of a second implementation.

    Why derived and not listed (measured 2026-12-06): the hand list in
    ``delfin.agent.swarm.land.INVARIANT_SUITES`` holds 7 names and the
    ``test_every_*`` glob adds the enumerators; 53 more tests scan the tree
    in shapes neither names, and
    ``tests/test_a_child_process_writes_into_no_real_home.py`` -- the
    invariant a bundle shipped without running -- is one of them.

    Empty is an ERROR, never a clean scan: a derivation that finds nothing
    has read nothing, and reporting "0 invariants" as a pass would be the
    silent-empty-answer failure this check exists to prevent.
    """
    from delfin.agent.pre_pr_check import _scan_areas

    found: list[str] = []
    for path in sorted(_TEST_ROOT.glob("*.py")):
        try:
            source = path.read_text(encoding="utf-8")
        except OSError as exc:
            raise SystemExit(f"cannot read {path} ({exc}); the invariant "
                             "derivation cannot run and must not report "
                             "clean")
        rel = path.relative_to(REPO).as_posix()
        selected = _scan_areas(source, rel) or any(
            pat in path.name for pat in _NAMED_INVARIANT_PATTERNS)
        if selected:
            found.append(rel)
    if not found:
        raise SystemExit(
            "the invariant derivation selected no test at all, which means "
            "it read nothing; refusing to report a clean scan")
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
        if rel.startswith(("tests/", "env/", "literature/")):
            continue
        try:
            tree = ast.parse(path.read_text(encoding="utf-8",
                                            errors="replace"))
        except SyntaxError:
            continue
        for node in ast.walk(tree):
            if not isinstance(node, ast.Call):
                continue
            if getattr(node.func, "attr", None) or getattr(
                    node.func, "id", None) not in _LOG_SINKS:
                continue
            sink = getattr(node.func, "attr", None) or node.func.id
            if sink not in _LOG_SINKS:
                continue
            for argument in node.args:
                for inner in ast.walk(argument):
                    if not isinstance(inner, ast.Call):
                        continue
                    name = (getattr(inner.func, "attr", None)
                            or getattr(inner.func, "id", None) or "")
                    if name and _SECRET_NAME.search(name):
                        warnings.append(
                            f"{rel}:{node.lineno}: {sink}() carries the "
                            f"result of {name}() in clear text")
    return warnings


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
        help="skip the derived invariant suites (they are ~60 files and a "
             "minute; CI runs them on every push)",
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

    changed = changed_files(args.diff)
    pins = select_pins(changed)
    # A deleted test file is still in the diff, but pytest cannot run it. A
    # branch that legitimately removes a test would otherwise fail precheck on
    # "file or directory not found" rather than on anything it measured.
    pins = {p for p in pins if (REPO / p).is_file()}
    print(f"changed files: {len(changed)}; pin test files: {len(pins)}")

    failures: list[str] = []
    exe = args.python or sys.executable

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

    # (3) One shard of CI's fast suite, planned by CI's own code.
    if args.shard is not None:
        shards = ci_shard_count()
        if not 1 <= args.shard <= shards:
            raise SystemExit(
                f"--shard {args.shard} is outside 1..{shards}, the count "
                "ci.yml names")
        files = {p.relative_to(REPO).as_posix()
                 for p in _TEST_ROOT.glob("*.py")}
        assignment = ci_shard_plan(files, shards)
        mine = sorted(f for f in files
                      if assignment.get(f, 0) == args.shard)
        if not mine:
            raise SystemExit(
                f"CI's plan assigns no file to shard {args.shard}; refusing "
                "to report an empty shard as a pass")
        print(f"shard {args.shard}/{shards}: {len(mine)} files "
              "(CI's own ci_shards.plan)")
        run = subprocess.run(
            [exe, "-m", "pytest", "-q", "-p", "no:cacheprovider",
             "-m", "not slow", *mine], cwd=REPO)
        if run.returncode != 0:
            failures.append(f"shard {args.shard} of the fast suite")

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
            print("tui/src/protocol/generated.ts is stale: regenerate "
                  "with delfin-dev precheck --write-protocol",
                  file=sys.stderr)
            failures.append("TUI protocol regeneration")

    if failures:
        print("precheck FAILED: " + "; ".join(failures))
        return 1
    print("precheck OK")
    return 0

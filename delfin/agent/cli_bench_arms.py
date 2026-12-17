"""``delfin-agent bench arms ...`` -- run a task set under several arms.

The product entry point for delfin/agent/bench_arms.py: the same task
set, an external agent command from a LOCAL untracked config, the plain
tool-calling baseline on DELFIN's own provider path, and one row schema
with 95 % CIs for the comparison. The verbs:

  run      put every task of a set through every named arm
  summary  print the CI table of a rows file written by ``run``

No agent product is named here: the external command exists only in the
operator's local config file, which this module reads and never writes.
"""
from __future__ import annotations

import argparse
import os
import sys
from pathlib import Path


def _default_config_path() -> Path:
    """The local, untracked arm config: $DELFIN_BENCH_ARMS_CONFIG, else
    ``~/.delfin/bench_arms.json`` (same home convention as the other
    benchmark runtime state)."""
    raw = os.environ.get("DELFIN_BENCH_ARMS_CONFIG", "").strip()
    if raw:
        return Path(raw).expanduser()
    return Path.home() / ".delfin" / "bench_arms.json"


def configure_parser(arms_parser: argparse.ArgumentParser
                     ) -> argparse.ArgumentParser:
    """Give *arms_parser* (the ``bench arms`` subparser) its verbs and
    route them to :func:`run_args`.

    cli.py calls this on the ``arms`` subparser of its ``bench``
    subcommand, so the flags are parsed by argparse itself and the
    handler receives a Namespace -- the same wiring as the ``swarm``
    verb (cli_swarm). The inner ``run``/``summary`` subparsers write the
    verb into ``bench_action``, overwriting the outer subcommand name;
    ``set_defaults(func=run_args)`` likewise overrides ``cmd_bench``, so
    ``delfin-agent bench arms run`` reaches THIS handler, not the LLM
    benchmark one.
    """
    parser = arms_parser
    parser.description = (
        "Run one task set through several agent arms -- an external "
        "agent command from a local untracked config, and the plain "
        "tool-calling baseline on DELFIN's provider path -- graded by "
        "the same fixed graders.")
    sub = parser.add_subparsers(dest="bench_action", required=True)

    run = sub.add_parser(
        "run",
        help="Run a task set under several arms (external command + "
             "tool-calling baseline) and write one row per attempt",
        description=(
            "Every task of the set goes to every arm in a FRESH "
            "workspace, graded by the task's own fixed graders through "
            "the benchmark's shared scorer, with the same wall/token/"
            "tool budgets. External arms come from a local config file "
            "(never from the repository); 'baseline' is the plain "
            "tool loop on DELFIN's provider path."))
    run.add_argument("--suite", action="append", default=[],
                     help="Task-set YAML file (repeatable). Default: the "
                          "shipped neutral set, pack/benchmark/arms/"
                          "tasks_arms.yaml")
    run.add_argument("--task", action="append", default=[],
                     help="Task ids or globs within the set (repeatable, "
                          "comma-separated). Default: every task.")
    run.add_argument("--arm", action="append", default=[],
                     help="Arms to run (repeatable, comma-separated): "
                          "'baseline' and/or names from the local config. "
                          "Default: baseline only.")
    run.add_argument("--arms-config", default="",
                     help="Local untracked JSON with the external arm "
                          "commands (default: $DELFIN_BENCH_ARMS_CONFIG "
                          "or ~/.delfin/bench_arms.json)")
    run.add_argument("--repeats", type=int, default=1,
                     help="Attempts per (arm, task); the summary reports "
                          "a 95%% Wilson interval over them (default 1)")
    run.add_argument("--out", default="",
                     help="Rows JSONL to append (default: a timestamped "
                          "file in the benchmark runs directory)")
    run.add_argument("--workspaces", default="",
                     help="Scratch root for per-attempt workspaces "
                          "(default: a fresh temporary directory)")
    run.add_argument("--model", default="",
                     help="Model id the baseline arm runs on (the same "
                          "endpoint as the external arm's config names)")
    run.add_argument("--provider", default="",
                     help="Provider for the baseline arm (DELFIN's own "
                          "provider path, as `bench run --provider`)")
    run.add_argument("--backend", default="api",
                     choices=["api", "cli"],
                     help="Backend for the baseline arm (default: api)")
    run.add_argument("--json", action="store_true",
                     help="Print the per-(arm,task) summary as JSON")
    run.set_defaults(bench_action="arms-run")

    summ = sub.add_parser(
        "summary", help="Print the CI table of a rows file")
    summ.add_argument("--rows", required=True,
                      help="JSONL written by 'arms run'")
    summ.add_argument("--json", action="store_true",
                      help="Print the summary as JSON instead of a table")
    summ.set_defaults(bench_action="arms-summary")

    parser.set_defaults(func=run_args)
    return parser


def run_args(args: argparse.Namespace) -> int:
    """Dispatch one parsed ``bench arms`` invocation. Returns the exit
    code; every failure says what it refuses and why (fail closed)."""
    from . import bench_arms as _arms
    action = getattr(args, "bench_action", "")
    if action == "arms-summary":
        return _summary(_arms, args)
    if action != "arms-run":
        print(f"unknown bench arms action: {action!r}", file=sys.stderr)
        return 2
    return _run(_arms, args)


def _split_flags(values: list[str]) -> list[str]:
    return [v.strip() for chunk in values or [] for v in chunk.split(",")
            if v.strip()]


def _summary(_arms, args: argparse.Namespace) -> int:
    import json as _json
    rows_path = Path(args.rows)
    if not rows_path.is_file():
        print(f"rows file not found: {rows_path}", file=sys.stderr)
        return 2
    try:
        rows = _arms.read_rows(rows_path)
    except ValueError as exc:
        print(f"rows file is not readable as measurements: {exc}",
              file=sys.stderr)
        return 2
    summary = _arms.arm_summary(rows)
    if not summary:
        print("rows file holds no measurements", file=sys.stderr)
        return 2
    if args.json:
        print(_json.dumps(summary, indent=1))
    else:
        print(_arms.format_arm_table(summary))
    return 0


def _run(_arms, args: argparse.Namespace) -> int:
    import json as _json
    import tempfile
    import time
    from . import benchmark as _bm

    suites = [Path(s) for s in _split_flags(args.suite)]
    if not suites:
        suites = [_pack_default_suite()]
    tasks: list = []
    for s in suites:
        try:
            tasks.extend(_arms.load_task_set(s))
        except FileNotFoundError as exc:
            print(str(exc), file=sys.stderr)
            return 2
    wanted = _split_flags(args.task)
    if wanted:
        tasks, unmatched = _bm.select_tasks(tasks, wanted)
        for pat in unmatched:
            print(f"--task {pat!r} matches nothing in the suite(s)",
                  file=sys.stderr)
        if not tasks:
            return 2

    arm_names = _split_flags(args.arm) or [_arms.BASELINE_ARM]
    config_path = Path(args.arms_config).expanduser() if args.arms_config \
        else _default_config_path()
    external: dict = {}
    if any(a != _arms.BASELINE_ARM for a in arm_names):
        try:
            external = _arms.load_arm_config(config_path)
        except (FileNotFoundError, ValueError) as exc:
            print(f"external arms need a readable local config: {exc}",
                  file=sys.stderr)
            return 2
        unknown = [a for a in arm_names
                   if a != _arms.BASELINE_ARM and a not in external]
        if unknown:
            print(f"arms not in the local config {config_path}: "
                  + ", ".join(unknown), file=sys.stderr)
            return 2
    arms_map = {a: (external[a].model if a in external
                    else (args.model or a))
                for a in arm_names}

    out_path = Path(args.out) if args.out else \
        _bm.runs_dir() / f"arms_rows_{int(time.time())}.jsonl"
    ws_root = Path(args.workspaces) if args.workspaces else \
        Path(tempfile.mkdtemp(prefix="delfin-arms-"))

    rows = _arms.run_arms_suite(
        tasks, arms_map, config_path="" if not external else config_path,
        root=Path.cwd(), workspace_base=ws_root,
        repeats=max(1, int(args.repeats)),
        provider=args.provider, backend=args.backend)
    written = _arms.write_rows(rows, out_path)
    summary = _arms.arm_summary(rows)
    if args.json:
        print(_json.dumps({"rows_file": str(written),
                           "workspaces": str(ws_root),
                           "summary": summary}, indent=1))
    else:
        print(_arms.format_arm_table(summary))
        print(f"\nrows: {written}\nworkspaces: {ws_root}")
    return 0


def _pack_default_suite() -> Path:
    from .benchmark import _DEFAULT_TASKS_PATH
    return (_DEFAULT_TASKS_PATH.parent / "arms" / "tasks_arms.yaml")


def main(argv: list[str] | None = None) -> int:
    """Entry point for ``delfin-agent bench arms`` given its own argv."""
    parser = configure_parser(argparse.ArgumentParser(
        prog="delfin-agent bench arms"))
    return run_args(parser.parse_args(argv))

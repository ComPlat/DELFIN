"""``delfin-agent bench public-issue run`` -- the two-arm public benchmark.

This module is the CLI half of the public-issue benchmark. Package P2.1
owns the task loader and the DELFIN arm; P2.2 (this package) owns the
control arm in :mod:`delfin.agent.bench_public.plain_loop` and adds the
``--arm`` flag that selects between them.

Both packages agreed on the flag's spelling in their briefs:
``--arm plain|delfin``. The flag name is the interface; the arms behind it
are each package's own. P2.1 lands the ``delfin`` branch and the task
loader; this module carries the ``plain`` branch and creates the parser in
the shape P2.1's branch will extend (see ``scratch/PR.md``, OWNER WIRING).

Design notes
------------
*The task source is an argument, not a fixed directory.* A benchmark
dataset is INPUT and never content of this repository (LICENSE_GUARD.md,
rule family 0), so the tasks arrive as a JSON file the caller names. The
file's rows are read with :func:`load_tasks` and turned into
``benchmark.Task`` objects, which is what the scorer and the run writer
already take.

*The arm is recorded in the run row.* ``--arm plain`` writes
``arm: "plain"`` on every row, so a run file says which arm produced it
without the file's name being trusted for it.
"""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path
from typing import Any, Sequence

ARMS: tuple[str, ...] = ("plain", "delfin")

_DESCRIPTION = """\
Run the public-issue benchmark against one of two arms.

  --arm plain   the control: four tools, one committed prompt, no DELFIN
                behaviour (delfin/agent/bench_public/plain_loop.py)
  --arm delfin  DELFIN's own agent on the same tasks

Both arms put the same model, on the same endpoint, against the same
tasks. A comparison between them is a comparison of scaffolds, which is
why the arm is recorded on every row rather than inferred from the file.
"""


def read_task_file(path: str | Path) -> list[Any]:
    """Read a JSON task file and coerce its rows with the product's own
    task loader.

    The file is a JSON list, or a JSON object with a ``tasks`` list -- the
    same shape ``benchmark.load_tasks`` reads for YAML, expressed in JSON
    because a benchmark dataset arrives as data rather than as a checked-in
    suite. The rows are coerced by ``benchmark._coerce_task``, which is
    what makes a signal, a rubric or a value behave exactly as it does for
    a packaged task; a second coercion here would be a second meaning for
    the same file.

    A row that cannot become a Task is an error naming the row, not a
    skip: silently dropping it would run a suite whose size nobody chose.
    """
    from delfin.agent import benchmark as _bm

    p = Path(path).expanduser()
    try:
        raw = json.loads(p.read_text(encoding="utf-8"))
    except OSError as exc:
        raise ValueError(f"cannot read the task file {p}: {exc}") from exc
    except json.JSONDecodeError as exc:
        raise ValueError(f"the task file {p} is not JSON: {exc}") from exc
    rows = raw.get("tasks") if isinstance(raw, dict) else raw
    if not isinstance(rows, list):
        raise ValueError(f"{p}: expected a list of tasks, or an object with "
                         "a 'tasks' list")
    tasks = []
    for i, row in enumerate(rows):
        if not isinstance(row, dict):
            raise ValueError(f"{p}: task {i} is not an object")
        if not str(row.get("id") or "").strip():
            raise ValueError(f"{p}: task {i} has no id")
        try:
            tasks.append(_bm._coerce_task(row))
        except (TypeError, ValueError, KeyError) as exc:
            raise ValueError(f"{p}: task {i} ({row.get('id')!r}) is not a "
                             f"benchmark task: {exc}") from exc
    return tasks


def _plain_arm(tasks: Sequence[Any], *, model: str, provider: str,
               api_key: str, base_url: str, workspace: Path,
               max_tokens: int) -> list[Any]:
    """Score every task against the control arm."""
    from delfin.agent import benchmark as _bm
    from delfin.agent import benchmark_runner as _br
    from delfin.agent.bench_public import plain_loop

    results = []
    for task in tasks:
        ws = workspace / str(task.id)
        ws.mkdir(parents=True, exist_ok=True)
        try:
            raw = plain_loop.run_once(
                task.prompt, workspace=ws, model=model, provider=provider,
                api_key=api_key, base_url=base_url,
                max_turns=int(getattr(task, "max_tool_calls", 20) or 20),
                max_tokens=max_tokens or 4096)
        except Exception as exc:                  # a broken arm is measured
            raw = {"text": "", "tool_calls": [], "tool_results": [],
                   "error": f"plain arm failed: {exc}", "arm": "plain",
                   "stop_reason": "error"}
        traj = _br.trajectory_from_run(
            raw, duration_s=0.0, checkout_root=str(ws))
        result = _bm.score_outcome(task, traj, model=model,
                                   profile_name="plain")
        # The arm and the endpoint identity on the row.
        # benchmark_runner's factory path sets the arm from the engine;
        # this path has to set it itself, or the row would be
        # indistinguishable from a DELFIN arm's. The endpoint travels on
        # the row for the same reason: paired_compare.identity_mismatch
        # reads the ROWS of the two run files (each file's header describes
        # only itself), so an arm that did not stamp its endpoint here
        # would compare silently on a field it never filled.
        try:
            result.arm = "plain"
            result.endpoint = str(raw.get("endpoint") or "")
            result.provider = str(raw.get("provider") or "")
        except AttributeError:
            pass
        results.append(result)
    return results


def run_action(args: argparse.Namespace) -> int:
    """``bench public-issue run`` -- run one arm and write its run file."""
    from delfin.agent import benchmark as _bm

    arm = str(getattr(args, "arm", "") or "").strip().lower()
    if arm not in ARMS:
        print(f"ERROR: --arm takes one of {', '.join(ARMS)}; got {arm!r}",
              file=sys.stderr)
        return 2
    if arm == "delfin":
        # P2.1 owns this route. Named here rather than silently running
        # the plain loop under the delfin label, which would be a wrong
        # measurement with a plausible name.
        print("ERROR: --arm delfin is not built in this branch (package "
              "P2.1 owns it). Use --arm plain for the control arm.",
              file=sys.stderr)
        return 2
    if not str(getattr(args, "tasks_file", "") or "").strip():
        print("ERROR: --tasks-file is required (a JSON file of tasks; the "
              "dataset is input, never part of this repository)",
              file=sys.stderr)
        return 2
    try:
        tasks = read_task_file(args.tasks_file)
    except ValueError as exc:
        print(f"ERROR: {exc}", file=sys.stderr)
        return 2
    if not tasks:
        print("ERROR: the task file names no tasks", file=sys.stderr)
        return 2

    workspace = Path(args.workspace).expanduser().resolve()
    workspace.mkdir(parents=True, exist_ok=True)
    try:
        results = _plain_arm(
            tasks, model=args.model, provider=args.provider,
            api_key=getattr(args, "api_key", "") or "",
            base_url=getattr(args, "base_url", "") or "",
            workspace=workspace,
            max_tokens=int(getattr(args, "max_tokens", 0) or 0))
    except Exception as exc:
        print(f"ERROR: the plain arm did not run: {exc}", file=sys.stderr)
        return 1

    runs_dir = (Path(args.runs_dir).expanduser().resolve()
                if getattr(args, "runs_dir", "") else None)
    out = _bm.write_run(results, model=args.model, runs_dir=runs_dir,
                        run_args={"arm": "plain",
                                  "tasks_file": str(args.tasks_file)})
    passed = sum(1 for r in results if r.success)
    print(f"arm plain: {passed}/{len(results)} passed")
    print(f"run file: {out}")
    return 0


def cli_run(args: argparse.Namespace) -> int:
    """Dispatch one ``bench public-issue`` action."""
    action = getattr(args, "public_issue_action", "") or "run"
    if action != "run":
        print(f"ERROR: unknown action {action!r}", file=sys.stderr)
        return 2
    return run_action(args)


def configure_parser(parser: argparse.ArgumentParser) -> argparse.ArgumentParser:
    """Give *parser* the ``public-issue`` subcommands.

    cli.py calls this on its ``bench public-issue`` subparser, the same way
    it calls ``cli_swarm.configure_parser`` on ``swarm``: the body lives in
    this module, owned and tested here, and cli.py carries only the call.
    """
    parser.description = _DESCRIPTION
    sub = parser.add_subparsers(dest="public_issue_action", metavar="ACTION")

    run = sub.add_parser(
        "run", help="Run one arm of the public-issue benchmark")
    run.add_argument(
        "--arm", default="plain", choices=list(ARMS),
        help=("Which arm: 'plain' is the four-tool control, 'delfin' is "
              "DELFIN's own agent. Both run the same model on the same "
              "endpoint (default: plain)"))
    run.add_argument(
        "--tasks-file", default="", dest="tasks_file",
        help=("JSON file of tasks (a list, or an object with a 'tasks' "
              "list). The dataset is INPUT: it is never part of this "
              "repository"))
    run.add_argument("--model", required=True, help="Model name")
    run.add_argument(
        "--provider", default="openai",
        help="openai / kit / blablador / ollama (default: openai)")
    run.add_argument(
        "--base-url", default="", dest="base_url",
        help=("The endpoint. Defaults to the named provider's own, which is "
              "how the two arms are kept on one endpoint"))
    run.add_argument("--api-key", default="", dest="api_key",
                     help="Credential (default: the stored one)")
    run.add_argument(
        "--workspace", default="./plain_arm",
        help="Directory the control arm works in (default: ./plain_arm)")
    run.add_argument("--max-tokens", type=int, default=0, dest="max_tokens")
    run.add_argument(
        "--runs-dir", default="", dest="runs_dir",
        help="Where the run file goes (default: the benchmark runs dir)")
    run.set_defaults(func=cli_run, public_issue_action="run")
    return parser

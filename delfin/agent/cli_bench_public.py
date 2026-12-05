"""``delfin-agent bench public-issue run`` -- an instance file as a bench run.

The run loop is here rather than in ``cli.py`` so the argument surface and the
per-attempt environment stay testable without a parser, and so ``cli.py`` keeps
to one ``add_parser`` block plus one dispatch line (both named in the package
brief; ``cli.py`` is not a protected path, but a small edit there is easier to
review than a large one).

Two arms, one command
=====================

``bench public-issue run --arm delfin`` (the default for an instance file) runs
the issue-patch suite below: every attempt is an ordinary
:class:`~delfin.agent.benchmark.Task` from
:func:`~delfin.agent.bench_public.issue_patch_suite.to_tasks`, executed by the
product's own :func:`delfin.agent.benchmark_runner.run_suite`, and each
attempt's ``git diff`` becomes one prediction line for the dataset's harness.

``bench public-issue run --arm plain`` runs the CONTROL arm: the same model on
the same endpoint, driven by the bare four-tool loop in
:mod:`delfin.agent.bench_public.plain_loop` instead of DELFIN's engine. The
scaffold cannot be switched off piecewise, so a comparison of scaffolds needs
a separate minimal loop; calling that loop the control is only honest if it
differs from DELFIN in the scaffold and in nothing else.

Both arms record ``arm`` on every run row, and the plain arm also records
``endpoint`` and ``provider``, because
:func:`delfin.agent.paired_compare.identity_mismatch` reads the ROWS of two
run files -- an arm that stamped its identity only in the file's header would
be compared silently on fields it never filled.

What an attempt is (``--arm delfin``)
=====================================

* a per-attempt HOME, exported as ``$DELFIN_PUBLIC_BENCH_ATTEMPT_HOME``, so the
  setup script can write the container settings where the attempt will read
  them and never into the operator's own file;
* ``$DELFIN_PUBLIC_BENCH_INSTANCE`` naming the instance for the length of the
  attempt;
* the instance map, rewritten to ONE entry per attempt. The workspace is shared
  by the whole family, and the setup/acceptance contract allows one argument,
  so the map is how an attempt says which instance it is.

Why the attempt gets a home of its own
--------------------------------------

``benchmark_runner._PristineWorkspace`` already points the agent's user state
at a fresh scratch home, but it does that by redirecting module attributes in
memory; a child process started by ``run_setup``/``run_acceptance`` resolves its
sinks at import time in the REAL home. The environment variable is the route
the scripts use, and the run loop is what exports it.

Unmeasured, never failed
------------------------

A missing mirror or a missing image exits the setup script with
``UNMEASURED_EXIT`` (3) and prints the phrase the runner already recognises, so
the attempt is recorded ``unmeasured`` -- the question was never put. That
distinction is the whole point of the exit code, and the test that pins it is
``tests/test_a_public_issue_instance_runs_as_a_benchmark_task.py``.
"""

from __future__ import annotations

import argparse
import json
import os
import sys
import tempfile
from pathlib import Path
from typing import Any, Callable, Iterable, Sequence

from .bench_public import issue_patch_suite as suite
from .bench_public.issue_patch_suite import (
    ATTEMPT_HOME_ENV,
    CACHE_ENV,
    INSTANCE_ENV,
    PREDICTIONS_ENV,
    load_instances,
    select_subset,
    to_tasks,
)
#: Names the settings file the attempt's setup script wrote, so the readers of
#: ``agent.bash_isolation`` / ``agent.container`` open THAT file and not the
#: operator's. Declared in the module that reads it; imported here so the two
#: spellings cannot drift into a variable nothing exports and nothing reads.
from .container_exec import ATTEMPT_SETTINGS_ENV

#: The provider key variables a child attempt may keep -- and only the one of
#: the provider under test. Same rule and same reason as
#: ``bench_ab.provider_env``: an attempt runs shell commands, so a token it can
#: read is a token it can spend.
PROVIDER_KEY_NAMES: dict[str, str] = {
    "kit": "KIT_TOOLBOX_API_KEY",
    "blablador": "BLABLADOR_API_KEY",
    "openai": "OPENAI_API_KEY",
    "claude": "ANTHROPIC_API_KEY",
    "anthropic": "ANTHROPIC_API_KEY",
}
DEFAULT_KEY_PROVIDER = "claude"


def _credential_file(path_raw: str) -> str:
    """The credential in ``path_raw``, or an empty string.

    The file form exists because ``--api-key`` put the credential on the
    command line, where ``ps`` shows it to every other user of the machine
    for as long as the run lasts. Read whole and stripped; an unreadable
    file is the caller's error, raised so the CLI can name it.
    """
    return Path(path_raw).expanduser().read_text(encoding="utf-8").strip()


#: The arms of the public benchmark. ``plain`` is the control, ``delfin`` the
#: issue-patch suite above.
ARMS: tuple[str, ...] = ("plain", "delfin")



_DESCRIPTION = """\
Run the public-issue benchmark against one of two arms.

  --arm delfin  an external instance file as benchmark tasks; each attempt's
                git diff becomes a prediction line (default)
  --arm plain   the control: four tools, one committed prompt, no DELFIN
                behaviour (delfin/agent/bench_public/plain_loop.py)

Both arms put the same model, on the same endpoint, against the same tasks.
A comparison between them is a comparison of scaffolds, which is why the arm
is recorded on every row rather than inferred from the file.
"""

def attempt_home_root(work_dir: Path) -> Path:
    """Where attempt homes live: one per task id, under the run's work dir.

    Named after the task and nothing else -- no model, no timestamp, no host --
    because it is the setup script's path into the attempt's settings and a
    stable name is easier to inspect than a fresh random one.
    """
    return Path(work_dir) / "homes"


def _default_predictions_path() -> Path:
    """Where a run that names no ``--predictions`` writes its rows.

    A PRIVATE directory, created here, and not the shared temp root. The
    default used to be ``<tmp>/public_issue_predictions_<stamp>.jsonl``: the
    stamp had one-second resolution and the directory is world-listable, so
    another local user could predict the name and plant a symlink that this
    run then appended through. ``mkdtemp`` creates the directory 0o700 with
    an unguessable name, so only this run can reach the file inside it.
    """
    return Path(tempfile.mkdtemp(prefix="public-issue-predictions-")) \
        / "predictions.jsonl"


def export_attempt_env(environ: dict, *, task_id: str, home: Path,
                       predictions: Path, model: str,
                       cache_dir: str = "") -> dict:
    """``environ`` with the attempt's own variables set. Returns a new dict.

    ``cache_dir`` is exported as ``CACHE_ENV`` because the SETUP SCRIPT is what
    reads the mirror, and it is a child process: the run loop's own
    ``--cache-dir`` argument does not reach it any other way. Measured before
    this line existed -- every attempt came back unmeasured with "no local
    mirror ... DELFIN_PUBLIC_BENCH_CACHE is not set", while the run loop held
    the path the whole time.

    ``ATTEMPT_SETTINGS_ENV`` is the same argument one step further: the setup
    script writes ``<home>/.delfin_settings.json``, and the ENGINE that runs
    the attempt reads a settings file through ``container_exec`` and the bash
    gate. Neither had any way to know which file belonged to this work, so both
    read the operator's ``~/.delfin_settings.json`` and the instance's image
    never reached a command. Measured on the base of 2026-12-04 (probe1): mode
    "auto", argv ``bwrap --ro-bind / / ...``, no image in it. Exported here
    rather than set in the attempt's process because the two readers resolve
    the variable lazily, per call.
    """
    out = dict(environ)
    out[INSTANCE_ENV] = str(task_id)
    out[ATTEMPT_HOME_ENV] = str(home)
    out[PREDICTIONS_ENV] = str(predictions)
    out["DELFIN_PUBLIC_BENCH_MODEL"] = str(model)
    out[ATTEMPT_SETTINGS_ENV] = str(Path(home) / ".delfin_settings.json")
    if cache_dir:
        out[CACHE_ENV] = str(cache_dir)
    return out


class _AttemptContext:
    """Point ``os.environ`` at one attempt for the length of its run.

    ``run_suite`` calls ``run_setup``/``run_acceptance`` inside the attempt and
    those children inherit ``os.environ``, so setting the variables here for
    the duration of the suite is what reaches them. ``benchmark_runner`` already
    does the same thing for its pinned behaviour variables (``_pinned_behaviour``)
    and restores exactly what it replaced, which this copies.

    It also sets the shell-isolation MODE for the attempt, through the
    product's own session-scoped setter (``api_client.set_bash_isolation_override``,
    the API behind ``delfin-agent --isolate``). Why the mode needs this when
    ``agent.container`` does not: the bash gate reads ``agent.bash_isolation``
    through ``load_settings()``, which resolves ``~/.delfin_settings.json`` and
    takes no file argument, so a file the setup script writes in the attempt's
    own home cannot reach it. The container/image half is read by
    ``container_exec._settings``, which DOES read the attempt's file
    (``ATTEMPT_SETTINGS_ENV``). With the mode left at the operator's "auto",
    ``_bash_isolation_argv`` never entered its ``container`` branch, so the
    image the setup script named was never consulted (probe1, 2026-12-04).

    The mode is the constant ``ATTEMPT_BASH_ISOLATION`` rather than a value
    read back from the settings file, and that is not a shortcut: the engine
    that will run the attempt is built by the factory BEFORE ``run_setup``
    executes (``benchmark_runner`` line ~1009 vs ~1050), so at this moment the
    file does not exist yet. Both spellings of the value therefore point at one
    place: ``ATTEMPT_BASH_ISOLATION`` is what the CLI sets here and what the
    setup script writes into that file, and
    ``tests/test_the_attempts_shell_runs_in_the_instance_image.py`` holds the
    two equal by reading the script's own output.
    """

    def __init__(self, mapping: dict) -> None:
        self._mapping = dict(mapping)
        self._saved: dict[str, str | None] = {}
        self._isolation_was: str = ""

    def __enter__(self) -> "_AttemptContext":
        for key, value in self._mapping.items():
            self._saved[key] = os.environ.get(key)
            os.environ[key] = str(value)
        from . import api_client as _ac
        self._isolation_was = str(_ac._BASH_ISOLATION_OVERRIDE or "")
        _ac.set_bash_isolation_override(ATTEMPT_BASH_ISOLATION)
        return self

    def __exit__(self, *exc) -> None:
        # Restored exactly, like the variables: a later attempt, and the
        # operator's own session in this process, get the mode they had.
        from . import api_client as _ac
        _ac.set_bash_isolation_override(self._isolation_was)
        for key, value in self._saved.items():
            if value is None:
                os.environ.pop(key, None)
            else:
                os.environ[key] = value
        self._saved = {}


#: The shell-isolation mode a public-issue attempt runs its commands under, and
#: the value the setup script writes into the attempt's settings file
#: (``pack/benchmark/setup/public_issue_patch.py``, ``_write_settings``). Named
#: once here and asserted equal to the script's own output by the test, so the
#: two cannot drift into a mode set in one place and stated in the other.
ATTEMPT_BASH_ISOLATION = "container"


def single_instance_map(workspace: Path | str, instance: suite.Instance,
                        image: str = "") -> Path:
    """Rewrite the instance map to ONE attempt's entry and return its path.

    The setup and acceptance scripts take exactly one argument, so the workspace
    carries the instance identity as data. Writing only the attempt's entry
    means the scripts need no variable at all in the common case, and cannot
    pick the wrong instance if they read the map without one.
    """
    ws = Path(workspace)
    return suite.write_instance_map(ws, [instance], {instance.instance_id:
                                                     image or instance.image})


def _make_engine_factory(base: Callable | None):
    """``base``, or the runner's own real factory when none was injected.

    A test passes one. A real run passes none and gets the product's
    ``_default_engine_factory`` -- the same one every other ``bench`` verb uses,
    so the engine, prompt pack and provider plumbing are not a second path.
    """
    if base is not None:
        return base
    from . import benchmark_runner as _br
    return _br._default_engine_factory


def run_public_issue(args: argparse.Namespace, *,
                     engine_factory: Callable | None = None,
                     run_once: Callable | None = None) -> int:
    """Run one issue-patch suite. Returns the process exit code.

    0 when the suite ran (whatever it found), 2 when it could not start (a
    missing or empty instance file, a bad predictions path), and 3 when the
    suite was refused because another benchmark holds the fixtures -- the same
    three-way contract ``bench run`` states.
    """
    from . import benchmark as _bm
    from . import benchmark_runner as _br

    instance_path = Path(str(getattr(args, "instances", "") or "")).expanduser()
    if not instance_path.is_file():
        print(f"ERROR: instance file not found: {instance_path}",
              file=sys.stderr)
        return 2
    try:
        instances = load_instances(instance_path)
    except ValueError as exc:
        print(f"ERROR: {exc}", file=sys.stderr)
        return 2
    if not instances:
        print(f"ERROR: {instance_path} holds no instances", file=sys.stderr)
        return 2

    seed = int(getattr(args, "subset_seed", 0) or 0)
    n = int(getattr(args, "n", 0) or 0)
    chosen = select_subset(instances, seed, n)

    model = (getattr(args, "model", "") or "").strip()
    if not model:
        print("ERROR: --model is required for `bench public-issue run`",
              file=sys.stderr)
        return 2

    cache_dir = (getattr(args, "cache_dir", "")
                 or os.environ.get(CACHE_ENV) or "").strip()
    if not cache_dir:
        print(f"ERROR: no mirror cache: pass --cache-dir or set {CACHE_ENV}",
              file=sys.stderr)
        return 2

    predictions = Path(
        getattr(args, "predictions", "") or "").expanduser()
    if not str(predictions):
        predictions = _default_predictions_path()
    try:
        predictions.parent.mkdir(parents=True, exist_ok=True)
    except OSError as exc:
        print(f"ERROR: cannot create {predictions.parent}: {exc}",
              file=sys.stderr)
        return 2

    work_dir = Path(getattr(args, "work_dir", "") or "").expanduser()
    if not str(work_dir):
        work_dir = Path(tempfile.mkdtemp(prefix="public-issue-run-"))
    work_dir.mkdir(parents=True, exist_ok=True)

    backend = getattr(args, "backend", "") or "api"
    provider = getattr(args, "provider", "") or ""
    repeats = max(1, int(getattr(args, "repeats", 1) or 1))
    max_tool_calls = int(getattr(args, "max_tool_calls",
                                 suite.DEFAULT_MAX_TOOL_CALLS)
                         or suite.DEFAULT_MAX_TOOL_CALLS)
    max_duration_s = float(getattr(args, "max_duration_s",
                                   suite.DEFAULT_MAX_DURATION_S)
                           or suite.DEFAULT_MAX_DURATION_S)

    workspace = _workspace_for_public_issue()
    if workspace is None:
        print("ERROR: the public_issue_patch fixture workspace does not exist "
              "(tests/fixtures/public_issue_workspace); the setup would be "
              "started with a cwd that does not exist", file=sys.stderr)
        return 2

    tasks = to_tasks(
        chosen, cache_dir=cache_dir, workspace=workspace,
        max_tool_calls=max_tool_calls, max_duration_s=max_duration_s,
    )

    print(f"public-issue suite: {len(tasks)} instance(s), model {model}, "
          f"repeats {repeats}", flush=True)
    print(f"  instances: {instance_path}", flush=True)
    print(f"  predictions: {predictions}", flush=True)

    factory = _make_engine_factory(engine_factory)
    results: list = []
    homes = attempt_home_root(work_dir)
    for task, instance in zip(tasks, chosen):
        home = homes / task.id
        home.mkdir(parents=True, exist_ok=True)
        single_instance_map(workspace, instance)
        env = export_attempt_env(
            os.environ, task_id=task.id, home=home,
            predictions=predictions, model=model, cache_dir=cache_dir)
        try:
            with _AttemptContext(env):
                got = _br.run_suite(
                    [task], model=model, backend=backend,
                    provider=provider, engine_factory=factory,
                    repeats=repeats, run_once=run_once,
                    profile_name=_br.resolve_profile_name(model))
        except _br.BenchmarkRunInProgress as exc:
            print(f"\nbenchmark not started: {exc}", file=sys.stderr)
            return 3
        results.extend(got)
        for r in got:
            mark = "UNMEASURED" if r.unmeasured else (
                "PASS" if r.success else "FAIL")
            print(f"  [{mark}] {r.task_id:<44} q={r.quality_0_100:>3}  "
                  f"{r.duration_s:>6.1f}s  tool={r.tool_calls}", flush=True)

    run_path = _bm.write_run(
        results, model=model,
        run_args={"instances": str(instance_path),
                  "subset_seed": seed, "n": n,
                  "repeats": repeats, "backend": backend,
                  "provider": provider})
    summary = _bm.summarise_run(results)
    print(f"\nresolved-by-DELFIN: {summary['n_pass']}/{summary['n_tasks']} "
          f"(unmeasured {summary['n_unmeasured']})", flush=True)
    print(f"run file: {run_path}", flush=True)
    print(f"predictions: {predictions}", flush=True)
    print(_REPORT_HINT.format(predictions=predictions, run=run_path),
          flush=True)
    return 0


_REPORT_HINT = (
    "judge the patches with the dataset's own harness, then:\n"
    "  delfin-agent bench public-issue report --results <harness.json> "
    "--predictions {predictions} --run {run} --out <report>"
)


def _workspace_for_public_issue() -> Path | None:
    """The fixture workspace the runner will hand each attempt.

    Resolved through ``benchmark_runner.workspace_for``, which is where the
    task-class mapping lives -- so the directory the CLI writes the instance map
    into is the one ``run_setup`` is started in.
    """
    from . import benchmark_runner as _br

    return _br.workspace_for(Path.cwd(), task_class=suite.TASK_CLASS)


# ---------------------------------------------------------------------------
# `bench public-issue report`
# ---------------------------------------------------------------------------


def _resolve_out(path_raw: str) -> Path:
    """The report path, refusing one inside a git work tree.

    ``bench_history.root`` refuses a history root in a checkout because
    benchmark records would show up as untracked files and get committed. A
    report holding instance ids and external harness results is the same
    hazard, so the same refusal applies -- through the same helper, not a second
    copy of the rule.
    """
    from . import bench_history as _bh

    path = Path(path_raw).expanduser()
    top = _bh._git_toplevel(path)
    if top:
        raise _bh.HistoryWriteError(
            f"the report path ({path}) lies inside the git work tree {top}: a "
            "benchmark report must never be written inside a repository. "
            "Choose a directory outside any checkout.")
    return path


def report_public_issue(args: argparse.Namespace) -> int:
    """``bench public-issue report``: markdown + JSON to a path the operator names."""
    from .bench_public import report as _report

    out_raw = str(getattr(args, "out", "") or "").strip()
    if not out_raw:
        print("ERROR: --out is required: a report needs a path the operator "
              "names", file=sys.stderr)
        return 2
    try:
        out = _resolve_out(out_raw)
    except Exception as exc:
        print(f"ERROR: {exc}", file=sys.stderr)
        return 2
    arms = []
    for i, raw in enumerate(getattr(args, "results", []) or []):
        if not raw:
            continue
        arms.append({"name": f"arm{i + 1}", "results": raw})
    if len(arms) == 1:
        arms[0]["name"] = str(getattr(args, "arm", "") or "arm")
    try:
        written = _report.write_report(
            arms=arms,
            predictions=[str(p) for p in (getattr(args, "predictions", []) or [])],
            runs=[str(r) for r in (getattr(args, "run", []) or [])],
            out=out,
            title=str(getattr(args, "title", "") or ""))
    except ValueError as exc:
        print(f"ERROR: {exc}", file=sys.stderr)
        return 2
    for path in written:
        print(f"wrote {path}")
    return 0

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


def _run_plain_arm(args: argparse.Namespace) -> int:
    """``bench public-issue run --arm plain`` -- one arm, one run file."""
    from delfin.agent import benchmark as _bm

    if not str(getattr(args, "tasks_file", "") or "").strip():
        print("ERROR: --tasks-file is required for --arm plain (a JSON file of "
              "tasks; the dataset is input, never part of this repository)",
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
    # The control arm's own default provider; an empty --provider keeps the
    # plain loop on the provider it documents.
    provider = str(getattr(args, "provider", "") or "openai")
    try:
        api_key, key_source = _credential_for(args, provider)
    except OSError as exc:
        print(f"ERROR: could not read the credential file: {exc}",
              file=sys.stderr)
        return 2
    print(f"credential: {key_source}", flush=True)
    try:
        results = _plain_arm(
            tasks, model=args.model,
            provider=provider,
            api_key=api_key,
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



def configure_parser(parser: argparse.ArgumentParser) -> argparse.ArgumentParser:
    """Give *parser* the ``public-issue`` subcommands.

    cli.py calls this on its ``bench public-issue`` subparser, the same way it
    calls ``cli_swarm.configure_parser`` on ``swarm``: the body lives in this
    module, owned and tested here, and cli.py carries only the call.

    ``run`` takes the arms' flags together. ``--instances`` and ``--tasks-file``
    are both optional at the parser level and required by the arm that reads
    them, so each arm names its own missing selector instead of argparse
    rejecting the other arm's command line.
    """
    parser.description = _DESCRIPTION
    sub = parser.add_subparsers(dest="public_issue_action", metavar="ACTION")

    # ``allow_abbrev=False``: without it argparse resolves any unambiguous
    # prefix, and ``--api-key`` is a prefix of ``--api-key-file``. The flag this
    # command deliberately dropped therefore still parsed -- the credential
    # went into argv exactly as before and only failed later, when the secret
    # was read as a filename. Measured: ``--api-key sk-...`` set
    # ``api_key_file='sk-...'``. A removed flag that still parses is not removed.
    run = sub.add_parser(
        "run", allow_abbrev=False,
        help="Run one arm: an instance file (delfin) or a task file (plain)")
    run.add_argument(
        "--arm", default="delfin", choices=list(ARMS),
        help=("Which arm: 'delfin' runs the issue-patch suite (default), "
              "'plain' the four-tool control. Both run the same model on the "
              "same endpoint"))
    run.add_argument(
        "--instances", default="",
        help="Instance file (JSONL or JSON) -- --arm delfin")
    run.add_argument(
        "--tasks-file", default="", dest="tasks_file",
        help=("JSON file of tasks (a list, or an object with a 'tasks' list) "
              "-- --arm plain. The dataset is INPUT: it is never part of this "
              "repository"))
    run.add_argument("--subset-seed", type=int, default=0,
                     dest="subset_seed",
                     help=("Seed of the subset draw (default: 0). The "
                           "instances are sorted by id first, so the same seed "
                           "and n give the same subset"))
    run.add_argument("--n", type=int, default=0,
                     help="How many instances to draw (default: all)")
    run.add_argument("--model", required=True, help="Model name")
    run.add_argument("--backend", default="", choices=["", "api", "cli"])
    run.add_argument("--provider", default="",
                     help=("claude / openai / kit / blablador (--arm plain "
                           "defaults to openai)"))
    run.add_argument("--base-url", default="", dest="base_url",
                     help=("The endpoint. Defaults to the named provider's "
                           "own, which is how the two arms are kept on one "
                           "endpoint"))
    run.add_argument("--api-key-file", default="", dest="api_key_file",
                     help=("File holding the credential, read whole "
                           "(default: the provider's own environment "
                           "variable). There is no --api-key: a credential "
                           "in argv is readable by every user via ps"))
    run.add_argument("--max-tokens", type=int, default=0, dest="max_tokens")
    run.add_argument("--repeats", type=int, default=1,
                     help=("N attempts per instance, for pass@k and pass^k "
                           "(default: 1)"))
    run.add_argument("--predictions", default="",
                     help=("Prediction JSONL to append to (default: a file "
                           "under the system temp directory)"))
    run.add_argument("--cache-dir", default="", dest="cache_dir",
                     help=("Local mirror cache holding <owner>__<repo>.git "
                           "(default: $DELFIN_PUBLIC_BENCH_CACHE)"))
    run.add_argument("--work-dir", default="", dest="work_dir",
                     help=("Where attempt homes are kept (default: a fresh "
                           "temp directory)"))
    run.add_argument("--workspace", default="./plain_arm",
                     help=("Directory the control arm works in (default: "
                           "./plain_arm)"))
    run.add_argument("--runs-dir", default="", dest="runs_dir",
                     help="Where the plain arm's run file goes")
    run.add_argument("--max-tool-calls", type=int, default=150,
                     dest="max_tool_calls")
    run.add_argument("--max-duration-s", type=float, default=2400.0,
                     dest="max_duration_s")
    run.set_defaults(public_issue_action="run")

    report = sub.add_parser(
        "report",
        help=("Join the external harness' results with the prediction files "
              "into a markdown and JSON report (never writes inside a repo)"))
    report.add_argument(
        "--results", action="append", default=[],
        help=("The harness' results file for an arm; repeat once per arm "
              "(one or two arms)"))
    report.add_argument(
        "--predictions", action="append", default=[],
        help="Prediction JSONL, one per arm in the same order as --results")
    report.add_argument(
        "--run", action="append", default=[],
        help=("The bench run JSONL, one per arm in the same order (tokens and "
              "wall time come from it)"))
    report.add_argument("--out", required=True,
                        help="Report path outside any checkout")
    report.add_argument("--title", default="")
    report.set_defaults(public_issue_action="report")
    return parser


def run_public_issue_or_plain(args: argparse.Namespace) -> int:
    """``bench public-issue run``: dispatch on ``--arm``.

    One command, two arms. The arm decides which selector is required, so a
    missing ``--tasks-file`` on the control arm and a missing ``--instances``
    on the suite each name themselves.
    """
    arm = str(getattr(args, "arm", "") or "").strip().lower()
    if arm not in ARMS:
        print(f"ERROR: --arm takes one of {', '.join(ARMS)}; got {arm!r}",
              file=sys.stderr)
        return 2
    if arm == "plain":
        return _run_plain_arm(args)
    return run_public_issue(args)


def _credential_for(args, provider: str) -> tuple[str, str]:
    """``(key, source)`` for the plain arm, from the file or the environment.

    ``--api-key`` is deliberately absent: a credential passed as a command
    line argument is readable by every user of the machine through ``ps``.
    The environment variable is the provider's usual one
    (``PROVIDER_KEY_NAMES``), and ``--api-key-file`` names a file only its
    owner can read.
    """
    path_raw = str(getattr(args, "api_key_file", "") or "").strip()
    if path_raw:
        return _credential_file(path_raw), f"--api-key-file {path_raw}"
    name = PROVIDER_KEY_NAMES.get(str(provider or "").strip().lower(),
                                  PROVIDER_KEY_NAMES[DEFAULT_KEY_PROVIDER])
    return (os.environ.get(name) or "").strip(), name



__all__ = [
    "ARMS",
    "PROVIDER_KEY_NAMES",
    "_credential_for",
    "_default_predictions_path",
    "attempt_home_root",
    "configure_parser",
    "export_attempt_env",
    "read_task_file",
    "report_public_issue",
    "run_public_issue",
    "run_public_issue_or_plain",
    "single_instance_map",
]

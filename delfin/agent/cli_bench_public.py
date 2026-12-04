"""``delfin-agent bench public-issue run`` -- an instance file as a bench run.

The run loop is here rather than in ``cli.py`` so the argument surface and the
per-attempt environment stay testable without a parser, and so ``cli.py`` keeps
to one ``add_parser`` block plus one dispatch line (both named in the package
brief; ``cli.py`` is not a protected path, but a small edit there is easier to
review than a large one).

What an attempt is
==================

One :class:`~delfin.agent.benchmark.Task` from
:func:`~delfin.agent.bench_public.issue_patch_suite.to_tasks`, run through
:func:`delfin.agent.benchmark_runner.run_suite` -- the product's own runner, so
the fixture guard, the scratch home, the acceptance script and the run record
are all the existing machinery. This module adds only what an instance needs on
top of that:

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
import os
import sys
import tempfile
from pathlib import Path
from typing import Callable, Iterable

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


def attempt_home_root(work_dir: Path) -> Path:
    """Where attempt homes live: one per task id, under the run's work dir.

    Named after the task and nothing else -- no model, no timestamp, no host --
    because it is the setup script's path into the attempt's settings and a
    stable name is easier to inspect than a fresh random one.
    """
    return Path(work_dir) / "homes"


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
    """
    out = dict(environ)
    out[INSTANCE_ENV] = str(task_id)
    out[ATTEMPT_HOME_ENV] = str(home)
    out[PREDICTIONS_ENV] = str(predictions)
    out["DELFIN_PUBLIC_BENCH_MODEL"] = str(model)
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
    """

    def __init__(self, mapping: dict) -> None:
        self._mapping = dict(mapping)
        self._saved: dict[str, str | None] = {}

    def __enter__(self) -> "_AttemptContext":
        for key, value in self._mapping.items():
            self._saved[key] = os.environ.get(key)
            os.environ[key] = str(value)
        return self

    def __exit__(self, *exc) -> None:
        for key, value in self._saved.items():
            if value is None:
                os.environ.pop(key, None)
            else:
                os.environ[key] = value
        self._saved = {}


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
        stamp = _timestamp()
        predictions = Path(tempfile.gettempdir()) / \
            f"public_issue_predictions_{stamp}.jsonl"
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


def _timestamp() -> str:
    import time
    return time.strftime("%Y%m%dT%H%M%S", time.localtime())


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


__all__ = [
    "PROVIDER_KEY_NAMES",
    "attempt_home_root",
    "export_attempt_env",
    "report_public_issue",
    "run_public_issue",
    "single_instance_map",
]

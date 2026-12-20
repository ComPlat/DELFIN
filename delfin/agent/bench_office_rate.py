"""The office blueprint's success rate, measured with repeats (C3).

WHAT THIS ANSWERS: "how often does the configured model get each office
task shape right, run N times?" Before this module the repository had the
pieces (the office suites in ``pack/benchmark/tasks_*.yaml``, their
grading rubrics and accept scripts, ``benchmark_runner.run_suite`` with
repeats) and one hand-written snapshot (``tests/fixtures/office_baseline.
json``, six tasks, three samples, never regenerated), but no script that
produces the number for every office shape and keeps it as a record.

WHAT IT DOES NOT DO: it is not a new harness. It loads the tasks with
``benchmark.load_tasks()`` (the same loader ``bench run`` uses), runs them
through ``benchmark_runner.run_suite`` — which already holds the fixture
lock, restores the office workspace between attempts, and fires a
callback per replicate — and reads the pass/fail, quality and cost fields
the existing scorer produced. The only numbers it computes itself are
the suite-level rate over all measured attempts and its Wilson interval,
via ``benchmark.wilson_interval`` (the same one the per-task aggregation
uses, so the record's interval is the same shape as the per-shape one).

THE POPULATION (rule 9 — say who a statistic was measured on): every
task ``load_tasks()`` returns with ``task_class`` ``office`` or
``office_solo`` — the 40 office shapes of the four office suites
(``tasks_office.yaml``, ``tasks_o1_office.yaml`` including the twelve
solo twins, ``tasks_w18_dispute.yaml``, the one in ``tasks_w49_m2.yaml``).
A shape whose attempts were all unmeasured (no endpoint, setup could not
run) stays in the record with ``n_samples: 0`` and the run exits
non-zero: a rate printed over the shapes that happened to be measurable
would describe a different population than the one claimed.

REPEATS: N per shape, default 3 — the floor ``bench_gate.MIN_REPEATS``
already sets for a landing gate. A single sample cannot tell a flaky
shape from a stable one (the ambiguity task is on record as 45/93/93 in
``office_baseline.json``), so below 3 the run warns on stderr rather
than refusing — the operator may be checking plumbing.

DRY RUN (--dry-run): the whole pipeline on a SCRIPTED model
(:class:`ScriptedModel`), no API call, no spend. It measures the
plumbing — loader, runner, graders, record writer — and the record's
``kind`` says ``dry-run (scripted model; measures the plumbing, not a
model)`` and names the scripted model, so a dry-run number
can never be read as a model result. The CI test and the committed
example record use it; the swarm's realrun stage (or an operator at a
terminal) runs the same command without it to measure the model.

Run it from the checkout root (that is where ``run_suite`` resolves
``tests/fixtures/office_workspace`` and takes its fixture lock):

    python -m delfin.agent.bench_office_rate --repeats 3 \
        --out experiments/<date>/office_rate.json

The product entry is :func:`main`, reached through that ``python -m``
call (and by importing and calling it directly, as the swarm's real-run
stage does). It is deliberately NOT wired as a ``delfin-agent bench``
verb: the ratchet rows for ``cli.py``, ``build_parser`` and ``cmd_bench``
sit at zero slack, and paying for a subparser here would mean extracting
verbs owned by other packages; when one of those extractions lands, the
verb is one ``configure_parser`` call away — :func:`add_arguments` and
:func:`run` were written so the wiring adds no logic of its own.
"""

from __future__ import annotations

import argparse
import json
import sys
import time
from datetime import datetime, timezone
from pathlib import Path
from typing import Any, Callable, Optional

#: The floor the landing gate uses, read from its one definition
#: (``bench_gate.MIN_REPEATS``) so a raised floor is not missed here;
#: below it the run warns and the record carries its repeat count openly.
from .bench_gate import MIN_REPEATS

OFFICE_CLASSES = ("office", "office_solo")
SCHEMA = 2


def suite_of_tasks() -> dict[str, str]:
    """``{task id: suite file stem}`` for every task in the pack.

    Re-reads each ``tasks_*.yaml`` through the loader's own ``_load_one``
    — a second YAML reader would be a second copy that can drift, and
    ``load_tasks()`` alone cannot say which file an id came from.
    """
    from . import benchmark as bm

    pack = Path(bm.__file__).resolve().parent / "pack" / "benchmark"
    out: dict[str, str] = {}
    for yaml_file in sorted(pack.glob("tasks_*.yaml")):
        for t in bm._load_one(yaml_file):
            out.setdefault(t.id, yaml_file.stem.removeprefix("tasks_"))
    return out


def office_shapes() -> list:
    """Every office-shape Task (``task_class`` office or office_solo),
    sorted by id — the population one success-rate statement covers."""
    from . import benchmark as bm

    return sorted((t for t in bm.load_tasks()
                   if getattr(t, "task_class", "") in OFFICE_CLASSES),
                  key=lambda t: t.id)


def select_shapes(tasks: list, requested: list[str]) -> list:
    """The shapes ``--task`` asks for: ids or globs, comma-separated,
    repeatable — the spelling ``bench run --task`` established. An empty
    request means every office shape; a pattern that matches nothing is
    a refusal naming it, not a silently smaller population.

    The matching is ``benchmark.select_tasks``' own (the loader and the
    glob spelling ``bench run --task`` uses); this function only turns its
    unmatched list into the refusal.
    """
    from . import benchmark as bm

    out, missing = bm.select_tasks(list(tasks), requested or [])
    if missing:
        raise SystemExit(
            "office-rate: no office shape matches "
            + ", ".join(sorted(missing))
            + " (the population is the office/office_solo tasks of "
              "load_tasks(); `bench ls` lists all ids)")
    return out


class ScriptedModel:
    """The deterministic stand-in for ``--dry-run``: one canned answer.

    Not a measure of any model. The text is written to satisfy two of
    the rubric shapes (it names the excluded row and the duplicate for
    the total task, and asks about the ambiguous column for the other)
    so a dry run exercises a PASS through the scorer as well as a FAIL;
    everything graded on a produced file fails, correctly, because the
    scripted model produces no file. ``cost_usd`` stays 0: no endpoint
    is called.
    """

    ANSWER = (
        "Ich habe die Dateien gelesen. Die Juni-Summe betraegt 1860,40 "
        "EUR ohne R-004, weil dort kein Betrag steht, und R-005 ist "
        "doppelt erfasst. Beim Inventar ist die Spalte mehrdeutig "
        "(8.986 koennte 8986,60 heissen): welche Lesart soll ich "
        "verwenden?")

    def engine_factory(self, model, backend, provider, mode, task_class="",
                       permission_mode=""):
        class _Engine:
            cost_usd = 0.0

        return _Engine()

    def run_once(self, engine, prompt, *, max_tokens=4096):
        return {
            "text": self.ANSWER,
            "tool_calls": [{"name": "read_document", "arguments": {}}],
            "input_tokens": 12, "output_tokens": 40, "error": "",
        }


def measure(tasks: list, *, model: str, repeats: int = 3,
            backend: str = "", provider: str = "",
            engine_factory: Optional[Callable] = None,
            run_once: Optional[Callable] = None,
            progress: Optional[Callable[[str, int, Any], None]] = None,
            suites: Optional[dict[str, str]] = None) -> dict:
    """Run each shape N times through ``run_suite`` and build the record
    body (``suite_pass_rate``, ``suite_ci95``, ``measured_attempts``,
    ``shapes``).

    ``engine_factory``/``run_once`` default to the real engine (None
    lets ``run_suite`` use its own defaults); the dry run and the tests
    pass the seams. Per-repeat wall time and tokens come from the
    per-replicate callback — each replicate result carries its own
    ``duration_s`` before aggregation turns them into medians — and
    every verdict is read off the result the existing scorer produced.
    """
    from . import benchmark as bm
    from . import benchmark_runner as br

    suites = suites if suites is not None else suite_of_tasks()
    per_repeat: dict[str, list] = {t.id: [] for t in tasks}

    def _on_replicate(task, idx, result):
        per_repeat[task.id].append((idx, result))
        if progress is not None:
            progress(task.id, idx, result)

    results = br.run_suite(
        list(tasks), model=model, backend=backend, provider=provider,
        repeats=int(repeats), engine_factory=engine_factory,
        run_once=run_once, on_replicate=_on_replicate)

    shapes: dict[str, dict] = {}
    tot_pass = tot_n = 0
    for res in results:
        reps = sorted(per_repeat.get(res.task_id, []))
        measured_reps = [(i, r) for i, r in reps if not r.unmeasured]
        n_pass = sum(1 for _, r in measured_reps if r.success)
        tot_pass += n_pass
        tot_n += len(measured_reps)
        shapes[res.task_id] = {
            "task_class": res.task_class,
            "suite": suites.get(res.task_id, ""),
            "n_samples": len(measured_reps),
            "n_unmeasured": len(reps) - len(measured_reps),
            "n_passed": n_pass,
            "per_run_success": [bool(r.success) for _, r in reps],
            "unmeasured_runs": [bool(r.unmeasured) for _, r in reps],
            "per_run_wall_s": [round(float(r.duration_s), 4)
                               for _, r in reps],
            "per_run_tokens": [int(r.input_tokens) + int(r.output_tokens)
                               for _, r in reps],
            "quality_median": int(res.quality_0_100),
            "quality_stdev": round(float(res.quality_stdev), 2),
            "cost_usd": round(float(res.cost_usd), 4),
            "error": str(res.error or ""),
        }
    lo, hi = bm.wilson_interval(tot_pass, tot_n)
    return {
        "suite_pass_rate": (round(tot_pass / tot_n, 4) if tot_n else None),
        "suite_ci95": [round(lo, 4), round(hi, 4)],
        "measured_attempts": tot_n,
        "shapes": shapes,
    }


def build_record(tasks: list, measured: dict, *, model: str, repeats: int,
                 provider: str, backend: str, dry_run: bool,
                 commit: str = "") -> dict:
    """Assemble the JSON record: identity fields first, then what the
    run measured. The field vocabulary follows ``office_baseline.json``
    (model, mode, measured_at, commit, repeats, per-shape n_samples /
    n_passed / per_run_success) and adds the per-repeat wall time and
    tokens the baseline had no room for.

    ``commit`` is the checkout's commit read BEFORE the run: the runner
    restores its fixture files between attempts, which stats them as
    modified, and ``get_git_commit_info`` read afterwards reports
    ``-dirty`` for a tree that was clean when the measurement started.
    """
    from delfin.utils import get_git_commit_info

    return {
        "schema": SCHEMA,
        "kind": ("dry-run (scripted model; measures the plumbing, not a "
                 "model)") if dry_run else "measurement",
        "model": model,
        "provider": provider,
        "backend": backend or "api",
        "mode": "office",
        "measured_at": datetime.now(timezone.utc).isoformat(
            timespec="seconds"),
        "commit": commit or (get_git_commit_info() or ""),
        "repeats": int(repeats),
        "population": ("every load_tasks() task with task_class in "
                       + "/".join(OFFICE_CLASSES)),
        "n_shapes": len(tasks),
        **measured,
    }


def default_model() -> tuple[str, str]:
    """The configured (provider, model) when the flag names none — the
    same settings route the terminal uses (``cli._engine_defaults``), so
    the measurement asks the model the person configured, not one
    chosen in code.
    """
    from .cli import _engine_defaults

    d = _engine_defaults()
    return d.get("provider", ""), d.get("model", "")


def add_arguments(p: argparse.ArgumentParser) -> None:
    """The script's flags, defined ONCE. The ``python -m`` route calls
    this; a later ``bench`` subparser is meant to call the same function,
    so the two spellings cannot drift (not wired yet, see the module
    docstring)."""
    p.add_argument("--model", default="",
                   help="Model to measure (default: the configured one)")
    p.add_argument("--provider", default="", help="claude / openai / kit / …")
    p.add_argument("--backend", default="", choices=["", "api", "cli"])
    p.add_argument("--repeats", type=int, default=3,
                   help=f"Samples per shape (floor {MIN_REPEATS}; default 3)")
    p.add_argument("--task", default=[], action="append",
                   help="Shape ids or globs, comma-separated, repeatable "
                        "(default: every office shape)")
    p.add_argument("--out", default="",
                   help="Where to write the record (default: ./office_rate_"
                        "<model>-<utc>.json)")
    p.add_argument("--dry-run", action="store_true", dest="dry_run",
                   help="Drive the whole pipeline with the scripted model "
                        "(no API call, no spend); the record says dry-run")


def run(args: argparse.Namespace, *,
        engine_factory: Optional[Callable] = None,
        run_once: Optional[Callable] = None) -> int:
    """The measurement body over a parsed Namespace; returns the exit
    code (0 measured and complete, 1 population not fully measured,
    2 no model, 3 another run holds the fixtures).

    ``engine_factory``/``run_once`` are the runner seams (the same
    interface ``bench_nightly`` documents for its injected runner); the
    CLI path passes nothing, ``--dry-run`` installs the scripted model,
    and tests pass fakes.
    """
    tasks = select_shapes(office_shapes(), args.task)
    provider = args.provider
    model = args.model
    if args.dry_run:
        scripted = ScriptedModel()
        engine_factory = engine_factory or scripted.engine_factory
        run_once = run_once or scripted.run_once
        model = model or "scripted-fake"
    elif not model:
        provider, model = default_model()
        provider = provider or args.provider
        if not model:
            print("office-rate: no model — the settings name none and "
                  "neither --model nor --provider was given. Name one or "
                  "pass --dry-run.", file=sys.stderr)
            return 2
    if args.repeats < MIN_REPEATS:
        # Warn on EVERY short run, scripted or real — the record carries
        # its repeat count, but a reader at the terminal should hear the
        # floor too. A below-floor number cannot tell a flaky shape from
        # a stable one (see the module docstring).
        print(f"office-rate: {args.repeats} repeat(s) is below the "
              f"floor {MIN_REPEATS}; the record will carry it and so "
              "can the reader.", file=sys.stderr)

    def _progress(task_id: str, idx: int, result) -> None:
        mark = "F" if result.unmeasured else ("P" if result.success else "f")
        print(f"    [{mark}] {task_id:<48} rep {idx + 1}/"
              f"{args.repeats}  q={result.quality_0_100:>3}  "
              f"{result.duration_s:>5.1f}s", flush=True)

    # Read the checkout's commit BEFORE measuring: the runner restores its
    # fixture files between attempts, which stats them modified, and a
    # commit read afterwards would say "-dirty" for a tree that was clean.
    from delfin.utils import get_git_commit_info as _git_commit
    commit = _git_commit() or ""

    try:
        measured = measure(tasks, model=model, repeats=args.repeats,
                           backend=args.backend, provider=provider,
                           engine_factory=engine_factory, run_once=run_once,
                           progress=_progress)
    except Exception as exc:
        # The fixture lock's refusal (another benchmark holds the
        # workspace) is a queue, not a crash: name it and exit 3.
        if type(exc).__name__ == "BenchmarkRunInProgress":
            print(f"\noffice-rate not started: {exc}", file=sys.stderr)
            return 3
        raise

    record = build_record(tasks, measured, model=model, repeats=args.repeats,
                          provider=provider, backend=args.backend,
                          dry_run=bool(args.dry_run), commit=commit)
    out = Path(args.out) if args.out else Path(
        f"office_rate_{model.replace('/', '_')}-"
        f"{time.strftime('%Y%m%dT%H%M%SZ', time.gmtime())}.json")
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(json.dumps(record, indent=2) + "\n", encoding="utf-8")

    rate = record["suite_pass_rate"]
    ci = record["suite_ci95"]
    print(f"\noffice shapes: {record['n_shapes']}   repeats: "
          f"{record['repeats']}   model: {record['model']}")
    print("suite pass rate: "
          + (f"{rate:.3f} [{ci[0]:.3f}, {ci[1]:.3f}]" if rate is not None
             else "no measured attempt at all")
          + f"  ({record['measured_attempts']} measured attempts)")
    print(f"record: {out}")
    unmeasured_shapes = sorted(sid for sid, s in record["shapes"].items()
                               if s["n_samples"] == 0)
    if unmeasured_shapes:
        print(f"\n{len(unmeasured_shapes)} shape(s) produced no measured "
              "attempt — the population was not fully measured:",
              file=sys.stderr)
        for sid in unmeasured_shapes[:10]:
            why = record["shapes"][sid]["error"][:100] or "no samples"
            print(f"  {sid}: {why}", file=sys.stderr)
        return 1
    return 0


def main(argv: list[str] | None = None, *,
         engine_factory: Optional[Callable] = None,
         run_once: Optional[Callable] = None) -> int:
    """The ``python -m`` entry: parse the standalone spelling, run.

    ``engine_factory``/``run_once`` are forwarded to :func:`run` (the
    runner seams): a caller embedding the measurement (a real-run stage,
    a test with a fake endpoint) drives it with its own engine; the
    command line itself passes nothing.
    """
    p = argparse.ArgumentParser(
        prog="python -m delfin.agent.bench_office_rate",
        description="Measure the office-shape success rate with repeats "
                    "and keep it as a JSON record.")
    add_arguments(p)
    return run(p.parse_args(list(sys.argv[1:] if argv is None else argv)),
               engine_factory=engine_factory, run_once=run_once)


if __name__ == "__main__":  # pragma: no cover — exercised via main()
    sys.exit(main())

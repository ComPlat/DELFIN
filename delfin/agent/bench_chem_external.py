"""Chemistry benchmark tasks graded against a reference OUTSIDE DELFIN, plus
the plain-tool-calling baseline arm and the interval report.

WHAT THIS ANSWERS. The benchmark pack grades chemistry on values the suite
itself produced (tasks_chem.yaml) or on literature numbers written into a
comment (tasks_w20_or1.yaml, tasks_w28_bt1.yaml). Nothing compared a DELFIN
result with a reference that lives outside the group -- an experimental
observable with a DOI and a licence -- and nothing measured the same tasks
with a plain tool-calling agent (same model, same budget, no DELFIN
specialists or procedures) next to the DELFIN arm. This module is the
measurement for both:

* :func:`provenance_gaps` -- fail-closed reader for the three provenance keys
  an external-truth task carries (``external_source``, ``external_licence``,
  ``external_doi``). A key the benchmark loader does not name is data nothing
  can measure, so the loader is READ here through the same YAML it reads and
  the check refuses a task that names fewer than all three.
* :func:`plain_engine_factory` -- the baseline arm. Same ``AgentEngine``
  (model, provider, mode, budget) with the product's OWN switches applied:
  ``skip_hook_discovery`` / ``skip_skill_discovery`` (api_client),
  ``skip_external_memory`` (prompt_loader) and ``narrow_tool_surface``
  (the session allow/deny lists), so the difference between the arms is the
  product's machinery, not prompt wording.
* :func:`measure_two_arms` -- runs the same tasks in both arms at the same
  repeats through ``benchmark_runner.run_suite`` and reports each arm's pass
  rate with the Wilson interval this repository already uses
  (``benchmark.wilson_interval``) and the difference with the Newcombe
  interval ``bench_ab.newcombe_interval`` already implements.
* :func:`main` -- the ``python -m`` entry (``add_arguments`` + ``run``), the
  same shape ``bench_office_rate`` uses because the ratchet rows for
  ``cli.py::build_parser`` and ``cmd_bench`` are at zero slack.

WHAT THIS DOES NOT DO. It does not vendor a reference database: LICENSE_GUARD.md
§0 forbids committing a share-alike data set, and a cited scalar with its DOI
is a citation, not a copy. It does not call a model: the entry takes the
runner's documented ``engine_factory``/``run_once`` seams, so the real run is
a ``delfin-agent`` invocation by the operator, not something this module
starts.
"""

from __future__ import annotations

import argparse
import json
import sys
from dataclasses import dataclass
from datetime import datetime, timezone
from pathlib import Path
from typing import Any, Callable, Optional

SCHEMA = 1

#: The three keys an external-truth task must name, in one place so the
#: reader, the test and the task file cannot drift apart.
EXTERNAL_KEYS: tuple[str, ...] = (
    "external_source",
    "external_licence",
    "external_doi",
)

#: The pack directory the tasks live in; relative to this module, like
#: bench_gate.SUITE_FILE, so a copied tree resolves its own pack. The suite
#: sits in its own ``external/`` folder, NOT named ``tasks_*.yaml``: the
#: production glob must not absorb it (the pack's task counts are pinned in
#: tests/test_every_task_that_writes_writes_where_it_belongs.py). Same
#: stance as ``foundation/tasks_foundation.yaml``.
_PACK_DIR = Path(__file__).resolve().parent / "pack" / "benchmark"
EXTERNAL_TASKS_YAML = _PACK_DIR / "external" / "chem_external_tasks.yaml"
_EXTERNAL_YAML = EXTERNAL_TASKS_YAML

#: Tools the plain arm must NOT be offered: the DELFIN specialists and the
#: procedures whose playbooks the treatment arm gets. These are the
#: product's OWN registries -- the session allow/deny list the executor gate
#: and the advertised surface share (api_client._session_tool_refusal) -- so
#: the arm differs by the product's own switches and not by a pattern.
_PLAIN_ARM_DENIED: tuple[str, ...] = (
    # the sub-agent spawn tools: no DELFIN specialists
    "subagent",
    "orchestrate",
    # the skill/procedure loader
    "skill",
    # the DELFIN chemistry tool group (toolsets.GROUPS "chemistry")
    "search_calcs",
    "get_calc_info",
    "calc_summary",
    "search_docs",
    "list_docs",
    "list_sections",
    "read_section",
    "orca_explain",
    "orca_check_input",
    "workflow_candidates",
    "show_molecule",
)

#: The tools a plain tool-calling agent keeps. Listed explicitly rather than
#: "everything minus denied" so a new DELFIN tool that arrives later is NOT
#: silently granted to the baseline arm: the arm must keep measuring the
#: same instrument.
_PLAIN_ARM_ALLOWED: tuple[str, ...] = (
    "read_file", "write_file", "edit_file", "multi_edit",
    "list_files", "grep_file", "bash", "bash_background",
    "bash_output", "bash_status", "bash_kill",
    "run_tests", "read_document",
)


@dataclass(frozen=True)
class Provenance:
    """One external-truth task's citation, read from its YAML entry."""

    task_id: str
    source: str
    licence: str
    doi: str

    def as_dict(self) -> dict[str, str]:
        return {
            "task_id": self.task_id,
            "source": self.source,
            "licence": self.licence,
            "doi": self.doi,
        }


def _load_yaml(path: Path) -> list[dict[str, Any]]:
    """The task dicts of one YAML, through the benchmark loader's own reader.

    ``benchmark._load_one`` coerces a dict into a ``Task`` and drops every key
    it does not name -- the three provenance keys are exactly such keys, so
    the check has to read the raw tasks, not the coerced ones. The YAML reader
    itself is still PyYAML through ``yaml.safe_load``, the same call
    ``benchmark._load_one`` makes.
    """
    import yaml

    raw = yaml.safe_load(path.read_text(encoding="utf-8")) or {}
    items = raw.get("tasks") if isinstance(raw, dict) else raw
    return [t for t in items if isinstance(t, dict)] if isinstance(items, list) else []


def provenance_gaps(path: Path | str | None = None) -> tuple[list[Provenance], list[str]]:
    """Read every external-truth task's provenance, and every gap it has.

    Fail-closed: a missing file is a gap (not an empty list and not a pass),
    and so is a row that names fewer than all three keys or an empty value
    for one. Returns ``(rows, gaps)``. A caller that wants the citations
    raises on ``gaps`` -- nothing in the measurement may run over a task
    whose reference is anonymous.
    """
    path = Path(path) if path is not None else _EXTERNAL_YAML
    gaps: list[str] = []
    rows: list[Provenance] = []
    if not path.is_file():
        return [], [f"external-truth task file not found: {path}"]
    try:
        items = _load_yaml(path)
    except Exception as exc:                                # noqa: BLE001
        # A YAML the reader cannot parse is a gap: silently returning [] would
        # let the measurement claim a suite of zero external-truth tasks.
        return [], [f"{path.name}: cannot be read ({type(exc).__name__}: {exc})"]
    if not items:
        gaps.append(f"{path.name}: no tasks in the file")
    for item in items:
        tid = str(item.get("id") or "").strip()
        if not tid:
            gaps.append(f"{path.name}: a task with no id")
            continue
        values = {k: str(item.get(k) or "").strip() for k in EXTERNAL_KEYS}
        missing = [k for k in EXTERNAL_KEYS if not values[k]]
        if missing:
            gaps.append(f"{tid}: names no {', '.join(missing)}")
            continue
        rows.append(Provenance(
            task_id=tid,
            source=values["external_source"],
            licence=values["external_licence"],
            doi=values["external_doi"],
        ))
    return rows, gaps


def external_tasks(path: Path | str | None = None) -> list[Any]:
    """The external-truth tasks as ``benchmark.Task`` objects, gaps refused.

    Uses ``benchmark._load_one`` -- the loader ``load_tasks`` uses for every
    ``tasks_*.yaml`` sibling -- so the tasks here are the same objects the
    runner and the scorer read.
    """
    path = Path(path) if path is not None else _EXTERNAL_YAML
    _rows, gaps = provenance_gaps(path)
    if gaps:
        raise SystemExit(
            "external-truth suite refused: the reference is not traceable -- "
            + "; ".join(gaps))
    from . import benchmark as bm

    return bm._load_one(path)


# ---------------------------------------------------------------------------
# The plain-tool-calling baseline arm
# ---------------------------------------------------------------------------


def _apply_plain_arm(engine: Any) -> list[str]:
    """Apply the product's own switches so *engine* is the plain arm.

    Returns the names of the switches that TOOK (read off the objects that
    hold them, the way ``cli._bare_coverage`` does), so a caller can assert
    the arm really narrowed instead of trusting a flag that parsed.

    No new switch exists here. Each line reaches an object the product
    already reads:
      * ``kit_permissions.skip_hook_discovery`` -- api_client._session_hooks;
      * ``kit_permissions.skip_skill_discovery`` -- api_client._session_skills
        and the ``skill`` tool executor;
      * ``loader.skip_external_memory`` -- prompt_loader's memory stores;
      * ``client.narrow_tool_surface(allowed=..., denied=...)`` -- the session
        allow/deny list both the executor gate and the advertised surface
        share (``_session_tool_refusal``).
    """
    took: list[str] = []
    perms = getattr(engine, "kit_permissions", None)
    if perms is None:
        client = getattr(engine, "client", None)
        perms = getattr(client, "_permissions", None) if client is not None else None
    if perms is not None:
        try:
            perms.skip_hook_discovery = True
            perms.skip_skill_discovery = True
            took.append("skip_hook_discovery")
            took.append("skip_skill_discovery")
        except Exception:
            pass
    loader = getattr(engine, "loader", None)
    if loader is not None:
        try:
            loader.skip_external_memory = True
            took.append("skip_external_memory")
        except Exception:
            pass
    client = getattr(engine, "client", None)
    narrow = getattr(client, "narrow_tool_surface", None)
    if callable(narrow):
        try:
            narrow(allowed=list(_PLAIN_ARM_ALLOWED),
                   denied=list(_PLAIN_ARM_DENIED))
            _enf = getattr(client, "enforced_tool_surface", None)
            if callable(_enf):
                _a, _d = _enf()
                _miss = [t for t in _PLAIN_ARM_DENIED if t not in _d]
                if not _miss:
                    took.append("narrow_tool_surface")
                else:
                    took.append("narrow_tool_surface:unenforced:" + ",".join(_miss))
        except Exception:
            pass
    return took


def plain_engine_factory(
    inner: Optional[Callable[..., Any]] = None,
) -> Callable[..., Any]:
    """A factory building the SAME engine as the treatment arm, then narrowing it.

    ``inner`` defaults to ``benchmark_runner._default_engine_factory`` -- the
    product's own engine construction -- so the arms differ in the switches
    and in nothing else (same model, provider, mode, budget, fixture
    workspace). A test passes its own stand-in factory.
    """
    from . import benchmark_runner as br

    build = inner or br._default_engine_factory

    def _factory(model: str, backend: str, provider: str, mode: str,
                 task_class: str = "", permission_mode: str = "") -> Any:
        try:
            engine = build(model, backend, provider, mode, task_class,
                           permission_mode=permission_mode)
        except TypeError:
            engine = build(model, backend, provider, mode, task_class)
        _apply_plain_arm(engine)
        return engine

    return _factory


# ---------------------------------------------------------------------------
# Two-arm measurement with intervals
# ---------------------------------------------------------------------------


def _arm_summary(results: list[Any]) -> dict[str, Any]:
    """One arm's pass counts, rates and Wilson intervals over its tasks.

    Reads ``per_run_success`` from the aggregated rows the runner already
    produced (``benchmark_runner.run_suite``) so an unmeasured attempt is
    excluded the way ``summarise_run`` excludes it -- None only when nothing
    measured at all.
    """
    from . import benchmark as bm

    n_tasks = len(results)
    n_pass = 0
    n_measured = 0
    n_unmeasured = 0
    per_task: dict[str, Any] = {}
    for res in results:
        # An attempt whose request never reached the endpoint is NOT a model
        # failure: booking it as one writes an outage into the rate (the
        # guard benchmark.summarise_run keeps for the same reason). It is
        # counted separately and excluded from every rate below.
        unmeasured = bool(getattr(res, "unmeasured", False))
        if unmeasured:
            n_unmeasured += 1
            measured: list[bool] = []
        else:
            flags = list(getattr(res, "per_run_success", None) or [])
            if flags:
                measured = [bool(f) for f in flags]
            else:
                measured = [bool(getattr(res, "success", False))]
        n_samples = len(measured)
        n_ok = sum(1 for f in measured if f)
        n_pass += n_ok
        n_measured += n_samples
        # wilson_interval(0, 0) is its own (0.0, 1.0) -- the full interval for
        # a sample that carries no information -- so no branch is needed here.
        lo, hi = bm.wilson_interval(n_ok, n_samples)
        per_task[res.task_id] = {
            "n_samples": n_samples,
            "n_passed": n_ok,
            "success_rate": round(n_ok / n_samples, 4) if n_samples else None,
            "ci95": [round(lo, 4), round(hi, 4)],
            "unmeasured": bool(getattr(res, "unmeasured", False)),
        }
    lo, hi = bm.wilson_interval(n_pass, n_measured)
    return {
        "n_tasks": n_tasks,
        "n_measured_attempts": n_measured,
        "n_unmeasured_tasks": n_unmeasured,
        "n_passed": n_pass,
        "pass_rate": round(n_pass / n_measured, 4) if n_measured else None,
        "ci95": [round(lo, 4), round(hi, 4)],
        "per_task": per_task,
    }


def measure_two_arms(
    tasks: list[Any],
    *,
    model: str,
    repeats: int = 3,
    backend: str = "api",
    provider: str = "",
    profile_name: str = "",
    engine_factory: Optional[Callable[..., Any]] = None,
    plain_factory: Optional[Callable[..., Any]] = None,
    run_once: Optional[Callable[..., Any]] = None,
    progress: Optional[Callable[[str, Any], None]] = None,
) -> dict[str, Any]:
    """Run ``tasks`` in BOTH arms (treatment then plain) at the same repeats.

    Returns the two arm summaries plus the difference interval computed with
    ``bench_ab.newcombe_interval`` and the name of the method, which is the
    same formula ``bench ab`` prints for a before/after pair: an interval on
    the difference built from the two Wilson intervals, so the two arms are
    reported with one reading.

    ``plain_factory`` defaults to :func:`plain_engine_factory` applied to
    ``engine_factory`` (a test's stand-in passes the same factory through to
    both arms so the only difference is the switches).
    """
    from . import bench_ab as ab
    from . import benchmark_runner as br

    repeats = max(1, int(repeats))
    base_factory = engine_factory or br._default_engine_factory
    plain = plain_factory or plain_engine_factory(base_factory)

    def _run(factory, arm_name, on_rep=None):
        def _wrap(task, idx, result):
            if on_rep is not None:
                on_rep(task, idx, result)
        return br.run_suite(
            list(tasks), model=model, backend=backend, provider=provider,
            profile_name=profile_name, repeats=repeats,
            engine_factory=factory, run_once=run_once,
            on_replicate=_wrap,
        )

    treatment_results = _run(base_factory, "treatment",
                             _progress_cb(progress, "treatment"))
    plain_results = _run(plain, "plain",
                         _progress_cb(progress, "plain"))

    treatment = _arm_summary(treatment_results)
    plain_sum = _arm_summary(plain_results)
    lo, hi = ab.newcombe_interval(
        int(plain_sum["n_passed"]), int(plain_sum["n_measured_attempts"]),
        int(treatment["n_passed"]), int(treatment["n_measured_attempts"]),
    )
    return {
        "treatment": treatment,
        "plain": plain_sum,
        "difference": {
            # Newcombe(pass_a=plain, pass_b=treatment) is treatment - plain,
            # the same sign convention bench_ab uses (head minus base).
            "rate": (round(treatment["pass_rate"] - plain_sum["pass_rate"], 4)
                     if (treatment["pass_rate"] is not None
                         and plain_sum["pass_rate"] is not None) else None),
            "ci95": [round(lo, 4), round(hi, 4)],
            "method": ab.INTERVAL_METHOD,
            "contains_zero": bool(lo <= 0.0 <= hi),
        },
    }


def _progress_cb(progress: Optional[Callable[[str, Any], None]], arm: str):
    if progress is None:
        return None

    def _cb(task, _idx, result):
        try:
            progress(arm, result)
        except Exception:
            pass
    return _cb


def build_record(measured: dict[str, Any], *, model: str, repeats: int,
                 provider: str, backend: str, commit: str,
                 dry_run: bool, probed_plain: list[str]) -> dict[str, Any]:
    """Assemble the JSON record: identity fields first, then both arms.

    The identity fields follow ``bench_office_rate.build_record`` (model,
    measured_at, commit, repeats) so a reader of both records sees the same
    vocabulary, and adds the switch names the plain arm reported taking.
    """
    return {
        "schema": SCHEMA,
        "kind": ("dry-run (scripted model; measures the plumbing, not a "
                 "model)") if dry_run else "measurement",
        "model": model,
        "provider": provider,
        "backend": backend or "api",
        "measured_at": datetime.now(timezone.utc).isoformat(
            timespec="seconds"),
        "commit": commit,
        "repeats": int(repeats),
        "population": "the tasks of tasks_chem_external.yaml (external truth)",
        "plain_arm_switches": list(probed_plain),
        "treatment": measured["treatment"],
        "plain": measured["plain"],
        "difference": measured["difference"],
    }


def _scripted_model() -> Any:
    """The deterministic stand-in for ``--dry-run`` (same shape as
    ``bench_office_rate.ScriptedModel``) -- builds an engine-shaped object
    and returns a fixed turn payload. It measures the plumbing, never a
    model."""
    class _Engine:
        cost_usd = 0.0
        messages: list = []
        kit_permissions = None
        loader = None
        client = None

    class _Scripted:
        def engine_factory(self, model, backend, provider, mode,
                           task_class="", permission_mode=""):
            return _Engine()

        def run_once(self, engine, prompt, *, max_tokens=4096):
            return {
                "text": ("The computed value is 2.9 kcal/mol at the stated "
                         "level of theory."),
                "tool_calls": [{"name": "read_file", "arguments": {}}],
                "input_tokens": 16, "output_tokens": 32, "error": "",
            }

    return _Scripted()


def add_arguments(p: argparse.ArgumentParser) -> None:
    """The script's flags, defined ONCE (:func:`run` and any future subparser
    call this same function)."""
    p.add_argument("--model", default="",
                   help="Model to measure (required unless --dry-run)")
    p.add_argument("--provider", default="", help="claude / openai / kit / …")
    p.add_argument("--backend", default="", choices=["", "api", "cli"])
    p.add_argument("--repeats", type=int, default=3,
                   help="Samples per task per arm (default 3)")
    p.add_argument("--task", default=[], action="append",
                   help="Task ids or globs, comma-separated, repeatable "
                        "(default: every external-truth task)")
    p.add_argument("--out", default="",
                   help="Where to write the record (default: "
                        "./chem_external_<model>-<utc>.json)")
    p.add_argument("--dry-run", action="store_true", dest="dry_run",
                   help="Drive the pipeline with a scripted model (no API "
                        "call, no spend); the record says dry-run")


def run(args: argparse.Namespace, *,
        engine_factory: Optional[Callable[..., Any]] = None,
        run_once: Optional[Callable[..., Any]] = None) -> int:
    """The measurement body over a parsed Namespace; returns the exit code."""
    from . import benchmark as bm

    tasks = external_tasks()
    if args.task:
        tasks, missing = bm.select_tasks(list(tasks), args.task)
        if missing:
            print("chem-external: no external-truth task matches "
                  + ", ".join(sorted(missing)), file=sys.stderr)
            return 2
    if not tasks:
        print("chem-external: the external-truth suite is empty",
              file=sys.stderr)
        return 2

    model = (args.model or "").strip()
    provider = args.provider
    if args.dry_run:
        scripted = _scripted_model()
        engine_factory = engine_factory or scripted.engine_factory
        run_once = run_once or scripted.run_once
        model = model or "scripted-fake"
    elif not model:
        print("chem-external: --model is required (or --dry-run)",
              file=sys.stderr)
        return 2

    from delfin.utils import get_git_commit_info as _git_commit
    commit = _git_commit() or ""

    # What the plain arm really took, read back off one plain engine the
    # factory builds -- the same rule cli._bare_coverage follows. A test
    # factory's engine may carry no kit_permissions; then the list is what the
    # factory could report and the record says so.
    probed: list[str] = []
    try:
        probe_engine = (engine_factory or
                        __import__("delfin.agent.benchmark_runner",
                                   fromlist=["_default_engine_factory"])
                        ._default_engine_factory)(
            model, args.backend or "api", provider, "solo", "chemistry")
        probed = _apply_plain_arm(probe_engine)
    except Exception as exc:                                # noqa: BLE001
        print(f"chem-external: plain-arm probe could not be built ({exc})",
              file=sys.stderr)

    def _progress(arm, result):
        print(f"    [{arm}] {result.task_id:<40} "
              f"success={bool(result.success)}", flush=True)

    measured = measure_two_arms(
        tasks, model=model, repeats=args.repeats,
        backend=args.backend or "api", provider=provider,
        engine_factory=engine_factory, run_once=run_once,
        progress=_progress,
    )
    record = build_record(measured, model=model, repeats=args.repeats,
                          provider=provider, backend=args.backend or "api",
                          commit=commit, dry_run=bool(args.dry_run),
                          probed_plain=probed)
    out = Path(args.out) if args.out else Path(
        f"chem_external_{model.replace('/', '_')}-"
        f"{datetime.now(timezone.utc).strftime('%Y%m%dT%H%M%SZ')}.json")
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(json.dumps(record, indent=2) + "\n", encoding="utf-8")

    t, p, d = record["treatment"], record["plain"], record["difference"]
    print(f"chem-external: model={record['model']} repeats={record['repeats']}")
    print(f"  treatment: {t['n_passed']}/{t['n_measured_attempts']} "
          f"({t['pass_rate']}) ci95={t['ci95']}")
    print(f"  plain:     {p['n_passed']}/{p['n_measured_attempts']} "
          f"({p['pass_rate']}) ci95={p['ci95']}")
    print(f"  difference (treatment - plain): {d['rate']} ci95={d['ci95']} "
          f"contains_zero={d['contains_zero']}")
    print(f"  record: {out}")
    return 0


def main(argv: list[str] | None = None, *,
         engine_factory: Optional[Callable[..., Any]] = None,
         run_once: Optional[Callable[..., Any]] = None) -> int:
    """The ``python -m`` entry: parse, run, return the exit code."""
    p = argparse.ArgumentParser(
        prog="python -m delfin.agent.bench_chem_external",
        description=("Chemistry benchmark against external truth, in two "
                     "arms (DELFIN vs a plain tool-calling agent), with "
                     "confidence intervals."))
    add_arguments(p)
    return run(p.parse_args(list(sys.argv[1:] if argv is None else argv)),
               engine_factory=engine_factory, run_once=run_once)


if __name__ == "__main__":  # pragma: no cover -- exercised via main()
    sys.exit(main())

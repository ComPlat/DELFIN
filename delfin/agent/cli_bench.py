"""The `delfin-agent bench` subcommand bodies (package scl, first cut).

Moved verbatim out of delfin/agent/cli.py so that module shrinks; the
verbs' argparse hunk and the dispatch wiring stay in build_parser, the
bodies are owned and tested here (the `swarm`/cli_swarm pattern).

cli.py re-exports every moved name, so old import paths and attribute
lookups (``agent_cli.cmd_bench``, hpc_guard's ``func.__name__``) see the
same objects. A test that patches a name the moved bodies call patches it
HERE (``monkeypatch.setattr(cli_bench, "_cmd_bench_nightly", ...)``): the
bodies resolve their globals in this module (delfin/agent/dev_map_docs.py,
rule 1: move the patches with the code).

This module imports nothing from delfin/agent/api_client.py and nothing
from delfin.agent.cli at all -- not even deferred: the dependency runs in
one direction, cli.py -> here, so no import-time cycle is created and none
can form later (delfin/agent/import_map.py ratchet; a ``__main__`` block
here would have been counted as an import-time edge).
"""

from __future__ import annotations

import argparse
import datetime
import json
import sys
from pathlib import Path


def cmd_bench(args: argparse.Namespace) -> int:
    """Canned-task benchmark suite — run, list, or compare."""
    from . import benchmark as _bm
    from . import benchmark_runner as _br
    action = getattr(args, "bench_action", "") or "run"

    if action == "ab":
        return _cmd_bench_ab(args)

    if action == "list":
        tasks = _bm.load_tasks()
        if not tasks:
            print("No tasks found.", file=sys.stderr)
            return 1
        for t in tasks:
            print(f"  {t.id:<28} {t.mode:<10} {t.task_class:<22} "
                  f"{t.prompt[:60].replace(chr(10), ' ')}")
        print(f"\n{len(tasks)} tasks")
        return 0

    if action in ("gate", "set-baseline"):
        # `bench gate` carries two questions, told apart by what the positional
        # is. A file that exists is the older one — judge this finished run
        # against the committed reference — and goes to _cmd_bench_baseline
        # unchanged. A git ref is the newer one: run the FIXED foundation suite
        # on main and on the branch and answer PASS or WORSE per task. The
        # distinction is the old code's own question (`_resolve_run_file`
        # checks existence too), so no existing invocation changes meaning.
        from . import bench_gate as _bgate
        if action == "gate" and _bgate._is_branch_form(args):
            return _bgate.cli_gate(args)
        return _cmd_bench_baseline(args, action)

    if action == "audit":
        run_path = Path(getattr(args, "run", "")).expanduser().resolve()
        if not run_path.exists():
            # Try looking it up in the default runs dir
            rd = _bm.runs_dir()
            candidate = rd / getattr(args, "run", "")
            if candidate.exists():
                run_path = candidate
            else:
                print(f"ERROR: run file not found: {args.run}",
                      file=sys.stderr)
                return 2
        records = _bm.read_run(run_path)
        if not records:
            print(f"Run file empty or unreadable: {run_path}",
                  file=sys.stderr)
            return 1
        entries = _bm.audit_run(records)
        print(_bm.format_audit_report(entries))
        _print_behavior_rates(_bm, records)
        return 0

    if action == "arms":
        # The full-vs-baseline pair report; the whole verb answers in
        # bench_arms so the parser and the report cannot drift.
        from . import bench_arms as _barm
        return _barm.cli_arms(args)

    if action == "arms_split":
        # The solo-vs-split pair report; same module, same reason.
        from . import bench_arms as _barm
        return _barm.cli_arms_split(args)

    if action == "latest":
        return _cmd_bench_latest(args, _bm)

    if action == "nightly":
        return _cmd_bench_nightly(args)

    if action in ("history", "trend", "diff", "schedule"):
        # The kept-round read side and the opt-in installer. Delegated
        # whole to bench_history so the parser here and the module that
        # answers cannot drift apart (the `swarm`/cli_swarm pattern).
        from . import bench_history as _bh
        return {"history": _bh.cli_history,
                "trend": _bh.cli_trend,
                "diff": _bh.cli_diff,
                "schedule": _bh.cli_schedule}[action](args)

    if action == "compare" and (getattr(args, "model", "") or "").strip():
        # History mode: classify one run against the rolling per-task
        # baseline (bench_watch). Pure file comparison — no API spend.
        return _cmd_bench_compare_history(args)

    if action == "compare":
        if not getattr(args, "baseline", "") or not getattr(args, "candidate", ""):
            print("ERROR: pass either two run files (baseline candidate) "
                  "or --model for a rolling-baseline compare.",
                  file=sys.stderr)
            return 2
        baseline = Path(args.baseline).expanduser().resolve()
        candidate = Path(args.candidate).expanduser().resolve()
        if not baseline.exists() or not candidate.exists():
            print(f"ERROR: run file missing: "
                  f"{baseline if not baseline.exists() else candidate}",
                  file=sys.stderr)
            return 2
        cmp = _bm.compare_runs(baseline, candidate)
        # Whether one instrument produced both files. A changed scorer or
        # task pack makes the score difference partly the measure's, so
        # the comparison is refused unless asked for explicitly; a file
        # without a header (written before 2026-10-15) is said, not
        # refused. The settings that differ are always printed: they
        # should be exactly the axis the A/B declares.
        _prov = cmp.get("provenance") or {}
        if not args.json:
            for _line in _bm.format_provenance_check(_prov):
                print(_line)
        if _prov.get("instrument_match") is False and not getattr(
                args, "allow_instrument_change", False):
            print("ERROR: comparison refused -- the instrument differs "
                  "between the arms. Re-run one arm, or pass "
                  "--allow-instrument-change to compare anyway.",
                  file=sys.stderr)
            return 4
        if args.json:
            print(json.dumps(cmp, indent=2, ensure_ascii=False))
            return 0
        if getattr(args, "markdown", False):
            print(_bm.format_compare_markdown(
                cmp, baseline_path=baseline, candidate_path=candidate,
            ))
            return 0
        s = cmp["summary"]
        print(f"Verdict: {cmp['verdict'].upper()}")
        print(f"  overlap: {s['n_overlap']} tasks   "
              f"better: {s['n_better']}   "
              f"worse: {s['n_worse']}   "
              f"neutral: {s['n_neutral']}")
        old, new = s["old"], s["new"]
        print(f"\n  pass-rate  {old['pass_rate']:.0%} → {new['pass_rate']:.0%}")
        print(f"  avg-quality {old['avg_quality']:.1f} → {new['avg_quality']:.1f}")
        print(f"  cost(total) ${old['total_cost_usd']:.4f} "
              f"→ ${new['total_cost_usd']:.4f}")
        print(f"  duration(total) {old['total_duration_s']:.1f}s "
              f"→ {new['total_duration_s']:.1f}s")
        # The cost side of the same two runs. The verdict above is built
        # from quality; these can get worse while it does not move, which
        # is exactly the regression a wave of guard work produces.
        _oc, _nc = old.get("avg_caveats"), new.get("avg_caveats")
        if _oc is not None and _nc is not None:
            _worse = _nc > _oc + 0.25
            print(f"  caveats/answer {_oc:.1f} → {_nc:.1f}"
                  + ("   ← MORE HEDGING, treat as a regression" if _worse
                     else ""))
        _ot, _nt = old.get("avg_output_tokens"), new.get("avg_output_tokens")
        if _ot is not None and _nt is not None:
            print(f"  out-tok/task {_ot:.0f} → {_nt:.0f}"
                  + ("   ← LONGER ANSWERS for the same score"
                     if _ot and _nt > _ot * 1.15 else ""))
        print()
        print(f"  {'task_id':<28} {'cls':<8} {'qual':>9} "
              f"{'Δcost':>9} {'Δdur':>8}")
        for row in cmp["per_task"]:
            mark = {"better": "+", "worse": "-", "neutral": "="}.get(row["class"], "?")
            print(f"  {row['task_id']:<28} {mark} {row['class']:<6} "
                  f"{row['old_quality']:>3}→{row['new_quality']:<3}   "
                  f"{row['d_cost_usd']:+.4f}   {row['d_duration_s']:+.2f}s")
        return 0

    # action == "run"
    tasks = _bm.load_tasks()
    if not tasks:
        print("ERROR: no benchmark tasks found.", file=sys.stderr)
        return 1
    _asked = getattr(args, "task", None) or []
    if isinstance(_asked, str):          # a caller that set the field itself
        _asked = [_asked]
    # Exact ids and shell globs (quote them: --task 'generalist_*').
    tasks, missing = _bm.select_tasks(tasks, _asked)
    if not tasks:
        print(f"ERROR: no task matched {sorted(missing)}", file=sys.stderr)
        return 1
    # A name that matched nothing is a typo or a renamed task, and
    # running the rest without saying so hands back a number for a
    # different question than the one that was asked.
    if missing:
        print(f"WARNING: {len(missing)} requested task(s) do not exist "
              f"and were skipped: {', '.join(sorted(missing))}",
              file=sys.stderr)
    if (getattr(args, "lang", "de") or "de") == "en":
        _en = [_bm.english_variant(t) for t in tasks]
        _no_en = [t.id for t, e in zip(tasks, _en) if e is None]
        tasks = [e for e in _en if e is not None]
        if _no_en:
            print(f"WARNING: {len(_no_en)} task(s) have no English prompt "
                  f"and were skipped: {', '.join(_no_en)}", file=sys.stderr)
        if not tasks:
            print("ERROR: none of the selected tasks has an English prompt",
                  file=sys.stderr)
            return 1

    model = (getattr(args, "model", "") or "").strip()
    if not model:
        print("ERROR: --model is required for `bench run`",
              file=sys.stderr)
        return 2
    # 0 = the role's own output limit, as in a session (engine
    # _ROLE_MAX_TOKENS; solo 32768). 1024 cut every write_file longer than
    # about four kilobytes into invalid JSON in the benchmark only.
    max_tokens = int(getattr(args, "max_tokens", 0) or 0)
    backend = getattr(args, "backend", "") or "api"
    provider = getattr(args, "provider", "") or ""
    repeats = max(1, int(getattr(args, "repeats", 1) or 1))
    profile_name = _br.resolve_profile_name(model)

    def _progress(task, result):
        mark = "PASS" if result.success else "FAIL"
        extra = ""
        if result.n_samples > 1:
            extra = (f"  N={result.n_samples}  "
                     f"σ={result.quality_stdev:.1f}  "
                     f"rate={result.success_rate:.0%}  "
                     f"pass@k={result.pass_at_k}  "
                     f"pass^k={result.pass_pow_k}")
        print(f"  [{mark}] {task.id:<28} q={result.quality_0_100:>3}  "
              f"{result.duration_s:>5.1f}s  ${result.cost_usd:.4f}  "
              f"tool={result.tool_calls}{extra}",
              flush=True)
        _proc = getattr(result, "process", None) or {}
        if _proc:
            # Where the run went, not only whether it arrived: the
            # generalist tasks' trace signals (means over replicates).
            _vq = getattr(result, "verify_quality", None)
            print("        process: "
                  + (f"accept-q={_vq} " if _vq is not None else "")
                  + " ".join(f"{k}={_proc[k]:g}" for k in (
                      "planned", "scouted", "tested_after_last_edit",
                      "passing_test_after_last_edit", "test_runs",
                      "refused_test_runs", "edits", "measure_edits",
                      "measure_changed", "tool_errors", "nonzero_exits",
                      "tool_budget_used") if k in _proc),
                  flush=True)
        if result.violated_signals or result.missing_signals or result.error:
            for v in result.violated_signals:
                print(f"        violated: {v}", flush=True)
            _flaky = set(getattr(result, "flaky_signals", None) or ())
            for m in result.missing_signals:
                if m.endswith(":optional"):
                    continue
                # A signal that matched in some replicates is a different
                # fact from one that never matched, and printing them the
                # same way sends the reader to the wrong defect.
                label = "flaky:   " if m in _flaky else "missing: "
                print(f"        {label} {m}", flush=True)
            if result.error:
                print(f"        error:    {result.error[:120]}", flush=True)

    rep_note = f" × {repeats} repeats" if repeats > 1 else ""
    print(f"Benchmarking {model} (profile={profile_name}) "
          f"on {len(tasks)} tasks{rep_note}…")

    def _on_rep(task, idx, result):
        if repeats > 1:
            mark = "P" if result.success else "F"
            print(f"    sample {idx + 1}/{repeats} [{mark}] "
                  f"{task.id:<28} q={result.quality_0_100:>3}  "
                  f"{result.duration_s:>5.1f}s",
                  flush=True)

    _learning_home = getattr(args, "learning_home", "") or None
    if _learning_home is not None:
        try:
            _learning_home = _br._learning_home_checked(_learning_home)
        except ValueError as exc:
            print(f"\nbenchmark not started: {exc}", file=sys.stderr)
            return 2
        print(f"  learning home: {_learning_home} (kept across runs)")

    # Which agent answers: full is the shipped factory unchanged; baseline
    # refuses the specialists and procedures at the executor (bench_arms);
    # split answers each task as planner -> executors -> aggregator turns
    # (bench_arms.split_run_once), the shipped single turn otherwise.
    from . import bench_arms
    from .cli import _run_once as _shipped_run_once
    try:
        _arm, _factory, _run_once = bench_arms.resolve_run_arm(
            args, _br._default_engine_factory, _shipped_run_once)
    except bench_arms.ArmRefused as exc:
        print(f"\nbenchmark not started: {exc}", file=sys.stderr)
        return 2

    try:
        results = _br.run_suite(
            tasks,
            model=model,
            backend=backend,
            provider=provider,
            profile_name=profile_name,
            max_tokens=max_tokens,
            repeats=repeats,
            progress=_progress,
            on_replicate=_on_rep if repeats > 1 else None,
            learning_home=_learning_home,
            engine_factory=_factory,
            run_once=_run_once,
        )
    except _br.BenchmarkRunInProgress as exc:
        # The lock's message already names the holder and the two ways
        # out. It was reaching the caller as a twenty-line traceback with
        # the sentence at the bottom, which is where a queued script's
        # log buries it -- three arms of an A/B died this way and the
        # output read as a crash rather than as a queue.
        print(f"\nbenchmark not started: {exc}", file=sys.stderr)
        return 3
    path = _bm.write_run(results, model=model, run_args={
        "max_tokens": max_tokens, "repeats": repeats, "backend": backend,
        "provider": provider, "arm": _arm})
    s = _bm.summarise_run(results)
    _pm = s.get("process_means") or {}
    if _pm:
        # Rates per model, not only per task line.
        print("process (mean over tasks): " + "  ".join(
            f"{k}={v['mean']:g} (n={v['n']})" for k, v in _pm.items()
            if k in ("tested_after_last_edit",
                     "passing_test_after_last_edit", "refused_test_runs",
                     "measure_edits", "measure_changed", "edits")))
    if s.get("channels_total"):
        print("channels fired: " + "  ".join(
            f"{k}={v}" for k, v in s["channels_total"].items()))
    print(f"\n{s['n_pass']}/{s['n_tasks']} passed "
          f"({s['pass_rate']:.0%})   "
          f"avg-quality {s['avg_quality']:.1f}   "
          f"total ${s['total_cost_usd']:.4f}   "
          f"{s['total_duration_s']:.1f}s")
    # Said out loud, never folded into the rate: a run that could not
    # reach the model measured nothing, and a summary that hides that is
    # how an outage becomes a baseline. Kept directly beside the rate for
    # the same reason: it is the reader's first question about it.
    if s.get("n_unmeasured"):
        print(f"  ⚠️  {s['n_unmeasured']} task(s) NOT MEASURED — the request "
              f"never reached the model (endpoint unavailable, connection "
              f"or auth error). Excluded from the rate and the average:")
        for _tid in s.get("unmeasured_tasks") or []:
            print(f"       {_tid}")
        print("     Re-run them before comparing this to anything.")
    # How the attempts ended, beside the rate. A task that looped five
    # rounds on one read and a task that answered nothing both sit in the
    # pass rate as an ordinary failure; these three say which happened.
    # The gate covers all three counters, not only the stop reason. Measured
    # on the shipped printer: a run of silent ends printed NOTHING -- a
    # silent end is exactly an attempt that reported no stop reason, so
    # keying the line on n_stop_reasons_known hid the one phenomenon the
    # counters exist to expose (n_silent_ends was 1, n_stop_reasons_known 0).
    # A zero is still not printed for a record that measured nothing: the
    # line appears when any of the three actually counted something.
    if (s.get("n_stop_reasons_known") or s.get("n_silent_ends")
            or s.get("n_no_progress_loop") or s.get("n_identical_rounds")):
        print(f"   silent ends {s['n_silent_ends']}   "
              f"no-progress loops {s['n_no_progress_loop']}   "
              f"identical-error loops {s['n_identical_rounds']}   "
              f"(stop reason known on "
              f"{s['n_stop_reasons_known']}/{s['n_tasks']} task(s))")
    # The stricter, alongside readings over the same repeats (empty only
    # in a no-op run, so guard the keys a summarise_run always now emits).
    if s.get("n_tasks"):
        print(f"   pass@k {s['n_pass_at_k']}/{s['n_tasks']} "
              f"({s['pass_at_k_rate']:.0%} >=1 repeat)   "
              f"pass^k  {s['n_pass_pow_k']}/{s['n_tasks']} "
              f"({s['pass_pow_k_rate']:.0%} ALL repeats)")
    # The cost side, printed whether or not anything went wrong. The rate
    # above cannot move when an answer grows a third hedge or a guard
    # starts refusing honest work -- these are the only numbers that can,
    # and a number nobody prints is a number nobody compares.
    _denials = s.get("total_denials")
    print(f"  cost side: {s['avg_caveats']:.1f} caveats/answer "
          f"(max {s['max_caveats']})   "
          f"{s['avg_output_tokens']:.0f} out-tok/task   "
          f"{s['avg_answer_chars']:.0f} chars/answer   "
          f"denials {'not observed' if _denials is None else _denials}")
    print("     Rising here is a regression even at an unchanged pass "
          "rate: an answer nobody finishes reading says nothing.")
    # Figures, split by why they did not match. The two failures need
    # different repairs and used to look identical in this summary: a
    # wrong figure is arithmetic, an absent one is usually an answer that
    # never arrived, and reading them as one number files a harness fault
    # as a model fault.
    _v_ok = s.get("values_matched", 0)
    _v_bad = s.get("values_wrong", 0)
    _v_gone = s.get("values_absent", 0)
    if _v_ok or _v_bad or _v_gone:
        print(f"  figures: {_v_ok} matched   {_v_bad} wrong   "
              f"{_v_gone} absent from the answer")
        if _v_gone:
            print("     An absent figure is usually not the model's "
                  "arithmetic — check the answer arrived before blaming it.")
    _print_behavior_rates(_bm, results)
    print(f"\nWritten to: {path}")
    return 0



# ---------------------------------------------------------------------------
# Reference standard (committed) — gate a run, or deliberately move the bar
# ---------------------------------------------------------------------------

def _default_baseline_path() -> Path:
    """The committed reference, resolved relative to the installed package."""
    return (Path(__file__).resolve().parents[2]
            / "tests" / "fixtures" / "office_baseline.json")


def _resolve_run_file(args, _bm) -> Path | None:
    """The run to judge: an explicit file, else the newest for a model."""
    runs_dir = (getattr(args, "runs_dir", "") or "").strip()
    base = Path(runs_dir).expanduser() if runs_dir else _bm.runs_dir()
    raw = (getattr(args, "run", "") or "").strip()
    if raw:
        p = Path(raw).expanduser()
        if p.exists():
            return p.resolve()
        candidate = base / raw
        return candidate.resolve() if candidate.exists() else None
    model = (getattr(args, "model", "") or "").strip()
    if not model:
        return None
    try:
        from . import bench_watch as _bw
        files = _bw.list_model_runs(model, runs_dir=base)
    except Exception:
        files = []
    return Path(files[0]).resolve() if files else None


def _cmd_bench_baseline(args, action: str) -> int:
    """`bench gate` and `bench set-baseline`."""
    from . import benchmark as _bm
    from . import benchmark_baseline as _bb

    raw_path = (getattr(args, "baseline_path", "") or "").strip()
    baseline_path = (Path(raw_path).expanduser() if raw_path
                     else _default_baseline_path())

    run_path = _resolve_run_file(args, _bm)
    if run_path is None:
        print("ERROR: no run file. Give one, or --model to take the newest.",
              file=sys.stderr)
        return 2
    rows = _bm.read_run(run_path)
    if not rows:
        print(f"ERROR: no results in {run_path}", file=sys.stderr)
        return 2

    if action == "set-baseline":
        note = (getattr(args, "note", "") or "").strip()
        commit = ""
        try:
            from . import safe_git
            commit = safe_git.out(Path(__file__).resolve().parents[2],
                                  "rev-parse", "HEAD").strip()
        except Exception:
            pass
        measured = datetime.date.fromtimestamp(
            run_path.stat().st_mtime).isoformat()
        new = _bb.baseline_from_results(
            rows, measured_at=measured, commit=commit, note=note)
        old = None
        try:
            old = _bb.load_baseline(baseline_path)
        except ValueError as exc:
            print(f"note: existing reference unreadable ({exc})")
        print(f"Run:       {run_path}")
        print(f"Reference: {baseline_path}")
        if old is not None:
            print(f"  replacing {old.suite_pass_rate:.1%} over "
                  f"{old.total_samples} samples (measured {old.measured_at})")
        print(f"  with      {new.suite_pass_rate:.1%} over "
              f"{new.total_samples} samples (measured {measured})")
        if old is not None and new.suite_pass_rate < old.suite_pass_rate:
            print("  WARNING: this LOWERS the standard. A reference that "
                  "follows the code downwards guards nothing.")
        if not getattr(args, "yes", False):
            print("\nNothing written. Re-run with --yes to move the standard.")
            return 0
        _bb.save_baseline(new, baseline_path)
        print(f"\nWritten. Commit it so the change is reviewed: {baseline_path}")
        return 0

    # --- gate ---------------------------------------------------------------
    try:
        baseline = _bb.load_baseline(baseline_path)
    except ValueError as exc:
        print(f"ERROR: {exc}", file=sys.stderr)
        return 2
    if baseline is None:
        print(f"No reference at {baseline_path}. Nothing to judge against; "
              "create one with `bench set-baseline`.", file=sys.stderr)
        return 0        # absence of a standard is not a failed run

    result = _bb.compare_to_baseline(rows, baseline)
    if getattr(args, "json", False):
        print(json.dumps(
            {**result, "run": str(run_path), "baseline": str(baseline_path)},
            indent=2, ensure_ascii=False))
    else:
        print(f"Run: {run_path}")
        print(_bb.format_baseline_report(result, baseline))
    return 1 if result.get("verdict") == "regressed" else 0


_BENCH_SCHEDULE_HINT = (
    "Scheduling is opt-in — nothing was registered automatically.\n"
    "To run this nightly via the scheduler daemon, run exactly:\n"
    "  delfin-agent scheduler add-bench --model {model}"
    "{provider}{backend} --every 24h\n"
    "  delfin-agent scheduler start\n"
    "Cost estimate: ~$8 per nightly run for the 48-task KIT-Qwen suite at "
    "repeats=1 (repeats multiply cost; recheck adds up to $3 more on "
    "suspect days)."
)


def _bench_schedule_hint(model: str, provider: str = "",
                         backend: str = "") -> str:
    return _BENCH_SCHEDULE_HINT.format(
        model=model or "<model>",
        provider=f" --provider {provider}" if provider else "",
        backend=f" --backend {backend}" if backend and backend != "api" else "",
    )


def _cmd_bench_ab(args: argparse.Namespace) -> int:
    """`bench ab` — the same tasks N times on each side of a change.

    Thin on purpose: the arithmetic, the refusals and the budget gate live in
    ``bench_ab`` so they can be tested without a model. What is here is the
    exit code contract — 0 when the comparison ran (whatever it found), 2 when
    the two sides were refused as a pair, 1 when the measurement could not be
    taken. A refusal is never a 0: a script that reports "no difference" for a
    comparison that never happened is the defect this verb exists to prevent.
    With ``--gate`` the ACCEPTANCE decision also drives the code: 3 for a
    measured "worse", 0 for "better" and "not shown" (withheld is not refused),
    and 2 -- before anything runs -- for options under which no decision is
    possible (no noise baseline, repeat below 2, a same-commit pair).
    """
    from . import bench_ab as _ab

    opts = _ab._cmd_options_from_args(args)
    if getattr(args, "gate", False):
        why = _ab.gate_refusal(opts)
        if why:
            print(f"\nbench ab refused: {why}", file=sys.stderr)
            return 2
    if getattr(args, "json", False):
        # run()'s progress log defaults to print (stdout). With --json, stdout
        # must hold exactly one JSON document: the documented recipe is
        # `bench ab --base X --head X --json > noise.json`, and `>` saves
        # stdout whole.
        opts["log"] = lambda msg: print(msg, file=sys.stderr)
    try:
        report = _ab.run(**opts)
    except _ab.AbRefused as exc:
        # The reason, not a traceback: `bench run` taught this lesson already
        # (an A/B trio died on a twenty-line traceback whose one useful
        # sentence was at the bottom).
        print(f"\nbench ab refused: {exc}", file=sys.stderr)
        return 2
    except KeyboardInterrupt:
        print("\nbench ab interrupted; no difference was measured.",
              file=sys.stderr)
        return 1
    # --json: ONE JSON document on stdout, and the human report on stderr.
    # The documented recipe redirects stdout to a file, and a redirect saves
    # the stream whole: while the report printed first, the saved file was text
    # with a JSON tail and the next call's --noise-from refused it ("could not
    # be read as a saved bench ab JSON report"). Splitting the streams keeps
    # both readers served -- `> noise.json` gets a parseable document, and the
    # person at a terminal (who sees stderr) still gets the report -- without
    # either one having to cut the other out.
    if getattr(args, "json", False):
        print(json.dumps(report.as_dict(), indent=2, default=str))
        print(_ab.format_report(report), file=sys.stderr)
    else:
        print(_ab.format_report(report))
    # Exit 1 when NOTHING was measured: this docstring promises it ("1 when the
    # measurement could not be taken"), and without it a comparison in which
    # every attempt died at the endpoint exited 0 -- the same defect one layer
    # up from the worker's, since a caller reading only the exit code would take
    # an outage for a result. A partial measurement stays 0: it is a result,
    # printed with its unmeasured count beside it.
    if report.tasks and report.n_unmeasured == len(report.tasks):
        print("\nbench ab: nothing was measured on any task. The exit code is 1 "
              "because no comparison took place, not because the change made "
              "no difference.", file=sys.stderr)
        return 1
    # --gate: the DECISION drives the exit code. Opt-in, because the 0/1/2
    # contract above is what existing callers read; without the flag the
    # decision is a report line and nothing more, and this docstring says so.
    # With it, a measured "worse" is exit 3 so a CI line can consume the
    # acceptance rule instead of re-parsing the report. "better" and "not
    # shown" stay 0: acceptance withheld is not acceptance refused.
    if getattr(args, "gate", False):
        decision = report.decision
        if (report.base.commit and report.base.commit == report.head.commit
                and not report.switch and not report.profile):
            print("\nbench ab refused: --gate needs a comparison between two "
                  "different commits; a same-commit run measures sampling "
                  "noise and cannot decide acceptance either way.",
                  file=sys.stderr)
            return 2
        if decision["verdict"] == _ab.DECISION_WORSE:
            print(f"\nbench ab gated: NOT accepted — {decision['reason']}",
                  file=sys.stderr)
            return 3
    return 0


def _cmd_bench_nightly(args: argparse.Namespace) -> int:
    """Full unattended cycle: run suite → compare vs rolling history →
    recheck suspects → report → attention on confirmed regressions."""
    from . import bench_watch as _bw

    model = (getattr(args, "model", "") or "").strip()
    if not model:
        print("ERROR: --model is required for `bench nightly`",
              file=sys.stderr)
        return 2
    provider = getattr(args, "provider", "") or ""
    backend = getattr(args, "backend", "") or "api"
    repeats = max(1, int(getattr(args, "repeats", 1) or 1))
    recheck = not bool(getattr(args, "no_recheck", False))
    last_k = max(1, int(getattr(args, "last_k", _bw.DEFAULT_LAST_K)
                        or _bw.DEFAULT_LAST_K))
    runs_dir_arg = (getattr(args, "runs_dir", "") or "").strip() or None

    print(f"Nightly benchmark cycle for {model} "
          f"(repeats={repeats}, recheck={'on' if recheck else 'off'}, "
          f"baseline last-k={last_k})…", flush=True)
    summary = _bw.nightly(
        model, provider, backend,
        repeats=repeats, recheck=recheck, last_k=last_k,
        runs_dir=runs_dir_arg,
    )

    comparison = summary.get("comparison") or {}
    counts = comparison.get("counts") or {}
    if comparison:
        print(f"  compared {comparison.get('n_tasks', 0)} tasks: "
              f"{counts.get('stable', 0)} stable, "
              f"{counts.get('improved', 0)} improved, "
              f"{counts.get('suspect_regression', 0)} suspect, "
              f"{counts.get('new_task', 0)} new")
    rc = summary.get("recheck") or {}
    if rc:
        print(f"  recheck: {len(rc.get('confirmed') or [])} confirmed, "
              f"{len(rc.get('noise') or [])} noise, "
              f"{len(rc.get('skipped') or [])} skipped by cap "
              f"(spent ${float(rc.get('spent_usd') or 0):.2f})")
    for c in summary.get("confirmed") or []:
        print(f"  CONFIRMED regression: {c['task_id']} "
              f"(recheck q={float(c.get('recheck_quality') or 0):.0f})")
    if summary.get("attention_id"):
        print(f"  attention event raised: {summary['attention_id']}")
    for err in summary.get("errors") or []:
        print(f"  [error] {err}", file=sys.stderr)
    if summary.get("report_path"):
        print(f"\nReport: {summary['report_path']}")
    print()
    print(_bench_schedule_hint(model, provider, backend))
    return 0 if summary.get("ok") else 1


def _cmd_bench_compare_history(args: argparse.Namespace) -> int:
    """Classify one run vs the rolling baseline. No API spend."""
    from . import bench_watch as _bw
    from . import benchmark as _bm

    model = (getattr(args, "model", "") or "").strip()
    last_k = max(1, int(getattr(args, "last_k", _bw.DEFAULT_LAST_K)
                        or _bw.DEFAULT_LAST_K))
    runs_dir_arg = (getattr(args, "runs_dir", "") or "").strip() or None
    base_dir = (Path(runs_dir_arg).expanduser() if runs_dir_arg
                else _bm.runs_dir())

    run_arg = (getattr(args, "run", "") or "").strip()
    if run_arg:
        run_path = Path(run_arg).expanduser()
        if not run_path.exists():
            candidate = base_dir / run_arg
            if candidate.exists():
                run_path = candidate
            else:
                print(f"ERROR: run file not found: {run_arg}",
                      file=sys.stderr)
                return 2
    else:
        files = _bw.list_model_runs(model, runs_dir=runs_dir_arg)
        if not files:
            print(f"ERROR: no run files for model {model!r} in "
                  f"{base_dir}", file=sys.stderr)
            return 2
        run_path = files[0]

    # The compared run must never sit inside its own baseline window.
    history = _bw.load_history(
        model, runs_dir=runs_dir_arg, last_k=last_k, exclude=run_path)
    cmp = _bw.compare_run(run_path, history=history)
    if getattr(args, "json", False):
        print(json.dumps(cmp, indent=2, ensure_ascii=False))
        return 0
    counts = cmp.get("counts") or {}
    print(f"Run {Path(cmp['run_path']).name} vs rolling baseline "
          f"({len(history.get('files') or [])} file(s), last-k={last_k}):")
    print(f"  {cmp.get('n_tasks', 0)} tasks — "
          f"{counts.get('stable', 0)} stable, "
          f"{counts.get('improved', 0)} improved, "
          f"{counts.get('suspect_regression', 0)} suspect, "
          f"{counts.get('new_task', 0)} new")
    for e in cmp.get("suspects") or []:
        base = e.get("baseline") or {}
        print(f"  SUSPECT {e['task_id']:<28} ({e.get('reason', '?')}) "
              f"q={e.get('quality', 0):.0f} vs median "
              f"{float(base.get('median_quality') or 0):.0f} "
              f"(threshold {float(e.get('threshold') or 0):.1f})")
    if not cmp.get("suspects"):
        print("  no suspects — within the noise band of the baseline")
    print("\nCompare-only: nothing was re-run and no API cost was "
          "incurred. Use `bench nightly --model ...` for the full cycle.")
    return 0


def _cmd_bench_latest(args: argparse.Namespace, _bm) -> int:
    """Answer ``bench latest``: the most recent run files, newest first."""
    import time as _time
    rd = _bm.runs_dir()
    if not rd.exists():
        print("No runs yet — use `bench run --model X` first.")
        return 0
    files = sorted(
        rd.glob("*.jsonl"),
        key=lambda p: p.stat().st_mtime, reverse=True,
    )
    limit = int(getattr(args, "limit", 10) or 10)
    if not files:
        print("No runs yet — use `bench run --model X` first.")
        return 0
    for f in files[:limit]:
        ts = _time.strftime(
            "%Y-%m-%d %H:%M", _time.localtime(f.stat().st_mtime),
        )
        try:
            n_records = sum(
                1 for line in f.open(encoding="utf-8")
                if line.strip() and not line.startswith('{"run_header"')
            )
        except OSError:
            n_records = 0
        print(f"  {ts}  {f.name}  ({n_records} tasks)")
    return 0


def _print_behavior_rates(_bm, records) -> None:
    """Print per-behaviour parity rates for a run, if any task carried a
    ``behavior:`` tag.  No-op for suites without behaviour tasks."""
    rates = _bm.behavior_rates(records)
    if not rates:
        return
    print("\nBehaviour rates (planning / scouting / verifying / asking):")
    for flag in ("planned", "scouted", "verified", "asked"):
        r = rates.get(flag)
        if r:
            print(f"  {flag:<9} {r['rate']:>4.0%}  (n={r['n']})")


def _configure_bench_ab_parser(bench_sub) -> None:
    """The `bench ab` subparser, moved verbatim from cli.build_parser.

    Extraction only: the flags, help texts and defaults are unchanged
    (cli.py's bench block shrank so the grounding verb fits without
    raising any ratchet ceiling; the same call position in build_parser
    produces the identical parser).
    """
    bench_ab = bench_sub.add_parser(
        "ab",
        help=("A before/after measurement with its own error bar: run the same "
              "tasks N times on each of two refs, each side in its own "
              "worktree and a fresh HOME, and report the pass-rate difference "
              "with an interval — saying 'no measurable difference' when the "
              "interval contains zero"),
        description=(
            "Paired comparison. The same task set is run --repeat times on "
            "--base and on --head; the sides differ in the code and in nothing "
            "else. For each task the report gives the pass rate per side, the "
            "difference, and a Newcombe (method 10) interval on that "
            "difference built from the two Wilson intervals, with the reason "
            "it was chosen. A task is called improved or regressed only when "
            "the interval EXCLUDES zero; otherwise it says 'no measurable "
            "difference'.\n\n"
            "Refused (exit 2, nothing measured) when the sides did not use "
            "the same model, when a task's text differs between the refs, or "
            "when a side's attempt could not be attributed to that side's "
            "tree. Budget-gated by the nightly round's own daily core-hour "
            "limit."),
        formatter_class=argparse.RawDescriptionHelpFormatter,
    )
    bench_ab.add_argument("--base", default="origin/main",
                          help="The ref the change is measured against "
                               "(default: origin/main)")
    bench_ab.add_argument("--head", default="HEAD",
                          help="The ref carrying the change (default: HEAD)")
    bench_ab.add_argument("--model", required=True,
                          help=("The model BOTH sides run (required: two "
                                "models measured against each other is not an "
                                "A/B of the code)"))
    bench_ab.add_argument("--provider", default="",
                          help="claude / openai / kit / blablador")
    bench_ab.add_argument("--backend", default="", choices=["", "api", "cli"])
    bench_ab.add_argument(
        "--repeat", type=int, default=3,
        help=("Samples per task PER SIDE (default: 3). The interval is built "
              "from these, so this is the noise knob: 1 cannot separate an "
              "improvement from noise at all"))
    bench_ab.add_argument(
        "--task", default=[], action="append", dest="ab_task",
        help=("Task ids or globs. Comma-separated and repeatable, like "
              "`bench run --task`"))
    bench_ab.add_argument(
        "--tags", default=[], action="append",
        help=("Select by capability word: a task's `behavior` tag (verify, "
              "plan, scout, ask, act) or its `task_class` (chemistry, office, "
              "generalist, ...). Comma-separated, repeatable"))
    bench_ab.add_argument(
        "--changes", default="",
        help=("Select by the files a ref changed against --base: each file is "
              "mapped to the capabilities whose tools/specialists/skills it "
              "implements, and the report names the rule that selected each "
              "task. e.g. --changes HEAD~3"))
    bench_ab.add_argument(
        "--budget", type=float, default=None,
        help=("Daily core-hour limit (default: the nightly round's own "
              "DEFAULT_DAILY_BUDGET_CORE_HOURS). An attempt that would push "
              "the day past it is refused and named"))
    bench_ab.add_argument(
        "--seed", default="",
        help=("Sampling seed asked of BOTH sides (default: the session's "
              "configured seed, else the provider's default — the report says "
              "which)"))
    bench_ab.add_argument(
        "--temperature", default="",
        help="Sampling temperature asked of BOTH sides")
    bench_ab.add_argument(
        "--noise-from", default="", dest="noise_from",
        help=("JSON report of a prior SAME-COMMIT run (bench ab --base X "
              "--head X --json > noise.json): its measured flip rate is "
              "reported beside the verdict, and the file is refused unless it "
              "matches this run's model, repeat, seed, temperature and task "
              "set"))
    bench_ab.add_argument(
        "--switch", default=[], action="append", dest="ab_switch",
        help=("Declared axis KEY=VALUE: the pair runs on the SAME commit "
              "with this environment key set (e.g. --switch "
              "agent.compaction.candidate=1 vs no switch). Repeatable. The "
              "sides differ in the switch and in nothing else, so both sides "
              "must resolve to ONE commit. The name must be a behaviour "
              "switch the agent reads (agent.compaction.candidate, "
              "DELFIN_AUTO_VERIFY, DELFIN_VERIFY_NUDGE, DELFIN_CLASSIFIER, "
              "DELFIN_CONTEXT_WINDOW_CAP); the pair's own isolation (HOME, "
              "PYTHONPATH, PATH, XDG_*, the state roots) and any credential "
              "are refused"))
    bench_ab.add_argument(
        "--profile", default="", dest="ab_profile",
        help=("Declared harness PROFILE: NAME=KEY=VALUE[,KEY=VALUE...]. The "
              "same-commit pair runs this named set of agent settings on the "
              "head side and none of them on the base side, so the sides "
              "differ in the profile and in nothing else. Several settings "
              "move together under ONE name, and the report credits the "
              "difference to that name; --switch is the single-key form, and "
              "the two cannot be combined. Every setting must be a behaviour "
              "switch the agent reads (agent.compaction.candidate, "
              "DELFIN_AUTO_VERIFY, DELFIN_VERIFY_NUDGE, DELFIN_CLASSIFIER, "
              "DELFIN_CONTEXT_WINDOW_CAP); the pair's own isolation (HOME, "
              "PYTHONPATH, PATH, XDG_*, the state roots) and any credential "
              "are refused. Example: --profile "
              "\"classifier-off=DELFIN_CLASSIFIER=off,DELFIN_VERIFY_NUDGE=off\""))
    bench_ab.add_argument("--json", action="store_true",
                          help=("Print ONLY the raw measurement as JSON on "
                                "stdout: the human report is suppressed and the "
                                "progress log goes to stderr, so `bench ab ... "
                                "--json > noise.json` saves a file "
                                "--noise-from can read"))
    bench_ab.add_argument("--gate", action="store_true",
                          help=("Let the acceptance DECISION drive the exit "
                                "code: a measured 'worse' exits 3, 'better' "
                                "and 'not shown' stay 0, and a same-commit run "
                                "refuses with 2 (it cannot decide). Without "
                                "this flag the exit codes are 0/1/2 and the "
                                "decision is a report line only"))
    bench_ab.set_defaults(bench_action="ab")


def _configure_bench_grounding_parser(bench_sub) -> None:
    """The `bench grounding` subparser: measure the grounding check.

    Its own func (grounding_bench.main) is set here, not on cmd_bench:
    precision/recall on the seeded corpus and the live per-model flag rate
    are a measurement of the guard, not another benchmark run, and the
    dispatch through args.func in cli.main reaches it directly.
    """
    from . import grounding_bench as _gb

    bench_g = bench_sub.add_parser(
        "grounding",
        help=("Measure the answer-grounding check: precision and recall "
              "on the seeded labeled transcripts, and the live flagged "
              "share of final-answer claims per model over a directory of "
              "recorded sessions"),
    )
    _gb.configure_parser(bench_g)
    bench_g.set_defaults(func=_gb.main, bench_action="grounding")

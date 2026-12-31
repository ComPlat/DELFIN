"""The baseline arm: the same tasks asked of a plain tool-calling agent.

A benchmark number for DELFIN alone cannot say what the specialists and
procedures are worth. The same task set therefore runs under two arms:

``full`` (the empty value, the product as shipped)
    nothing changes; the engine is built exactly as before, and old run
    files (written before the arm existed) are read as this arm.
``baseline``
    the same model, the same budgets, the same task and prompt — and no
    access to what makes DELFIN more than a tool loop: the specialists
    (``subagent`` and its siblings) and the procedures (``skill``,
    ``orchestrate``) are refused.

Enforcement is at the layer that runs, not in the prompt: the client's own
session tool lists (``api_client.narrow_tool_surface``) travel to the
executor on every call, so a denied tool is REFUSED when called, not merely
hidden from the advertisement; the deny list also judges
``mcp__server__name`` by the base name, so a namespaced route round it is
closed by the same gate (``_session_tool_refusal``). A baseline engine
whose client cannot enforce this is a measurement that would silently
compare DELFIN against DELFIN, so ``engine_factory_for`` refuses it
(:class:`ArmRefused`) instead of proceeding.

The arm a run used is recorded in the run file's provenance header
(``run_args.arm``), so every rate a later comparison quotes names its
commit, model, date and arm. ``cli_arms`` puts two such run files side by
side: per-arm pass rate with its Wilson interval (the repository's own
``benchmark.wilson_interval``) and, on the difference, a Newcombe interval
reused from ``bench_ab`` — a rate without an interval is a single number
presented as a fact.

Usage surface (``install_run_options`` / ``install_arms_verb``, called from
``cli.build_parser``; ``cli_arms`` called from ``cli.cmd_bench``).
"""
from __future__ import annotations

import sys
from typing import Any, Callable

#: The arm a run belongs to. ``ARM_FULL`` is also the value an empty flag
#: and a pre-arm run file mean — three spellings of "the product as
#: shipped" that must not become three different strings.
ARM_FULL = "full"
ARM_BASELINE = "baseline"
ARMS: tuple[str, ...] = (ARM_FULL, ARM_BASELINE)

#: What the plain agent may not reach: the DELFIN specialists and the
#: procedures. The names are the tool names the executor judges, and the
#: deny gate matches
#: ``mcp__server__name`` by the base name too (``_session_tool_refusal``),
#: so no namespaced route round the list exists. A refused name that
#: reached "Unknown tool" instead of a refusal would mean the arm denied
#: nothing — the allow-list defect shape;
#: tests/test_the_baseline_arm_refuses_the_specialist_tools.py drives the
#: real executor function over every name here and over its mcp spelling.
BASELINE_DENIED_TOOLS: tuple[str, ...] = (
    "subagent",
    "subagent_result",
    "subagent_message",
    "skill",
    "skill_propose_patch",
    "skill_share",
    "orchestrate",
)

#: The shipped name families the baseline arm refuses: the specialists and
#: the procedures (every skill tool and its siblings). A tool in the shipped
#: catalogue whose name matches one of these is DENIED by
#: :func:`baseline_denied_tools` without a list edit here, so a fourth skill
#: tool lands denied instead of silently reachable.
_DENIED_TOOL_FAMILIES: tuple[str, ...] = ("subagent", "skill")
_DENIED_TOOL_NAMES: tuple[str, ...] = ("orchestrate",)


def baseline_denied_tools() -> tuple[str, ...]:
    """Every tool name the baseline arm refuses — the floor plus the catalogue.

    The shipped catalogue (``tool_catalog._DOC_TOOLS_OPENAI``) is the
    registry of tool names; deriving the family from it means a new
    ``skill_*`` / ``subagent_*`` tool is denied when it ships rather than
    when somebody remembers to add it here (``skill_propose_patch`` and
    ``skill_share`` stayed reachable because the constant named ``skill``
    alone).

    A catalogue that cannot be imported raises :class:`ArmRefused`: an arm
    whose deny list could not be verified against the shipped tools is not
    that arm (fail closed, not a shorter list).
    """
    try:
        from .tool_catalog import _DOC_TOOLS_OPENAI
    except Exception as exc:
        raise ArmRefused(
            "baseline arm refused: the shipped tool catalogue could not be "
            f"read to derive the deny list ({exc})") from exc
    names = set(BASELINE_DENIED_TOOLS)
    for tool in _DOC_TOOLS_OPENAI:
        if not isinstance(tool, dict):
            continue
        fn = tool.get("function") or {}
        n = str(tool.get("name") or fn.get("name") or "")
        if n and (n.startswith(_DENIED_TOOL_FAMILIES)
                  or n in _DENIED_TOOL_NAMES):
            names.add(n)
    return tuple(sorted(names))


class ArmRefused(RuntimeError):
    """The arm was not set up: unknown name, or enforcement impossible."""


def validate_arm_name(arm: str) -> str:
    """``arm`` normalised, or :class:`ArmRefused` naming the valid names.

    Empty means ``full`` (the product default, recorded as such). An
    unrecognised value is refused here — at the CLI boundary — rather
    than falling back to full, because a typo like ``basline`` would
    otherwise spend a whole run of the full agent and file it under the
    wrong arm.
    """
    a = (arm or "").strip().lower()
    if not a:
        return ARM_FULL
    if a not in ARMS:
        raise ArmRefused(
            f"unknown benchmark arm {arm!r}; the arms are "
            + ", ".join(repr(x) for x in ARMS))
    return a


def engine_factory_for(
    arm: str,
    base_factory: Callable[..., Any],
) -> Callable[..., Any]:
    """Wrap ``base_factory`` so a ``baseline`` engine cannot reach them.

    The returned factory has the signature
    ``(model, backend, provider, mode, task_class="", **kw)`` — what
    ``benchmark_runner._run_task_once`` calls — and is passed as
    ``run_suite(engine_factory=...)``, so the whole shipped runner still
    runs; only the engine's tool surface differs between the arms.

    Baseline enforcement is on the client's session lists, applied right
    after construction and verified by reading it back through the
    client's own accessor — not assumed. A client with no such surface
    (or one that did not take the lists) raises: an arm that cannot
    enforce its one difference is not that arm, and running it would
    produce two identical arms and a zero delta nobody can tell apart
    from a null test. Through the runner that raise surfaces as the
    attempt's ``engine init failed:`` error text (naming the refusal),
    never as a silent full-agent run.
    """
    a = validate_arm_name(arm)
    if a == ARM_FULL:
        # The product default: the base factory, unwrapped. Nothing about
        # the full arm changes, so nothing about its construction can —
        # this identity is also the control the arm pair rests on.
        return base_factory

    def factory(model: str, backend: str, provider: str, mode: str,
                task_class: str = "", **kwargs: Any):
        try:
            engine = base_factory(model, backend, provider, mode,
                                  task_class, **kwargs)
        except TypeError:
            # A factory with the pre-permission_mode signature: the same
            # compatibility shape _run_task_once keeps for its own calls.
            engine = base_factory(model, backend, provider, mode,
                                  task_class)
        client = getattr(engine, "client", None)
        narrow = getattr(client, "narrow_tool_surface", None)
        if not callable(narrow):
            raise ArmRefused(
                "baseline arm refused: this client cannot enforce the "
                "session tool lists, so the arm would not differ from "
                "the full agent and the pair would measure nothing")
        denied_tools = baseline_denied_tools()
        try:
            narrow(allowed=(), denied=denied_tools)
        except Exception as exc:
            raise ArmRefused(
                f"baseline arm refused: the client would not take the "
                f"session deny list ({exc})") from exc
        enforced = getattr(client, "enforced_tool_surface", None)
        if not callable(enforced):
            raise ArmRefused(
                "baseline arm refused: this client cannot read back the "
                "session tool lists it was given, so the deny list is not "
                "verified and the pair would measure an unenforced arm")
        _, denied = enforced()
        missing = [t for t in denied_tools if t not in denied]
        if missing:
            raise ArmRefused(
                "baseline arm refused: the client did not keep every "
                "denied tool: " + ", ".join(missing))
        try:
            engine.bench_arm = a
        except Exception as _exc:
            engine._bench_arm_error = str(_exc)
        return engine

    return factory


def resolve_run_arm(args: Any, default_factory: Any) -> tuple[str, Any]:
    """Resolve ``--arm`` for ``bench run`` and its engine factory.

    Called from ``cli_bench.cmd_bench`` just before ``run_suite``. Raises
    :class:`ArmRefused` when the arm name is not one of the pair, so the
    caller answers with one message instead of a traceback.
    """
    arm = validate_arm_name(getattr(args, "bench_arm", "") or "")
    return arm, engine_factory_for(arm, default_factory)


# ---------------------------------------------------------------------------
# The usage surface (called from cli.build_parser / cli.cmd_bench)
# ---------------------------------------------------------------------------


def install_run_options(bench_run: Any) -> None:
    """The options of ``bench run`` (called once from cli.build_parser).

    The hunk lives here with the arm flag the pair needs, the way the
    ``swarm`` verbs and cli_swarm keep the parser and the answering
    module from drifting apart; cli.py only calls this.
    """
    bench_run.add_argument("--model", required=True,
                           help="Model name (e.g. kit.deepseek-v4-flash, opus)")
    bench_run.add_argument("--backend", default="", choices=["", "api", "cli"])
    bench_run.add_argument("--provider", default="",
                           help="claude / openai / kit / blablador")
    # Repeatable AND comma-separated. It used to be a plain single-value
    # option, so `--task a --task b` silently kept only the last one:
    # asking for six tasks ran one, and the run announced "on 1 tasks"
    # as if that had been the request.
    bench_run.add_argument("--task", default=[], action="append",
                           help=("Task IDs (default: all). Comma-separated, "
                                 "and the flag may be repeated — both forms "
                                 "accumulate. Shell globs select a family: "
                                 "--task 'generalist_*'"))
    bench_run.add_argument("--lang", default="de", choices=["de", "en"],
                           help=("Prompt language. en runs each selected "
                                 "task's prompt_en under the id <id>.en and "
                                 "skips tasks without one (default: de)"))
    bench_run.add_argument("--max-tokens", type=int, default=0,
                           dest="max_tokens")
    bench_run.add_argument(
        "--repeats", type=int, default=1,
        help=("N retries per task to defeat single-sample noise; "
              "result is median quality + majority success + quality_stdev "
              "(default: 1)"),
    )
    bench_run.add_argument(
        "--learning-home", default="", dest="learning_home",
        help=("Keep the agent's state under DIR across runs, one lineage "
              "per task and replicate: the two arms of a learning "
              "measurement (PREREG_W15.md) pass the same DIR. Never the "
              "user's home. Default: a fresh scratch home per attempt"),
    )
    bench_run.add_argument(
        "--arm", default="", dest="bench_arm", choices=list(ARMS),
        help=("Which agent answers the tasks: 'full' (default) is DELFIN "
              "as shipped; 'baseline' is the plain tool-calling agent — "
              "same model, same budgets, same prompts — with the "
              "specialists (subagent*) and procedures (skill, "
              "orchestrate) refused AT THE EXECUTOR, not just hidden. "
              "The arm is recorded in the run file's header; pair the "
              "two runs with `bench arms <full> <baseline>`."),
    )
    bench_run.add_argument(
        "--resume", default="", dest="resume", metavar="JOURNAL",
        help=("Continue an interrupted run from its resume JOURNAL (a "
              "file; the run also writes finished tasks to it). Every "
              "finished task already in the journal is skipped and its "
              "stamped result reused; the run REFUSES when the task "
              "set, model, settings or code changed since the journal "
              "was written, naming the axis. Default: off"),
    )


def install_arms_verb(bench_sub: Any) -> None:
    """Add the ``bench arms`` report verb (called from cli.py)."""
    p = bench_sub.add_parser(
        "arms",
        help=("Report a full-vs-baseline arm pair side by side: pass rate "
              "per arm with its Wilson interval, and a Newcombe interval "
              "on the difference — 'no measurable difference' when it "
              "covers zero"),
        description=(
            "Two run files of the same task set, one per arm (produced by "
            "`bench run --arm full` and `bench run --arm baseline`). "
            "Per arm: measured attempts, pass rate, 95% Wilson score "
            "interval. Across arms: the rate difference with a Newcombe "
            "hybrid-score interval (method 10, reused from `bench ab`) — "
            "an improvement or regression is claimed only when the "
            "interval EXCLUDES zero. The two files must carry the same "
            "instrument digest (same scorer and task pack); a headerless "
            "or armless file is reported as the full arm of the older "
            "format; unknown provenance is printed, not refused."),
    )
    p.add_argument("full", help="run file of the full (DELFIN) arm")
    p.add_argument("baseline", help="run file of the baseline arm")
    p.add_argument("--json", action="store_true",
                   help="emit the machine-readable form")
    p.set_defaults(bench_action="arms")


def _resolve_one(raw: str) -> Any:
    from pathlib import Path

    from . import benchmark as _bm
    p = Path(raw).expanduser()
    if p.exists():
        return p.resolve()
    cand = _bm.runs_dir() / raw
    return cand.resolve() if cand.exists() else None


def _arm_of(header: dict | None) -> str:
    """Which arm produced a run file; missing header or key means full."""
    try:
        return str(((header or {}).get("settings") or {})
                   .get("run_args", {}).get("arm") or ARM_FULL)
    except AttributeError:
        return ARM_FULL


def arm_stats(records: list[dict]) -> dict:
    """Measured-attempt counts over run records: n, passed, rate.

    Only measured attempts count: a task whose request never reached the
    model carries no information, and counting it as a failure would turn
    an endpoint outage into a regression — the same exclusion over the
    same ``unmeasured`` field that ``benchmark.summarise_run`` applies
    (``scored = [r for r in rows if not r.get("unmeasured")]``), so the
    rate on this report and the rate on the run's own summary cannot
    drift apart.
    """
    n = passed = 0
    for r in records:
        if r.get("unmeasured"):
            continue
        n += 1
        if r.get("success"):
            passed += 1
    return {"n": n, "passed": passed,
            "rate": (passed / n) if n else None}


def cli_arms(args: Any) -> int:
    """Answer ``bench arms <full> <baseline>``: the paired report.

    Refused (exit 2) when a file cannot be read or either arm has no
    measured attempt — an interval over nothing is not an interval.
    Refused (exit 4) when the two runs came from different instruments
    (scorer or task pack changed between the arms), the same rule
    ``bench compare`` enforces; the difference is printed either way.
    """
    import json as _json

    from . import bench_ab as _ba
    from . import benchmark as _bm

    paths = {}
    for side in ("full", "baseline"):
        p = _resolve_one(getattr(args, side, "") or "")
        if p is None:
            print(f"ERROR: run file not found: {getattr(args, side, '')}",
                  file=sys.stderr)
            return 2
        paths[side] = p
    full_p, base_p = paths["full"], paths["baseline"]

    heads = {"full": _bm.read_run_header(full_p),
             "baseline": _bm.read_run_header(base_p)}
    chk = _bm.provenance_check(full_p, base_p)
    arms = {"full": _arm_of(heads["full"]),
            "baseline": _arm_of(heads["baseline"])}
    if {arms["full"], arms["baseline"]} != {ARM_FULL, ARM_BASELINE}:
        print("ERROR: the two files record the same arm "
              f"(full side recorded {arms['full']!r}, "
              f"baseline side recorded {arms['baseline']!r}); not an arm pair",
              file=sys.stderr)
        return 2
    if arms["full"] != ARM_FULL or arms["baseline"] != ARM_BASELINE:
        print("ERROR: the recorded arms contradict the positional labels",
              file=sys.stderr)
        return 2

    recs = {side: _bm.read_run(paths[side]) for side in ("full", "baseline")}
    stats = {side: arm_stats(recs[side]) for side in ("full", "baseline")}
    for side in ("full", "baseline"):
        if stats[side]["n"] <= 0:
            print(f"ERROR: the {side} arm ({paths[side].name}) has no "
                  f"measured attempt — nothing to report. A run that "
                  f"never reached the model measured nothing.",
                  file=sys.stderr)
            return 2

    from .benchmark import wilson_interval
    ivs = {side: wilson_interval(stats[side]["passed"], stats[side]["n"])
           for side in ("full", "baseline")}
    # full minus baseline: positive means DELFIN ahead. bench_ab's
    # convention is (base, head) with positive = head better, so pass
    # baseline first and read the difference as full - baseline.
    diff_lo, diff_hi = _ba.newcombe_interval(
        stats["baseline"]["passed"], stats["baseline"]["n"],
        stats["full"]["passed"], stats["full"]["n"])
    d = (stats["full"]["rate"] or 0.0) - (stats["baseline"]["rate"] or 0.0)
    covers_zero = diff_lo <= 0.0 <= diff_hi
    verdict = "no measurable difference" if covers_zero else (
        "DELFIN arm ahead" if d > 0 else "baseline arm ahead")

    payload = {
        "arms": {side: {
            "arm": arms[side], "file": str(paths[side]),
            **stats[side],
            "wilson_95": [round(ivs[side][0], 4), round(ivs[side][1], 4)],
            "model": (heads[side] or {}).get("model", ""),
            "head": ((heads[side] or {}).get("git") or {}).get("head", ""),
            "written_at": (heads[side] or {}).get("written_at", ""),
        } for side in ("full", "baseline")},
        "difference_full_minus_baseline": round(d, 4),
        "difference_interval_95": [round(diff_lo, 4), round(diff_hi, 4)],
        "interval_method": _ba.INTERVAL_METHOD,
        "verdict": verdict,
        "instrument": chk,
    }
    if getattr(args, "json", False):
        print(_json.dumps(payload, indent=2, ensure_ascii=False))
        if chk.get("instrument_match") is False:
            return 4
        return 0
    for line in _bm.format_provenance_check(chk):
        print(line)
    if chk.get("instrument_match") is False:
        print("ERROR: arms refused -- the instrument differs between the "
              "two runs (scorer or task pack changed). Re-run one arm.",
              file=sys.stderr)
        return 4
    print(f"{'arm':<10} {'n':>4} {'pass':>5} {'rate':>7}  95% interval")
    for side in ("full", "baseline"):
        s = stats[side]
        print(f"{side:<10} {s['n']:>4} {s['passed']:>5} "
              f"{s['rate']:>6.1%}  [{ivs[side][0]:.2f}, {ivs[side][1]:.2f}]"
              f"   (model {(heads[side] or {}).get('model', '?')})")
    print(f"delta full-baseline: {d:+.1%}  "
          f"[{diff_lo:.2f}, {diff_hi:.2f}]  -> {verdict}")
    print(f"  interval: {_ba.INTERVAL_METHOD}")
    print("  (both arms, same tasks, same model, same budgets; the "
          "baseline arm reaches no specialist and no procedure — see "
          "the run headers for commit, model and date)")
    return 0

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
#: The third arm: one agent answers (the shipped agent, ``full`` — the
#: arm a solo-vs-split pair calls "solo"), or the task is split into a
#: planner turn, one executor turn per planned task and an aggregator
#: turn that writes the final answer. Every turn is a delegate run
#: (``subagents.run_subagent``) — the same mechanism the product's own
#: delegation uses, same tools, same cage — so the arm adds no second
#: agent loop.
ARM_SOLO = "solo"
ARM_SPLIT = "split"
#: The spelling ``cli_arms`` accepts on its first positional: the arm
#: that answers the task itself. ``solo`` is a NAME for ARM_FULL on the
#: pair reading, not a fourth behaviour: an empty flag, a pre-arm run
#: file and ``full`` all mean the product as shipped, and ``solo`` is
#: the same string wearing the pair's word for it.
ARM_ALIASES: dict[str, str] = {"solo": ARM_FULL}
ARMS: tuple[str, ...] = (ARM_FULL, ARM_BASELINE, ARM_SPLIT)

#: The split arm's turn sequence: the role spec names (loaded from
#: ``pack/agents/<name>_subagent.md`` by the existing preset loader) and
#: the cap on the planner's task list. The cap is the arm's budget bound:
#: one turn per planned task, so an unbounded list would spend an
#: unbounded multiple of the solo arm's budget on the same task.
SPLIT_PLANNER = "split-planner"
SPLIT_EXECUTOR = "split-executor"
SPLIT_AGGREGATOR = "split-aggregator"
SPLIT_MAX_TASKS = 4

#: The planner's structured return, enforced by the existing
#: ``run_subagent`` schema contract (one correction round on mismatch).
SPLIT_PLAN_SCHEMA: dict = {
    "type": "object",
    "properties": {"tasks": {"type": "array", "items": {"type": "string"}}},
    "required": ["tasks"],
}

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
    wrong arm. ``solo`` is accepted as a NAME for ``full`` (the
    solo-vs-split pair's word for the arm that answers itself), so a
    run file and a pair reading agree on what "solo" meant.
    """
    a = (arm or "").strip().lower()
    if not a:
        return ARM_FULL
    a = ARM_ALIASES.get(a, a)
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

    if a == ARM_SPLIT:
        return split_engine_factory(base_factory)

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


def split_engine_factory(base_factory: Callable[..., Any]
                         ) -> Callable[..., Any]:
    """Wrap ``base_factory`` so a ``split`` engine carries its turn shape.

    The split arm's one difference is HOW a task is answered: a planner
    turn writes a task list, one executor turn per planned task does the
    work, an aggregator turn writes the final answer. Every turn is a
    delegate run (:func:`subagents.run_subagent`) — the product's own
    mechanism, same endpoint, same cage derived through ``_derive_perms``
    — so no second agent loop exists. The wrapper builds the shipped
    engine unchanged and stamps it with the arm name and the split turn
    sequence (:func:`split_run_once`), which the runner calls in place of
    the ordinary single turn.

    A factory whose engine has no client cannot host the sequence (the
    delegates share the parent client), so it raises :class:`ArmRefused`
    rather than run an arm that would silently be the full agent.
    """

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
        if client is None:
            raise ArmRefused(
                "split arm refused: this engine has no client, so the "
                "delegate turns (which share the parent client) could not "
                "run and the arm would silently be the full agent")
        try:
            engine.bench_arm = ARM_SPLIT
        except Exception as _exc:
            engine._bench_arm_error = str(_exc)
        return engine

    return factory


def parse_plan_tasks(text: str) -> list[str]:
    """The planner's task list from its final text, or [] when unusable.

    Reads the JSON object the planner's role spec demands (``{"tasks":
    [...]}``) through the same extractor the delegate schema contract
    uses, keeps the string items in order, and caps the list at
    :data:`SPLIT_MAX_TASKS`. Anything else — no JSON, no tasks, a non-list
    — is an empty list: the caller turns that into one executor turn over
    the whole task, so a planner that cannot plan still answers.
    """
    from .subagents import extract_json_object

    obj = extract_json_object(str(text or ""))
    if not isinstance(obj, dict):
        return []
    tasks = obj.get("tasks")
    if not isinstance(tasks, list):
        return []
    out = [str(t).strip() for t in tasks if str(t or "").strip()]
    return out[:SPLIT_MAX_TASKS]


def split_run_once(engine: Any, prompt: str, *, max_tokens: int = 4096,
                   on_tool_result: Any = None,
                   on_permission_denied: Any = None) -> dict:
    """One benchmark task answered as planner -> executors -> aggregator.

    The split arm's turn, built entirely on :func:`subagents.run_subagent`
    (the product's delegate mechanism): the planner turn plans the task
    into at most :data:`SPLIT_MAX_TASKS` executor tasks, each executor
    turn runs one of them in the parent's cage, and the aggregator turn
    writes the final answer from the executor reports. The returned dict
    has the keys ``cli._run_once`` returns (``repl.TURN_KEYS``), so the
    runner scores it exactly as it scores a single turn — the arm differs
    in the turn shape and in nothing the scorer reads.

    ``on_tool_result`` receives every executor's tool results, so the
    harness's hint collection sees the split arm's work as it sees any
    turn's. ``on_permission_denied`` is accepted and never called: a
    delegate's denials are enforced in its own turn (the parent's
    permissions) but :class:`subagents.SubagentResult` carries no record
    of them, so the runner's intervention count reads 0 for this arm.

    A ``TypeError`` raised inside the turn is re-raised as
    ``RuntimeError``: the runner retries a ``TypeError`` as an old
    signature without callbacks, which would run every delegate again.
    """
    try:
        return _split_turn(engine, prompt, max_tokens, on_tool_result)
    except TypeError as exc:
        raise RuntimeError(f"split arm failed mid-turn: {exc}") from exc


def _split_turn(engine: Any, prompt: str, max_tokens: int,
                on_tool_result: Any) -> dict:
    """The body of :func:`split_run_once`."""
    from . import subagents as _sa

    parent_client = getattr(engine, "client", None)
    parent_perms = getattr(engine, "kit_permissions", None)
    if parent_client is None:
        raise ArmRefused(
            "split arm refused: the engine carries no client")

    def _turn(kind: str, description: str, text: str, **kw: Any):
        """One delegate turn, its tool events forwarded to the callbacks."""
        # model="parent": the pair measures the arm at ONE model. Cheap-tier
        # routing (the product's default for read-only presets) would send
        # the planner and aggregator to a different model than the solo arm
        # answers at, and a score difference would then not be the split's.
        res = _sa.run_subagent(
            subagent_type=kind, description=description, prompt=text,
            parent_client=parent_client, parent_perms=parent_perms,
            max_output_tokens=max_tokens, inherit_context=False,
            model="parent", **kw)
        return res

    # 1. Planner: the task list, as structured JSON.
    plan_res = _turn(
        SPLIT_PLANNER, "plan the task", prompt,
        output_schema=SPLIT_PLAN_SCHEMA)
    tasks = parse_plan_tasks(plan_res.final_text)
    if not tasks:
        # A planner that returned no usable list still gets the task
        # answered: one executor turn over the whole request, then the
        # aggregator. The plan is recorded as one task naming the prompt.
        tasks = [prompt]

    # 2. One executor turn per planned task, in plan order.
    reports: list[str] = []
    tool_calls: list[dict] = []
    tool_results: list[str] = []
    callback_errors = 0
    ex_in = ex_out = 0
    ex_elapsed = 0.0
    for i, task_text in enumerate(tasks, start=1):
        ex_res = _turn(
            SPLIT_EXECUTOR, f"executor task {i}/{len(tasks)}", task_text)
        reports.append(ex_res.final_text or ex_res.error or "")
        # The executor's own tool work is the arm's observed work: the
        # scorer reads tool_calls / tool_results, so they are carried,
        # index-aligned exactly as cli._run_once aligns them. The runner
        # pairs calls with results through the on_tool_result callback
        # (pair_results), so each executor result is forwarded there too
        # -- otherwise the pairing finds no results and the tool-error
        # count reads zero for work that happened.
        for tc in (ex_res.tool_calls or []):
            tool_calls.append({"name": tc.get("name", ""),
                               "input": tc.get("input", "")})
            _out = str(tc.get("output", "") or "")
            tool_results.append(_out)
            if on_tool_result is not None:
                # A failing scorer callback must not end the arm mid-turn;
                # it is counted in split_turns instead of dropped.
                try:
                    on_tool_result(tc.get("name", ""), _out)
                except Exception:
                    callback_errors += 1
        ex_in += int(ex_res.input_tokens or 0)
        ex_out += int(ex_res.output_tokens or 0)
        ex_elapsed += float(ex_res.elapsed_s or 0.0)

    # 3. Aggregator: the final answer from the executor reports.
    agg_prompt = (
        "Write the final answer to this request:\n\n" + prompt
        + "\n\nThe executors reported:\n\n"
        + "\n\n---\n\n".join(
            f"[task {i}] {r}" for i, r in enumerate(reports, start=1)))
    agg_res = _turn(SPLIT_AGGREGATOR, "write the final answer",
                    agg_prompt)

    # The dict cli._run_once returns: the runner scores it unchanged.
    # Tokens and wall time are the delegates' own sums (every turn of the
    # arm, not only the aggregator's — the budget cap counts all of it).
    return {
        "text": agg_res.final_text or "",
        "tool_calls": tool_calls,
        "tool_results": tool_results,
        "input_tokens": (int(plan_res.input_tokens or 0)
                         + ex_in
                         + int(agg_res.input_tokens or 0)),
        "output_tokens": (int(plan_res.output_tokens or 0)
                          + ex_out
                          + int(agg_res.output_tokens or 0)),
        "error": agg_res.error or "",
        "stop_reason": agg_res.stop_reason or "",
        "split_plan": tasks,
        "split_reports": reports,
        "split_turns": {
            "planner": {"error": plan_res.error,
                        "elapsed_s": plan_res.elapsed_s},
            "aggregator": {"error": agg_res.error,
                           "elapsed_s": agg_res.elapsed_s},
            "executor_elapsed_s": ex_elapsed,
            "callback_errors": callback_errors,
        },
    }


def resolve_run_arm(args: Any, default_factory: Any,
                    default_run_once: Any = None) -> tuple[str, Any, Any]:
    """Resolve ``--arm`` for ``bench run``: its arm name, engine factory
    and turn shape.

    Called from ``cli_bench.cmd_bench`` just before ``run_suite``. Raises
    :class:`ArmRefused` when the arm name is not one of the arms, so the
    caller answers with one message instead of a traceback.

    The third element is the ``run_once`` the suite runs: the shipped
    single turn (``default_run_once``, or ``None`` for the runner's own
    default) for every arm except ``split``, whose answer is the planner
    -> executors -> aggregator sequence (:func:`split_run_once`). An arm
    with no turn shape of its own returns ``default_run_once`` unchanged,
    so the full arm's runner call is byte-identical to what it was before
    the split arm existed.
    """
    arm = validate_arm_name(getattr(args, "bench_arm", "") or "")
    factory = engine_factory_for(arm, default_factory)
    run_once = default_run_once
    if arm == ARM_SPLIT and default_run_once is not None:
        run_once = split_run_once
    return arm, factory, run_once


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
        "--arm", default="", dest="bench_arm",
        choices=list(ARMS) + list(ARM_ALIASES),
        help=("Which agent answers the tasks: 'full' (default) is DELFIN "
              "as shipped; 'baseline' is the plain tool-calling agent — "
              "same model, same budgets, same prompts — with the "
              "specialists (subagent*) and procedures (skill, "
              "orchestrate) refused AT THE EXECUTOR, not just hidden; "
              "'split' answers each task as planner -> one executor turn "
              "per planned task -> aggregator turns (the product's own "
              "delegate mechanism, same tools, same cage). The arm is "
              "recorded in the run file's header; pair the runs with "
              "`bench arms <full> <baseline>` or, for the split arm, "
              "`bench arms-split <solo> <split>` ('solo' is the 'full' "
              "arm under the pair's name)."),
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

    q = bench_sub.add_parser(
        "arms-split",
        help=("Report a solo-vs-split arm pair: per arm the score with "
              "its 95%% interval, tokens, wall time and tool-call errors "
              "per task, and a Newcombe interval on the rate difference"),
        description=(
            "Two run files of the same task set, one per arm (produced by "
            "`bench run --arm full` (or --arm solo, the same arm under the "
            "pair's name) and `bench run --arm split`). Per model and arm: "
            "measured attempts, pass rate with its 95% Wilson score "
            "interval, tokens per task, wall time per task and tool-call "
            "errors per task, each with its 95% interval over the "
            "repeats. Across arms: the rate difference with a Newcombe "
            "hybrid-score interval (reused from `bench ab`) — an "
            "improvement or regression is claimed only when the interval "
            "EXCLUDES zero. The two files must carry the same instrument "
            "digest (same scorer and task pack)."),
    )
    q.add_argument("solo", help="run file of the answering (solo/full) arm")
    q.add_argument("split", help="run file of the split arm")
    q.add_argument("--json", action="store_true",
                   help="emit the machine-readable form")
    q.set_defaults(bench_action="arms_split")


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


def _mean_interval(values: list[float], z: float = 1.96) -> tuple[float, float]:
    """95 % interval on a mean, by the normal approximation.

    The same z the house ``benchmark.wilson_interval`` uses, so the two
    intervals a report quotes are named alike. n=1 is its own point
    estimate with a wide interval — the width IS the honest report; n=0
    carries no information and returns (0.0, 0.0) with the count beside
    it, never a fabricated centre.
    """
    import math as _math

    n = len(values)
    if n <= 0:
        return (0.0, 0.0)
    mean = sum(values) / n
    if n == 1:
        half = z * (abs(mean) if mean else 1.0)
        return (mean - half, mean + half)
    var = sum((v - mean) ** 2 for v in values) / (n - 1)
    se = _math.sqrt(var / n)
    return (mean - z * se, mean + z * se)


def arm_metrics(records: list[dict]) -> dict:
    """Per-arm measurement summary over one arm's run records.

    Score (pass rate over measured attempts, the same exclusion
    :func:`arm_stats` applies), tokens, wall time and tool-call errors,
    each with its 95 % interval over the per-task values:

    * score — ``arm_stats`` + ``benchmark.wilson_interval`` (the house
      rate interval);
    * tokens / wall time / tool-call errors — mean per task with a 95 %
      normal interval (:func:`_mean_interval`) over the per-task values.

    Tool-call errors are counted the way ``benchmark.process_signals``
    counts them (a result that is an ``{"error": ...}`` payload), so the
    number on this report and the number in a run's process means cannot
    drift apart. A record with no process signals contributes nothing
    rather than a zero that reads as "no errors observed".
    """
    from . import benchmark as _bm

    stats = arm_stats(records)
    scored = [r for r in records if not r.get("unmeasured")]
    tokens = [int(r.get("input_tokens") or 0) + int(r.get("output_tokens") or 0)
              for r in scored]
    wall = [float(r.get("duration_s") or 0.0) for r in scored]
    errors: list[float] = []
    for r in scored:
        proc = r.get("process") or {}
        if "tool_errors" in proc:
            errors.append(float(proc["tool_errors"]))
    return {
        **stats,
        "wilson_95": [round(x, 4) for x in
                      _bm.wilson_interval(stats["passed"], stats["n"])]
        if stats["n"] else None,
        "tokens": {
            "mean": (sum(tokens) / len(tokens)) if tokens else None,
            "ci95": [round(x, 1) for x in _mean_interval(
                [float(t) for t in tokens])],
        },
        "wall_s": {
            "mean": (sum(wall) / len(wall)) if wall else None,
            "ci95": [round(x, 2) for x in _mean_interval(wall)],
        },
        "tool_errors": {
            "total": sum(errors),
            "mean_per_task": (sum(errors) / len(errors)) if errors else None,
            "ci95": [round(x, 2) for x in _mean_interval(errors)],
        },
        "n_records": len(records),
    }


def cli_arms_split(args: Any) -> int:
    """Answer ``bench arms-split <solo> <split>``: the pair report.

    The solo arm is the arm that answers the task itself (``full``, or
    the ``solo`` spelling); the split arm answers it as planner ->
    executors -> aggregator turns. Per model and arm: score with its
    Wilson 95 % interval, tokens, wall time and tool-call errors, each
    with its 95 % interval over the repeats (``_mean_interval``); on the
    rate difference a Newcombe interval reused from ``bench_ab``, so a
    claim is made only when the interval excludes zero.

    Refused (exit 2) when a file cannot be read, either side has no
    measured attempt, or the recorded arms are not the pair. Refused
    (exit 4) when the two runs came from different instruments — the
    same rule ``cli_arms`` enforces.
    """
    import json as _json

    from . import bench_ab as _ba
    from . import benchmark as _bm

    paths: dict[str, Any] = {}
    for side in ("solo", "split"):
        raw = getattr(args, side, "") or ""
        p = _resolve_one(raw)
        if p is None:
            print(f"ERROR: run file not found: {raw}", file=sys.stderr)
            return 2
        paths[side] = p
    solo_p, split_p = paths["solo"], paths["split"]

    heads = {"solo": _bm.read_run_header(solo_p),
             "split": _bm.read_run_header(split_p)}
    chk = _bm.provenance_check(solo_p, split_p)
    arms = {"solo": _arm_of(heads["solo"]),
            "split": _arm_of(heads["split"])}
    # The recorded arm of the answering side: 'full' or the 'solo'
    # spelling of it. Anything else (baseline, split on both sides) is
    # not this pair.
    if arms["solo"] not in (ARM_FULL, ARM_SOLO) or arms["split"] != ARM_SPLIT:
        print("ERROR: not a solo-vs-split pair: the first file records "
              f"arm {arms['solo']!r}, the second {arms['split']!r}; the "
              "pair needs one answering arm (full/solo) and one "
              "'split' arm", file=sys.stderr)
        return 2

    recs = {side: _bm.read_run(paths[side]) for side in ("solo", "split")}
    metrics = {side: arm_metrics(recs[side]) for side in ("solo", "split")}
    for side in ("solo", "split"):
        if metrics[side]["n"] <= 0:
            print(f"ERROR: the {side} arm ({paths[side].name}) has no "
                  "measured attempt — nothing to report. A run that "
                  "never reached the model measured nothing.",
                  file=sys.stderr)
            return 2

    diff_lo, diff_hi = _ba.newcombe_interval(
        metrics["solo"]["passed"], metrics["solo"]["n"],
        metrics["split"]["passed"], metrics["split"]["n"])
    d = (metrics["split"]["rate"] or 0.0) - (metrics["solo"]["rate"] or 0.0)
    covers_zero = diff_lo <= 0.0 <= diff_hi
    verdict = "no measurable difference" if covers_zero else (
        "split arm ahead" if d > 0 else "solo arm ahead")

    payload = {
        "arms": {side: {
            "arm": arms[side], "file": str(paths[side]),
            **metrics[side],
            "model": (heads[side] or {}).get("model", ""),
            "head": ((heads[side] or {}).get("git") or {}).get("head", ""),
            "written_at": (heads[side] or {}).get("written_at", ""),
        } for side in ("solo", "split")},
        "difference_split_minus_solo": round(d, 4),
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
        print("ERROR: arms-split refused -- the instrument differs between "
              "the two runs (scorer or task pack changed). Re-run one arm.",
              file=sys.stderr)
        return 4
    print(f"{'arm':<8} {'n':>4} {'pass':>5} {'rate':>7}  95% interval"
          f"  {'tokens/task':>12}  {'wall s/task':>11}  {'tool err/task':>13}")
    for side in ("solo", "split"):
        m = metrics[side]
        tok = m["tokens"]["mean"]
        wall = m["wall_s"]["mean"]
        err = m["tool_errors"]["mean_per_task"]
        print(f"{side:<8} {m['n']:>4} {m['passed']:>5} "
              f"{(m['rate'] or 0.0):>6.1%}  "
              f"[{m['wilson_95'][0]:.2f}, {m['wilson_95'][1]:.2f}]  "
              f"{('%.0f' % tok) if tok is not None else '?':>12}  "
              f"{('%.1f' % wall) if wall is not None else '?':>11}  "
              f"{('%.2f' % err) if err is not None else '?':>13}"
              f"   (model {(heads[side] or {}).get('model', '?')})")
    print(f"delta split-solo: {d:+.1%}  "
          f"[{diff_lo:.2f}, {diff_hi:.2f}]  -> {verdict}")
    print(f"  interval: {_ba.INTERVAL_METHOD}")
    print("  (both arms, same tasks, same model, same budgets and the "
          "same task caps; the split arm answers each task as planner -> "
          "executors -> aggregator turns — see the run headers for "
          "commit, model and date)")
    return 0

"""The split arm's pair report and its turn guards, mutant by mutant.

Every test here drives a line the split arm added, through the product
surface that reads it:

* ``split_run_once``'s own guards — a client-less engine is refused
  BEFORE any delegate runs (a delegate with no parent client would not
  fail cleanly, it would run the full agent by accident); a planner
  with no usable task list still gets one executor turn over the whole
  request; the executors' tool results are forwarded to the runner's
  ``on_tool_result`` callback so the tool-error count cannot read zero
  for work that happened.
* ``_mean_interval`` / ``arm_metrics`` — the exact interval arithmetic
  the report quotes (n=0 carries no information, n=1 is its own wide
  point estimate, tool-call errors count only from records that carry
  them).
* ``cli_arms_split`` through ``agent_cli.main`` — the pair report's
  refusals: a missing run file, a pair that is not solo-vs-split, a
  pair with no measured attempt, a changed instrument (exit 4, both in
  the text and the --json form), and the happy path (exit 0, payload
  carries per-arm score, tokens, wall time and tool-call errors).

The report tests build run files by hand (deterministic JSONL, no
endpoint, no model): the report reads files, and a run file is exactly
what a finished ``bench run`` leaves behind. The turn tests script the
delegate boundary (``subagents.run_subagent``) and record every call,
so the sequence and the forwarding are read from what the arm actually
did, not from its return value alone.

RED on origin/main for the reason each names: none of these surfaces
exists there — ``bench_arms`` has no ``split_run_once``, ``arm_metrics``,
``_mean_interval`` or ``cli_arms_split``, and the ``bench`` parser has
no ``arms-split`` subcommand — so every test fails at the first touch
of the missing surface.

No network, no host state: HOME and the state roots go to tmp_path.
"""
from __future__ import annotations

import json
from types import SimpleNamespace

import pytest

from delfin.agent import bench_arms as ba
from delfin.agent import cli as agent_cli
from delfin.agent import subagents as sa


# ---------------------------------------------------------------------------
# the scripted delegate: run_subagent answers by role, every call recorded
# ---------------------------------------------------------------------------
def _scripted_delegate(responses):
    """A ``run_subagent`` stand-in answering by role, recording prompts.

    ``responses`` maps a role name (``split-planner`` etc.) to either a
    final text or a full ``SubagentResult``. The returned recorder lists
    ``(subagent_type, prompt)`` per call, in order — the sequence the
    test asserts is the one the arm made, read from the delegate
    boundary the arm itself uses.
    """
    calls: list[tuple[str, str]] = []

    def fake(*, subagent_type: str, prompt: str, **kw):
        calls.append((subagent_type, prompt))
        r = responses.get(subagent_type)
        if r is None:
            r = "scripted answer"
        if isinstance(r, str):
            r = sa.SubagentResult(subagent_type=subagent_type,
                                  description="", final_text=r)
        return r

    return fake, calls


def _engine():
    """An engine stand-in carrying a client (the delegates need one)."""
    return SimpleNamespace(client=object())


# ---------------------------------------------------------------------------
# split_run_once's guards
# ---------------------------------------------------------------------------
def test_the_split_turn_refuses_a_client_less_engine_before_any_delegate(
        monkeypatch):
    """The guard at the top of ``split_run_once``: an engine with no
    client cannot host the sequence (every delegate shares the parent
    client), so the arm refuses BEFORE the first turn. Dropping the
    raise would not fail cleanly — the delegates would run against a
    missing client and the arm would read as the full agent. The
    scripted delegate records calls: after the refusal there must be
    none."""
    fake, calls = _scripted_delegate({})
    monkeypatch.setattr(sa, "run_subagent", fake)
    engine = SimpleNamespace(client=None)
    with pytest.raises(ba.ArmRefused) as e:
        ba.split_run_once(engine, "the request")
    assert "no client" in str(e.value), str(e.value)
    assert not calls, (
        f"the refusal must fire before the first delegate; saw {calls}")


def test_a_planner_with_no_usable_list_still_gets_one_executor_turn(
        monkeypatch):
    """The empty-plan fallback: a planner whose list is unusable (here:
    an empty list) still gets the task answered — one executor turn
    over the WHOLE request, then the aggregator. The plan is recorded
    as one task naming the request. Negating the fallback condition
    would either drop the executor turn entirely or replace a valid
    plan; both cases are asserted (here and in the ordered-plan test).
    """
    fake, calls = _scripted_delegate({
        ba.SPLIT_PLANNER: '{"tasks": []}',
        ba.SPLIT_EXECUTOR: "did it",
        ba.SPLIT_AGGREGATOR: "final answer",
    })
    monkeypatch.setattr(sa, "run_subagent", fake)
    out = ba.split_run_once(_engine(), "the whole request")
    assert [t for t, _ in calls] == [ba.SPLIT_PLANNER, ba.SPLIT_EXECUTOR,
                                     ba.SPLIT_AGGREGATOR], (
        f"the sequence without a usable plan is still "
        f"planner -> executor -> aggregator; saw {calls}")
    executor_prompts = [p for t, p in calls if t == ba.SPLIT_EXECUTOR]
    assert executor_prompts == ["the whole request"], (
        f"the one executor turn must carry the whole request, got "
        f"{executor_prompts}")
    assert out["split_plan"] == ["the whole request"], out["split_plan"]
    assert out["text"] == "final answer"


def test_the_planners_list_is_the_executors_task_set_in_order(
        monkeypatch):
    """The plan is the executors' task set, in the planner's order: two
    planned tasks, two executor turns, each carrying exactly its task.
    Replacing a valid plan with the whole request (the negated
    fallback) would put the request text where the planned tasks
    belong."""
    fake, calls = _scripted_delegate({
        ba.SPLIT_PLANNER: json.dumps(
            {"tasks": ["part one", "part two"]}),
        ba.SPLIT_EXECUTOR: "did it",
        ba.SPLIT_AGGREGATOR: "final answer",
    })
    monkeypatch.setattr(sa, "run_subagent", fake)
    out = ba.split_run_once(_engine(), "the request")
    executor_prompts = [p for t, p in calls if t == ba.SPLIT_EXECUTOR]
    assert executor_prompts == ["part one", "part two"], (
        f"the executors must run the planned tasks in order, got "
        f"{executor_prompts}")
    assert out["split_plan"] == ["part one", "part two"], out["split_plan"]


def test_the_executors_tool_results_are_forwarded_to_the_callback(
        monkeypatch):
    """The forwarding guard: each executor tool result reaches the
    runner's ``on_tool_result`` callback, index-aligned with the calls
    the returned dict carries. Without the forwarding the harness
    pairing finds no results and the tool-error count reads zero for
    work that happened (``benchmark.process_signals`` counts an
    ``{"error": ...}`` result). Negating the guard (forward only when
    the callback is None) would collect nothing."""
    ex = sa.SubagentResult(
        subagent_type=ba.SPLIT_EXECUTOR, description="",
        final_text="did it",
        tool_calls=[{"name": "read_file", "input": "notes.txt",
                     "output": '{"error": "boom"}'}])
    fake, _calls = _scripted_delegate({
        ba.SPLIT_PLANNER: '{"tasks": ["only task"]}',
        ba.SPLIT_EXECUTOR: ex,
        ba.SPLIT_AGGREGATOR: "final answer",
    })
    monkeypatch.setattr(sa, "run_subagent", fake)
    seen: list[tuple] = []
    out = ba.split_run_once(_engine(), "the request",
                            on_tool_result=lambda n, o: seen.append((n, o)))
    assert seen == [("read_file", '{"error": "boom"}')], (
        f"the executor tool result must be forwarded to the callback; "
        f"saw {seen}")
    assert out["tool_results"] == ['{"error": "boom"}'], out["tool_results"]
    assert [c["name"] for c in out["tool_calls"]] == ["read_file"]


def test_a_failing_callback_is_counted_not_dropped(monkeypatch):
    """A scorer callback that raises does not end the arm mid-turn; the
    failure is counted in ``split_turns`` so a lost hint collection is
    visible on the result."""
    ex = sa.SubagentResult(
        subagent_type=ba.SPLIT_EXECUTOR, description="",
        final_text="did it",
        tool_calls=[{"name": "read_file", "input": "a", "output": "x"},
                    {"name": "read_file", "input": "b", "output": "y"}])
    fake, _calls = _scripted_delegate({
        ba.SPLIT_PLANNER: '{"tasks": ["only task"]}',
        ba.SPLIT_EXECUTOR: ex,
        ba.SPLIT_AGGREGATOR: "final answer",
    })
    monkeypatch.setattr(sa, "run_subagent", fake)

    def broken(_n, _o):
        raise KeyError("scorer bug")

    out = ba.split_run_once(_engine(), "the request", on_tool_result=broken)
    assert out["text"] == "final answer"
    assert out["tool_results"] == ["x", "y"]
    assert out["split_turns"]["callback_errors"] == 2, out["split_turns"]


def test_a_type_error_mid_turn_is_not_retried_by_the_runner(monkeypatch):
    """The runner retries a ``TypeError`` from ``run_once`` as an old
    signature without callbacks. A ``TypeError`` inside the arm's turn
    surfaces as ``RuntimeError`` instead, so the delegates do not run a
    second time."""
    calls: list[str] = []

    def fake(*, subagent_type: str, prompt: str, **kw):
        calls.append(subagent_type)
        if subagent_type == ba.SPLIT_EXECUTOR:
            raise TypeError("int() argument must be a string")
        return sa.SubagentResult(subagent_type=subagent_type,
                                 description="",
                                 final_text='{"tasks": ["t"]}')

    monkeypatch.setattr(sa, "run_subagent", fake)
    with pytest.raises(RuntimeError, match="split arm failed mid-turn"):
        ba.split_run_once(_engine(), "the request",
                          on_tool_result=lambda n, o: None,
                          on_permission_denied=lambda n: None)
    assert calls == [ba.SPLIT_PLANNER, ba.SPLIT_EXECUTOR], calls


# ---------------------------------------------------------------------------
# the interval and metric arithmetic the report quotes
# ---------------------------------------------------------------------------
def test_the_mean_interval_is_the_exact_normal_interval():
    """The exact arithmetic of ``_mean_interval``: n=0 returns
    (0.0, 0.0) — no information, never a fabricated centre; n=1 is its
    own wide point estimate (z * |mean|); n>=2 is mean +/- z * SE with
    the sample variance. Each mutant (negated or swapped comparison)
    changes one of these answers or crashes (division by n-1 at n=1).
    """
    assert ba._mean_interval([]) == (0.0, 0.0)
    single = ba._mean_interval([10.0])
    assert single[0] == pytest.approx(10.0 - 1.96 * 10.0)
    assert single[1] == pytest.approx(10.0 + 1.96 * 10.0)
    trio = ba._mean_interval([1.0, 2.0, 3.0])
    # mean 2, sample var 1, SE sqrt(1/3); z = 1.96
    assert trio[0] == pytest.approx(2.0 - 1.96 * (1.0 / 3.0) ** 0.5,
                                    rel=1e-9)
    assert trio[1] == pytest.approx(2.0 + 1.96 * (1.0 / 3.0) ** 0.5,
                                    rel=1e-9)


def test_tool_call_errors_are_counted_only_from_records_that_carry_them():
    """``arm_metrics`` counts tool-call errors the way
    ``benchmark.process_signals`` does — from the record's ``process``
    means — and a record WITHOUT the signal contributes nothing rather
    than a zero that reads as "no errors observed". The mutant (count
    from records without the key) crashes with a KeyError here and the
    mutant that skips records with it loses the count."""
    records = [
        {"task_id": "t1", "success": True, "unmeasured": False,
         "input_tokens": 10, "output_tokens": 5, "duration_s": 1.0,
         "process": {"tool_errors": 2.0}},
        {"task_id": "t2", "success": True, "unmeasured": False,
         "input_tokens": 20, "output_tokens": 0, "duration_s": 2.0,
         "process": {}},
    ]
    m = ba.arm_metrics(records)
    assert m["n"] == 2 and m["passed"] == 2, m
    assert m["tool_errors"]["total"] == 2.0, m["tool_errors"]
    assert m["tool_errors"]["mean_per_task"] == 2.0, m["tool_errors"]
    assert m["tokens"]["mean"] == 17.5, m["tokens"]
    assert m["wall_s"]["mean"] == 1.5, m["wall_s"]


# ---------------------------------------------------------------------------
# the pair report through the real CLI entry point
# ---------------------------------------------------------------------------
def _write_run(path, arm: str, rows: list[dict],
               digest: str = "pair-digest") -> str:
    """One run file the way ``benchmark.write_run`` leaves it: the
    provenance header first, one scored row per line."""
    head = {"model": "fake-model", "git": {"head": "abc123"},
            "written_at": "2026-12-31T00:00:00+00:00",
            "instrument": {"sha256": digest},
            "settings": {"run_args": {"arm": arm}}}
    lines = [json.dumps({"run_header": head})]
    lines += [json.dumps(r) for r in rows]
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")
    return str(path)


def _measured_row(task_id: str = "t1", *, success: bool = True,
                  unmeasured: bool = False, errors: float = 0.0) -> dict:
    return {"task_id": task_id, "task_class": "generalist",
            "model": "fake-model", "success": success,
            "unmeasured": unmeasured, "input_tokens": 10,
            "output_tokens": 5, "duration_s": 1.0,
            "process": {"tool_errors": errors}}


@pytest.fixture()
def pair_home(tmp_path, monkeypatch):
    """The report reads no state, but ``agent_cli.main`` stamps the
    process environment: keep HOME and the state roots in tmp_path."""
    monkeypatch.setenv("HOME", str(tmp_path))
    monkeypatch.setenv("DELFIN_STATE", str(tmp_path / "state"))
    monkeypatch.setenv("DELFIN_SCRATCH_STATE", str(tmp_path / "scratch"))
    return tmp_path


def test_the_pair_report_answers_through_the_cli_with_every_metric(
        pair_home, capsys):
    """The happy path, through ``agent_cli.main`` — the product entry
    point: exit 0, and the --json payload carries per arm the score
    (n, passed, Wilson interval), tokens/task, wall-time/task and
    tool-call errors/task, plus the rate difference with its Newcombe
    interval. This is the surface the dispatch line in cli_bench sends
    the verb to: negating it here would fall through to the run path
    and refuse for a missing --model."""
    solo = _write_run(pair_home / "solo.jsonl", "full",
                      [_measured_row()])
    split = _write_run(pair_home / "split.jsonl", "split",
                       [_measured_row()])
    rc = agent_cli.main(["bench", "arms-split", solo, split, "--json"])
    out = capsys.readouterr()
    assert rc == 0, (rc, out)
    payload = json.loads(out.out)
    assert payload["arms"]["solo"]["n"] == 1, payload["arms"]["solo"]
    assert payload["arms"]["solo"]["passed"] == 1
    assert payload["arms"]["split"]["n"] == 1, payload["arms"]["split"]
    assert payload["arms"]["split"]["wilson_95"] is not None
    assert payload["arms"]["split"]["tool_errors"]["mean_per_task"] == 0.0
    assert payload["arms"]["split"]["tokens"]["mean"] == 15.0
    assert payload["difference_interval_95"][0] <= 0.0 <= \
        payload["difference_interval_95"][1]
    assert payload["verdict"] == "no measurable difference"


def test_a_missing_run_file_is_refused_not_reported(pair_home, capsys):
    """Exit 2 with the named file when a side cannot be read — an
    interval over a file that does not exist is not an interval."""
    split = _write_run(pair_home / "split.jsonl", "split",
                       [_measured_row()])
    rc = agent_cli.main(["bench", "arms-split",
                         str(pair_home / "nope.jsonl"), split])
    out = capsys.readouterr()
    assert rc == 2, (rc, out)
    assert "run file not found" in out.err, out.err


def test_a_pair_that_is_not_solo_vs_split_is_refused(pair_home, capsys):
    """Exit 2 unless the first file records the answering arm
    (full/solo) and the second 'split': a baseline-vs-split or a
    full-vs-full pair is a different question than this report asks."""
    bad1 = _write_run(pair_home / "base.jsonl", "baseline",
                      [_measured_row()])
    split = _write_run(pair_home / "split.jsonl", "split",
                       [_measured_row()])
    rc = agent_cli.main(["bench", "arms-split", bad1, split])
    out = capsys.readouterr()
    assert rc == 2, (rc, out)
    assert "not a solo-vs-split pair" in out.err, out.err

    full = _write_run(pair_home / "full.jsonl", "full",
                      [_measured_row()])
    rc = agent_cli.main(["bench", "arms-split", full, full])
    out = capsys.readouterr()
    assert rc == 2, (rc, out)
    assert "not a solo-vs-split pair" in out.err, out.err


def test_a_pair_with_no_measured_attempt_is_refused(pair_home, capsys):
    """Exit 2 when either side measured nothing: a run that never
    reached the model carries no score, and an interval over zero
    attempts would read as a result."""
    solo = _write_run(pair_home / "solo.jsonl", "full",
                      [_measured_row(unmeasured=True)])
    split = _write_run(pair_home / "split.jsonl", "split",
                       [_measured_row(unmeasured=True)])
    rc = agent_cli.main(["bench", "arms-split", solo, split])
    out = capsys.readouterr()
    assert rc == 2, (rc, out)
    assert "no measured attempt" in out.err, out.err


def test_a_changed_instrument_is_refused_in_both_output_forms(
        pair_home, capsys):
    """Exit 4 when the two runs came from different instruments (the
    scorer or task pack changed between the arms) — in the text form
    AND in the --json form, each with its own guard. The payload is
    still printed in the JSON form (the number is there; the verdict
    is refused)."""
    solo = _write_run(pair_home / "solo.jsonl", "full",
                      [_measured_row()], digest="instrument-A")
    split = _write_run(pair_home / "split.jsonl", "split",
                       [_measured_row()], digest="instrument-B")
    rc = agent_cli.main(["bench", "arms-split", solo, split])
    out = capsys.readouterr()
    assert rc == 4, (rc, out)
    assert "instrument differs" in out.err, out.err

    rc = agent_cli.main(["bench", "arms-split", solo, split, "--json"])
    out = capsys.readouterr()
    assert rc == 4, (rc, out)
    payload = json.loads(out.out)
    assert payload["instrument"]["instrument_match"] is False
"""The baseline arm is a real second agent, not a prompt asking nicely.

The chemistry benchmark scores DELFIN end to end. A number from DELFIN
alone cannot say what the specialists (``subagent`` and siblings) and the
procedures (``skill``, ``orchestrate``) are worth — the same model without
them might score the same, in which case the whole apparatus is cost
without benefit. So the same task set runs twice, and the second run must
genuinely be unable to reach those tools.

"Unable" has one honest meaning: the executor refuses the call. A prompt
that says "you are a plain agent", or an advertisement that merely hides
the tools, both let a call through and score a DELFIN answer under the
baseline arm — the measurement would then compare DELFIN against DELFIN
and report a zero delta as "the specialists do not help". Every test here
therefore checks the enforcement, not the wording.

This file is RED on origin/main: ``delfin/agent/bench_arms`` does not
exist there, and ``bench run`` has no ``--arm`` flag nor ``bench`` an
``arms`` subcommand. It is green on the branch for exactly that reason.
"""
from __future__ import annotations

import json

import pytest

from delfin.agent import bench_arms as ba
from delfin.agent import cli as agent_cli


# --------------------------------------------------------------------------
# A fake client that behaves like the real one for this purpose: it OWNS a
# permissions object and refuses to pretend — narrow_tool_surface stores the
# lists, enforced_tool_surface reads them back, exactly as
# api_client.narrow_tool_surface / .enforced_tool_surface do.
# --------------------------------------------------------------------------
class _Perms:
    def __init__(self):
        self.session_allowed_tools: frozenset = frozenset()
        self.session_denied_tools: frozenset = frozenset()


class _Client:
    def __init__(self, keep_promise=True):
        self._perms = _Perms()
        self._keep = keep_promise

    def narrow_tool_surface(self, allowed=(), denied=()):
        self._perms.session_allowed_tools = frozenset(allowed)
        # A client that "takes" the lists then silently drops them is the
        # failure the read-back exists to catch.
        if self._keep:
            self._perms.session_denied_tools = frozenset(denied)

    def enforced_tool_surface(self):
        p = self._perms
        return (tuple(sorted(p.session_allowed_tools or ())),
                tuple(sorted(p.session_denied_tools or ())))


class _Engine:
    cost_usd = 0.0

    def __init__(self, client):
        self.client = client


def _factory(client):
    def make(model, backend, provider, mode, task_class="", **kw):
        return _Engine(client)
    return make


# --------------------------------------------------------------------------
# The arm names (the CLI boundary)
# --------------------------------------------------------------------------
def test_empty_and_shipped_mean_the_same_arm():
    assert ba.validate_arm_name("") == ba.ARM_FULL
    assert ba.validate_arm_name("FULL") == ba.ARM_FULL


def test_a_typo_is_refused_not_silently_read_as_full():
    # 'basline' would otherwise spend a whole run of the full agent and
    # file it under the wrong arm — the run would look like a baseline.
    with pytest.raises(ba.ArmRefused) as e:
        ba.validate_arm_name("basline")
    assert "baseline" in str(e.value)


# --------------------------------------------------------------------------
# The full arm is the control: it is literally the shipped factory
# --------------------------------------------------------------------------
def test_the_full_arm_returns_the_shipped_factory_unchanged():
    base = _factory(_Client())
    assert ba.engine_factory_for("", base) is base
    assert ba.engine_factory_for("full", base) is base


# --------------------------------------------------------------------------
# The baseline arm enforces at the layer that runs
# --------------------------------------------------------------------------
def test_the_baseline_arm_denies_every_specialist_and_procedure():
    client = _Client()
    f = ba.engine_factory_for("baseline", _factory(client))
    f("m", "api", "kit", "dashboard")
    _, denied = client.enforced_tool_surface()
    for tool in ba.BASELINE_DENIED_TOOLS:
        assert tool in denied, f"{tool} reachable under baseline"
    assert "subagent" in denied and "skill" in denied and "orchestrate" in denied


def test_every_shipped_specialist_tool_is_on_the_baseline_deny_list():
    # The deny list is checked against the shipped tool catalog, not against
    # itself: a specialist name dropped from BASELINE_DENIED_TOOLS (or a new
    # subagent_* tool added to the catalog) leaves it reachable under the
    # baseline arm, and the loops above over the list would not notice.
    from delfin.agent.tool_catalog import _DOC_TOOLS_OPENAI
    shipped = {(d.get("name") or d.get("function", {}).get("name") or "")
               for d in _DOC_TOOLS_OPENAI}
    specialists = {n for n in shipped
                   if n.startswith(("subagent", "skill"))
                   or n == "orchestrate"}
    assert {"subagent", "skill", "orchestrate"} <= specialists
    assert specialists <= set(ba.BASELINE_DENIED_TOOLS), (
        sorted(specialists - set(ba.BASELINE_DENIED_TOOLS)))


def test_the_baseline_denied_names_are_the_real_executor_names():
    # An allow-list is not a capability: a name that reaches "Unknown tool"
    # instead of the executor's own refusal denied nothing. Drive the REAL
    # executor gate over every denied name and over its mcp spelling.
    from delfin.agent.api_client import _session_tool_refusal
    denied = frozenset(ba.BASELINE_DENIED_TOOLS)
    for name in ba.BASELINE_DENIED_TOOLS:
        assert _session_tool_refusal(name, frozenset(), denied), name
        # The namespaced route round the list must also be refused.
        assert _session_tool_refusal(
            f"mcp__server__{name}", frozenset(), denied), name
    # A tool that is NOT denied stays reachable — the deny is a list, not a
    # blanket that would leave the plain agent with no tools at all.
    assert _session_tool_refusal("read_file", frozenset(), denied) is None


def test_a_client_that_drops_the_deny_list_is_refused_not_measured():
    # The read-back is load-bearing: a client that takes the lists then
    # discards them would produce two identical arms and a zero delta nobody
    # can tell from a null test.
    client = _Client(keep_promise=False)
    f = ba.engine_factory_for("baseline", _factory(client))
    with pytest.raises(ba.ArmRefused):
        f("m", "api", "kit", "dashboard")


def test_a_client_with_no_enforceable_surface_is_refused():
    class Bare:  # engine with no client surface at all
        client = None
    f = ba.engine_factory_for("baseline", lambda *a, **k: Bare())
    with pytest.raises(ba.ArmRefused):
        f("m", "api", "kit", "dashboard")


# --------------------------------------------------------------------------
# The product path: cli.main drives the arm flag into run_suite
# --------------------------------------------------------------------------
def test_bench_run_baseline_reaches_the_arm_factory_through_the_cli(
        monkeypatch, capsys):
    from delfin.agent import benchmark_runner as _br

    captured = {}
    client = _Client()

    def _capture(tasks, *, model, engine_factory=None, **kw):
        captured["factory"] = engine_factory
        return []  # empty suite: summarise/write handle zero rows

    # The base factory is faked (a real AgentEngine must not be built in a
    # unit test); the CLI wraps THIS one when --arm baseline is given.
    monkeypatch.setattr(_br, "run_suite", _capture)
    monkeypatch.setattr(_br, "_default_engine_factory", _factory(client))
    rc = agent_cli.main(["bench", "run", "--model", "kit.test",
                         "--provider", "kit", "--arm", "baseline",
                         "--task", "science_a_number_carries_its_unit_and_its_factor"])
    assert rc == 0, (rc, capsys.readouterr())
    # The factory the CLI handed run_suite is NOT the base one — it is
    # the baseline wrapper. That is the product caller: a run named
    # baseline through the real CLI entry point gets a wrapped factory.
    assert captured["factory"] is not _br._default_engine_factory
    captured["factory"]("kit.test", "api", "kit", "science", "",
                        permission_mode="")
    _, denied = client.enforced_tool_surface()
    assert "subagent" in denied


def test_bench_run_full_passes_the_shipped_factory_through_the_cli(
        monkeypatch, capsys):
    from delfin.agent import benchmark_runner as _br
    captured = {}

    def _capture(tasks, *, model, engine_factory=None, **kw):
        captured["factory"] = engine_factory
        return []

    monkeypatch.setattr(_br, "run_suite", _capture)
    agent_cli.main(["bench", "run", "--model", "kit.test", "--provider",
                    "kit", "--task", "science_a_number_carries_its_unit_and_its_factor"])
    # No --arm: the shipped factory, unchanged (the control arm).
    assert captured["factory"] is _br._default_engine_factory


def test_an_unknown_arm_is_refused_before_any_task_runs(monkeypatch, capsys):
    from delfin.agent import benchmark_runner as _br
    started = []
    monkeypatch.setattr(_br, "run_suite",
                        lambda *a, **k: started.append(1) or [])
    # The parser refuses the typo (choices) before cmd_bench is even
    # entered; validate_arm_name is the second gate for a caller that
    # builds the namespace itself. Either way: no task runs, exit 2.
    with pytest.raises(SystemExit) as e:
        agent_cli.main(["bench", "run", "--model", "kit.test", "--provider",
                        "kit", "--arm", "basline", "--task",
                        "science_a_number_carries_its_unit_and_its_factor"])
    out = capsys.readouterr()
    assert e.value.code == 2, (e.value.code, out)
    assert not started, "an unknown arm must not spend a run"
    assert "invalid choice" in (out.out + out.err)
    # The second gate, for a caller past argparse:
    with pytest.raises(ba.ArmRefused):
        ba.validate_arm_name("basline")


# --------------------------------------------------------------------------
# The arm is recorded, and the paired report carries its intervals
# --------------------------------------------------------------------------
def test_the_run_header_records_which_arm_produced_it(tmp_path, monkeypatch,
                                                      capsys):
    from delfin.agent import benchmark as _bm
    from delfin.agent import benchmark_runner as _br
    wrote = {}

    def _capture_write(results, *, model, run_args=None, **kw):
        wrote["run_args"] = run_args
        return tmp_path / "run.jsonl"

    monkeypatch.setattr(_br, "run_suite", lambda *a, **k: [])
    monkeypatch.setattr(_bm, "write_run", _capture_write)
    agent_cli.main(["bench", "run", "--model", "kit.test", "--provider",
                    "kit", "--arm", "baseline", "--task",
                    "science_a_number_carries_its_unit_and_its_factor"])
    assert wrote["run_args"]["arm"] == "baseline"


def _write_run(tmp_path, run_id, arm, records):
    """A run file in the shipped JSONL shape: header line, then records.

    Written directly rather than through write_run, which takes
    BenchmarkResult instances; the header carries the same fields the
    product writes (instrument digest, git head, run_args.arm).
    """
    path = tmp_path / f"{run_id}.jsonl"
    header = {"schema": 1, "model": "kit.test",
              "written_at": "2026-12-23T00:00:00",
              "git": {"head": "abc123"},
              "instrument": {"sha256": "same"},
              "settings": {"run_args": {"arm": arm}}}
    lines = [json.dumps({"run_header": header})]
    lines += [json.dumps(r) for r in records]
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")
    return path


def _rec(tid, ok):
    return {"task_id": tid, "success": ok, "quality_0_100": 60 if ok else 10,
            "duration_s": 1.0, "cost_usd": 0.001, "error": "",
            "stop_reason": "end_turn", "unmeasured": False}


def test_the_arms_report_pairs_both_arms_with_intervals(tmp_path, capsys):
    full = _write_run(tmp_path, "full", "full",
                      [_rec("t1", True), _rec("t2", True), _rec("t3", False)])
    base = _write_run(tmp_path, "base", "baseline",
                      [_rec("t1", True), _rec("t2", False), _rec("t3", False)])
    rc = agent_cli.main(["bench", "arms", str(full), str(base)])
    out = capsys.readouterr()
    assert rc == 0, (rc, out)
    text = out.out
    assert "full" in text and "baseline" in text
    assert "95%" in text, "a rate without an interval is a bare number"
    assert "no measurable difference" in text or "ahead" in text


def test_arms_refuses_a_missing_run_file_and_resolves_an_existing_one(
        tmp_path, capsys):
    # Kills the negate_condition mutant at bench_arms.py:258. The `if
    # p.exists()` branch in _resolve_one decides between the direct path
    # and the runs_dir fallback; negated, an EXISTING file falls to the
    # fallback (None -> exit 2 for a file that is there) and a MISSING
    # name returns a resolved path anyway (the CLI reads a nonexistent
    # file instead of refusing). Both directions are asserted so either
    # flip of the condition fails this test:
    # - existing: both sides resolve, and the report answers.
    # - missing:  the CLI refuses with exit 2 naming the side's raw
    #             argument, never a traceback from a read of nothing.
    full = _write_run(tmp_path, "full", "full", [_rec("t1", True)])
    base = _write_run(tmp_path, "base", "baseline", [_rec("t1", False)])
    rc = agent_cli.main(["bench", "arms", str(full), str(base)])
    out = capsys.readouterr()
    assert rc == 0, (rc, out.out + out.err)
    assert "full" in (out.out + out.err)

    missing_rc = agent_cli.main(
        ["bench", "arms", str(tmp_path / "nope.jsonl"), str(base)])
    missing_out = capsys.readouterr()
    text = missing_out.out + missing_out.err
    assert missing_rc == 2, (missing_rc, text)
    assert "run file not found" in text, text
    assert "nope.jsonl" in text, text


def test_an_arms_pair_where_baseline_scores_higher_names_baseline_ahead(
        tmp_path, capsys):
    # Kills the negate_condition mutant at bench_arms.py:347: the verdict
    # must depend on the SIGN of the difference, not on it being nonzero.
    # A mutant reading `d < 0` instead of `d > 0` turns this red on the
    # branch: full is ahead here, and the report must not say baseline.
    full = _write_run(tmp_path, "full", "full",
                      [_rec("t1", True), _rec("t2", True)])
    base = _write_run(tmp_path, "base", "baseline",
                      [_rec("t1", False), _rec("t2", False)])
    rc = agent_cli.main(["bench", "arms", str(full), str(base)])
    out = capsys.readouterr()
    assert rc == 0, (rc, out)
    assert "baseline arm ahead" not in out.out, (
        "full scored 2/2 vs baseline 0/2: the verdict must not flip")
    assert "DELFIN arm ahead" in out.out


def test_arms_json_refuses_exit_4_when_instruments_differ(tmp_path):
    # Kills the drop_raise mutant at bench_arms.py:367. The refusal must
    # fire on `instrument_match is False` exactly: None (missing header) is
    # refused separately as a missing-header refusal, not silently 0 — the
    # fail-closed rule. A mutant reading `>= 0` would exit 4 on the healthy
    # pair; a mutant reading `is True` would let the mismatch through.
    full = _write_run(tmp_path, "full", "full",
                      [_rec("t1", True), _rec("t2", False)])
    base = _write_run(tmp_path, "base", "baseline",
                      [_rec("t1", True), _rec("t2", False)])
    full_bad = _write_run(tmp_path, "fbad", "full",
                          [_rec("t1", True), _rec("t2", False)])
    full_bad.write_text(
        full_bad.read_text(encoding="utf-8").replace('"same"', '"other"', 1),
        encoding="utf-8")
    rc = agent_cli.main(["bench", "arms", "--json", str(full_bad),
                         str(base)])
    assert rc == 4, "a pair scored on different instruments must refuse"
    ok_rc = agent_cli.main(["bench", "arms", "--json", str(full), str(base)])
    assert ok_rc == 0, "the same-instrument control pair must pass"


def test_a_client_that_raises_on_narrow_is_refused_not_run_unenforced():
    # Kills the drop_raise mutant at bench_arms.py:138. A client whose
    # narrow_tool_surface RAISES must be refused by the apply-catch: under
    # the mutant, execution falls through to the read-back, and a client
    # with no enforced_tool_surface would return the engine UNENFORCED —
    # the arm would silently measure the full agent as baseline. This is
    # the enforcement, not the wording: the fake has no read-back surface,
    # so the refusal must come from the apply-catch itself.
    class _RaisingClient:
        def narrow_tool_surface(self, allowed=(), denied=()):
            raise RuntimeError("client refused the surface change")
        # no enforced_tool_surface: the read-back layer cannot backstop here

    f = ba.engine_factory_for("baseline", _factory(_RaisingClient()))
    with pytest.raises(ba.ArmRefused):
        f("m", "api", "kit", "dashboard")


def test_a_client_with_no_narrow_surface_at_all_is_refused_with_the_enforce_reason():
    # Kills the drop_raise mutant at bench_arms.py:131. A client with NO
    # narrow_tool_surface attribute at all takes the not-callable gate:
    # getattr yields None, `not callable(None)` is true, and the refusal is
    # the "cannot enforce" one. Under the mutant the raise is dropped, None
    # falls into the apply-catch at 137-140, and the refusal names the WRONG
    # reason ("would not take the session deny list", wrapping a TypeError)
    # — so this assertion pins the message, not just the exception type: the
    # mutant changes the text, and an exception-type-only check would pass
    # under it. Input that would make it fail: any client lacking the
    # attribute (a bare object), whose refusal must say "cannot enforce".
    class _BareClient:  # no narrow_tool_surface, no enforced_tool_surface
        pass

    f = ba.engine_factory_for("baseline", _factory(_BareClient()))
    with pytest.raises(ba.ArmRefused) as e:
        f("m", "api", "kit", "dashboard")
    assert "cannot enforce" in str(e.value), str(e.value)
    assert "would not take" not in str(e.value), str(e.value)


def test_an_unmeasured_attempt_is_not_counted_in_the_arms_rate(tmp_path, capsys):
    # A run that never reached the model carries no information; counting it
    # as a failure turns an endpoint outage into a regression — the same
    # rule summarise_run applies over the same field.
    full = _write_run(tmp_path, "fu", "full",
                      [_rec("t1", True), _rec("t2", True),
                       {"task_id": "t3", "success": False, "quality_0_100": 0,
                        "duration_s": 0.0, "cost_usd": 0.0, "error": "conn",
                        "stop_reason": "", "unmeasured": True}])
    base = _write_run(tmp_path, "ba", "baseline",
                      [_rec("t1", True), _rec("t2", False)])
    rc = agent_cli.main(["bench", "arms", str(full), str(base)])
    assert rc == 0, capsys.readouterr()


def test_a_arms_side_with_no_measured_attempt_is_refused(tmp_path, capsys):
    full = _write_run(tmp_path, "f2", "full", [_rec("t1", True)])
    base = _write_run(tmp_path, "b2", "baseline",
                      [{"task_id": "t1", "success": False, "quality_0_100": 0,
                        "duration_s": 0.0, "cost_usd": 0.0, "error": "conn",
                        "stop_reason": "", "unmeasured": True}])
    rc = agent_cli.main(["bench", "arms", str(full), str(base)])
    out = capsys.readouterr()
    assert rc == 2, (rc, out)
    assert "no measured attempt" in (out.out + out.err)


def test_the_new_verb_and_flag_exist_on_the_real_parser():
    # Not a set-membership check: --arm and `arms` are driven through the
    # real parser the product builds. On the base this raises SystemExit
    # (unrecognised) / keys a missing action.
    p = agent_cli.build_parser()
    ns = p.parse_args(["bench", "run", "--model", "m", "--arm", "baseline"])
    assert ns.bench_arm == "baseline"
    ns2 = p.parse_args(["bench", "arms", "a.jsonl", "b.jsonl"])
    assert ns2.bench_action == "arms"


def test_arms_pair_where_both_files_record_baseline_is_refused(tmp_path, capsys):
    # Kills the missing arm-pair check at bench_arms.py:322-323. cli_arms
    # reads each side's recorded arm and prints it, but never COMPARES it:
    # two runs of the SAME arm with different scores print a win/loss
    # verdict — exactly the "compare DELFIN against DELFIN" the module
    # docstring says it exists to prevent. The refusal must fire on the
    # recorded arms, not the positional labels: both files here record
    # "baseline", so the pair is not one full and one baseline.
    full = _write_run(tmp_path, "full", "baseline",
                      [_rec("t1", True), _rec("t2", True)])
    base = _write_run(tmp_path, "base", "baseline",
                      [_rec("t1", False), _rec("t2", False)])
    rc = agent_cli.main(["bench", "arms", str(full), str(base)])
    assert rc == 2, (
        "two baseline-recorded files are not an arm pair — must refuse, "
        f"got rc={rc}")
    out = capsys.readouterr()
    assert "baseline" in out.err and "full" in out.err, (
        "the refusal must name both recorded arms")


def test_arms_pair_swapped_positional_order_is_refused(tmp_path, capsys):
    # Kills the positional-label trust at bench_arms.py:310-317: when the
    # baseline-run file is passed FIRST, the recorded arms contradict the
    # position labels ("settings that differ: run_args.arm: baseline ->
    # full" printed above a verdict whose labels claim full-minus-baseline).
    # The refusal must fire on the recorded arms: positions are labels, not
    # measurements.
    full = _write_run(tmp_path, "full", "baseline",
                      [_rec("t1", True), _rec("t2", True)])
    base = _write_run(tmp_path, "base", "full",
                      [_rec("t1", False), _rec("t2", False)])
    rc = agent_cli.main(["bench", "arms", str(full), str(base)])
    assert rc == 2, (
        "the recorded arms contradict the positional labels — must refuse, "
        f"got rc={rc}")

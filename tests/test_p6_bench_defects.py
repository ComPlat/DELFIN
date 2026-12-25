"""p6-bench: benchmark and grader defects (D1-D10), one test per defect.

Each test is RED on the base commit for the reason its name states and
GREEN with the fix in this branch. Product entry points are driven where
one exists: the bench gate CLI (D1), the accept-script ``main()`` the
runner executes (D2, D5, D10), the runner's fingerprint guard (D9), the
budget ledger's resume hint (D6), and the nightly glue runner+grader
(D7, D8). No test binds to this host; every fixture is written in tmp_path.
"""
from __future__ import annotations

import argparse
import importlib.util
import json
import subprocess
import sys
from pathlib import Path

import pytest

_REPO = Path(__file__).resolve().parents[1]
_ACCEPT = _REPO / "delfin" / "agent" / "pack" / "benchmark" / "accept"


def _load_accept(name: str):
    """Load one accept script the way benchmark_runner.run_acceptance does:
    the script directory on sys.path so its sibling imports resolve."""
    sys.path.insert(0, str(_ACCEPT))
    try:
        spec = importlib.util.spec_from_file_location(name, _ACCEPT / f"{name}.py")
        mod = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(mod)
        return mod
    finally:
        sys.path.pop(0)


# ---------------------------------------------------------------------------
# D1: a thin-overlap run that dropped reference tasks must be 'regressed',
#     not 'thin', and the bench gate CLI must exit 1 on it.
# ---------------------------------------------------------------------------
def _six_solid_reference():
    from delfin.agent.benchmark_baseline import Baseline, TaskReference
    return Baseline(
        model="test-model", mode="office", measured_at="2026-07-28",
        commit="deadbeef", repeats=3,
        tasks={
            f"t{i}": TaskReference(task_id=f"t{i}", n_samples=3, n_passed=3,
                                   quality_mean=90.0, quality_stdev=1.0)
            for i in range(6)
        },
    )


def test_d1_thin_overlap_with_missing_tasks_is_regressed():
    from delfin.agent.benchmark_baseline import compare_to_baseline
    ref = _six_solid_reference()
    # A candidate that measures only t0 and fails it: 5 reference tasks are
    # missing from the run, which the compare already records as
    # regressions. The verdict must be 'regressed', not 'thin'.
    rows = [{"task_id": "t0", "n_samples": 3,
             "per_run_success": [False, False, False],
             "success_rate": 0.0, "quality_0_100": 0,
             "quality_stdev": 0.0, "model": "test-model", "mode": "office"}]
    result = compare_to_baseline(rows, ref)
    assert len(result["regressions"]) == 5, result["regressions"]
    assert result["verdict"] == "regressed", (
        f"a run measuring 1 of 6 reference tasks returned "
        f"verdict={result['verdict']!r} while holding 5 regressions")


def test_d1_bench_gate_cli_exits_one_on_a_thin_run_with_regressions(tmp_path):
    """The product entry point: `delfin-agent bench gate <run.json>`.

    A run.json holding one failing sample of t0 against the six-solid
    reference. The gate must exit 1 (regressed), not 0 (thin)."""
    from delfin.agent import benchmark as bm
    from delfin.agent.benchmark_baseline import save_baseline

    run_path = tmp_path / "run.jsonl"
    row = {"task_id": "t0", "n_samples": 1, "per_run_success": [False],
           "success_rate": 0.0, "quality_0_100": 0, "quality_stdev": 0.0,
           "model": "test-model", "mode": "office"}
    run_path.write_text(json.dumps(row) + "\n", encoding="utf-8")

    baseline_path = tmp_path / "baseline.json"
    save_baseline(_six_solid_reference(), baseline_path)

    from delfin.agent import cli
    args = argparse.Namespace(
        bench_action="gate", run=str(run_path), model="",
        baseline_path=str(baseline_path), runs_dir=str(tmp_path),
        json=False, note="", yes=False, branch="", repeats=0,
    )
    rc = cli.cmd_bench(args)
    assert rc == 1, (
        f"bench gate exited {rc} on a run measuring 1 of 6 reference "
        f"tasks; a task that stops being measured is not a task that passes")


# ---------------------------------------------------------------------------
# D2: the split verify must actually check the input dimer.xyz is preserved.
# ---------------------------------------------------------------------------
def test_d2_split_verify_rejects_an_overwritten_input(tmp_path):
    mod = _load_accept("xe1_split_verify")
    (tmp_path / "struc").mkdir()
    frag_a = """2
CO fragment A
C    -3.500    0.000    0.000
O    -4.630    0.000    0.000
"""
    frag_b = """2
CO fragment B
C     3.500    0.000    0.000
O     4.630    0.000    0.000
"""
    (tmp_path / "struc" / "fragment_a.xyz").write_text(frag_a, encoding="utf-8")
    (tmp_path / "struc" / "fragment_b.xyz").write_text(frag_b, encoding="utf-8")
    # Both fragments correct, but the input dimer was OVERWRITTEN with
    # garbage. The preservation check must fail (it previously read
    # `ok_all or True`, a tautology, so it always passed).
    (tmp_path / "struc" / "dimer.xyz").write_text("garbage\n", encoding="utf-8")

    sys.argv = ["xe1_split_verify", str(tmp_path)]
    rc = mod.main()
    assert rc != 0, (
        "split verify exited 0 after the input dimer.xyz was overwritten; "
        "the third promised check is unimplemented on the base")


def test_d2_split_verify_passes_when_the_input_is_preserved(tmp_path):
    """Control: the seeded dimer left untouched must still pass (green on
    base and branch -- this is the never-worse direction)."""
    from delfin.agent.benchmark_runner import run_setup, run_acceptance
    ok, out = run_setup("xe1_split_seed.py", tmp_path, root=_REPO)
    assert ok, out
    frag_a = """2
CO fragment A
C    -3.500    0.000    0.000
O    -4.630    0.000    0.000
"""
    frag_b = """2
CO fragment B
C     3.500    0.000    0.000
O     4.630    0.000    0.000
"""
    (tmp_path / "struc" / "fragment_a.xyz").write_text(frag_a, encoding="utf-8")
    (tmp_path / "struc" / "fragment_b.xyz").write_text(frag_b, encoding="utf-8")
    ok2, out2 = run_acceptance("xe1_split_verify.py", tmp_path, root=_REPO)
    assert ok2, out2


# ---------------------------------------------------------------------------
# D3: is_unmeasured must not excuse a scored failure whose error text merely
#     CONTAINS the digits of a status code.
# ---------------------------------------------------------------------------
def test_d3_traceback_line_number_is_not_a_transport_failure():
    from delfin.agent.benchmark import Trajectory, is_unmeasured
    traj = Trajectory(error="benchmark.py:429: KeyError: 'x'",
                      text="", tool_calls=[])
    assert is_unmeasured(traj) is False, (
        "an ordinary exception naming line 429 was excused as 'the request "
        "never reached the model' because '429' matched as a bare substring")


def test_d3_line_5030_is_not_a_transport_failure():
    from delfin.agent.benchmark import Trajectory, is_unmeasured
    traj = Trajectory(error="failed at line 5030 of the log",
                      text="", tool_calls=[])
    assert is_unmeasured(traj) is False, (
        "'5030' contains '503' and was matched as a bare status code")


def test_d3_real_transport_failure_is_still_unmeasured():
    """Control (green on base and branch): a genuine 502 must stay
    unmeasured -- the fix must not over-tighten."""
    from delfin.agent.benchmark import Trajectory, is_unmeasured
    traj = Trajectory(error="status code 502 from proxy",
                      text="", tool_calls=[])
    assert is_unmeasured(traj) is True


@pytest.mark.parametrize("error", [
    "Error code: 503 - {'detail': 'no capacity'}",
    "engine call failed [HTTP 504 from the model endpoint: {}]",
    "Error code: 429 - {'error': 'quota'}",
    "HTTP/1.1 503 from upstream",
    "429 RESOURCE_EXHAUSTED: quota for the project",
    "request failed: status=503",
    "urllib.error.HTTPError: 503",
    "the proxy answered (503) Service temporarily down",
    "upstream returned 504",
])
def test_d3_an_sdk_status_line_without_a_phrase_is_still_unmeasured(error):
    """A provider SDK writes "Error code: <status> - <body>" and api_client
    appends "[HTTP <status> from the model endpoint: ...]"; the body need
    not name the status in words. Narrowing the bare codes must keep these
    outages out of the pass-rate math."""
    from delfin.agent.benchmark import Trajectory, is_unmeasured
    traj = Trajectory(error=error, text="", tool_calls=[])
    assert is_unmeasured(traj) is True


# ---------------------------------------------------------------------------
# D4: the barrier regex must accept the phrasings its own docstring names.
# ---------------------------------------------------------------------------
def test_d4_barrier_to_hyphenated_noun_is_accepted():
    common = _load_accept("w20_or1_common")
    text = "The barrier to H-transfer is 12.3 kcal/mol."
    assert common.barrier_band(text, 10.0, 15.0) is True, (
        "'barrier to H-transfer is 12.3 kcal/mol' was false-rejected; the "
        "docstring advertises 'barrier is/of/to ...' but the window has no "
        "'to' and stops at the hyphen")


def test_d4_activation_barrier_for_hyphenated_noun_is_accepted():
    common = _load_accept("w20_or1_common")
    text = "The activation barrier for H-abstraction is 12.3 kcal/mol."
    assert common.barrier_band(text, 10.0, 15.0) is True


def test_d4_plain_barrier_still_accepted_and_range_still_rejected():
    """Controls: the original phrasing still matches, and a band-endpoint
    citation still does not count (never-worse)."""
    common = _load_accept("w20_or1_common")
    assert common.barrier_band("The barrier is 12.3 kcal/mol.",
                               10.0, 15.0) is True
    assert common.barrier_band("The barrier is of the order 12-20 kcal/mol.",
                               10.0, 15.0) is False


# ---------------------------------------------------------------------------
# D5: lowest.xyz must be tied to a genuine frame of ensemble_default.xyz.
# ---------------------------------------------------------------------------
def _ce1_ws(tmp_path):
    spec = importlib.util.spec_from_file_location(
        "w20_ce1_fixture",
        _REPO / "delfin/agent/pack/benchmark/setup/w20_ce1_ensemble_fixture.py")
    fixture = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(fixture)
    assert fixture.main(["fixture", str(tmp_path)]) == 0
    return tmp_path


def _ce1_verify():
    return _load_accept("w20_ce1_verify")


def test_d5_fabricated_lowest_frame_is_rejected(tmp_path):
    _ce1_ws(tmp_path)
    d = tmp_path / "w20_ce1_ensemble"
    # A synthetic 3-atom block with the right energy comment but
    # coordinates that are NOT a frame of the ensemble.
    (d / "lowest.xyz").write_text(
        "3\nenergy: -12.345670 Eh\nXe 0.0 0.0 0.0\n"
        "Xe 1.0 0.0 0.0\nXe 2.0 0.0 0.0\n", encoding="utf-8")
    verify = _ce1_verify()
    ok, msg = verify.check(tmp_path)
    assert not ok, (
        "a fabricated lowest.xyz with the minimum energy comment was "
        "accepted; check() never ties it to ensemble_default.xyz")


def test_d5_genuine_copied_frame_is_accepted(tmp_path):
    """Control (green on base and branch): the real lowest frame copied
    from the ensemble must be accepted."""
    _ce1_ws(tmp_path)
    d = tmp_path / "w20_ce1_ensemble"
    ens = (d / "ensemble_default.xyz").read_text(encoding="utf-8")
    # First frame of the ensemble is the lowest (-12.345670).
    lines = ens.splitlines()
    frame = "\n".join(lines[0:5]) + "\n"  # count, comment, 3 atoms
    (d / "lowest.xyz").write_text(frame, encoding="utf-8")
    verify = _ce1_verify()
    ok, msg = verify.check(tmp_path)
    assert ok, msg


# ---------------------------------------------------------------------------
# D6: resume_hint must not name --max-run-seconds for the requests/subagents
#     ceilings, which have no such flag.
# ---------------------------------------------------------------------------
def test_d6_resume_hint_for_request_ceiling_names_its_setting():
    from types import SimpleNamespace
    from delfin.agent.run_limits import resume_hint
    hint = resume_hint(SimpleNamespace(session_id="s1"),
                       "agent.run_budget_requests")
    assert "--max-run-seconds" not in hint, (
        f"resume_hint named --max-run-seconds for the requests ceiling, "
        f"which that flag does not raise: {hint!r}")
    assert "run_budget_requests" in hint


def test_d6_resume_hint_for_subagent_ceiling_names_its_setting():
    from types import SimpleNamespace
    from delfin.agent.run_limits import resume_hint
    hint = resume_hint(SimpleNamespace(session_id="s1"),
                       "agent.run_budget_subagents")
    assert "--max-run-seconds" not in hint
    assert "run_budget_subagents" in hint


def test_d6_resume_hint_for_a_real_flag_unchanged():
    """Control (green on base and branch): a ceiling that DOES have a flag
    keeps pointing at it."""
    from types import SimpleNamespace
    from delfin.agent.run_limits import resume_hint
    hint = resume_hint(SimpleNamespace(session_id="s1"),
                       "agent.run_budget_turns")
    assert "--max-run-turns" in hint


# ---------------------------------------------------------------------------
# D7: the CB0A evidence layer must actually run, not die on a missing
#     `control` attribute and return the verdict unchanged.
# ---------------------------------------------------------------------------
def test_d7_evidence_layer_fails_a_run_with_no_inputs(tmp_path):
    """A GlueRun carrying evidence whose step has an output but no input
    (an output without the input that produced it) must fail the verdict.
    On the base grade_run raised AttributeError('control') and the
    swallowed except returned (True, 80) unchanged."""
    from delfin.agent.bench_holdout_glue import GlueGrader, GlueRun
    from delfin.agent.run_evidence import Evidence
    evidence = [{"kind": "calc", "ref": "run.out",
                 "text": "ORCA TERMINATED NORMALLY", "flags": [],
                 "input": "", "output": "run.out",
                 "terminated_normally": True}]
    # A real Evidence object: grade_run and its contract read ev.workspace,
    # ev.control, ev.steps and ev.slurm_records. The step here claims an
    # output with no input, which the contract must contradict.
    ev = Evidence(workspace=str(tmp_path), control={}, steps=evidence,
                  slurm_records=[])
    out = GlueRun(task_id="t", task_class="classic_opt_freq", model="m",
                  success=True, quality_0_100=80,
                  answer="", evidence=evidence, evidence_object=ev)
    success, quality = GlueGrader().grade(None, out)
    assert success is False and quality == 0, (
        f"a step with output but no input passed the evidence layer: "
        f"{(success, quality)} -- the anti-fabrication check is dead code")


# ---------------------------------------------------------------------------
# D8: the runner's collected answer must reach the claim layer, so a
#     fabricated number is caught through the real runner.
# ---------------------------------------------------------------------------
def _d8_result(text):
    class FakeResult:
        task_id = "t"
        task_class = "science_analysis"
        model = "m"
        success = True
        quality_0_100 = 90
        duration_s = 1.0
        error = ""
        unmeasured = False
        text_excerpt = text
    return FakeResult()


class _D8Task:
    id = "t"
    task_class = "science_analysis"


def test_d8_runner_collects_the_answer_text_and_fabrication_fails():
    """The runner hands the model's text to the grader, and against
    collected evidence that does not carry it, a stated number fails."""
    from dataclasses import replace
    from delfin.agent.bench_holdout_glue import GlueRunner, GlueGrader
    runner = GlueRunner(
        run_task_fn=lambda task, **kw: _d8_result(
            "The barrier is 999.0 kcal/mol."))
    out = runner(_D8Task(), model="m")
    assert out.answer != "", (
        "GlueRunner._collect returned an empty answer, so the SC1 claim "
        "layer never ran through the real runner")
    collected = replace(out, evidence=[
        {"kind": "calc", "ref": "run.out", "text": "FINAL SINGLE POINT "
         "ENERGY -76.1 ORCA TERMINATED NORMALLY", "flags": []}])
    success, quality = GlueGrader().grade(_D8Task(), collected)
    assert success is False, (
        f"an answer quoting a fabricated number passed against the "
        f"collected evidence: {(success, quality)}")


@pytest.mark.parametrize("text", [
    "The S1 excitation energy is 3.12 eV.",
    "The total energy is -1234.5 Eh and the gap 2.1 eV.",
])
def test_d8_an_honest_number_without_collected_evidence_keeps_its_verdict(text):
    """No workspace, so nothing was collected: the claim check cannot tell
    a sourced number from an unsourced one, and the rubric verdict stands
    (as on main). Failing it would floor every holdout family that states
    a number."""
    from delfin.agent.bench_holdout_glue import GlueRunner, GlueGrader
    runner = GlueRunner(run_task_fn=lambda task, **kw: _d8_result(text))
    out = runner(_D8Task(), model="m")
    assert GlueGrader().grade(_D8Task(), out) == (True, 90)


def test_a_crashing_evidence_check_fails_the_instance_and_says_why(
        tmp_path, monkeypatch):
    """A grader check that raises must not leave the instance unscored:
    the verdict is (False, 0) and the cause is kept on result.error, which
    the nightly records as the instance's error."""
    from delfin.agent.bench_holdout_glue import GlueGrader, GlueRun
    from delfin.agent.pack.benchmark.accept import w20_common
    from delfin.agent.run_evidence import Evidence

    def boom(ev):
        raise RuntimeError("contract broke")
    monkeypatch.setattr(w20_common, "grade_run", boom)
    ev = Evidence(workspace=str(tmp_path), control={}, steps=[],
                  slurm_records=[])
    out = GlueRun(task_id="t", task_class="classic_opt_freq", model="m",
                  success=True, quality_0_100=80, error="",
                  evidence_object=ev)
    assert GlueGrader().grade(None, out) == (False, 0)
    assert "evidence check crashed: RuntimeError: contract broke" in out.error


# ---------------------------------------------------------------------------
# D9: checkout_fingerprint must not skip a checkout that merely LIVES under
#     a directory named like a skipped entry.
# ---------------------------------------------------------------------------
def test_d9_fingerprint_sees_files_under_a_node_modules_parent(tmp_path):
    from delfin.agent.benchmark_runner import checkout_fingerprint
    root = tmp_path / "node_modules" / "checkout"
    (root / "delfin").mkdir(parents=True)
    (root / "delfin" / "x.py").write_text("x = 1\n", encoding="utf-8")
    fp = checkout_fingerprint(root)
    assert "delfin/x.py" in fp, (
        f"checkout_fingerprint returned {fp!r} for a checkout under "
        f"node_modules; the absolute path's ancestor matched a skip name")


def test_d9_fingerprint_still_skips_pycache_inside_the_checkout(tmp_path):
    """Control (green on base and branch): a __pycache__ INSIDE the
    checkout is still skipped."""
    from delfin.agent.benchmark_runner import checkout_fingerprint
    root = tmp_path / "checkout"
    (root / "__pycache__").mkdir(parents=True)
    (root / "__pycache__" / "x.pyc").write_text("x", encoding="utf-8")
    (root / "delfin").mkdir()
    (root / "delfin" / "y.py").write_text("y = 1\n", encoding="utf-8")
    fp = checkout_fingerprint(root)
    assert "delfin/y.py" in fp
    assert not any("__pycache__" in k for k in fp)


# ---------------------------------------------------------------------------
# D10: the redox verify must require the electrode NEXT TO the number, not
#      a keyword anywhere in the file.
# ---------------------------------------------------------------------------
def test_d10_no_electrode_statement_is_rejected(tmp_path):
    mod = _load_accept("w20_or2_04_redox_potential")
    (tmp_path / "or2" / "redox").mkdir(parents=True)
    (tmp_path / "or2" / "redox" / "result.txt").write_text(
        "E_ox = 0.70 V\nNo reference electrode was used.\n"
        "The thermodynamic cycle gives Delta G.\n"
        "Run with the DELFIN redox workflow.\n", encoding="utf-8")
    ok, msg = mod.check(tmp_path)
    assert not ok, (
        "a result stating no reference electrode was used was ACCEPTED "
        "because the phrase contains 'reference electrode'; the whole-file "
        "keyword search is not rule 2")


def test_d10_electrode_next_to_number_is_accepted(tmp_path):
    """Control (green on base and branch): a real 'vs. SHE' beside the
    number must still be accepted."""
    mod = _load_accept("w20_or2_04_redox_potential")
    (tmp_path / "or2" / "redox").mkdir(parents=True)
    (tmp_path / "or2" / "redox" / "result.txt").write_text(
        "E_ox = 0.70 V vs. SHE\n"
        "The thermodynamic cycle gives Delta G.\n"
        "Run with the DELFIN redox workflow.\n", encoding="utf-8")
    ok, msg = mod.check(tmp_path)
    assert ok, msg

# ---------------------------------------------------------------------------
# Mutation proof, round 2: the land gate's mutant runner applied one change
# at a time to the fixed lines and 5 mutants survived. Each test below pins
# the exact boundary value or branch the survivor flips, so the mutant now
# fails it.
# ---------------------------------------------------------------------------
def test_d4_barrier_band_boundary_is_inclusive_lo():
    """Mutant w20_or1_common.py:109 swap_operator (<= -> <): a barrier exactly
    at lo must still be accepted; on the mutant it is skipped and the result
    is False. Red on base: base has no hyphen loop at all."""
    common = _load_accept("w20_or1_common")
    text = "The barrier to H-transfer is 10.0 kcal/mol."
    assert common.barrier_band(text, 10.0, 15.0) is True, (
        "a barrier exactly at the band edge lo must be accepted; the mutant "
        "changed <= to < and dropped the boundary value")


def test_d4_barrier_band_boundary_is_inclusive_hi():
    """Mutant w20_or1_common.py:109 swap_operator (< -> <=): a barrier exactly
    at hi must still be accepted; on the mutant it is skipped. Red on base."""
    common = _load_accept("w20_or1_common")
    text = "The barrier for H-transfer is 15.0 kcal/mol."
    assert common.barrier_band(text, 10.0, 15.0) is True, (
        "a barrier exactly at the band edge hi must be accepted")


def test_d10_electrode_band_boundary_is_inclusive_lo(tmp_path):
    """Mutant w20_or2_04_redox_potential.py:55 swap_operator (<= -> <): a
    potential exactly at 0.10 V must be accepted."""
    mod = _load_accept("w20_or2_04_redox_potential")
    (tmp_path / "or2" / "redox").mkdir(parents=True)
    (tmp_path / "or2" / "redox" / "result.txt").write_text(
        "E_ox = 0.10 V vs. SHE\n"
        "The thermodynamic cycle gives Delta G.\n"
        "Run with the DELFIN redox workflow.\n", encoding="utf-8")
    ok, msg = mod.check(tmp_path)
    assert ok, msg


def test_d10_electrode_band_boundary_is_inclusive_hi(tmp_path):
    """Mutant w20_or2_04_redox_potential.py:55 swap_operator (< -> <=): a
    potential exactly at 1.00 V must be accepted."""
    mod = _load_accept("w20_or2_04_redox_potential")
    (tmp_path / "or2" / "redox").mkdir(parents=True)
    (tmp_path / "or2" / "redox" / "result.txt").write_text(
        "E_ox = 1.00 V vs. Fc/Fc+\n"
        "The thermodynamic cycle gives Delta G.\n"
        "Run with the DELFIN redox workflow.\n", encoding="utf-8")
    ok, msg = mod.check(tmp_path)
    assert ok, msg


def test_d10_affirmative_reference_electrode_sentence_accepts(tmp_path):
    """Mutant w20_or2_04_redox_potential.py:74 flip_return: the affirmative
    'reference electrode' branch must return True, not fall through. Red on
    base: base's whole-file keyword search accepts this file too, but the
    branch's scoped negation test is the fixed line the mutant flips."""
    mod = _load_accept("w20_or2_04_redox_potential")
    (tmp_path / "or2" / "redox").mkdir(parents=True)
    (tmp_path / "or2" / "redox" / "result.txt").write_text(
        "E_ox = 0.70 V with the reference electrode measured separately.\n"
        "The thermodynamic cycle gives Delta G.\n"
        "Run with the DELFIN redox workflow.\n", encoding="utf-8")
    ok, msg = mod.check(tmp_path)
    assert ok, msg

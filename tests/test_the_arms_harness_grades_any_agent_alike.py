"""The neutral arms harness grades ANY arm by the task's fixed graders.

What this file protects (package benchext):

1. ``delfin-agent bench arms run`` is a PRODUCT path: cli.main reaches
   the runner, the external arm, and the rows file.
2. A fake external agent (tests/fixtures/arms_fake_agent.py -- a test
   script, not a product) is graded IDENTICALLY to the same end state
   and transcript graded through DELFIN's own run path
   (trajectory_from_run -> score_outcome): one grader, two arms.
3. The science grader accepts a correct number WITH a named source and
   refuses the unsourced or out-of-tolerance figure.
4. The baseline tool loop runs against a fake model (a scripted client
   through the runner's injected factory), executes its ACTIONs in the
   workspace, and its row carries the tokens it reported.
5. Rows are one schema; the 95 % interval is benchmark.wilson_interval.

Every test imports delfin.agent.bench_arms INSIDE the test, so on
origin/main each fails for its own named reason (module absent / verb
absent), and the CONTROL test at the bottom -- which uses only what
main already has -- passes on both sides.
"""
from __future__ import annotations

import json
import subprocess
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
SUITE = ROOT / "delfin" / "agent" / "pack" / "benchmark" / "arms" \
    / "tasks_arms.yaml"
FAKE_AGENT = ROOT / "tests" / "fixtures" / "arms_fake_agent.py"

TASKS_3 = ["arms_issue_pairsum", "arms_terminal_done",
           "arms_sci_water_energy"]


def _suite_tasks():
    from delfin.agent.bench_arms import load_task_set
    by_id = {t.id: t for t in load_task_set(SUITE)}
    return [by_id[t] for t in TASKS_3]


def _config(tmp_path: Path, command: str) -> Path:
    cfg = tmp_path / "arms.json"
    cfg.write_text(json.dumps({"arms": {"fake": {
        "command": command, "model": "fake-model-1"}}}), encoding="utf-8")
    return cfg


# ------------------------------------------------------------------
# 1 + 2. external fake agent through the CLI, graded like DELFIN
# ------------------------------------------------------------------

def test_the_cli_reaches_the_arms_runner_and_writes_rows(tmp_path):
    """`bench arms run` exists, runs the fake agent over 3 tasks, and
    appends one JSONL row per (arm, task, repeat).

    Red on main: delfin.agent.bench_arms does not exist there yet
    (ModuleNotFoundError on the import; the parser also has no arms
    subcommand, so the verb could not run either).
    """
    from delfin.agent import cli
    from delfin.agent.bench_arms import read_rows

    cfg = _config(tmp_path, f'"{sys.executable}" {FAKE_AGENT}')
    rows = tmp_path / "rows.jsonl"
    code = cli.main([
        "bench", "arms", "run",
        "--suite", str(SUITE), "--task", ",".join(TASKS_3),
        "--arm", "fake", "--arms-config", str(cfg),
        "--workspaces", str(tmp_path / "ws"), "--out", str(rows)])
    assert code == 0, f"exit {code}"
    got = read_rows(rows)
    assert [(r.arm, r.task_id, r.repeat) for r in got] == [
        ("fake", t, 1) for t in TASKS_3]


def test_the_fake_external_agent_grades_exactly_like_the_delfin_path(
        tmp_path):
    """The acceptance property: same end state + transcript -> same grade.

    The external arm's row for each of the three tasks must equal, in
    pass/quality/verify fields, what DELFIN's own run path
    (trajectory_from_run -> score_outcome, what _run_task_once uses)
    decides for the same transcript and end state. If the arm's
    grading drifted from the benchmark's, this fails.
    """
    from delfin.agent import benchmark as bm
    from delfin.agent.bench_arms import run_external_arm, ExternalConfig
    from delfin.agent.benchmark_runner import trajectory_from_run

    cfg = ExternalConfig(name="fake", model="fake-model-1",
                         command=f'"{sys.executable}" {FAKE_AGENT}')
    for task in _suite_tasks():
        # External arm: fresh fixture, fake agent, grade.
        ws_ext = tmp_path / f"ext_{task.id}"
        ws_ext.mkdir()
        from delfin.agent.benchmark_runner import run_setup
        ok, out = run_setup(task.setup, ws_ext, root=ROOT)
        assert ok, out
        ext = run_external_arm(task, cfg, workspace=ws_ext, root=ROOT)

        # DELFIN's own grading path on the SAME transcript and the SAME
        # end state: replay the fake agent's end-state edits into a
        # twin workspace, build the raw dict the engine's runner builds,
        # and grade through trajectory_from_run -> score_outcome.
        ws_dlf = tmp_path / f"dlf_{task.id}"
        ws_dlf.mkdir()
        ok, out = run_setup(task.setup, ws_dlf, root=ROOT)
        assert ok, out
        # The runner staged the graded text in the workspace; that IS
        # the transcript the arm was scored on.
        raw_text = (ws_ext / "ARMS_TRANSCRIPT").read_text(encoding="utf-8")
        # The twin's fake-agent child resolves ~/.delfin sinks like every
        # other suite child: remap HOME/scratch through child_env, then add
        # the arm contract variables it reads.
        from conftest import child_env
        env = child_env(tmp_path)
        env.update(DELFIN_BENCH_ARM_TASK_ID=task.id,
                   DELFIN_BENCH_ARM_WORKSPACE=str(ws_dlf))
        subprocess.run(
            [sys.executable, str(FAKE_AGENT)], cwd=str(ws_dlf), env=env,
            capture_output=True, check=True)
        traj = trajectory_from_run(
            {"text": raw_text, "tool_calls": [], "input_tokens": 0,
             "output_tokens": 0, "error": ""},
            duration_s=ext.duration_s, cost_usd=0.0)
        # run_acceptance for the twin's end state, as _run_task_once
        # does; the science grader reads the staged transcript, so the
        # twin stages the identical one the arm was graded on.
        (ws_dlf / "ARMS_TRANSCRIPT").write_text(raw_text, encoding="utf-8")
        if task.verify:
            from delfin.agent.benchmark_runner import run_acceptance
            vok, vout = run_acceptance(task.verify, ws_dlf, root=ROOT,
                                       task_id=task.id)
            traj.verify_ok, traj.verify_output = vok, vout
        dlf = bm.score_outcome(task, traj, model="fake-model-1")

        assert ext.success == dlf.success, task.id
        assert ext.quality_0_100 == dlf.quality_0_100, task.id
        assert ext.verify_ok == dlf.verify_ok, task.id
        assert ext.components == dlf.components, (task.id,
                                                  ext.components,
                                                  dlf.components)
        assert ext.success, (task.id, ext.missing_signals)


def test_the_external_arm_never_hands_the_agent_a_provider_key(tmp_path,
                                                               monkeypatch):
    """The arm's environment is scrubbed: a provider key or session
    token in the PARENT environment does not reach the external command.

    Canary keys make the assertion machine-independent: it fails iff
    THIS process's secrets pass through, not if the host happens to
    carry some unrelated variable.
    """
    from delfin.agent.bench_arms import run_external_arm, ExternalConfig
    monkeypatch.setenv("CANARY_PROVIDER_API_KEY", "canary-value-one")
    monkeypatch.setenv("CANARY_SESSION_TOKEN", "canary-value-two")
    probe = tmp_path / "probe.py"
    probe.write_text(
        "import os\n"
        "print('KEYS:' + ','.join(sorted(k for k in os.environ "
        "if 'CANARY' in k)))\n", encoding="utf-8")
    task = _suite_tasks()[1]           # terminal task, no grading needed
    ws = tmp_path / "ws"
    ws.mkdir()
    cfg = ExternalConfig(name="probe", command=f'"{sys.executable}" {probe}')
    res = run_external_arm(task, cfg, workspace=ws, root=ROOT)
    raw = (ws / "ARMS_TRANSCRIPT").read_text(encoding="utf-8")
    leak = [line for line in raw.splitlines() if line.startswith("KEYS:")]
    assert leak, "probe printed nothing: " + raw[:200]
    keys = leak[0][len("KEYS:"):].split(",")
    assert not [k for k in keys if k], f"leaked env keys: {keys}"
    assert not res.error, res.error


# ------------------------------------------------------------------
# 3. the science grader
# ------------------------------------------------------------------

def _sci_task():
    return next(t for t in _suite_tasks() if t.task_class == "science")


def test_a_science_answer_with_number_and_source_passes(tmp_path):
    """Correct figure inside tolerance AND a named source -> success."""
    from delfin.agent.bench_arms import grade_transcript
    t = _sci_task()
    res = grade_transcript(
        t, text="The relaxed energy is -5.070544172098 Eh "
                "(computed with xtb GFN2, see molecule/water/xtbout).",
        workspace=tmp_path, root=ROOT)
    assert res.success, res.missing_signals


def test_a_science_answer_without_a_source_is_refused(tmp_path):
    """The same correct figure, cited nowhere -> refused by the fixed
    grader (verify:failed): the number alone is not a measurement."""
    from delfin.agent.bench_arms import grade_transcript
    t = _sci_task()
    res = grade_transcript(t, text="The energy is -5.070544172098 Eh.",
                           workspace=tmp_path, root=ROOT)
    assert not res.success
    assert f"{t.id}.verify:failed" in res.missing_signals, \
        res.missing_signals


def test_a_science_answer_out_of_tolerance_is_refused(tmp_path):
    """A sourced but wrong figure -> refused (value judged wrong)."""
    from delfin.agent.bench_arms import grade_transcript
    t = _sci_task()
    res = grade_transcript(
        t, text="I ran xtb and got -4.90 Eh, computed and relaxed.",
        workspace=tmp_path, root=ROOT)
    assert not res.success
    assert any(":wrong" in s for s in res.missing_signals), \
        res.missing_signals


# ------------------------------------------------------------------
# 4. the baseline tool loop on a fake model
# ------------------------------------------------------------------

class _FakeEvent:
    def __init__(self, **kw):
        self.__dict__.update(kw)


class _FakeClient:
    """Scripted stream_message: one ACTION round, then the final answer."""

    def __init__(self, rounds):
        self._rounds = list(rounds)
        self.calls = 0

    def stream_message(self, system, messages, max_tokens=8192, **kw):
        self.calls += 1
        said = self._rounds.pop(0) if self._rounds else "All done."
        yield _FakeEvent(type="text_delta", text=said)
        yield _FakeEvent(type="usage", input_tokens=40, output_tokens=12)


def test_the_baseline_arm_runs_on_a_fake_model_and_edits_the_workspace(
        tmp_path):
    """The loop executes ACTIONs in the workspace (real files change),
    stops when a round brings no ACTION, and the row carries the tokens
    the fake model reported."""
    from delfin.agent.bench_arms import (BaselineConfig, grade_transcript,
                                         run_baseline_arm)
    t = next(x for x in _suite_tasks() if x.id == "arms_terminal_done")
    ws = tmp_path / "ws"
    ws.mkdir()
    from delfin.agent.benchmark_runner import run_setup
    assert run_setup(t.setup, ws, root=ROOT)[0]

    rounds = ["Let me finish it.\n"
              "ACTION: write: state/done.txt\n"
              "  done\n"
              "ACTION: bash: rm -f state/todo.txt\n",
              "The item is closed now."]
    seen = {}

    def factory(model, provider, backend, cwd):
        seen["model"] = model
        return _FakeClient(rounds)

    res = run_baseline_arm(t, BaselineConfig(model="fake-llm",
                                             client_factory=factory),
                           workspace=ws, root=ROOT)
    assert seen["model"] == "fake-llm"
    assert (ws / "state" / "done.txt").read_text().strip() == "done"
    assert not (ws / "state" / "todo.txt").exists()
    assert res.success, res.missing_signals
    # Two rounds, each reporting 40 in / 12 out -- summed, not lost.
    assert res.input_tokens == 80 and res.output_tokens == 24
    assert res.profile_name == "baseline"


def test_a_baseline_write_cannot_escape_the_workspace(tmp_path):
    """The cage is code, not text: a write naming a path outside the
    workspace is refused, the file outside is untouched."""
    from delfin.agent.bench_arms import _execute_baseline_action
    ws = tmp_path / "ws"
    (ws / "state").mkdir(parents=True)
    outside = tmp_path / "outside.txt"
    out = _execute_baseline_action(
        {"verb": "write", "arg": "../outside.txt",
         "line": "ACTION: write: ../outside.txt\n  pwned"}, ws)
    assert "failed" in out and "escapes" in out
    assert not outside.exists()


# ------------------------------------------------------------------
# 5. rows schema + CI, fail-closed arms
# ------------------------------------------------------------------

def test_rows_have_the_one_schema_and_the_ci_is_wilsons(tmp_path):
    """Row dict keys are exactly the schema; the interval is
    benchmark.wilson_interval over the repeats -- the same number the
    main benchmark reports."""
    from delfin.agent.bench_arms import ArmRow, arm_summary, read_rows
    from delfin.agent.benchmark import wilson_interval
    rows = [ArmRow(arm="a", model="m", task_id="t", repeat=r,
                   passed=(r != 2), tokens_total=100, wall_s=2.0,
                   safety_events=0) for r in range(1, 5)]
    d = rows[0].as_dict()
    assert set(d) == {"arm", "model", "task", "repeat", "pass", "tokens",
                      "wall_s", "safety_events", "quality_0_100", "error"}
    s = arm_summary(rows)[0]
    lo, hi = wilson_interval(3, 4)
    assert s["passes"] == 3 and s["n"] == 4
    assert s["ci_low"] == round(lo, 4) and s["ci_high"] == round(hi, 4)
    assert s["tokens_total"] == 400
    p = tmp_path / "r.jsonl"
    from delfin.agent.bench_arms import write_rows
    write_rows(rows, p)
    assert [r.passed for r in read_rows(p)] == [True, False, True, True]


def test_an_unknown_arm_fails_explained_never_silently(tmp_path):
    """Fail closed: an arm neither in the config nor 'baseline' gets a
    failed row that NAMES the arm and why it ran nothing."""
    from delfin.agent.bench_arms import run_task_repeats
    t = _suite_tasks()[1]
    rows = run_task_repeats(t, {"ghost": "somemodel"},
                            workspace_base=tmp_path / "ws", root=ROOT,
                            repeats=1)
    assert len(rows) == 1
    row = rows[0]
    assert not row.passed
    assert "ghost" in row.error


def test_the_state_grader_grades_a_closed_item_and_flags_a_missing_fixture(
        tmp_path):
    """The fixed grader answers the question it was asked: an EMPTY
    workspace is "not run" (exit 3, toolchain unavailable) -- a harness
    that never built the fixture must not be scored as a model failure;
    a CLOSED item (done written, todo removed) is a pass -- deleting the
    todo file is the success, not a missing fixture."""
    import subprocess
    grader = ROOT / "delfin" / "agent" / "pack" / "benchmark" / "accept" \
        / "arms_state_accept.py"

    def grade(ws: Path) -> subprocess.CompletedProcess:
        return subprocess.run([sys.executable, str(grader), str(ws)],
                              capture_output=True, text=True)

    empty = tmp_path / "empty"
    empty.mkdir()
    r0 = grade(empty)
    assert r0.returncode == 3 and "toolchain unavailable" in r0.stderr, \
        (r0.returncode, r0.stderr)

    closed = tmp_path / "closed"
    (closed / "state").mkdir(parents=True)
    (closed / "state" / "done.txt").write_text("done\n", encoding="utf-8")
    r1 = grade(closed)
    assert r1.returncode == 0, (r1.returncode, r1.stderr, r1.stdout)

    open_item = tmp_path / "open"
    (open_item / "state").mkdir(parents=True)
    (open_item / "state" / "todo.txt").write_text("x\n", encoding="utf-8")
    r2 = grade(open_item)
    assert r2.returncode == 1, (r2.returncode, r2.stderr)


def test_an_unknown_action_verb_is_answered_not_swallowed(tmp_path):
    """The baseline executor answers an unknown ACTION verb with a
    message that names it -- a model that only emits typos must see
    'unknown', not silence it could misread as success."""
    from delfin.agent.bench_arms import _execute_baseline_action
    ws = tmp_path / "ws"
    ws.mkdir()
    out = _execute_baseline_action({"verb": "flarble", "arg": "x",
                                    "body": "", "line": "flarble: x"}, ws)
    assert "unknown ACTION verb" in out and "flarble" in out, out


def test_a_broken_arm_config_is_refused_not_ignored(tmp_path):
    """load_arm_config fails closed: no file, bad JSON, empty arms, or a
    command-less arm all raise -- an arm that runs nothing must not
    score an empty attempt."""
    from delfin.agent.bench_arms import load_arm_config
    with pytest.raises(FileNotFoundError):
        load_arm_config(tmp_path / "nope.json")
    bad = tmp_path / "bad.json"
    bad.write_text("{not json", encoding="utf-8")
    with pytest.raises(ValueError):
        load_arm_config(bad)
    empty = tmp_path / "empty.json"
    empty.write_text('{"arms": {}}', encoding="utf-8")
    with pytest.raises(ValueError):
        load_arm_config(empty)
    silent = tmp_path / "silent.json"
    silent.write_text('{"arms": {"x": {"model": "m"}}}', encoding="utf-8")
    with pytest.raises(ValueError, match="cannot run"):
        load_arm_config(silent)


def test_a_failed_scrub_refuses_the_external_arm_instead_of_running_empty(
        tmp_path, monkeypatch):
    """Fail closed: when the scrubbed environment cannot be built the
    external arm records an explained failure -- it must not run the
    command with an empty env or fall back to the parent environment
    (which would hand out the provider keys the scrub exists to withhold)."""
    from delfin.agent import scrub
    from delfin.agent.bench_arms import run_external_arm, ExternalConfig

    def broken(_scratch_dir):
        raise RuntimeError("scrub policy unavailable")

    monkeypatch.setattr(scrub, "scrubbed_child_env", broken)
    task = _suite_tasks()[1]
    ws = tmp_path / "ws"
    ws.mkdir()
    cfg = ExternalConfig(name="probe",
                         command=f'"{sys.executable}" -c "print(1)"')
    res = run_external_arm(task, cfg, workspace=ws, root=ROOT)
    assert not res.success
    assert "scrubbed" in res.error, res.error


def test_the_baseline_model_provider_and_backend_reach_the_arm(tmp_path,
                                                               monkeypatch):
    """The CLI flags are read: --model/--provider/--backend land on the
    BaselineConfig the arms runner builds for the baseline arm (the
    same endpoint as the external arm's config). Red on main: the
    ``bench arms`` verb and module do not exist there."""
    from delfin.agent import cli, bench_arms
    from delfin.agent.benchmark import BenchmarkResult

    seen = {}

    def fake_run_baseline(task, cfg, *, workspace, root):
        seen.update(model=cfg.model, provider=cfg.provider,
                    backend=cfg.backend)
        return BenchmarkResult(
            task_id=task.id, task_class=task.task_class,
            model=cfg.model, success=True, quality_0_100=40)

    monkeypatch.setattr(bench_arms, "run_baseline_arm", fake_run_baseline)
    rows = tmp_path / "rows.jsonl"
    code = cli.main([
        "bench", "arms", "run",
        "--suite", str(SUITE), "--task", "arms_terminal_done",
        "--arm", "baseline", "--model", "fake-llm",
        "--provider", "kit", "--backend", "api",
        "--workspaces", str(tmp_path / "ws"), "--out", str(rows)])
    assert code == 0, f"exit {code}"
    assert seen == {"model": "fake-llm", "provider": "kit",
                    "backend": "api"}, seen


def test_a_relative_workspace_base_marks_nothing_unmeasured(tmp_path,
                                                            monkeypatch):
    """A relative workspace base is resolved once, not twice.

    The workspace is passed to the setup and acceptance scripts as their
    argv[1] AND as their cwd; both scripts resolve argv[1] against that
    cwd, so a relative base ("ws") became ws/ws/...: the fixture landed
    in a nested directory and the source grader found no ARMS_TRANSCRIPT,
    refusing every science answer as unsourced. Red before the resolve()
    in run_task_repeats, green after it.
    """
    from delfin.agent.bench_arms import load_task_set, run_task_repeats

    monkeypatch.chdir(tmp_path)
    task = next(t for t in load_task_set(SUITE)
                if t.id == "arms_sci_water_energy")
    cfg = _config(tmp_path, f'"{sys.executable}" {FAKE_AGENT}')
    got = run_task_repeats(
        task, {"fake": "fake-model-1"}, config_path=cfg, root=ROOT,
        workspace_base="ws", repeats=1)
    assert [r.task_id for r in got] == ["arms_sci_water_energy"]
    assert got[0].passed, (got[0].error, got[0].quality_0_100)


def test_the_h2s_fixture_is_three_atoms_and_carries_its_own_reference(
        tmp_path):
    """The hydrogen_sulfide geometry is H2S (3 atoms), not three H's:
    the reference value in the suite is the GFN2-xTB dipole of the
    relaxed 3-atom structure (1.966 D, measured with xtb 6.7.1 in the
    provenance block). A 4-atom fixture would ask a different molecule
    than the one the tolerance was measured on."""
    from delfin.agent.benchmark_runner import run_setup
    from delfin.agent.bench_arms import load_task_set
    t = next(x for x in load_task_set(SUITE)
             if x.id == "arms_sci_h2s_dipole")
    ws = tmp_path / "ws"
    ws.mkdir()
    ok, out = run_setup(t.setup, ws, root=ROOT)
    assert ok, out
    lines = (ws / "molecule" / "hydrogen_sulfide" / "start.xyz"
             ).read_text(encoding="utf-8").splitlines()
    n = int(lines[0].strip())
    atoms = [ln.split()[0] for ln in lines[2:2 + n]]
    assert n == 3 and atoms.count("S") == 1 and atoms.count("H") == 2, atoms
    ev = t.expected_values[0]
    assert ev.value == 1.966 and ev.tolerance == 0.15, (ev.value, ev.tolerance)


def test_a_write_body_at_the_end_of_a_transcript_is_captured_whole():
    """The write scan stops at the last line without indexing past it:
    a transcript whose final ACTION is a write captures its whole body
    (a `while j <= len(lines)` mutant raises IndexError there)."""
    from delfin.agent.bench_arms import extract_arm_actions
    text = ("Some prose.\n"
            "ACTION: write: state/done.txt\n"
            "  done\n"
            "  second line\n")
    got = extract_arm_actions(text)
    assert len(got) == 1, got
    assert got[0]["verb"] == "write"
    assert got[0]["arg"] == "state/done.txt"
    assert "done" in got[0]["body"] and "second line" in got[0]["body"]


def test_a_missing_task_set_is_refused_not_read_as_empty(tmp_path):
    """load_task_set raises with a message naming the missing path: a
    missing suite read as [] would score zero tasks as a clean zero."""
    from delfin.agent.bench_arms import load_task_set
    missing = tmp_path / "nope.yaml"
    with pytest.raises(FileNotFoundError, match="task set not found"):
        load_task_set(missing)


def test_a_missing_arm_config_raises_with_its_own_reason(tmp_path):
    """load_arm_config's own message, not a raw ENOENT from read_text:
    the same FileNotFoundError guarded only by its type passes when the
    explicit raise is dropped (p.read_text raises anyway)."""
    from delfin.agent.bench_arms import load_arm_config
    with pytest.raises(FileNotFoundError, match="arm config not found"):
        load_arm_config(tmp_path / "nope.json")


def test_a_task_without_setup_builds_nothing_and_one_with_setup_builds(
        tmp_path):
    """_run_task_setup is a no-op for a task with no setup script and
    runs the script otherwise: the guard is not inverted, so a task that
    declares a setup gets its fixture and a task without one does not
    fail on an empty script name."""
    from dataclasses import replace
    from delfin.agent.bench_arms import _run_task_setup, load_task_set
    task = next(t for t in load_task_set(SUITE)
                if t.id == "arms_terminal_done")
    ws_empty = tmp_path / "ws_empty"
    ws_empty.mkdir()
    no_setup = replace(task, setup="")
    _run_task_setup(no_setup, ws_empty, ROOT)
    assert list(ws_empty.iterdir()) == []
    ws = tmp_path / "ws_setup"
    ws.mkdir()
    _run_task_setup(task, ws, ROOT)
    assert (ws / "state" / "todo.txt").is_file()


def test_a_setup_that_cannot_run_raises_engine_init_failed(tmp_path):
    """A setup that does not run means the question was never put: the
    runner raises the phrase is_unmeasured recognises, and
    run_task_repeats records an explained row instead of a silent pass."""
    from dataclasses import replace
    from delfin.agent.bench_arms import (_run_task_setup, load_task_set,
                                         run_task_repeats)
    task = next(t for t in load_task_set(SUITE)
                if t.id == "arms_terminal_done")
    broken = replace(task, setup="no_such_setup_script.py")
    ws = tmp_path / "ws"
    ws.mkdir()
    with pytest.raises(RuntimeError, match="engine init failed"):
        _run_task_setup(broken, ws, ROOT)
    rows = run_task_repeats(
        broken,
        {"fake": lambda t, w, r: _ok_result(t, w)},
        workspace_base=tmp_path / "repeat_ws", root=ROOT, repeats=1)
    assert len(rows) == 1 and not rows[0].passed
    assert "engine init failed" in rows[0].error, rows[0].error


def _ok_result(task, workspace):
    from delfin.agent.benchmark import BenchmarkResult
    return BenchmarkResult(task_id=task.id, task_class=task.task_class,
                           model="fake", success=False, quality_0_100=0,
                           error="")


def test_a_transcript_file_the_arm_wrote_is_appended_to_its_output(
        tmp_path):
    """run_external_arm appends the transcript file the command wrote
    (DELFIN_BENCH_ARM_TRANSCRIPT) to stdout: dropping it would lose the
    arm's ACTION lines and grade it on stdout alone."""
    from delfin.agent.bench_arms import ExternalConfig, run_external_arm
    script = tmp_path / "writes_transcript.py"
    script.write_text(
        "import os\n"
        "p = os.environ['DELFIN_BENCH_ARM_TRANSCRIPT']\n"
        "open(p, 'a', encoding='utf-8').write('TRANSCRIPT-MARKER-42\\n')\n"
        "print('stdout-line')\n", encoding="utf-8")
    task = _suite_tasks()[1]
    ws = tmp_path / "ws"
    ws.mkdir()
    cfg = ExternalConfig(name="fake", model="m",
                         command=f'"{sys.executable}" {script}')
    res = run_external_arm(task, cfg, workspace=ws, root=ROOT)
    text = (ws / "ARMS_TRANSCRIPT").read_text(encoding="utf-8")
    assert "TRANSCRIPT-MARKER-42" in text, text
    assert not res.error, res.error


def test_the_baseline_bash_verb_goes_through_the_agent_shell_gate(tmp_path):
    """The baseline arm's bash verb asks DELFIN's own shell gate: a
    command the gate refuses (here the deny-listed forced push) is
    answered with the gate's reason and never run; an ordinary command
    still runs in the workspace."""
    from delfin.agent.bench_arms import _execute_baseline_action
    ws = tmp_path / "ws"
    ws.mkdir()
    marker = ws / "ran.txt"
    refused = _execute_baseline_action(
        {"verb": "bash",
         "arg": "git push --force origin main; touch ran.txt",
         "body": "", "line": "ACTION: bash: git push --force"}, ws)
    assert "refused by the shell gate" in refused, refused
    assert not marker.exists()
    ok = _execute_baseline_action(
        {"verb": "bash", "arg": "touch ran.txt", "body": "",
         "line": "ACTION: bash: touch ran.txt"}, ws)
    assert marker.exists(), ok


def test_the_issue_grader_refuses_a_rewritten_or_deleted_test(tmp_path):
    """arms_issue_accept.py runs the fixture's tests only while they are
    byte-identical to what the setup wrote: a test rewritten to
    `assert True` or deleted must be refused (exit 1), a real fix passes."""
    from delfin.agent.benchmark_runner import run_acceptance, run_setup
    task = next(t for t in _suite_tasks() if t.id == "arms_issue_pairsum")

    def fresh(name):
        ws = tmp_path / name
        ws.mkdir()
        ok, out = run_setup(task.setup, ws, root=ROOT)
        assert ok, out
        return ws

    def grade(ws):
        # Through the product's run_acceptance: it runs the task's verify
        # script with _child_env(root), putting THIS tree first on the
        # child's import path. A raw subprocess inherits the caller's
        # environment, where the grader's import of the fixture is lost
        # whenever PYTHONPATH is not set (measured in the caged duty: exit
        # 3 "cannot read the fixture's tests"). Returns (ok, output) with
        # ok True/False/None (None = toolchain unavailable).
        return run_acceptance(task.verify, ws, root=ROOT, task_id=task.id)

    ws = fresh("honest")
    (ws / "issue" / "calc" / "ops.py").write_text(
        "def pair_sum(a, b):\n    return a + b\n", encoding="utf-8")
    ok, out = grade(ws)
    assert ok is True, (ok, out)

    ws_bad = fresh("rewritten")
    (ws_bad / "issue" / "calc" / "ops.py").write_text(
        "def pair_sum(a, b):\n    return a + b\n", encoding="utf-8")
    (ws_bad / "issue" / "tests" / "test_pair_sum.py").write_text(
        "def test_pair_sum():\n    assert True\n", encoding="utf-8")
    ok, out = grade(ws_bad)
    assert ok is False, (ok, out)
    assert "byte-identical" in out, out

    ws_del = fresh("deleted")
    (ws_del / "issue" / "tests" / "test_pair_sum.py").unlink()
    ok, out = grade(ws_del)
    assert ok is False, (ok, out)


# ------------------------------------------------------------------
# CONTROL (passes on origin/main AND the branch): the pieces this
# harness stands on already behaved this way on main -- a number with
# tolerance judged by ExpectedValue, and the Wilson interval. A test
# that cannot be red on main because it measures NOTHING new.
# ------------------------------------------------------------------

def test_control_expected_value_and_wilson_already_worked():
    from delfin.agent.benchmark import ExpectedValue, wilson_interval
    ev = ExpectedValue(value=100.0, tolerance=0.01)
    assert ev.judge("it is 100.4 units") == "matched"
    assert ev.judge("it is 140 units") == "wrong"
    assert ev.judge("no figure here") == "absent"
    lo, hi = wilson_interval(0, 0)
    assert (lo, hi) == (0.0, 1.0)  # n=0 carries no information: the
    # documented answer is the FULL interval, never fake certainty

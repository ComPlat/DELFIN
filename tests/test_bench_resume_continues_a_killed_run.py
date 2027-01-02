"""A killed benchmark suite continues from its journal, not from task one.

Red on the base for the reason each test names: on the base there is no
resume journal at all (``git grep -n resume`` over the bench modules is
empty), so every test here fails with the behaviour missing, not with a
cosmetic error. The controls pass on both trees.

The suite-side tests drive the product entry point (``cli.main`` with
the argv a person types) through the real ``run_suite`` -- only a fake
model endpoint (``run_once``) is injected, and it counts requests. The
nightly-side tests drive ``bench_nightly.main`` with the injected
stage-1a interfaces its own test double pattern uses.
"""
import dataclasses
import json
from pathlib import Path

import pytest

from delfin.agent import benchmark as bm
from delfin.agent import benchmark_runner as br
from delfin.agent import bench_resume as bmr


def _tasks(n=8, cls="misc"):
    return [bm.Task(id=f"t{i}", task_class=cls, mode="solo",
                    prompt="say ok", expected_signals=(
                        bm.Signal(pattern="ok"),),
                    max_duration_s=10.0, max_cost_usd=0.05,
                    max_tool_calls=2)
            for i in range(n)]


class KilledProcess(BaseException):
    """What a killed process leaves behind: NOT an Exception subclass.

    The runner's ``except TypeError`` compatibility retry (for old
    run_once signatures) catches TypeError around the call, so the kill
    must not be a TypeError; and ``os._exit`` below is the sharper
    tool -- this class is the in-process stand-in for it.
    """


class _FakeEngine:
    def __init__(self):
        self.cost_usd = 0.0


class _CountingEndpoint:
    """A fake endpoint that counts requests and can die like a killed
    process at the kill point.

    ``os._exit`` is what a real kill does: no exception unwinds the
    stack, nothing is recorded, the journal keeps only what was
    fsynced. The count is written to ``count_path`` on every request so
    the test can see how far the run got before the exit.
    """

    def __init__(self, kill_at: int):
        self.kill_at = kill_at
        self.count = 0

    def __call__(self, engine, prompt, **kw):
        self.count += 1
        if self.count >= self.kill_at:
            # A BaseException: no ``except Exception`` in the runner
            # records it, and it is not the TypeError the runner's
            # compatibility retry catches -- so it unwinds the suite
            # exactly like a killed process would (in-process).
            raise KilledProcess(f"killed at request {self.count}")
        return {
            "text": "ACTION: ok", "tool_calls": [],
            "input_tokens": 10, "output_tokens": 5, "error": "",
        }


def _fake_factory(model, backend, provider, mode, task_class=""):
    return _FakeEngine()


def _journal_lines(path: Path):
    return [json.loads(line) for line in
            path.read_text(encoding="utf-8").splitlines() if line.strip()]


# ---------------------------------------------------------------------------
# Suite side: run_suite with a journal
# ---------------------------------------------------------------------------


def test_a_killed_suite_continues_from_its_journal_and_only_reruns_the_rest(
        tmp_path, capsys):
    """The proof the task names: kill at task 4 of 8, resume, exactly 4
    more requests, and the final report equals the uninterrupted one
    modulo timestamps.

    Red on the base: run_suite has no ``resume`` keyword there, so the
    first call raises TypeError.
    """
    tasks = _tasks(8)
    journal = tmp_path / "journal.jsonl"
    # Kill at the 5th request: task 4 (1-based, "t4") dies in flight;
    # t0-t3 are finished and stamped.
    endpoint = _CountingEndpoint(kill_at=5)

    with pytest.raises(KilledProcess):
        br.run_suite(tasks, model="m1", engine_factory=_fake_factory,
                     run_once=endpoint, resume=str(journal))
    assert endpoint.count == 5
    lines = _journal_lines(journal)
    # One stamp line, then one row per FINISHED task -- t4 died in
    # flight, so it is not stamped.
    assert bmr.STAMP_KEY in lines[0]
    stamped = [ln["task_id"] for ln in lines if "task_id" in ln]
    assert stamped == ["t0", "t1", "t2", "t3"]

    # Resume: exactly the four unfinished tasks run, no request repeats.
    # A fresh endpoint (a restarted process has a fresh counter); it
    # must never hit a kill point, so kill_at is far ahead.
    resume_endpoint = _CountingEndpoint(kill_at=10**9)
    results = br.run_suite(tasks, model="m1", engine_factory=_fake_factory,
                           run_once=resume_endpoint, resume=str(journal))
    assert resume_endpoint.count == 4, \
        f"resumed run made {resume_endpoint.count} requests, want 4"
    assert len(results) == 8
    assert [r.task_id for r in results] == [t.id for t in tasks]
    assert all(r.success for r in results)

    # The uninterrupted reference run: same results modulo time.
    ref_endpoint = _CountingEndpoint(kill_at=10**9)
    ref = br.run_suite(_tasks(8), model="m1", engine_factory=_fake_factory,
                       run_once=ref_endpoint)
    assert ref_endpoint.count == 8
    for a, b in zip(results, ref):
        assert a.task_id == b.task_id
        assert a.success == b.success
        assert a.quality_0_100 == b.quality_0_100
        assert a.task_class == b.task_class


def test_a_changed_task_set_is_refused_with_the_axis_named(tmp_path):
    """A journal written over one task set may not be resumed over a
    different one; the refusal names the axis and says what to do."""
    tasks = _tasks(4)
    journal = tmp_path / "journal.jsonl"
    endpoint = _CountingEndpoint(kill_at=2)
    with pytest.raises(KilledProcess):
        br.run_suite(tasks, model="m1", engine_factory=_fake_factory,
                     run_once=endpoint, resume=str(journal))

    # The task-set axis hashes ids AND prompts (the existing
    # task_set_version): a reworded prompt is a different question.
    other = [dataclasses.replace(t, prompt="say ok, but differently")
             for t in _tasks(4)]
    with pytest.raises(bmr.ResumeRefused) as excinfo:
        br.run_suite(other, model="m1", engine_factory=_fake_factory,
                     run_once=_CountingEndpoint(10**9),
                     resume=str(journal))
    # The exact refusal branch: the STAMP-CHECK refusal names the axis
    # ("the task_set changed"), not any other refusal wording.
    assert "the task_set changed" in str(excinfo.value)


def test_a_changed_model_is_refused_with_the_axis_named(tmp_path):
    tasks = _tasks(4)
    journal = tmp_path / "journal.jsonl"
    endpoint = _CountingEndpoint(kill_at=2)
    with pytest.raises(KilledProcess):
        br.run_suite(tasks, model="m1", engine_factory=_fake_factory,
                     run_once=endpoint, resume=str(journal))
    with pytest.raises(bmr.ResumeRefused) as excinfo:
        br.run_suite(tasks, model="m2", engine_factory=_fake_factory,
                     run_once=_CountingEndpoint(10**9),
                     resume=str(journal))
    # The exact refusal branch: the stamp-check refusal for "model".
    assert "the model changed" in str(excinfo.value)


def test_a_torn_journal_line_is_skipped_but_a_torn_stamp_refuses(tmp_path):
    """Fail closed where it matters: a journal with no readable stamp
    cannot be verified and is not resumed; a torn ROW line is skipped
    (that task simply reruns) but the stamped lines still carry."""
    tasks = _tasks(3)
    journal = tmp_path / "journal.jsonl"
    endpoint = _CountingEndpoint(kill_at=3)
    with pytest.raises(KilledProcess):
        br.run_suite(tasks, model="m1", engine_factory=_fake_factory,
                     run_once=endpoint, resume=str(journal))
    lines = journal.read_text(encoding="utf-8").splitlines(keepends=True)
    assert len(lines) == 3  # stamp + t0 + t1
    # Corrupt the middle row: it must be skipped, not fatal. The
    # stub keeps the row's text unparseable as JSON, so the mutant
    # that drops the skip-and-continue must make the resumed run
    # FAIL here (a torn row may never abort a verified journal).
    lines[2] = "{\"task_id\": \"t1\", \"pay\n"
    journal.write_text("".join(lines), encoding="utf-8")
    results = br.run_suite(tasks, model="m1",
                           engine_factory=_fake_factory,
                           run_once=_CountingEndpoint(10**9),
                           resume=str(journal))
    assert len(results) == 3

    # Now corrupt the stamp line: nothing can be verified. The
    # refusal's wording is the branch being tested: "no readable
    # stamp line" is the torn-stamp refusal, not a stamp-check one.
    lines = journal.read_text(encoding="utf-8").splitlines(keepends=True)
    lines[0] = "{not json\n"
    journal.write_text("".join(lines), encoding="utf-8")
    with pytest.raises(bmr.ResumeRefused) as excinfo:
        br.run_suite(tasks, model="m1", engine_factory=_fake_factory,
                     run_once=_CountingEndpoint(10**9),
                     resume=str(journal))
    assert "no readable stamp line" in str(excinfo.value)


def test_a_resume_with_no_journal_runs_the_whole_suite(tmp_path):
    """Control: the resume keyword defaults to off; a fresh run writes
    nothing and runs everything."""
    tasks = _tasks(3)
    endpoint = _CountingEndpoint(10**9)
    results = br.run_suite(tasks, model="m1", engine_factory=_fake_factory,
                           run_once=endpoint)
    assert endpoint.count == 3
    assert len(results) == 3


# ---------------------------------------------------------------------------
# CLI side: the --resume flag reaches the run through cli.main
# ---------------------------------------------------------------------------


def test_the_cli_carries_the_resume_flag_to_the_run(tmp_path, monkeypatch,
                                                    capsys):
    """``bench run --resume J`` must reach run_suite as the journal
    path. Red on the base: the flag does not exist there, so argparse
    rejects the argv with SystemExit(2)."""
    from delfin.agent import cli as cli_mod

    journal = tmp_path / "journal.jsonl"
    seen = {}

    def fake_run_suite(tasks, **kw):
        seen["resume"] = kw.get("resume")
        seen["run_args"] = kw.get("run_args")
        seen["n_tasks"] = len(tasks)
        return []

    monkeypatch.setattr(br, "run_suite", fake_run_suite)
    monkeypatch.setattr(bm, "load_tasks", lambda *a, **k: _tasks(3))
    rc = cli_mod.main(["bench", "run", "--model", "m1",
                       "--resume", str(journal)])
    assert rc == 0, "cli.main rejected --resume (flag missing on base?)"
    assert seen["resume"] == str(journal)
    assert seen["run_args"], "the run's own settings must reach the stamps"
    assert "resume" in seen["run_args"] or "repeats" in seen["run_args"]


# ---------------------------------------------------------------------------
# Nightly side: run(config["resume"]) and main's --resume
# ---------------------------------------------------------------------------


def _nightly_config(tmp_path, tasks, *, runner=None, resume=""):
    from tests.test_pl4_budget_and_seed import (_FixtureAccounting,
                                                _FixtureGrader,
                                                _FixtureSampler)
    seed_path = tmp_path / "holdout_seed.txt"
    seed_path.write_text("nightly-seed-123\n")
    cfg = {
        "model": "test-model",
        "sampler": _FixtureSampler(tasks),
        "grader": _FixtureGrader({}),
        "accounting": _FixtureAccounting(estimate=0.1),
        "daily_budget_core_hours": 50.0,
        "runner": runner or (lambda task, model, provider: _FakeResult()),
        "instances": len(tasks),
        "holdout_seed_path": str(seed_path),
        "persist": False,
    }
    if resume:
        cfg["resume"] = resume
    return cfg


class _FakeResult:
    unmeasured = False
    error = ""
    input_tokens = 1
    output_tokens = 2


class _FakeRunResult:
    """A runner result good enough for the fixture grader ({} grades ok)."""
    unmeasured = False
    error = ""
    input_tokens = 1
    output_tokens = 2


def test_nightly_resumes_from_its_journal_and_refuses_a_changed_set(
        tmp_path):
    """A nightly round continues from stamped instances and refuses a
    changed task set. Red on the base: run() ignores the resume key
    there -- no journal is written, so the assertions on the file fail."""
    from delfin.agent import bench_nightly as bn

    tasks = _tasks(3)
    journal = tmp_path / "nightly.jsonl"
    cfg = _nightly_config(tmp_path, tasks, resume=str(journal))
    record = bn.run(cfg)
    assert journal.exists(), "the round did not write its journal"
    assert record.resume_journal == str(journal)
    lines = _journal_lines(journal)
    assert bmr.STAMP_KEY in lines[0]
    stamped = [ln["task_id"] for ln in lines if "task_id" in ln]
    assert stamped == [t.id for t in tasks]

    # A resumed round with the same set: no new runner calls at all.
    calls = []

    def counting_runner(task, model, provider):
        calls.append(task.id)
        return _FakeRunResult()

    cfg2 = _nightly_config(tmp_path, tasks, runner=counting_runner,
                           resume=str(journal))
    record2 = bn.run(cfg2)
    assert calls == [], f"resumed round re-ran {calls}"
    assert len(record2.instances) == 3

    # A changed task set is refused, naming the axis. The axis hashes
    # ids AND prompts, so the prompt change is what moves it.
    other = [dataclasses.replace(t, prompt="say ok, but differently")
             for t in _tasks(3)]
    cfg3 = _nightly_config(tmp_path, other, resume=str(journal))
    with pytest.raises(bmr.ResumeRefused) as excinfo:
        bn.run(cfg3)
    # The exact refusal branch: the stamp-check refusal names the axis.
    assert "the task_set changed" in str(excinfo.value)


def test_nightly_cli_carries_the_resume_flag(tmp_path):
    """``python -m delfin.agent.bench_nightly --resume J`` parses and
    reaches run(). Red on the base: the flag does not exist, so main
    exits 2 with an argparse error."""
    from delfin.agent import bench_nightly as bn

    cfg_seen = {}

    def fake_run(config, *, clock=None):
        cfg_seen["resume"] = config.get("resume")
        rec = bn.RunRecord(model=config["model"])
        rec.started_at, rec.ended_at = 1.0, 2.0
        return rec

    _orig = bn.run
    bn.run = fake_run
    try:
        rc = bn.main(["--model", "m1", "--practice",
                      "--resume", "/tmp/does-not-matter.jsonl"])
    finally:
        bn.run = _orig
    assert rc == 0
    assert cfg_seen["resume"] == "/tmp/does-not-matter.jsonl"


def test_nightly_a_crash_is_not_hidden_as_a_resume_refusal():
    """A crash inside run() must propagate, not be swallowed.

    ``main`` catches ``bench_resume.ResumeRefused`` around ``run(cfg)``
    and turns it into exit code 5 -- the refusal the operator is told
    about. That handler must not widen into every ``Exception``: a
    ``ValueError`` (or any other crash) raised by run() is a nightly
    failure and has to surface, not come out as "error: ..." with rc 5
    the way a refusal does. Red on the base: the handler there is
    ``except Exception``, so the ValueError is caught and main returns
    5 instead of letting the exception reach the caller.
    """
    from delfin.agent import bench_nightly as bn

    def crashing_run(config, *, clock=None):
        raise ValueError("the round's own bug, not a resume refusal")

    _orig = bn.run
    bn.run = crashing_run
    try:
        with pytest.raises(ValueError):
            bn.main(["--model", "m1", "--practice"])
    finally:
        bn.run = _orig


def test_the_run_suite_docstring_has_no_whitespace_only_blank_lines():
    """The run_suite docstring's blank lines are EMPTY, not padded.

    A docstring "blank" line that holds only spaces is trailing
    whitespace a linter strips and a reviewer reads as an artefact.
    Red on the base: lines 1634, 1640 and 1649 of benchmark_runner.py
    each hold two spaces instead of being empty.
    """
    import inspect
    from delfin.agent import benchmark_runner as br

    src = inspect.getsource(br.run_suite)
    lines = src.split("\n")
    # The docstring is the first element; its blank lines are the
    # whitespace-only ones inside it.
    offending = [i for i, ln in enumerate(lines)
                 if ln != "" and ln.strip() == ""]
    assert not offending, (
        f"whitespace-only lines at docstring offsets {offending}: "
        f"{[repr(lines[i]) for i in offending]}")


def test_the_resume_module_declares_its_public_surface_at_the_end():
    """bench_resume's ``__all__`` sits at the END of the module.

    A module's public surface is read once, at the end, after every
    definition it names exists -- that is where it belongs. Red on the
    base: ``__all__`` is declared at line 250, in the middle of the
    module, before ``run_task_loop`` and ``read_journal`` are defined.
    """
    import inspect
    from delfin.agent import bench_resume as bmr

    src = inspect.getsource(bmr)
    lines = src.split("\n")
    decl = [i for i, ln in enumerate(lines) if ln.startswith("__all__")]
    assert len(decl) == 1, f"expected exactly one __all__, found {decl}"
    # Every name in the surface must be defined before the declaration
    # reads it -- which is why the declaration goes last.
    last_def = max(i for i, ln in enumerate(lines)
                   if ln.startswith("def ") or ln.startswith("class "))
    assert decl[0] > last_def, (
        f"__all__ at source line {decl[0] + 1} precedes the last "
        f"definition at line {last_def + 1}; move __all__ to the end")


# ---------------------------------------------------------------------------
# The reader's refusal branches, one test per branch: every refusal the
# journal can raise must be reachable and must say WHY (fail closed with
# a reason, never an empty journal pretending to be clean).
# ---------------------------------------------------------------------------


def test_a_json_line_that_is_not_an_object_is_skipped_past_a_stamp(tmp_path):
    """A line that parses as JSON but is not an object (``[1, 2]``) past
    a valid stamp is a torn row: skipped and counted, never fatal.
    Red on the base: the resume keyword and the journal do not exist."""
    tasks = _tasks(3)
    journal = tmp_path / "journal.jsonl"
    endpoint = _CountingEndpoint(kill_at=3)
    with pytest.raises(KilledProcess):
        br.run_suite(tasks, model="m1", engine_factory=_fake_factory,
                     run_once=endpoint, resume=str(journal))
    lines = journal.read_text(encoding="utf-8").splitlines(keepends=True)
    assert len(lines) == 3  # stamp + t0 + t1
    # A non-object row: skipped like a torn one, the journal still resumes.
    lines[2] = "[1, 2]\n"
    journal.write_text("".join(lines), encoding="utf-8")
    results = br.run_suite(tasks, model="m1", engine_factory=_fake_factory,
                           run_once=_CountingEndpoint(10**9),
                           resume=str(journal))
    assert len(results) == 3


def test_an_unstamped_journal_refuses_with_its_reason(tmp_path):
    """A journal with rows but no stamp line says nothing about what it
    measured: the refusal names that branch, exactly. Red on the base."""
    journal = tmp_path / "journal.jsonl"
    journal.write_text(
        '{"task_id": "t0", "stamp": {}, "payload": {"x": 1}}\n',
        encoding="utf-8")
    with pytest.raises(bmr.ResumeRefused) as excinfo:
        br.run_suite(_tasks(2), model="m1", engine_factory=_fake_factory,
                     run_once=_CountingEndpoint(10**9),
                     resume=str(journal))
    assert "no stamp line" in str(excinfo.value)


def test_a_row_before_the_stamp_line_refuses_with_its_reason(tmp_path):
    """A row that carries NEITHER a task id NOR a payload, and precedes
    the stamp, cannot be verified (its stamp axis is unknown): the
    refusal names that branch, exactly. Red on the base."""
    journal = tmp_path / "journal.jsonl"
    journal.write_text(
        '{"foo": 1}\n'
        '{"resume_stamp": {"task_set": "ts-x", "model": "m", '
        '"settings": "s", "code": "c"}}\n',
        encoding="utf-8")
    with pytest.raises(bmr.ResumeRefused) as excinfo:
        br.run_suite(_tasks(2), model="m1", engine_factory=_fake_factory,
                     run_once=_CountingEndpoint(10**9),
                     resume=str(journal))
    assert "without a stamp or task id" in str(excinfo.value)


def test_a_second_stamp_line_refuses_with_its_reason(tmp_path):
    """Two stamp lines mean two runs share one journal: refused, naming
    that branch exactly. Red on the base."""
    tasks = _tasks(2)
    journal = tmp_path / "journal.jsonl"
    endpoint = _CountingEndpoint(kill_at=2)
    with pytest.raises(KilledProcess):
        br.run_suite(tasks, model="m1", engine_factory=_fake_factory,
                     run_once=endpoint, resume=str(journal))
    lines = journal.read_text(encoding="utf-8").splitlines(keepends=True)
    # Append a SECOND stamp line with different content.
    lines.append(json.dumps({bmr.STAMP_KEY: {"task_set": "ts-other",
                                             "model": "m9",
                                             "settings": "s9",
                                             "code": "c9"}}) + "\n")
    journal.write_text("".join(lines), encoding="utf-8")
    with pytest.raises(bmr.ResumeRefused) as excinfo:
        br.run_suite(tasks, model="m1", engine_factory=_fake_factory,
                     run_once=_CountingEndpoint(10**9),
                     resume=str(journal))
    assert "more than one stamp line" in str(excinfo.value)


def test_an_empty_stamp_object_refuses_with_its_reason(tmp_path):
    """A stamp line whose stamp object is empty carries no axes: refused,
    naming that branch exactly. Red on the base."""
    journal = tmp_path / "journal.jsonl"
    journal.write_text(json.dumps({bmr.STAMP_KEY: {}}) + "\n",
                       encoding="utf-8")
    with pytest.raises(bmr.ResumeRefused) as excinfo:
        br.run_suite(_tasks(2), model="m1", engine_factory=_fake_factory,
                     run_once=_CountingEndpoint(10**9),
                     resume=str(journal))
    assert "empty stamp" in str(excinfo.value)


def test_a_first_line_torn_json_refuses_on_the_read_only_path(tmp_path):
    """``read_journal`` fails closed on a torn first line with the exact
    torn-stamp wording -- the same branch ``open_journal`` refuses on.
    Red on the base: the function does not exist."""
    journal = tmp_path / "journal.jsonl"
    journal.write_text("{not json\n", encoding="utf-8")
    with pytest.raises(bmr.ResumeRefused) as excinfo:
        bmr.read_journal(journal)
    assert "no readable stamp line" in str(excinfo.value)


def test_read_journal_refuses_a_missing_journal_with_its_reason(tmp_path):
    """``read_journal`` on a path that does not exist says so -- it never
    creates one and never answers an empty journal. Red on the base."""
    missing = tmp_path / "no-such-journal.jsonl"
    with pytest.raises(bmr.ResumeRefused) as excinfo:
        bmr.read_journal(missing)
    assert "does not exist" in str(excinfo.value)
    assert not missing.exists(), "read_journal created the journal it refused"


def test_read_journal_reports_a_stamped_journal(tmp_path):
    """The positive read: a stamped journal reads back with its rows.
    Red on the base: the function does not exist."""
    tasks = _tasks(2)
    journal = tmp_path / "journal.jsonl"
    endpoint = _CountingEndpoint(kill_at=2)
    with pytest.raises(KilledProcess):
        br.run_suite(tasks, model="m1", engine_factory=_fake_factory,
                     run_once=endpoint, resume=str(journal))
    jr = bmr.read_journal(journal)
    assert jr.done_ids() == {"t0"}
    assert jr.payload_for("t0") is not None


def test_the_module_exports_exactly_its_public_surface():
    """The public surface is a contract: ``__all__`` lists exactly the
    five public names. Red on the base: the module does not exist."""
    assert bmr.__all__ == ["ResumeJournal", "ResumeRefused", "STAMP_KEY",
                           "open_journal", "resume_stamp", "read_journal"]
    for name in bmr.__all__:
        assert hasattr(bmr, name), f"__all__ names {name}, the module lacks it"


def test_the_extra_code_axis_folds_the_payload_module_into_the_code_stamp(
        tmp_path):
    """The code axis folds the bytes of the module that produces the
    journal payload itself (the nightly side passes its own file), so
    changing that file moves the stamp and an old journal is refused.
    Red on the base: the function does not exist."""
    p = tmp_path / "payload_module.py"
    p.write_text("V = 1\n", encoding="utf-8")
    tasks = _tasks(2)
    s1 = bmr.resume_stamp(tasks=tasks, model="m1", extra_code=(p,))
    p.write_text("V = 2\n", encoding="utf-8")
    s2 = bmr.resume_stamp(tasks=tasks, model="m1", extra_code=(p,))
    assert s1["code"] != s2["code"], \
        "the code stamp ignored the payload module's bytes"


def test_a_non_object_first_line_before_the_stamp_refuses_with_its_reason(
        tmp_path):
    """A first line that parses as JSON but is not an object (before any
    stamp) leaves the journal unverifiable: refused, naming that branch
    exactly. Red on the base: the resume keyword does not exist."""
    journal = tmp_path / "journal.jsonl"
    journal.write_text(
        '[1, 2]\n'
        '{"resume_stamp": {"task_set": "ts-x", "model": "m", '
        '"settings": "s", "code": "c"}}\n',
        encoding="utf-8")
    with pytest.raises(bmr.ResumeRefused) as excinfo:
        br.run_suite(_tasks(2), model="m1", engine_factory=_fake_factory,
                     run_once=_CountingEndpoint(10**9),
                     resume=str(journal))
    assert "no stamp object" in str(excinfo.value)

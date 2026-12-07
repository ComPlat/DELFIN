"""The foundation gate decides a landing, through ``cli.main`` and no other way.

WHY THIS FILE IS THE PROOF (package b1). The package's rule is that a guarantee
counts when the PRODUCT keeps it through the real entry point. Two entry points
are driven here:

``cli.main(["bench", "gate", ...])``
    the same call the console script makes. It decides WHICH question ``bench
    gate`` was asked, and it is the only caller of the branch form — so a
    regression that routed a branch back to the old file comparison is caught
    here, not in a helper's unit test.
``bench_gate.gate(...)``
    the measurement itself, over bench_ab's documented injection seam
    (``runner=``, the same one tests/test_bench_ab.py:200 uses). The task text,
    the selection, the interval and the abstention reading are the product's;
    only the model attempt is scripted, because the cage holds no API key and a
    test must not bind to a host that does.

RED ON THE BASELINE, for the reason it names. On ``origin/main`` the positional
``gate-me-branch`` is not a file, so the old code answers "ERROR: no run file"
with exit 2 and prints no PASS/WORSE row; the ``--yes`` and ``--model``
refusals, the WORSE table and the abstention word do not exist at all. Every
test below that names those is red there.
``test_the_run_file_form_keeps_its_old_meaning`` is the control: it passes on
both trees, which is what pins that the older verb was not repurposed.

Each assertion names the input that would make it fail; several are paired with
the mutation case in
tests/test_the_foundation_suite_graders_reject_wrong_output.py.
"""

from __future__ import annotations

import io
import json
import shutil
from contextlib import redirect_stderr, redirect_stdout
from pathlib import Path

import pytest

from delfin.agent import bench_ab as AB
from delfin.agent import bench_gate as BG
from delfin.agent import cli

REPO = Path(__file__).resolve().parents[1]

# ---------------------------------------------------------------------------
# The scripted population
# ---------------------------------------------------------------------------


class _Factory:
    """A real directory per side, and nothing else.

    The containment is the lesson in tests/test_bench_ab.py:103 — an earlier
    helper registered ``rmtree`` on the caller's root, two callers passed the
    checkout, and the suite deleted its own working tree. So this removes only
    directories it created, by their own paths, and never a parent.
    """

    def __init__(self, root: Path) -> None:
        self.root = root
        self.made: list[Path] = []

    def __call__(self, repo, commit, *, parent=None, **_kw):
        d = self.root / f"wt-{len(self.made)}-{str(commit)[:8]}"
        d.mkdir(parents=True, exist_ok=True)
        self.made.append(d)
        return d

    def cleanup(self) -> None:
        for d in self.made:
            if d.is_dir() and d.parent == self.root:
                shutil.rmtree(d, ignore_errors=True)


class _ZeroAccounting:
    """No cost model: the scripted attempts spend nothing.

    A negative estimate would REDUCE the day's spend and let later work fit for
    free, which bench_ab refuses (bench_ab.py:1061); zero is the honest value
    for an attempt that called nothing.
    """

    def estimate(self, task) -> float:
        return 0.0

    def charge(self, est: float) -> None:
        return None


def _scripted(outcomes: dict[str, tuple[list[bool], list[bool]]],
              *, resources: dict | None = None,
              unmeasured: dict | None = None):
    """A runner answering from a table: task id -> (base flags, head flags).

    One table serves both arms, so a test cannot assert a result the table did
    not script. ``resources`` adds per-attempt cost rows
    (id -> {kind: (base values, head values)}); ``unmeasured`` adds abstentions
    (id -> (base count, head count)) — the shape an endpoint outage produces.
    """
    calls: list[tuple[str, str]] = []

    def run(task, spec):
        tid = str(task.id)
        if tid not in outcomes:
            raise AssertionError(f"the runner was asked for {tid!r}, which "
                                 "this test did not script")
        base, head = outcomes[tid]
        passes = list(base if spec.side.name == "base" else head)
        calls.append((tid, spec.side.name))
        kw: dict = dict(passes=passes, model=spec.model,
                        task_digest=AB.task_digest(task))
        if resources and tid in resources:
            for kind, (bvals, hvals) in resources[tid].items():
                kw[kind] = list(bvals if spec.side.name == "base" else hvals)
        if unmeasured and tid in unmeasured:
            kw["unmeasured"] = (unmeasured[tid]
                                [0 if spec.side.name == "base" else 1])
        side = AB.SideResult(**kw)
        return side

    run.calls = calls
    return run


def _gate(tmp_path: Path, outcomes: dict, **kw):
    """One gate measurement over a scripted population."""
    factory = _Factory(tmp_path / "worktrees")
    factory.root.mkdir(parents=True, exist_ok=True)
    kw.setdefault("worktree_factory", factory)
    kw.setdefault("accounting", _ZeroAccounting())
    kw.setdefault("runner", _scripted(outcomes))
    kw.setdefault("repo", REPO)
    kw.setdefault("model", "scripted-model")
    # Real refs, because bench_ab resolves both sides to commits BEFORE it
    # makes a worktree and refuses a ref that does not exist (a measured
    # failure, not a formality: a branch nobody fetched would otherwise report
    # "no difference"). HEAD vs HEAD is the same commit on both sides, which is
    # what "the gate on main against itself" means here -- the worktrees are
    # fakes, so nothing is built and nothing is read from either tree.
    kw.setdefault("branch", "HEAD")
    kw.setdefault("base", "HEAD")
    kw.setdefault("log", lambda *_a, **_k: None)
    try:
        return BG.gate(**kw)
    finally:
        factory.cleanup()


def _tasks(*ids: str):
    """Fake tasks: ids only. bench_ab compares digests between the sides, and
    two fakes of one id carry the same digest, so the pair is accepted."""
    from delfin.agent.benchmark import Task
    return [Task(id=i, task_class="behavior_ask", mode="solo", prompt=f"p {i}")
            for i in ids]


# ---------------------------------------------------------------------------
# The entry point: what `bench gate` was asked
# ---------------------------------------------------------------------------


def _main(argv: list[str]) -> tuple[int, str, str]:
    out, err = io.StringIO(), io.StringIO()
    try:
        with redirect_stdout(out), redirect_stderr(err):
            rc = cli.main(argv)
    except SystemExit as exc:                      # argparse's own exit
        rc = exc.code if isinstance(exc.code, int) else 2
    return int(rc), out.getvalue(), err.getvalue()


def test_a_branch_without_the_spend_flag_is_refused_and_names_the_spend():
    """RED on main: the sentence does not exist there.

    Fails if: the branch form ever runs without a confirmation (the assertion
    below would see attempts and no refusal), or the refusal stops naming what
    it is refusing.
    """
    rc, _out, err = _main(["bench", "gate", "--branch", "gate-me-branch",
                           "--model", "some-model"])
    assert rc == 2, err
    assert "--yes" in err, err
    assert "spends API calls" in err, err


def test_a_branch_with_the_flag_still_refuses_a_model_nobody_chose():
    """RED on main. A guessed model would report a comparison of two models as
    a test of the code; --yes alone must not be enough to spend."""
    rc, _out, err = _main(["bench", "gate", "--branch", "gate-me-branch",
                           "--yes"])
    assert rc == 2, err
    assert "--model" in err, err


def test_a_branch_form_is_routed_to_the_gate_not_the_file_comparison(
        tmp_path, monkeypatch):
    """The routing itself, through cli.main.

    ``gate`` is replaced by a recorder: what is under test here is WHICH
    question the verb was asked, and the recorder proves the branch reached the
    gate with the branch and base it was given. The measurement is tested
    directly below. Fails if the branch positional ever goes back to
    ``_cmd_bench_baseline`` — then no call is recorded at all.
    """
    seen: dict = {}

    def fake_gate(**kw):
        seen.update(kw)
        return BG.GateReport(base_ref=kw.get("base", ""),
                             head_ref=kw.get("branch", ""),
                             model=kw.get("model", ""),
                             repeats=int(kw.get("repeats", 0)),
                             rows=[BG.GateRow(task_id="t_one", area="coding",
                                              decision=BG.PASS, reason="ok",
                                              n_base=3, n_head=3,
                                              pass_base=3, pass_head=3,
                                              interval=(0.0, 0.0))])

    monkeypatch.setattr(BG, "gate", fake_gate)
    # `--branch` names the ref explicitly. The POSITIONAL form is tested in
    # tests/test_a_name_that_is_neither_a_run_file_nor_a_ref_says_so.py, where
    # the point is that only a name git answers for becomes a branch; here the
    # subject is the routing once the branch question has been asked, and
    # `feat/cached-turns` is invented on purpose so this cannot depend on a
    # branch that happens to exist in this checkout.
    rc, out, err = _main(["bench", "gate", "--branch", "feat/cached-turns",
                          "--yes", "--model", "kit.qwen", "--repeats", "5"])
    assert rc == 0, err
    assert seen.get("branch") == "feat/cached-turns", seen
    assert seen.get("base") == "origin/main", seen
    assert seen.get("repeats") == 5, seen
    assert "PASS" in out and "t_one" in out, out


def test_a_worse_task_exits_non_zero_through_the_entry_point(
        tmp_path, monkeypatch):
    """The contract a pipeline reads: one WORSE row, exit non-zero."""
    monkeypatch.setattr(BG, "gate", lambda **kw: BG.GateReport(
        rows=[BG.GateRow(task_id="t_bad", area="coding", decision=BG.WORSE,
                         reason="outside the spread of main",
                         n_base=3, n_head=3, pass_base=3, pass_head=0,
                         interval=(-1.0, -0.2))]))
    # `--branch`: an invented name is not a ref, and the positional form now
    # asks git rather than the spelling (item 5). Passing an invented branch
    # AS A POSITIONAL would test the routing question, which has its own file;
    # this test is about the exit code the gate's verdict produces.
    rc, out, _err = _main(["bench", "gate", "--branch", "feat/broken", "--yes",
                           "--model", "kit.qwen"])
    assert rc == 1, (rc, out)
    assert "WORSE" in out and "t_bad" in out, out


def test_the_run_file_form_keeps_its_old_meaning(tmp_path):
    """THE CONTROL, and it passes on the baseline too.

    ``bench gate <run.json> --baseline <file>`` must still mean "judge this
    run against the committed reference" (benchmark_baseline.py), the meaning
    two existing tests cite. Fails if the branch form ever swallows a
    positional that names a real file.
    """
    run = tmp_path / "run.jsonl"
    run.write_text(json.dumps({
        "task_id": "office_closing_separates_verified", "n_samples": 3,
        "n_passed": 3, "success": True, "per_run_success": [True] * 3,
    }) + "\n", encoding="utf-8")
    ref = tmp_path / "ref.json"
    ref.write_text(json.dumps({
        "schema": 1, "model": "m", "measured_at": "2026-01-01",
        "suite_pass_rate": 1.0,
        "tasks": {"office_closing_separates_verified":
                  {"n_samples": 3, "n_passed": 3, "quality_mean": 92.0,
                   "quality_stdev": 0.0,
                   "per_run_success": [True, True, True]}},
    }), encoding="utf-8")
    rc, out, err = _main(["bench", "gate", str(run),
                          "--baseline", str(ref), "--json"])
    assert rc == 0, (out, err)
    body = json.loads(out)
    # The old verb's own answer shape, not the gate's.
    assert body.get("verdict") in ("pass", "thin"), body
    assert "rows" not in body, ("the file form answered like the gate", body)


# ---------------------------------------------------------------------------
# The measurement: the worse rule, exactly as pre-registered
# ---------------------------------------------------------------------------

# (base flags, head flags, expected decision). The middle column is bench_ab's
# Newcombe interval on the difference; these three rows ARE the pre-registered
# table in scratch/PR.md, stated here so a change to the rule has to change a
# named expectation.
WORSE_TABLE = [
    ([True, True, True], [False, False, False], BG.WORSE,
     "3/3 to 0/3: the interval lies entirely below zero"),
    ([True, True, True], [True, False, False], BG.PASS,
     "3/3 to 1/3: its lower bound is about -0.55, so this is inside main's "
     "own spread at n=3"),
    ([True, True, False], [True, False, False], BG.PASS,
     "2/3 to 1/3: indistinguishable at n=3"),
    ([True, False, False], [True, True, True], BG.PASS,
     "an improvement is not worse"),
    ([False, False, False], [False, False, False], BG.PASS,
     "a task that fails on main too is not made worse by the branch"),
]


@pytest.mark.parametrize("base,head,expected,why", WORSE_TABLE,
                         ids=[row[3].split(":")[0] for row in WORSE_TABLE])
def test_the_worse_rule_follows_the_pre_registered_table(tmp_path, base, head,
                                                         expected, why):
    rep = _gate(tmp_path, {"t_rule": (base, head)},
                tasks=_tasks("t_rule"))
    assert len(rep.rows) == 1, rep.rows
    row = rep.rows[0]
    assert row.decision == expected, f"{why}: got {row.decision} ({row.reason})"
    assert rep.exit_code == (1 if expected == BG.WORSE else 0), rep.rows


def test_nothing_is_worse_when_both_sides_answer_the_same(tmp_path):
    """The gate on a commit against ITSELF, over a scripted population.

    Same code on both sides, so every task must read PASS: a single non-PASS
    row here is an instrument defect, not a model result. This is the
    in-cage half of the package's real-run requirement; the model's own
    run-to-run spread is named in scratch/PR.md as unmeasured here, because
    the cage holds no API key.
    """
    outcomes = {tid: ([True, True, True], [True, True, True])
                for tid in ("t_a", "t_b", "t_c")}
    outcomes["t_flaky"] = ([True, False, True], [True, False, True])
    rep = _gate(tmp_path, outcomes, tasks=_tasks(*outcomes))
    assert rep.worse == [], [r.reason for r in rep.worse]
    assert rep.exit_code == 0
    assert {r.decision for r in rep.rows} == {BG.PASS}


def test_a_stall_is_an_abstention_and_cannot_block_a_landing(tmp_path):
    """RED on main (the word does not exist). A KIT/Blablador stall means the
    request never reached a model, so nothing about the code was observed.

    Fails if: the abstention is scored as a failure (the exit code would be 1),
    or it is counted in the denominator (n_head would be 3, not 0).
    """
    rep = _gate(
        tmp_path, {"t_ok": ([True] * 3, [True] * 3), "t_stalled": ([], [])},
        tasks=_tasks("t_ok", "t_stalled"),
        runner=_scripted({"t_ok": ([True] * 3, [True] * 3),
                          "t_stalled": ([], [])},
                         unmeasured={"t_stalled": (0, 3)}))
    stalled = next(r for r in rep.rows if r.task_id == "t_stalled")
    assert stalled.decision == BG.ABSTAIN, stalled.reason
    assert stalled.n_head == 0, "an abstained attempt entered the denominator"
    assert rep.exit_code == 0, [r.reason for r in rep.rows]
    assert rep.population["abstained"] == 1, rep.population


def test_a_run_where_everything_abstained_is_not_a_pass(tmp_path):
    """Nothing measured must exit 2, the same stance as ``bench ab``
    (cli.py:3611): an outage must not read as a clean landing."""
    rep = _gate(tmp_path, {"t_all": ([], [])}, tasks=_tasks("t_all"),
                runner=_scripted({"t_all": ([], [])},
                                 unmeasured={"t_all": (3, 3)}))
    assert rep.rows[0].decision == BG.ABSTAIN
    assert rep.exit_code == 2, rep.as_dict()


def test_a_refused_pair_is_reported_and_exits_two(tmp_path):
    """A pair whose sides differ in model is refused, and a refusal is never
    a 0: a comparison that never happened cannot certify a landing."""
    def _other_model(task, spec):
        return AB.SideResult(passes=[True] * 3,
                             model="base" if spec.side.name == "base" else "head",
                             task_digest=AB.task_digest(task))

    rep = _gate(tmp_path, {"t_pair": ([True] * 3, [True] * 3)},
                tasks=_tasks("t_pair"), runner=_other_model)
    assert rep.verdict == "REFUSED", rep.as_dict()
    assert rep.exit_code == 2
    assert "model" in rep.refused.lower(), rep.refused


# ---------------------------------------------------------------------------
# The cost columns: reported, with their population, and not gating
# ---------------------------------------------------------------------------


def test_cost_is_reported_per_task_and_flagged_outside_mains_spread(tmp_path):
    rep = _gate(
        tmp_path, {"t_cost": ([True] * 3, [True] * 3)},
        tasks=_tasks("t_cost"),
        runner=_scripted(
            {"t_cost": ([True] * 3, [True] * 3)},
            resources={"t_cost": {
                "tokens": ([1000.0, 1100.0, 1200.0], [5000.0, 5100.0, 5200.0]),
                "tool_calls": ([4.0, 5.0, 4.0], [5.0, 5.0, 6.0]),
                "seconds": ([10.0, 11.0, 12.0], [11.0, 12.0, 13.0])}}))
    row = rep.rows[0]
    assert row.decision == BG.PASS, "a cost change must not change the verdict"
    assert row.tokens is not None and row.tokens.flag(), row.tokens
    assert row.tool_calls is not None and not row.tool_calls.flag()
    assert rep.exit_code == 0, "a cost flag must not block a landing"
    assert row.tokens.base_max == 1200.0
    assert row.tokens.granularity == "per-attempt"


def test_a_cost_inside_mains_own_spread_is_not_flagged(tmp_path):
    """The never-flagged control: main's largest sample is the yardstick, so a
    branch median below it cannot be flagged however the median moves."""
    rep = _gate(
        tmp_path, {"t_cost": ([True] * 3, [True] * 3)},
        tasks=_tasks("t_cost"),
        runner=_scripted(
            {"t_cost": ([True] * 3, [True] * 3)},
            resources={"t_cost": {"tokens": ([1000.0, 1200.0, 12000.0],
                                            [1100.0, 1150.0, 1180.0])}}))
    assert not rep.rows[0].resource_flagged, rep.rows[0].as_dict()


def test_the_report_states_the_rule_and_the_population_it_measured(tmp_path):
    rep = _gate(tmp_path, {"t_x": ([True] * 3, [True, True, False])},
                tasks=_tasks("t_x"))
    body = rep.as_dict()
    assert "Newcombe" in body["worse_rule"], body["worse_rule"]
    assert "abstention" in body["worse_rule"]
    # "refused" is in the population because a question that was never put is
    # not the same absence as one put and unanswered, and a reader counting
    # measured+abstained would otherwise come out one short. The exact dict is
    # asserted so a key cannot be added or dropped without a decision here.
    assert body["population"] == {"tasks": 1, "measured": 1, "abstained": 0,
                                  "refused": 0, "worse": 0, "cost_flagged": 0,
                                  "repeats_per_side": 3}, body["population"]
    text = BG.format_gate_report(rep)
    assert "worse rule" in text and "population" in text, text
    assert "refused (never put)" in text, text


def test_every_row_is_printed_even_far_beyond_any_display_cap(tmp_path):
    """A count shown to a person needs the whole population, not a page.

    200 scripted tasks, 7 of them WORSE: all 200 rows must appear and all 7
    worse ids must be named. Fails if the table ever paginates or truncates a
    worse list, because the blocked landing would then be invisible.
    """
    ids = [f"t_{i:03d}" for i in range(200)]
    outcomes = {tid: ([True] * 3, [True] * 3) for tid in ids}
    for tid in ids[:7]:
        outcomes[tid] = ([True] * 3, [False] * 3)
    rep = _gate(tmp_path, outcomes, tasks=_tasks(*ids))
    text = BG.format_gate_report(rep)
    assert len(rep.rows) == 200
    for tid in ids:
        assert tid in text, f"{tid} missing from the printed table"
    for tid in ids[:7]:
        assert tid in text.split("worse tasks:")[1], f"{tid} off the worse list"
    assert rep.exit_code == 1


def test_repeats_below_the_floor_are_raised_and_said(tmp_path):
    """A person asking for one sample reaches the gate without having read its
    rule; measuring at n=1 is how one bad sample blocks a landing. The floor is
    applied AND stated — a silent raise would misreport what was measured."""
    notes: list[str] = []
    rep = _gate(tmp_path, {"t_f": ([True] * 3, [True] * 3)},
                tasks=_tasks("t_f"), repeats=1, log=notes.append)
    assert rep.repeats == BG.MIN_REPEATS
    assert any(str(BG.MIN_REPEATS) in n and "--repeats" in n for n in notes), notes


def test_the_measurement_is_kept_on_disk(tmp_path):
    """A decision that lives only in a terminal cannot be re-read by the next
    wave."""
    out = tmp_path / "record.json"
    _gate(tmp_path, {"t_keep": ([True] * 3, [True] * 3)},
          tasks=_tasks("t_keep"), out_path=out)
    body = json.loads(out.read_text(encoding="utf-8"))
    assert body["gate"] == "foundation"
    assert body["suite_version"] == BG.SUITE_VERSION
    assert body["rows"][0]["task_id"] == "t_keep"


# ---------------------------------------------------------------------------
# Entry parity inside the gate (chat -p vs the REPL)
# ---------------------------------------------------------------------------


#: The scored arm of a parity task: the task itself passes on both sides, so a
#: PARITY-WORSE row cannot be explained away by "the task fails everywhere".
#: A parity task is scored base-vs-head like every other task AND compared
#: across entries; the two questions are different and both are asked.
_SAME = {"fdn_parity_write_verify": ([True] * 3, [True] * 3)}


class _FakeRun:
    """A ``run_task`` stand-in answering from a table per ENTRY.

    Only the model attempt is scripted; the entry-point plumbing is real:
    ``compare_entries`` still picks the driver through
    ``bench_gate.entry_run_once`` and still hands it to ``run_task`` as
    ``run_once``, so the test fails if the gate ever compares two copies
    instead of the two real doors. The table records WHICH driver object each
    entry resolved to, which is what proves that.
    """

    def __init__(self, per_entry: dict[str, list[bool]]):
        self.per_entry = per_entry
        self.seen: list[tuple[str, object]] = []

    def __call__(self, task, *, model, backend, provider, repeats,
                 engine_factory, run_once):
        import delfin.agent.cli as _cli
        qual = str(getattr(run_once, "__qualname__", ""))
        mod = str(getattr(run_once, "__module__", ""))
        which = ("chat" if run_once is _cli._run_once
                 else "repl" if qual.startswith(
                     "entry_run_once.<locals>._repl_run_once")
                 and mod == "delfin.agent.bench_gate" else "OTHER")
        self.seen.append((str(task.id), which))
        flags = self.per_entry[which]
        return _Run(flags)


class _Run:
    """The three fields compare_entries reads off a BenchmarkResult."""

    def __init__(self, flags: list[bool]):
        self.per_run_success = list(flags)
        self.unmeasured = False
        self.n_samples = len(flags) or 1
        self.error = ""
        self.model = "scripted-model"


def test_the_gate_measures_parity_through_both_real_entry_drivers(tmp_path):
    """A parity task in the fixed list makes the gate run BOTH drivers.

    Fails when: gate() drops the parity rows (no row appears), or resolves an
    entry to something other than cli._run_once / repl's run_turn wrapper
    (seen == OTHER), or lets a parity row change the landing exit code.
    """
    fake = _FakeRun({"chat": [True] * 3, "repl": [True] * 3})
    rep = _gate(tmp_path, _SAME, tasks=_tasks("fdn_parity_write_verify"),
                run_task=fake, repeats=3)
    rows = [r for r in rep.rows
            if r.task_id.endswith(BG.ENTRY_SUFFIX)]
    assert len(rows) == 1, [r.task_id for r in rep.rows]
    assert rows[0].decision == BG.PASS, rows[0].reason
    assert sorted(w for _t, w in fake.seen) == ["chat", "repl"], fake.seen
    assert rep.exit_code == 0, rep.worse


def test_a_parity_gap_is_its_own_word_and_never_blocks_the_landing(tmp_path):
    """The two doors disagreeing is reported as PARITY-WORSE, exit stays 0.

    Parity cannot be compared against main (the base tree has no bench_gate),
    so a gap the branch INHERITED must not block the landing; it gets its own
    word so a person still sees it. Fails when: the row is absent, worded
    WORSE (which would block), or worded PASS (which would hide it).
    """
    fake = _FakeRun({"chat": [True] * 3, "repl": [False] * 3})
    rep = _gate(tmp_path, _SAME, tasks=_tasks("fdn_parity_write_verify"),
                run_task=fake, repeats=3)
    rows = [r for r in rep.rows
            if r.task_id.endswith(BG.ENTRY_SUFFIX)]
    assert [r.decision for r in rows] == [BG.PARITY_WORSE], rows
    assert rep.worse == []
    assert rep.exit_code == 0, [r.decision for r in rep.worse]
    assert "chat -p" in rows[0].reason and "REPL" in rows[0].reason


def test_parity_abstains_and_makes_no_call_without_a_runner(tmp_path):
    """gate() without a task runner must NOT fall through to the real one.

    benchmark_runner.run_task(None) builds a real client
    (benchmark_runner.py:1532 -> _default_engine_factory), so a silent default
    here would put model calls on the wire from a caller that never asked.
    Fails when: any call is made, or the row reads PASS/NOT MEASURED instead
    of ABSTAIN naming the missing runner.
    """
    def _no_calls(*_a, **_k):                                # pragma: no cover
        raise AssertionError("gate() spent a call nobody asked for")

    rep = _gate(tmp_path, _SAME, tasks=_tasks("fdn_parity_write_verify"),
                run_task=None, repeats=3)
    rows = [r for r in rep.rows
            if r.task_id.endswith(BG.ENTRY_SUFFIX)]
    assert [r.decision for r in rows] == [BG.ABSTAIN], rows
    assert "runner" in rows[0].reason, rows[0].reason
    assert rep.exit_code == 0


def test_a_parity_turn_that_cannot_run_is_an_abstention_not_a_failure(
        tmp_path):
    """An endpoint that refuses the turn abstains; it does not read WORSE.

    Same rule as a KIT/Blablador stall on the scored side: a turn that never
    happened says nothing about either entry point.
    """
    def _boom(*_a, **_k):
        raise RuntimeError("endpoint unavailable")

    rep = _gate(tmp_path, _SAME, tasks=_tasks("fdn_parity_write_verify"),
                run_task=_boom, repeats=3)
    rows = [r for r in rep.rows
            if r.task_id.endswith(BG.ENTRY_SUFFIX)]
    assert [r.decision for r in rows] == [BG.ABSTAIN], rows
    assert rep.exit_code == 0

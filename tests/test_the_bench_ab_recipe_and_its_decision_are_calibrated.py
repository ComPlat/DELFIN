"""The `bench ab` recipe and its acceptance rule, driven through cli.main.

Each test here is RED on origin/land/w108 and GREEN on the branch, for the
reason named in its docstring. The five findings are B1 (the documented
`--json > noise.json` recipe produced a file `--noise-from` refused), S1 (the
tolerance was measured with a different criterion than the one it gated), S2 (a
stalled attempt counted as a flip), S3 (a baseline from another study was
accepted), S4 (nothing consumed the decision).

WHAT IS DRIVEN. ``cli.main(["bench", "ab", ...])`` -- the argv a person types --
through the real ``run()``. Only its two documented injectable seams are faked
(``subprocess_runner``, ``make_worktree``), exactly as ``test_bench_ab.py`` and
``test_a_change_must_beat_the_noise_it_measures_before_it_is_called_better.py``
fake them. No model, no network, nothing outside a tmpdir.

THE STDOUT SAVED HERE IS VERBATIM. The baseline files below are written from
``capsys.readouterr().out`` -- exactly the bytes a shell's ``>`` would put in
the file -- and validated with ``json.loads`` on the whole capture. The older
suite's ``_json_from`` cut the JSON tail out of mixed output, and that is what
hid B1 from it.
"""
from __future__ import annotations

import json
import shutil
import subprocess
from pathlib import Path

import pytest

from delfin.agent import bench_ab as AB
from delfin.agent import benchmark as bm
from delfin.agent import cli as cli_mod
from delfin.agent.benchmark import Task


# ---------------------------------------------------------------------------
# Fixtures: a throwaway repo, a scripted runner, a fake worktree factory
# ---------------------------------------------------------------------------

def _task(tid: str) -> Task:
    return Task(id=tid, task_class="generalist", mode="solo",
                prompt=f"the {tid} question", expected_signals=(),
                behavior="verify")


class _FakeWorktree:
    def __init__(self, path: Path) -> None:
        self.path = path
        self.name = "base"
        self.info = type("I", (), {"base_ref": ""})()


def _factory():
    made = []
    root = Path(__import__("tempfile").mkdtemp(prefix="bench-ab-wt-"))

    def make(repo, commit, *, name="base", parent=None, **kw):
        p = root / f"wt-{len(made)}-{commit[:7]}"
        p.mkdir(parents=True, exist_ok=True)
        info = _FakeWorktree(p)
        info.name = name
        info.base_ref = commit
        made.append(info)
        return info

    make.cleanup = lambda: shutil.rmtree(root, ignore_errors=True)
    return make


_CLEANUP: list = []
#: stderr of the most recent ``_cli`` call. The refusal messages live there and
#: the recipe under test writes its document to stdout, so the two are kept
#: apart on purpose: a test that mixed them could not tell the recipe working
#: from the recipe silently echoing the report into the file.
LAST_ERR: str = ""
LAST_OUT: str = ""


@pytest.fixture(autouse=True)
def _sweep():
    yield
    while _CLEANUP:
        _CLEANUP.pop()()


def _git(root: Path, *args: str) -> None:
    subprocess.run(["git", *args], cwd=str(root), check=True,
                   capture_output=True)


def _repo(tmp_path: Path) -> Path:
    """A two-commit throwaway repo: HEAD~1 and HEAD are different commits."""
    root = tmp_path / "repo"
    root.mkdir()
    (root / "a.txt").write_text("one\n")
    _git(root, "init", "-q")
    _git(root, "config", "user.email", "tests@example.invalid")
    _git(root, "config", "user.name", "Test")
    _git(root, "add", "-A")
    _git(root, "commit", "-qm", "base")
    (root / "a.txt").write_text("two\n")
    _git(root, "add", "-A")
    _git(root, "commit", "-qm", "the change")
    return root


def _scripted(outcomes: dict):
    """A runner answering scripted (base_passes, head_passes) per task id."""
    def run(task, spec):
        tid = str(task.id)
        if tid not in outcomes:
            raise AssertionError(f"the runner was asked for {tid!r}, which "
                                 f"this test did not script")
        base, head = outcomes[tid]
        passes = list(base if spec.side.name == "base" else head)
        return AB.SideResult(passes=passes, model=spec.model,
                             task_digest=AB.task_digest(task))
    return run


def _cli(repo: Path, argv, outcomes, population, monkeypatch, capsys):
    """One real ``cli.main(['bench','ab',...])``; (rc, stdout-only).

    ``stdout`` is returned ALONE and verbatim: it is what ``>`` writes. stderr
    is kept in ``LAST_ERR`` for the tests whose assertion is a refusal.
    """
    global LAST_ERR, LAST_OUT
    factory = _factory()
    _CLEANUP.append(factory.cleanup)
    monkeypatch.chdir(repo)
    monkeypatch.setattr(bm, "load_tasks", lambda *a, **k: [_task(t)
                                                          for t in population])
    monkeypatch.setattr(AB, "subprocess_runner", _scripted(outcomes))
    monkeypatch.setattr(AB, "make_worktree", factory)
    rc = cli_mod.main(["bench", "ab", *argv])
    cap = capsys.readouterr()
    LAST_ERR, LAST_OUT = cap.err, cap.out
    return rc, cap.out


def _baseline_doc(out: str) -> dict:
    """The report dict from a ``bench ab --json`` run, for the NON-B1 tests.

    B1's own test parses the capture VERBATIM and must keep doing so. The other
    items are about the rule and the loader, not about the stream split, so they
    must be able to obtain a baseline on the BASE too -- otherwise every one of
    them fails on B1's JSONDecodeError instead of on the axis it names, and
    "red on the base" would prove nothing about them.

    So: parse the whole capture when it is one document (the branch), and fall
    back to the JSON tail when it is not (the base). The fallback is used ONLY
    here; if it ever starts being needed on the branch, B1's test fails.
    """
    try:
        return json.loads(out)
    except json.JSONDecodeError:
        start = out.find("{")
        assert start != -1, f"no JSON document in the capture: {out[:200]!r}"
        return json.JSONDecoder().raw_decode(out[start:])[0]


def _noise_file(tmp_path, repo, monkeypatch, capsys, population, outcomes,
                name="noise.json", repeat="3"):
    """The documented recipe: same commit twice, ``--json``, stdout to a file.

    The file's CONTENT is the report object (see ``_baseline_doc``); B1's test
    is what proves the bytes a shell's ``>`` writes are that document and
    nothing else.
    """
    rc, out = _cli(repo, ["--model", "m1", "--base", "HEAD", "--head", "HEAD",
                          "--repeat", repeat, "--task", ",".join(population),
                          "--json"], outcomes, population, monkeypatch, capsys)
    assert rc == 0, f"the noise run failed ({rc}): {LAST_ERR!r}"
    doc = _baseline_doc(out)
    path = tmp_path / name
    path.write_text(json.dumps(doc))
    return path, doc


# ---------------------------------------------------------------------------
# B1: the documented recipe's file is one JSON document
# ---------------------------------------------------------------------------

def test_the_json_recipe_writes_a_file_noise_from_can_read(
        tmp_path, monkeypatch, capsys):
    """`bench ab --base X --head X --json > noise.json` then --noise-from it.

    RED on the base: stdout was the human report followed by the JSON, so the
    saved file was text with a JSON tail and ``load_noise_baseline`` refused it
    ("could not be read as a saved bench ab JSON report"). The test fails at
    ``json.loads(stdout)`` on the whole capture, which is what ``>`` does.
    """
    repo = _repo(tmp_path)

    def _cli_repo(argv, outcomes, population, cwd=None):
        return _cli(cwd or repo, argv, outcomes, population, monkeypatch, capsys)

    pop = ["t-a", "t-b", "t-c", "t-d"]
    quiet = {"t-a": ([True, True], [True, True]),
             "t-b": ([True, True], [False, True]),
             "t-c": ([False, False], [False, False]),
             "t-d": ([True, False], [True, False])}

    rc, out = _cli_repo(["--model", "m1", "--base", "HEAD", "--head", "HEAD",
                         "--repeat", "2", "--task", ",".join(pop), "--json"],
                        quiet, pop)
    assert rc == 0, f"the noise run failed ({rc}): {LAST_ERR!r}"
    doc = json.loads(out)                 # VERBATIM: one document, no tail cut
    assert doc["same_commit"] is True
    assert doc["noise"]["flip_rate"] == pytest.approx(0.25)
    # The person still sees the report: it went to stderr, not into the file.
    assert "DECISION:" in LAST_ERR
    assert "DECISION:" not in out

    noise_path = tmp_path / "noise.json"
    noise_path.write_text(out)            # exactly what `>` writes

    comparison = {tid: (b, b) for tid, (b, _h) in quiet.items()}
    rc2, out2 = _cli_repo(["--model", "m1", "--base", "HEAD~1", "--head",
                           "HEAD", "--repeat", "2", "--task", ",".join(pop),
                           "--noise-from", str(noise_path), "--json"],
                          comparison, pop)
    assert rc2 == 0, (
        "the file the documented recipe redirects must be accepted by "
        f"--noise-from; exit {rc2}, stderr: {LAST_ERR!r}")
    assert "noise.json" in json.loads(out2)["noise"]["source"]


def test_without_json_the_report_is_the_only_thing_on_stdout(
        tmp_path, monkeypatch, capsys):
    """Control: the default output is unchanged -- a person's report, no JSON.

    Passes on the base tooland must keep passing: the stream split must not turn
    the ordinary invocation into a JSON document.
    """
    repo = _repo(tmp_path)
    pop = ["t-a", "t-b"]
    outcomes = {"t-a": ([True], [True]), "t-b": ([False], [True])}
    rc, out = _cli(repo, ["--model", "m1", "--base", "HEAD", "--head", "HEAD",
                          "--repeat", "1", "--task", ",".join(pop)],
                   outcomes, pop, monkeypatch, capsys)
    assert rc == 0
    assert out.lstrip().startswith("bench ab:")
    assert "DECISION:" in out
    with pytest.raises(json.JSONDecodeError):
        json.loads(out)


# ---------------------------------------------------------------------------
# S2: a stalled attempt abstains; it is not a flip
# ---------------------------------------------------------------------------

def test_a_stalled_attempt_does_not_count_as_a_flip(tmp_path, monkeypatch,
                                                    capsys):
    """[T,T,T] vs [T,T] (one attempt reached nothing) abstains -- not noise.

    RED on the base: the differing multiset lengths made this pair "flipped",
    so the instrument charged the environment's stall to the model's noise.
    After: it abstains, ``flip_rate`` is None because no comparable pair is left,
    and the record names the abstention. The control in the SAME run -- t-b at
    [T,T,T] vs [F,T,T], equal measured n -- keeps its flip, so "never flip
    anything" fails here.
    """
    repo = _repo(tmp_path)
    pop = ["t-stall", "t-b"]
    outcomes = {
        "t-stall": ([True, True, True], [True, True]),      # head stalled once
        "t-b": ([True, True, True], [False, True, True]),   # a real flip
    }
    rc, out = _cli(repo, ["--model", "m1", "--base", "HEAD", "--head", "HEAD",
                          "--repeat", "3", "--task", ",".join(pop), "--json"],
                   outcomes, pop, monkeypatch, capsys)
    assert rc == 0, LAST_ERR
    noise = _baseline_doc(out)["noise"]
    assert noise["flipped_tasks"] == ["t-b"], (
        f"the stall must abstain and the real flip must stay, got "
        f"{noise['flipped_tasks']}")
    assert noise["n_tasks"] == 1
    assert noise["n_abstained"] == 1
    assert noise["abstained_tasks"] == ["t-stall"]


# ---------------------------------------------------------------------------
# S3: a baseline from another study is refused, naming the mismatch
# ---------------------------------------------------------------------------

def test_a_baseline_from_another_study_is_refused_naming_it(
        tmp_path, monkeypatch, capsys):
    """Same model is not enough: repeat, task set and floor size must match.

    RED on the base: all four planted mismatches were ACCEPTED and the run
    proceeded, substituting another study's floor for this one's. After: each
    exits 2 and names the axis. Each has its untouched control in the same test,
    so a blanket refusal cannot pass.
    """
    repo = _repo(tmp_path)
    pop = ["t-a", "t-b", "t-c", "t-d"]
    quiet = {"t-a": ([True, True], [True, True]),
             "t-b": ([True, True], [False, True]),
             "t-c": ([False, False], [False, False]),
             "t-d": ([True, False], [True, False])}
    noise_path, doc = _noise_file(tmp_path, repo, monkeypatch, capsys, pop,
                                  quiet, name="good.json", repeat="2")
    comparison = {tid: (b, b) for tid, (b, _h) in quiet.items()}

    def plant(name, mutate):
        d = json.loads(json.dumps(doc))
        mutate(d)
        p = tmp_path / name
        p.write_text(json.dumps(d))
        return p

    wrong_repeat = plant("repeat.json", lambda d: d.__setitem__("repeat", 1))
    subset = plant("subset.json",
                   lambda d: d["noise"].__setitem__("task_ids", ["t-a", "t-b"]))
    tiny = plant("tiny.json", lambda d: d["noise"].__setitem__("n_tasks", 1))
    other_seed = plant("seed.json", lambda d: d.__setitem__("seed", "101"))

    base_argv = ["--model", "m1", "--base", "HEAD~1", "--head", "HEAD",
                 "--repeat", "2", "--task", ",".join(pop)]

    # Control first: the untouched file is accepted, so a refusal below means
    # the planted field, not the file's shape.
    rc_ok, _ = _cli(repo, base_argv + ["--noise-from", str(noise_path), "--json"],
                    comparison, pop, monkeypatch, capsys)
    assert rc_ok == 0, f"the untouched baseline must be accepted: {LAST_ERR!r}"

    for path, word in ((wrong_repeat, "repeat"), (subset, "task set"),
                       (tiny, "n_tasks"), (other_seed, "seed")):
        rc, _ = _cli(repo, base_argv + ["--noise-from", str(path)],
                     comparison, pop, monkeypatch, capsys)
        assert rc == 2, f"{path.name} must refuse the pair, got exit {rc}"
        assert word in LAST_ERR, (
            f"{path.name}'s refusal must name the {word!r} mismatch; "
            f"got: {LAST_ERR!r}")


# ---------------------------------------------------------------------------
# S1: the rule is calibrated -- measured, not asserted
# ---------------------------------------------------------------------------

def test_five_clean_repairs_are_shown_better(tmp_path, monkeypatch, capsys):
    """A study big enough for the test decides; a smaller one says so.

    Four tasks move 0/3 -> 3/3 and none moves down. The sign test sees 4 of 4
    is p = 1/16 = 0.0625 -- above alpha -- so nothing can be shown and the
    reason must say the study is too small. The base calls this BETTER: net 4
    against a tolerance of ``flip_rate x n`` = 0.0, and any surplus clears a
    zero. That is the miscalibration item S1 measures, and it is the first
    assertion here.

    With a FIFTH such task p = 1/32 = 0.031 < 0.05 and the answer is BETTER --
    the control that keeps the rule from simply never accepting anything.
    """
    repo = _repo(tmp_path)
    pop = [f"t-{i}" for i in range(6)]
    quiet = {tid: ([True, True, True], [True, True, True]) for tid in pop}
    noise_path, _doc = _noise_file(tmp_path, repo, monkeypatch, capsys, pop,
                                   quiet, name="quiet.json")
    base_argv = ["--model", "m1", "--base", "HEAD~1", "--head", "HEAD",
                 "--repeat", "3", "--task", ",".join(pop),
                 "--noise-from", str(noise_path), "--json"]

    # FOUR repairs: below what a sign test can call at 0.05.
    four = {tid: ([False, False, False], [True, True, True]) for tid in pop[:4]}
    four[pop[4]] = ([True, True, True], [True, True, True])
    four[pop[5]] = ([True, True, True], [True, True, True])
    rc, out = _cli(repo, base_argv, four, pop, monkeypatch, capsys)
    assert rc == 0, LAST_ERR
    d = _baseline_doc(out)["decision"]
    assert d["verdict"] == AB.DECISION_NOT_SHOWN, (
        "four repairs at repeat 3 cannot reach p < 0.05 under an exact sign "
        f"test (p = 1/16); the answer must not be {d['verdict']!r}: "
        f"{d['reason']}")
    assert "too small" in d["reason"]

    # FIVE repairs: p = 1/32, which does clear it.
    five = {tid: ([False, False, False], [True, True, True]) for tid in pop[:5]}
    five[pop[5]] = ([True, True, True], [True, True, True])
    rc2, out2 = _cli(repo, base_argv, five, pop, monkeypatch, capsys)
    assert rc2 == 0, LAST_ERR
    d2 = _baseline_doc(out2)["decision"]
    assert d2["verdict"] == AB.DECISION_BETTER, d2["reason"]
    assert d2.get("n_moved") == 5 and d2.get("n_moved_up") == 5
    assert d2.get("p_value") == pytest.approx(1 / 32)


def test_a_change_that_only_flips_noisy_tasks_is_not_shown(
        tmp_path, monkeypatch, capsys):
    """Movement inside the noisy band is not a repair, and is not a verdict.

    Every task keeps its pass COUNT (1/3 stays 1/3) and only the pattern moves,
    so no task is repair-or-regression by the ledger. The base's rule compares
    `repaired - regressed` -- here 0 -- against ``flip_rate x n``, where the
    flip rate counts exactly this pattern churn; with six tasks flipping in the
    baseline that tolerance is 6.0 and 0 does not beat it either, so the verdict
    line is NOT SHOWN on both sides. What differs is WHY and WHAT IS REPORTED:
    the base says "does not exceed the noise tolerance 6.00", the branch says
    nothing moved in pass count at all.

    The assertion is therefore on the reason a person reads, which is the part
    S1 changes: a run whose tasks only shuffled inside their band must not be
    described as if it had measured repairs.
    """
    repo = _repo(tmp_path)
    pop = [f"t-{i}" for i in range(6)]
    quiet = {tid: ([True, True, True], [True, True, True]) for tid in pop}
    shuffled = {tid: ([True, True, False], [True, False, True]) for tid in pop}
    # The baseline is measured on UNCHANGED code, so it is quiet; the run below
    # then shuffles every task's pattern without changing any pass count.
    noise_path, _doc = _noise_file(tmp_path, repo, monkeypatch, capsys, pop,
                                   quiet, name="q2.json")
    rc, out = _cli(repo, ["--model", "m1", "--base", "HEAD~1", "--head",
                          "HEAD", "--repeat", "3", "--task", ",".join(pop),
                          "--noise-from", str(noise_path), "--json"],
                   shuffled, pop, monkeypatch, capsys)
    assert rc == 0, LAST_ERR
    d = _baseline_doc(out)["decision"]
    assert d["verdict"] == AB.DECISION_NOT_SHOWN
    assert d.get("repaired", 0) == 0 and d.get("regressed", 0) == 0, (
        "pattern churn must not be labelled a repair or a regression")
    assert "moved" in d["reason"], (
        "the reason must speak in the sign test's own terms (tasks that "
        f"moved), got: {d['reason']!r}")
    assert "0 moved" in d["reason"] or "0 task(s) moved" in d["reason"], (
        f"no task changed pass count, and the reason must say so: {d['reason']!r}")


def test_a_stall_cannot_be_counted_as_a_repair(
        tmp_path, monkeypatch, capsys):
    """S2 reaching the DECISION, not just the noise record.

    One task's head side ran a single attempt (0/3 -> 1/1). That is not a
    repair: the denominator moved, so the comparison is across two different
    measurements. But the Newcombe interval on 0/3 vs 1/1 is [+0.028, +1.000],
    which EXCLUDES zero -- so on the base this task is labelled ``repaired`` and
    counts toward the verdict. Four real repairs plus that stall are therefore
    five "repairs" out of five on the base; here the stall abstains and only
    four moved tasks remain, which no sign test at 0.05 can call.

    So the assertion is on the VERDICT and the abstention, not on a field name:
    a stalled attempt must not be able to buy an acceptance.
    """
    repo = _repo(tmp_path)
    pop = [f"t-{i}" for i in range(5)]
    quiet = {tid: ([True, True, True], [True, True, True]) for tid in pop}
    noise_path, _doc = _noise_file(tmp_path, repo, monkeypatch, capsys, pop,
                                   quiet, name="q3.json")
    outcomes = {tid: ([False, False, False], [True, True, True])
                for tid in pop[:4]}
    outcomes[pop[4]] = ([False, False, False], [True])   # head stalled: 1 of 3
    rc, out = _cli(repo, ["--model", "m1", "--base", "HEAD~1", "--head",
                          "HEAD", "--repeat", "3", "--task", ",".join(pop),
                          "--noise-from", str(noise_path), "--json"],
                   outcomes, pop, monkeypatch, capsys)
    assert rc == 0, LAST_ERR
    d = _baseline_doc(out)["decision"]
    assert d["verdict"] == AB.DECISION_NOT_SHOWN, (
        "a stalled attempt must not be able to buy an acceptance: with the "
        f"stall counted as a repair this run would read BETTER ({d['reason']})")
    assert d.get("n_abstained") == 1
    assert d.get("n_moved") == 4, "the stalled task must not enter the sign test"
    # And the stall is visible in the report a person reads, not silently gone.
    assert "abstained" in LAST_ERR


# ---------------------------------------------------------------------------
# S4: --gate makes the decision an exit code
# ---------------------------------------------------------------------------

def _worse_fixture(tmp_path, repo, monkeypatch, capsys):
    """Six tasks sliding 3/3 -> 0/3 with a quiet baseline: WORSE, p = 1/64."""
    pop = [f"t-{i}" for i in range(6)]
    quiet = {tid: ([True, True, True], [True, True, True]) for tid in pop}
    noise_path, _doc = _noise_file(tmp_path, repo, monkeypatch, capsys, pop,
                                   quiet, name="worse-noise.json")
    outcomes = {tid: ([True, True, True], [False, False, False]) for tid in pop}
    return pop, noise_path, outcomes


def test_gate_exits_three_for_a_measured_worse_change(
        tmp_path, monkeypatch, capsys):
    """RED on the base: ``--gate`` was not an argument at all.

    With it, a measured "worse" exits 3 so a CI line can consume the acceptance
    rule. Without it the 0/1/2 contract is unchanged, which is the control in
    the second half of this test.
    """
    repo = _repo(tmp_path)
    pop, noise_path, outcomes = _worse_fixture(tmp_path, repo, monkeypatch,
                                               capsys)
    argv = ["--model", "m1", "--base", "HEAD~1", "--head", "HEAD",
            "--repeat", "3", "--task", ",".join(pop),
            "--noise-from", str(noise_path), "--json"]
    rc_gated, out = _cli(repo, argv + ["--gate"], outcomes, pop, monkeypatch,
                         capsys)
    assert rc_gated == 3, (
        f"--gate on a measured WORSE must exit 3, got {rc_gated}; "
        f"stderr: {LAST_ERR!r}")
    assert _baseline_doc(out)["decision"]["verdict"] == AB.DECISION_WORSE
    assert "NOT accepted" in LAST_ERR

    rc_plain, _ = _cli(repo, argv, outcomes, pop, monkeypatch, capsys)
    assert rc_plain == 0, "without --gate the 0/1/2 contract must not move"


def test_gate_leaves_better_at_zero_and_refuses_what_cannot_decide(
        tmp_path, monkeypatch, capsys):
    """Controls: --gate is not "exit nonzero whenever there is a result".

    BETTER exits 0 (a change worth taking is not a failure). Without a noise
    baseline no decision is possible at all, so --gate refuses BEFORE the run
    (2) instead of spending the budget and exiting 0 on a collapse (review
    2026-12-05: 8 of 8 tasks 3/3 -> 0/3 exited 0 that way).
    """
    repo = _repo(tmp_path)
    pop = [f"t-{i}" for i in range(6)]
    quiet = {tid: ([True, True, True], [True, True, True]) for tid in pop}
    noise_path, _doc = _noise_file(tmp_path, repo, monkeypatch, capsys, pop,
                                   quiet, name="better-noise.json")
    better = {tid: ([False, False, False], [True, True, True]) for tid in pop}
    base_argv = ["--model", "m1", "--base", "HEAD~1", "--head", "HEAD",
                 "--repeat", "3", "--task", ",".join(pop), "--json"]
    rc_b, out_b = _cli(repo, base_argv + ["--noise-from", str(noise_path),
                                          "--gate"],
                       better, pop, monkeypatch, capsys)
    assert rc_b == 0, f"--gate on BETTER must exit 0, got {rc_b}: {LAST_ERR!r}"
    assert _baseline_doc(out_b)["decision"]["verdict"] == AB.DECISION_BETTER

    worse = {tid: ([True, True, True], [False, False, False]) for tid in pop}
    rc_ns, _out = _cli(repo, base_argv + ["--gate"], worse, pop,
                       monkeypatch, capsys)
    assert rc_ns == 2, f"--gate without a baseline must refuse, got {rc_ns}"
    assert "noise baseline" in LAST_ERR, LAST_ERR
    rc_r1, _out = _cli(repo, [a if a != "3" else "1" for a in base_argv]
                       + ["--noise-from", str(noise_path), "--gate"],
                       worse, pop, monkeypatch, capsys)
    assert rc_r1 == 2, f"--gate at repeat 1 must refuse, got {rc_r1}"


def test_gate_refuses_a_same_commit_run(tmp_path, monkeypatch, capsys):
    """A same-commit run measures noise and cannot decide: --gate refuses (2).

    Exiting 0 would let a script "gate" on a run that decided nothing; exiting
    3 would call noise a regression. The exit-2 refusal is the pair's contract.
    """
    repo = _repo(tmp_path)
    pop = ["t-a", "t-b"]
    outcomes = {"t-a": ([True, True], [True, True]),
                "t-b": ([False, False], [True, False])}
    rc, _ = _cli(repo, ["--model", "m1", "--base", "HEAD", "--head", "HEAD",
                        "--repeat", "2", "--task", ",".join(pop), "--gate"],
                 outcomes, pop, monkeypatch, capsys)
    assert rc == 2, f"--gate on a same-commit run must refuse, got {rc}"
    assert "same-commit" in LAST_ERR.lower(), LAST_ERR


# ---------------------------------------------------------------------------
# The calibration itself: the shipped rule, simulated
# ---------------------------------------------------------------------------

def test_the_shipped_rule_is_calibrated_on_unchanged_code():
    """The product's own criterion, simulated at the sizes it runs at.

    This is the measurement behind the rule, kept as a test so the number in
    PR.md cannot drift from the code. It draws 400 studies of 40 unchanged
    tasks (40% always-pass / 30% always-fail / 30% noisy at p=0.5) and counts
    how often ``ABReport.decision`` says BETTER anyway; at alpha 0.05 that
    should be at or below ~5%, and the same draw with a real effect (20% of
    tasks moved 0/3 -> 3/3) must say BETTER clearly more often.
    """
    import random

    rng = random.Random(20261204)

    def study(n: int, moved: set[int]):
        tasks = []
        for i in range(n):
            u = rng.random()
            p = 1.0 if u < 0.4 else (0.0 if u < 0.7 else 0.5)
            if i in moved:
                b, h = [False, False, False], [True, True, True]
            else:
                b = [rng.random() < p for _ in range(3)]
                h = [rng.random() < p for _ in range(3)]
            tasks.append(AB.TaskAB(
                task_id=f"t{i}",
                base=AB.SideResult(passes=b),
                head=AB.SideResult(passes=h)))
        rep = AB.ABReport(
            base=AB.Side(name="base", ref="a", commit="a" * 40),
            head=AB.Side(name="head", ref="b", commit="b" * 40),
            tasks=tasks, repeat=3, model="m1",
            noise={"flip_rate": 0.0, "n_tasks": n, "drift_p": 1.0})
        return rep.decision["verdict"]

    n, trials = 40, 400
    false_better = sum(1 for _ in range(trials) if study(n, set()) == "better")
    rate = false_better / trials
    assert rate <= 0.05, (
        f"the shipped rule called {rate:.1%} of unchanged 40-task studies "
        f"BETTER; at alpha {AB.DECISION_ALPHA} it must stay near 5%")

    # Power control: the same study with a real effect must decide, so a rule
    # that simply never says BETTER cannot pass this file.
    effect = sum(1 for _ in range(trials)
                 if study(n, set(range(0, n, 5))) == "better")
    assert effect / trials > 0.6, (
        f"only {effect / trials:.1%} of 40-task studies with 8 tasks repaired "
        f"0/3 -> 3/3 were called BETTER; the rule has no power")


def test_repeat_one_says_a_repair_cannot_be_labelled(tmp_path, monkeypatch,
                                                     capsys):
    """A one-attempt study must say WHY it cannot decide, not just "not shown".

    The ledger's repaired/regressed labels come from a Newcombe interval on the
    difference of pass rates. At repeat 1 the only move available is 0/1 -> 1/1,
    whose interval is (-0.122, +1.000) -- it CONTAINS zero, so no task can ever
    be labelled repaired. The interval is a fact about the estimator, and the
    product must state it: otherwise a person sees "not shown" and cannot tell
    an under-powered study from a broken rule.

    RED on the base for the reason this names. The base reaches the same
    NOT SHOWN verdict by accident of arithmetic -- "repaired 0, regressed 0
    (net +0) does not exceed the noise tolerance 0.00" -- which reads as "the
    change made no difference" when the truth is that THIS REPEAT COUNT cannot
    express a repair at all. A reader takes the first meaning and reruns the
    same command; the branch tells them to change --repeat instead.

    The control is the same comparison at repeat 3, which must still decide, so
    the refusal cannot be implemented by refusing every study.
    """
    repo = _repo(tmp_path)
    pop = [f"t-{i}" for i in range(6)]
    quiet = {tid: ([True], [True]) for tid in pop}
    noise_1, _ = _noise_file(tmp_path, repo, monkeypatch, capsys, pop, quiet,
                             name="one.json", repeat="1")
    # Five tasks move up, one stays put: 5 of 5 up is p = 1/32 < 0.05, which the
    # sign test would call -- and it must not, because no task here can be
    # labelled repaired.
    moved = {tid: ([False], [True]) for tid in pop[:5]}
    moved[pop[5]] = ([True], [True])
    rc, out = _cli(repo, ["--model", "m1", "--base", "HEAD~1", "--head", "HEAD",
                          "--repeat", "1", "--task", ",".join(pop),
                          "--noise-from", str(noise_1), "--json"],
                   moved, pop, monkeypatch, capsys)
    assert rc == 0, LAST_ERR
    d = _baseline_doc(out)["decision"]
    assert d["verdict"] == AB.DECISION_NOT_SHOWN, (
        "a repeat-1 study cannot label any task repaired -- the Newcombe "
        f"interval on 0/1 -> 1/1 contains zero -- so it must not answer "
        f"{d['verdict']!r}: {d['reason']}")
    assert "repeat 1" in d["reason"], (
        f"the reason does not name the repeat count: {d['reason']}")
    assert "repaired" in d["reason"], (
        f"the reason does not say what cannot be labelled: {d['reason']}")

    # CONTROL: the identical comparison at repeat 3 DOES decide, so the rule
    # above is a statement about repeat 1 and not a refusal to ever accept.
    at3 = {tid: ([False, False, False], [True, True, True]) for tid in pop[:5]}
    at3[pop[5]] = ([True, True, True], [True, True, True])
    quiet3 = {tid: ([True, True, True], [True, True, True]) for tid in pop}
    noise_3, _ = _noise_file(tmp_path, repo, monkeypatch, capsys, pop, quiet3,
                             name="three.json", repeat="3")
    rc3, out3 = _cli(repo, ["--model", "m1", "--base", "HEAD~1", "--head", "HEAD",
                            "--repeat", "3", "--task", ",".join(pop),
                            "--noise-from", str(noise_3), "--json"],
                     at3, pop, monkeypatch, capsys)
    assert rc3 == 0, LAST_ERR
    d3 = _baseline_doc(out3)["decision"]
    assert d3["verdict"] == AB.DECISION_BETTER, d3["reason"]

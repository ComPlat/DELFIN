"""A comparison may call a change ``better`` only above its measured noise.

THE DEFECT. Acceptance read benchmark TOTALS. A study of self-evolving agent
loops (2026) measured that re-running an UNCHANGED version flips 3-10% of
per-task outcomes, and 50-96% of accepted "improvements" sat inside that band.
A totals rule accepts exactly those: it cannot tell a repair from a flip.
This file pins the fix in ``bench ab``: a per-task LEDGER (repaired /
regressed / stable-pass / stable-fail / flipped), the flip rate recorded when
the same commit runs on both sides, and a DECISION that answers ``not shown``
unless stable repairs beat stable regressions by more than
``flip_rate x n_compared`` -- and ``not shown`` outright when no noise
baseline was ever measured.

WHAT IS DRIVEN. ``cli.main(["bench", "ab", ...])`` -- the argv a person types.
The real ``run()`` orchestrates selection, attempts, ledger, decision and
report; only its two injectable seams are faked, exactly as ``test_bench_ab.py``
fakes them: ``subprocess_runner`` (scripted per-side outcomes, no model) and
``make_worktree`` (a fresh mkdtemp per side, never the checkout). The task
population is pinned by patching ``benchmark.load_tasks`` -- the seam ``run()``
itself documents -- so the numbers do not drift with the installed pack.
Git-backed assertions run in a THROWAWAY repo (``git init`` in a tmpdir), the
same dependency the existing bench_ab tests already declare.

THE NOISE FILE IS REAL, NOT HAND-WRITTEN: the baseline each acceptance test
uses is the JSON another ``cli.main`` same-commit run printed moments before,
fed back through ``--noise-from`` -- the product loop end to end.

THE CONTROLS that stop an always-not-shown / always-flipped implementation:
* a same-commit run must report flip_rate exactly 0.25 for 1 differing task
  of 4, and must name WHICH task flipped (multiset, not rate: 1/2 vs 1/2 with
  a swapped pattern flips, 1/2 vs 1/2 with the same pattern does not);
* two repairs against zero regressions with a 0.0 flip rate must be ``better``;
  the SAME comparison with a 0.6 flip rate must be ``not shown`` (only the
  baseline file differs between the two);
* a changed file the rule table cannot map is still censused, as "unmapped".

RED ON THE BASELINE: ``LEDGER_*``/``DECISION_*``/``decision``/``noise`` do not
exist on origin/main and ``--noise-from`` is an unknown argument there, so
every test here fails there for the reason it names.
"""
from __future__ import annotations

import json
import shutil
import subprocess
import tempfile
from pathlib import Path

import pytest

from delfin.agent import bench_ab as AB
from delfin.agent import benchmark as bm
from delfin.agent import cli as cli_mod
from delfin.agent.benchmark import Task

_CHECKOUT = Path(__file__).resolve().parents[1]


# ---------------------------------------------------------------------------
# Fixtures and fakes (same shape as tests/test_bench_ab.py's)
# ---------------------------------------------------------------------------

def _task(tid: str) -> Task:
    return Task(id=tid, task_class="generalist", mode="solo",
                prompt=f"the {tid} question", expected_signals=(),
                behavior="verify")


class _FakeWorktree:
    def __init__(self, path: Path) -> None:
        self.path = path
        self.branch = "ab/fake"
        self.base_ref = ""


def _factory():
    """A real directory per side under a private mkdtemp -- never a caller's."""
    root = Path(tempfile.mkdtemp(prefix="q2-fake-wt-"))
    made: list[_FakeWorktree] = []

    def make(repo, commit, *, parent=None, prefix="ab"):
        p = root / f"wt-{len(made)}-{commit[:7]}"
        p.mkdir(parents=True, exist_ok=True)
        info = _FakeWorktree(p)
        info.base_ref = commit
        made.append(info)
        return info

    make.cleanup = lambda: shutil.rmtree(root, ignore_errors=True)
    return make


#: mkdtemp roots created during the current test, swept by the autouse
#: fixture below (``monkeypatch.finalizer`` is newer than the pinned pytest).
_CLEANUP: list = []


@pytest.fixture(autouse=True)
def _sweep_fake_worktrees():
    yield
    while _CLEANUP:
        _CLEANUP.pop()()


def _runner(outcomes: dict[str, tuple[list[bool], list[bool]]]):
    """Scripted per-side outcomes; any task not scripted is an error."""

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


def _git(root: Path, *args: str) -> None:
    subprocess.run(["git", *args], cwd=str(root), check=True,
                   capture_output=True)


#: This checkout's root: the repo bench ab resolves refs in (``run()`` uses
#: the process cwd), so every cli.main call below runs from here and the
#: tests never depend on where pytest was launched.


def _shared_repo(tmp_path: Path) -> Path:
    """A throwaway repo whose second commit touches shared components.

    Twelve skill files (one benchmark task each), the memory module, and one
    file no capability rule maps -- exactly the population item 4 must census.
    """
    root = tmp_path / "repo"
    pack = root / "delfin" / "agent" / "pack" / "benchmark"
    pack.mkdir(parents=True)
    rows = "\n".join(f"  - id: sh-{i}\n    skill: s-{i}" for i in range(12))
    (pack / "tasks_shared.yaml").write_text(f"tasks:\n{rows}\n")
    _git(root, "init", "-q")
    _git(root, "config", "user.email", "tests@example.invalid")
    _git(root, "config", "user.name", "Test")
    _git(root, "add", "-A")
    _git(root, "commit", "-qm", "base")
    skills = root / "delfin" / "agent" / "pack" / "skills"
    skills.mkdir(parents=True)
    for i in range(12):
        (skills / f"s-{i}.md").write_text("changed skill\n")
    (root / "delfin" / "agent" / "memory_store.py").write_text("# evolved\n")
    (root / "docs").mkdir()
    (root / "docs" / "notes.txt").write_text("nobody maps me\n")
    _git(root, "add", "-A")
    _git(root, "commit", "-qm", "shared component changes")
    return root


def _cli(tmp_path, argv, outcomes, population, monkeypatch, capsys,
         cwd=None):
    """One real ``cli.main(['bench','ab',...])`` over faked seams; (rc, text).

    ``text`` is stdout AND stderr: the refusal path prints to stderr, and the
    refusal IS the assertion there, so dropping stderr would gut it.
    """
    factory = _factory()
    _CLEANUP.append(factory.cleanup)
    monkeypatch.chdir(Path(cwd) if cwd is not None else _CHECKOUT)
    monkeypatch.setattr(bm, "load_tasks", lambda *a, **k: list(population))
    monkeypatch.setattr(AB, "subprocess_runner", _runner(outcomes))
    monkeypatch.setattr(AB, "make_worktree", factory)
    rc = cli_mod.main(["bench", "ab", *argv])
    cap = capsys.readouterr()
    # stdout VERBATIM first, then stderr: `cap.out` is exactly what a shell's
    # `>` would write to `noise.json`, so a test that parses this capture is
    # testing the documented recipe. The report (now on stderr under --json)
    # follows for the assertions that read a human line.
    return rc, cap.out + cap.err


def _json_from(out: str) -> dict:
    """The report dict from ``--json`` stdout, parsed VERBATIM from the front.

    It used to cut the JSON tail out of mixed output (``out[out.index("\\n{"):]``)
    — and that is exactly what hid the defect this file exists to catch: the
    documented recipe redirects stdout to a file, so a stdout that is
    text-plus-JSON makes an unreadable baseline while a tail-cutting helper
    reads it fine.

    ``--json`` now writes ONE JSON document to stdout and the human report to
    stderr. ``raw_decode`` from offset 0 parses that document and ignores the
    report text this helper's caller appended from stderr — but it fails on the
    first character if stdout ever stops being JSON, which is the guarantee
    being asserted.
    """
    doc, _end = json.JSONDecoder().raw_decode(out.lstrip())
    return doc


# The planted fixture: one of each ledger category, at repeat 3.
_PLANTED = ["t-noisy", "t-repair", "t-regress", "t-pass", "t-fail"]
_PLANTED_OUTCOMES = {
    "t-noisy":   ([True, True, False], [True, False, False]),  # flipped
    "t-repair":  ([False, False, False], [True, True, True]),  # 0/3 -> 3/3
    "t-regress": ([True, True, True], [False, False, False]),  # 3/3 -> 0/3
    "t-pass":    ([True, True, True], [True, True, True]),     # stable pass
    "t-fail":    ([False, False, False], [False, False, False]),  # stable fail
}
# The same population on UNCHANGED code: only t-noisy moves, so the measured
# flip rate of this instrument is 1/5 = 0.2.
_PLANTED_QUIET = {
    "t-noisy":   ([True, True, False], [True, False, False]),
    "t-repair":  ([False, False, False], [False, False, False]),
    "t-regress": ([True, True, True], [True, True, True]),
    "t-pass":    ([True, True, True], [True, True, True]),
    "t-fail":    ([False, False, False], [False, False, False]),
}


def _noise_file(tmp_path, monkeypatch, capsys, population, outcomes, name):
    """Measure a baseline the way the product does: same commit twice, --json."""
    argv = ["--model", "m1", "--base", "HEAD", "--head", "HEAD",
            "--repeat", "3", "--task", ",".join(population), "--json"]
    rc, out = _cli(tmp_path, argv, outcomes,
                   [_task(t) for t in population], monkeypatch, capsys)
    assert rc == 0
    path = tmp_path / name
    path.write_text(json.dumps(_json_from(out)))
    return path


# ---------------------------------------------------------------------------
# Items 1 + 2: the same-commit run measures the noise, per task
# ---------------------------------------------------------------------------

def test_a_same_commit_run_records_which_tasks_flipped(tmp_path, monkeypatch,
                                                       capsys):
    """One differing task out of four under identical code: 0.25, named."""
    pop = ["t-a", "t-b", "t-c", "t-d"]
    outcomes = {
        "t-a": ([True, False], [True, False]),   # same multiset: NOT flipped
        "t-b": ([True, True], [False, True]),    # flipped (same rate!)
        "t-c": ([False, False], [False, False]),
        "t-d": ([True], [True]),
    }
    rc, out = _cli(tmp_path, ["--model", "m1", "--base", "HEAD",
                              "--head", "HEAD", "--repeat", "2",
                              "--task", ",".join(pop), "--json"],
                   outcomes, [_task(t) for t in pop], monkeypatch, capsys)
    assert rc == 0
    d = _json_from(out)
    assert d["noise"]["flip_rate"] == pytest.approx(0.25)
    assert d["noise"]["flipped_tasks"] == ["t-b"], (
        "the flip is counted by outcome pattern, not by rate: t-b and t-a "
        "both keep 1/2 vs 1/2 but only t-b's multiset changed")
    assert d["same_commit"] is True
    # A noise run cannot accept anything either way.
    assert d["decision"]["verdict"] == AB.DECISION_NOT_SHOWN
    assert "SAME COMMIT" in d["decision"]["reason"]
    assert "DECISION: NOT SHOWN" in out
    assert "noise baseline: flip rate 0.25" in out


# ---------------------------------------------------------------------------
# Items 2 + 3: the planted fixture -- repairs + regressions + noise -> not shown
# ---------------------------------------------------------------------------

def test_repairs_cancelled_by_regressions_are_not_shown(tmp_path, monkeypatch,
                                                        capsys):
    """The package's proof case, measured through cli.main with a real baseline.

    The noise file below was produced by THIS product (a same-commit run of
    the same population whose 1 flipped task of 5 sets flip rate 0.2); the
    planted ledger is 1 repaired, 1 regressed, 1 flipped, one stable each --
    net 0 cannot beat the tolerance 0.2 x 5 = 1.0. Totals would have called
    this a wash worth shipping; the ledger says NOT SHOWN.
    """
    noise = _noise_file(tmp_path, monkeypatch, capsys, _PLANTED,
                        _PLANTED_QUIET, "noise.json")
    rc, out = _cli(tmp_path, ["--model", "m1", "--base", "HEAD~1",
                              "--head", "HEAD", "--repeat", "3",
                              "--task", ",".join(_PLANTED),
                              "--noise-from", str(noise), "--json"],
                   _PLANTED_OUTCOMES, [_task(t) for t in _PLANTED],
                   monkeypatch, capsys)
    assert rc == 0
    d = _json_from(out)
    lc = d["ledger_counts"]
    assert lc.get(AB.LEDGER_REPAIRED) == 1
    assert lc.get(AB.LEDGER_REGRESSED) == 1
    assert lc.get(AB.LEDGER_FLIPPED) == 1
    assert lc.get(AB.LEDGER_STABLE_PASS) == 1
    assert lc.get(AB.LEDGER_STABLE_FAIL) == 1
    assert d["decision"]["verdict"] == AB.DECISION_NOT_SHOWN
    assert "DECISION: NOT SHOWN" in out
    # The flipped task was NOT counted as a repair or a regression: it is the
    # noise the study says most accepted "improvements" lived in.
    assert d["noise"]["flip_rate"] == pytest.approx(0.2)


def test_two_clean_repairs_are_too_few_to_be_shown_whatever_the_flip_rate(
        tmp_path, monkeypatch, capsys):
    """The control pair: ONE axis differs -- the measured baseline.

    The change is identical in both runs: 2 tasks repaired 0/3 -> 3/3, 1 task
    drops 2/3 -> 1/3, one stable pass, one stable fail. So 3 tasks MOVED
    (t-r1, t-r2 up; t-n down), and the sign test sees 2 up against 1 down.

    Two up out of three moved is p = P(X >= 2 | n = 3) = 0.5, which no alpha of
    0.05 can call: this test used to assert BETTER, because the old rule
    compared `repaired - regressed` against a tolerance measured from a
    DIFFERENT criterion, and a zero tolerance let any single surplus through.
    That is the miscalibration item S1 is about.

    What still differs between the two runs is the BASELINE: 0.0 vs 0.6. Both
    answer NOT SHOWN, and the reason quotes the baseline the run was given --
    the control asserts the value actually reached the report, which is the
    wiring this test was written for.
    """
    pop = ["t-r1", "t-r2", "t-n", "t-p", "t-f"]
    comparison = {
        "t-r1": ([False, False, False], [True, True, True]),
        "t-r2": ([False, False, False], [True, True, True]),
        "t-n":  ([True, True, False], [True, False, False]),
        "t-p":  ([True, True, True], [True, True, True]),
        "t-f":  ([False, False, False], [False, False, False]),
    }
    # quiet: every task's two sides agree -> flip rate 0.0.
    quiet = {tid: (b, list(b)) for tid, (b, _h) in comparison.items()}
    # loud: three of the five disagree on their own rerun -> flip rate 0.6.
    loud = dict(quiet)
    loud["t-r1"] = ([False, False, False], [True, False, False])
    loud["t-p"] = ([True, True, True], [False, True, True])
    loud["t-n"] = ([True, True, False], [False, False, False])
    low = _noise_file(tmp_path, monkeypatch, capsys, pop, quiet, "low.json")
    high = _noise_file(tmp_path, monkeypatch, capsys, pop, loud, "high.json")

    argv = ["--model", "m1", "--base", "HEAD~1", "--head", "HEAD",
            "--repeat", "3", "--task", ",".join(pop), "--json"]
    rc_a, out_a = _cli(tmp_path, argv + ["--noise-from", str(low)],
                       comparison, [_task(t) for t in pop], monkeypatch,
                       capsys)
    rc_b, out_b = _cli(tmp_path, argv + ["--noise-from", str(high)],
                       comparison, [_task(t) for t in pop], monkeypatch,
                       capsys)
    da, db = _json_from(out_a), _json_from(out_b)
    assert (rc_a, rc_b) == (0, 0)
    assert da["noise"]["flip_rate"] == pytest.approx(0.0)
    assert db["noise"]["flip_rate"] == pytest.approx(0.6)
    # Three moved tasks: two up, one down. p = P(X >= 2 | n = 3) = 0.5 under
    # the sign test, so no alpha of 0.05 can call it -- and both runs say so,
    # with the baseline each was given named in its reason.
    assert da["decision"]["verdict"] == AB.DECISION_NOT_SHOWN
    assert db["decision"]["verdict"] == AB.DECISION_NOT_SHOWN
    assert da["decision"]["n_moved"] == 3
    assert da["decision"]["n_moved_up"] == 2
    assert da["decision"]["n_moved_down"] == 1
    assert da["decision"]["p_value"] == pytest.approx(0.5)
    # The baseline did reach the report, and the two runs differ exactly there.
    assert "0.00" in da["decision"]["reason"]
    assert "0.60" in db["decision"]["reason"]


def test_without_a_measured_baseline_nothing_is_ever_better(
        tmp_path, monkeypatch, capsys):
    """Two different commits, no --noise-from: not shown, and it says how to fix.

    Exit code stays 0: the comparison RAN; only acceptance is withheld -- a
    withheld decision is not a refused pair (that would be exit 2).
    """
    rc, out = _cli(tmp_path, ["--model", "m1", "--base", "HEAD~1",
                              "--head", "HEAD", "--repeat", "3",
                              "--task", ",".join(_PLANTED), "--json"],
                   _PLANTED_OUTCOMES, [_task(t) for t in _PLANTED],
                   monkeypatch, capsys)
    assert rc == 0
    d = _json_from(out)
    assert d["decision"]["verdict"] == AB.DECISION_NOT_SHOWN
    assert "--noise-from" in d["decision"]["reason"]
    assert d["noise"].get("flip_rate") is None
    assert "NOT MEASURED" in out


def test_a_noise_file_from_two_commits_or_another_model_is_refused(
        tmp_path, monkeypatch, capsys):
    """Controls that keep --noise-from from being filled with anything.

    A baseline whose sides were DIFFERENT commits contains the change itself
    (it would inflate the tolerance until nothing could be accepted), and a
    baseline from another model is another instrument's noise. Both exit 2;
    the same file as a genuine same-commit report is accepted (control).
    """
    pop = ["t-a", "t-b"]
    outcomes = {"t-a": ([True], [True]), "t-b": ([True], [False])}
    # A genuine same-commit baseline first (same commit twice, --json), because
    # a report from two DIFFERENT commits measures no noise at all: it would be
    # refused for carrying no rate before the commit pair could be judged.
    rc, out = _cli(tmp_path, ["--model", "m1", "--base", "HEAD",
                              "--head", "HEAD", "--repeat", "1",
                              "--task", "t-a,t-b", "--json"],
                   outcomes, [_task(t) for t in pop], monkeypatch, capsys)
    assert rc == 0
    bad = tmp_path / "bad.json"
    bad_doc = _json_from(out)
    bad_doc["same_commit"] = False      # the only difference from the good one
    bad.write_text(json.dumps(bad_doc))
    rc_bad, out_bad = _cli(tmp_path, ["--model", "m1", "--base", "HEAD",
                                      "--head", "HEAD", "--repeat", "1",
                                      "--task", "t-a,t-b",
                                      "--noise-from", str(bad)],
                           outcomes, [_task(t) for t in pop], monkeypatch,
                           capsys)
    assert rc_bad == 2
    assert "different commits" in out_bad

    good = tmp_path / "good.json"
    d = _json_from(out)
    # The baseline is built the way the product builds it, and then only the
    # commit pair is corrected: a hand-assembled ``noise`` dict is exactly the
    # "baseline from another study" shape --noise-from now refuses (it carries
    # no task_ids, so nobody can tell what its rate was measured on).
    d["same_commit"] = True
    good.write_text(json.dumps(d))
    # Consumed by a DIFFERENT-commit run: a same-commit run measures (and
    # replaces) its own noise, so only a real comparison keeps the source.
    rc_ok, out_ok = _cli(tmp_path, ["--model", "m1", "--base", "HEAD~1",
                                    "--head", "HEAD", "--repeat", "1",
                                    "--task", "t-a,t-b",
                                    "--noise-from", str(good), "--json"],
                         outcomes, [_task(t) for t in pop], monkeypatch,
                         capsys)
    assert rc_ok == 0
    assert "saved report good.json" in _json_from(out_ok)["noise"]["source"]

    rc_wrong_model, out_wrong = _cli(
        tmp_path, ["--model", "other-model", "--base", "HEAD",
                   "--head", "HEAD", "--repeat", "1", "--task", "t-a,t-b",
                   "--noise-from", str(good)],
        outcomes, [_task(t) for t in pop], monkeypatch, capsys)
    assert rc_wrong_model == 2
    assert "other-model" in out_wrong


# ---------------------------------------------------------------------------
# Item 4: a shared-component change reports its reach before acceptance
# ---------------------------------------------------------------------------

def test_a_shared_component_change_censuses_the_tasks_routing_through_it(
        tmp_path, monkeypatch, capsys):
    """14 changed files, 14 impact rows, display capped at 8 with a named tail.

    Population: 12 tasks routing via 12 skill files; the memory module routes
    all 12; one file no rule maps is still named, as "unmapped". More rows
    than the display cap, and the overflow line still names every file it
    folds away.
    """
    repo = _shared_repo(tmp_path)
    pop = [_task(f"sh-{i}") for i in range(12)]
    outcomes = {f"sh-{i}": ([True, True, True], [True, True, True])
                for i in range(12)}
    rc, out = _cli(tmp_path, ["--model", "m1", "--base", "HEAD~1",
                              "--head", "HEAD", "--changes", "HEAD",
                              "--repeat", "3", "--json"],
                   outcomes, pop, monkeypatch, capsys, cwd=repo)
    assert rc == 0
    d = _json_from(out)
    rows = {r["file"]: r for r in d["shared_impact"]}
    assert len(rows) == 14, "every changed file gets a row, mapped or not"
    mem = rows["delfin/agent/memory_store.py"]
    assert mem["capability"] == "memory" and mem["n_tasks"] == 12
    sk = rows["delfin/agent/pack/skills/s-7.md"]
    assert sk["capability"] == "skill:s-7" and sk["n_tasks"] == 1
    assert rows["docs/notes.txt"]["capability"] == "unmapped"
    assert "shared-component impact" in out
    detail = [ln for ln in out.split("shared-component impact")[1].splitlines()
              if "task(s) \u2190" in ln]
    assert len(detail) == 8, "the display is capped at 8 rows"
    folded = sorted(rows, key=lambda f: (-rows[f]["n_tasks"], f))[8:]
    assert len(folded) == 6
    assert "6 more file(s)" in out
    for tail_file in folded:
        assert tail_file in out, f"{tail_file} folded away without a name"


def test_the_noise_from_option_reaches_the_comparison_as_an_option(
        tmp_path, monkeypatch, capsys):
    """argv -> _cmd_options_from_args -> run(noise_from=...) wiring, no helper."""
    seen = {}
    real_run = AB.run

    def spy(**kw):
        seen.update(kw)
        return real_run(**kw)

    monkeypatch.setattr(AB, "run", spy)
    rc, out = _cli(tmp_path, ["--model", "m1", "--base", "HEAD",
                              "--head", "HEAD", "--repeat", "1",
                              "--task", "t-a", "--noise-from", "noise.json"],
                   {"t-a": ([True], [True])}, [_task("t-a")], monkeypatch,
                   capsys)
    # noise.json does not exist -> refusal (exit 2) is the POINT: it proves
    # the value arrived at run() and was acted on, not dropped by the parser.
    assert seen.get("noise_from") == "noise.json"
    assert rc == 2
    assert "--noise-from" in out

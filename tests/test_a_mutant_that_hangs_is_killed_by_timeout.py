"""A mutant that hangs is killed by timeout -- but only against a control.

The field case (an SCF module, 2026-12-17): negating the condition that
switches DIIS on, or a guard that then always returns None, made the SCF crawl
and the mutant run hit its 300 s limit, while the same selection without the
mutant finished in seconds. The land duty filed both as ``mutants_unmeasured``
-- "no verdict" -- although the bundle's tests had detected the change.

The convention of mutmut and Stryker: a mutant that exceeds its time limit is
killed by timeout. Here only with a control (``mutation_proof``): the duty
times the UNMUTATED selection in the mutants' tree once, before the mutants,
and a timeout is a kill only when that control ran green in at most a third of
the per-mutant limit, and only when the limit was the full per-mutant one --
a limit cut down by the duty's budget measures the budget, not the mutant.

The bundles below run through the product's ``landcheck.run`` with REAL
pytest on a planted repository; the runner reproduces the caged runner's
timeout refusal, and the last test pins that sentence to ``run_caged`` itself.
"""

from __future__ import annotations

import subprocess
import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parent))

from test_the_harness_runs_the_landers_self_check import Repo, _git  # noqa: E402

from delfin.agent.swarm import landcheck, mutation_proof  # noqa: E402

#: The bundle's product. Negating line 3 keeps the step at 1.0 for the
#: default call, so the loop never ends; the two mutants of line 5 end it at
#: once (returns 8) or one step late (returns 0.5) and are killed by a failure.
SETTLE = '''\
def settle(x, fast=True):
    step = 0.5
    if not fast:
        step = 1.0
    while x > 1:
        x = x * step
    return x
'''

#: Main's version: the same decisions spelled differently, and a loop that
#: stops at 2 -- so the bundle's pin is red on the base, and every decisive
#: line of the bundle is a changed line.
SETTLE_ON_MAIN = SETTLE.replace("if not fast:", "if fast is False:").replace(
    "while x > 1:", "while x > 2:")


def _pins(sleep: float = 0.0) -> str:
    return ("import time\n\nfrom delfin.settle import settle\n\n\n"
            "def test_settle_halves_down_to_one():\n"
            f"    time.sleep({sleep})\n"
            "    assert settle(8) == 1\n")


#: The per-mutant limit for these runs: short enough for a test, long enough
#: that the fast control (a tiny tree) stays far below a third of it.
LIMIT = 9


@pytest.fixture
def repo(tmp_path, monkeypatch):
    return Repo(tmp_path, monkeypatch)


def _timed_pytest(python, tree, tests, *, tag, limit, **_):
    """REAL pytest with a real time limit; a run past it raises the sentence
    ``landcheck.run_caged`` raises (pinned below), and the report is judged as
    the cage runner judges it."""
    report = Path(tree) / f".{tag}-report.xml"
    try:
        done = subprocess.run([python, "-m", "pytest", "-q", "-p", "no:cacheprovider",
                               "-p", "no:randomly", f"--junitxml={report}",
                               *[str(t) for t in tests]],
                              cwd=str(tree), capture_output=True, text=True,
                              timeout=limit)
    except subprocess.TimeoutExpired:
        raise RuntimeError(f"{tag}: the run did not finish within its {int(limit)} s")
    got = landcheck.cases(report) if report.is_file() else {}
    return landcheck.report_verdict(got, done.returncode, tests, tag=tag)


def _bundle(repo, sleep: float = 0.0) -> None:
    repo.advance_main("delfin/settle.py", SETTLE_ON_MAIN)
    _git("merge", "-q", "--no-edit", "origin/main", cwd=repo.wt)
    repo.change("delfin/settle.py", SETTLE)
    repo.change("tests/test_settle.py", _pins(sleep))
    repo.commit("settle")


def _run(repo, **kw) -> dict:
    return landcheck.run(repo.wt, repo.base, caged_pytest=_timed_pytest,
                         cage=(True, ""), **kw)


def _hang(entries) -> list[dict]:
    return [m for m in entries or [] if m["line"] == 3]


def test_a_hanging_mutant_with_a_fast_control_is_killed_by_timeout(repo, monkeypatch):
    """Red on main: the hanging mutant was ``mutants_unmeasured`` (a blocking
    "gave no verdict" finding), and no count of timeout kills existed."""
    monkeypatch.setattr(mutation_proof, "MUTANT_LIMIT_S", LIMIT, raising=False)
    _bundle(repo)
    result = _run(repo)
    assert result["mutants_applied"] == 3, result
    hung = _hang(result["killed"])
    assert [m.get("by") for m in hung] == ["timeout"], result
    assert result["mutant_control"]["green"] is True, result.get("mutant_control")
    assert result["mutant_control"]["seconds"] <= LIMIT / 3, result["mutant_control"]
    assert result["killed_by_timeout"] == 1
    assert not result.get("mutants_unmeasured"), result.get("mutants_unmeasured")
    # the two mutants a failure kills are filed exactly as before
    assert sorted((m["kind"], m.get("by")) for m in result["killed"]
                  if m["line"] == 5) == [("negate_condition", None),
                                         ("swap_operator", None)]
    findings = result["findings"]
    assert not any("a mutant gave no verdict" in f for f in findings), findings


def test_a_hanging_mutant_with_a_slow_control_stays_unmeasured(repo, monkeypatch):
    """The same mutant, but the unmutated selection itself needs more than a
    third of the limit: the timeout may be the load, not the mutant. Red on
    main: the entry did not say why it was no kill."""
    monkeypatch.setattr(mutation_proof, "MUTANT_LIMIT_S", LIMIT, raising=False)
    _bundle(repo, sleep=LIMIT / 3 + 0.5)
    result = _run(repo)
    assert not _hang(result["killed"]), result["killed"]
    hung = _hang(result.get("mutants_unmeasured"))
    assert len(hung) == 1, result.get("mutants_unmeasured")
    assert "more than a third" in hung[0].get("not_a_kill", ""), hung[0]
    assert result["mutant_control"]["seconds"] > LIMIT / 3, result["mutant_control"]
    assert result["killed_by_timeout"] == 0
    assert any("a mutant gave no verdict" in f for f in result["findings"]), result["findings"]


def test_a_timeout_the_duty_budget_cut_short_is_never_a_kill(repo, monkeypatch):
    """A per-mutant limit no budget reaches: every mutant run gets only what is
    left of the duty, the hang eats it, and the timeout measures the budget --
    never a kill, however fast the control was. Red on main: the entry did
    not name the budget as the reason."""
    monkeypatch.setattr(mutation_proof, "MUTANT_LIMIT_S", 10 ** 6, raising=False)
    _bundle(repo)
    result = _run(repo, budget_s=20)
    assert not _hang(result["killed"]), result["killed"]
    hung = _hang(result.get("mutants_unmeasured"))
    assert len(hung) == 1, result
    assert "the duty's budget" in hung[0].get("not_a_kill", ""), hung[0]
    assert result["mutant_control"]["green"] is True, result.get("mutant_control")
    assert result["killed_by_timeout"] == 0
    assert result["truncated"] is True


def test_the_timeout_rule_and_the_caged_runners_sentence():
    """The rule on its own, and the sentence it reads taken from the REAL
    ``run_caged`` (its cage call replaced by one that times out)."""
    fast = {"mutant_control": {"seconds": 1.0, "limit_s": 300, "green": True}}
    full = mutation_proof.MUTANT_LIMIT_S
    from delfin.agent.swarm import land

    def times_out(*a, **k):
        raise subprocess.TimeoutExpired(cmd="pytest", timeout=full)

    mp = pytest.MonkeyPatch()
    mp.setattr(land, "run_branch_code", times_out)
    try:
        with pytest.raises(RuntimeError) as caught:
            landcheck.run_caged(sys.executable, Path("."), ["tests/t.py"],
                                tag="mutant", limit=full)
    finally:
        mp.undo()
    why = str(caught.value)
    assert mutation_proof.timeout_kill(why, full, fast) == ""
    # the budget cut the limit; the control was slow, red, or never ran
    assert "budget" in mutation_proof.timeout_kill(why, full - 1, fast)
    slow = {"mutant_control": {"seconds": full / 3 + 1, "green": True}}
    assert "a third" in mutation_proof.timeout_kill(why, full, slow)
    red = {"mutant_control": {"seconds": 1.0, "green": False}}
    assert "not green" in mutation_proof.timeout_kill(why, full, red)
    assert "no green control" in mutation_proof.timeout_kill(why, full, {})
    # any other refusal is not a timeout, and a collection break keeps its path
    for other in ("mutant: the run wrote no JUnit report",
                  "mutant: pytest exited 3, which is not a finished run"):
        assert mutation_proof.timeout_kill(other, full, fast) == "not a timeout"
    shape = {**fast, "added_not_green_on_head": []}
    mutation_proof.no_verdict(shape, {"file": "a.py", "line": 1}, why, limit=full)
    mutation_proof.no_verdict(shape, {"file": "a.py", "line": 2},
                              "mutant: pytest exited 4, x", limit=full)
    assert [m["by"] for m in shape["killed"]] == ["timeout", "collection"]
    assert shape["killed_by_timeout"] == 1
    # a timeout kill counts for the mutation proof like any other kill
    proof = mutation_proof.judge(
        {"added_not_green_on_head": [], "own": [], "mutants_applied": 3,
         "survived": [], "killed": [{"file": "delfin/a.py", "line": n, "by": b}
                                    for n, b in ((1, "timeout"), (2, None), (3, None))]},
        {"delfin/a.py": {1, 2, 3}})
    assert proof["stands"] is True, proof

"""A behaviour-preserving bundle can land on its mutation proof; a base run
gets the time its selection needs.

Two defects of the lander's duty (``swarm wave land-test``), both measured on
2026-12-13:

* about ten file splits and dedups were refused for "not red on the base".
  A refactor's tests pin behaviour the base already has, so no test of it can
  be red there by construction -- while the duty's own mutation gate had
  killed every mutant of the moved code. ``swarm.mutation_proof`` decides
  when that proof stands in for red-on-base, and the result records which
  proof carried it (``red_on_base``);
* seven bundles got "base: the run did not finish within its 2829 s" at a
  host load of ~350: the base control (the merged run's selection again) was
  given a flat 40 % of what was left, less than the merged run had just
  needed. It now gets the merged run's measured time with a margin
  (``landcheck.control_limit``), and a timeout stays NOT measured.

The bundles below run through the product's ``landcheck.run`` with REAL
pytest on a planted repository (the seam the self-check suite uses; the cage
cannot be built on a test host).
"""

from __future__ import annotations

import sys
import time
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parent))

from test_the_harness_runs_the_landers_self_check import (  # noqa: E402
    Repo,
    _git,
    _real_pytest,
)

from delfin.agent.swarm import landcheck  # noqa: E402


@pytest.fixture
def repo(tmp_path, monkeypatch):
    return Repo(tmp_path, monkeypatch)

#: Main's module: three decisions and a refusal, which the bundle MOVES.
RULES = '''\
def classify(x):
    if x > 10:
        raise ValueError("too big")
    if x >= 5:
        return "big"
    return "small"


def is_small(x):
    return x < 5
'''

#: After the split: the old module only re-exports the moved code.
SHIM = "from delfin.rules_core import classify, is_small  # noqa: F401\n"

#: The bundle's test: it pins the behaviour main already has, so it is GREEN
#: on the base -- and it kills every mutant of the moved lines.
PINS = '''\
import pytest

from delfin.rules import classify, is_small


def test_the_split_keeps_the_refusal():
    with pytest.raises(ValueError):
        classify(11)


def test_the_split_keeps_the_boundaries():
    assert classify(10) == "big"
    assert classify(5) == "big"
    assert classify(4) == "small"


def test_the_split_keeps_is_small():
    assert is_small(4) is True
    assert is_small(5) is False
'''


def _main_has_rules(repo) -> None:
    """Main gains ``delfin/rules.py``; the bundle starts from that main."""
    repo.advance_main("delfin/rules.py", RULES)
    _git("merge", "-q", "--no-edit", "origin/main", cwd=repo.wt)


def _split(repo, pins: str = PINS) -> None:
    repo.change("delfin/rules_core.py", RULES)
    repo.change("delfin/rules.py", SHIM)
    repo.change("tests/test_rules_split.py", pins)
    repo.commit("split rules into rules_core")


def _run(repo, **kw) -> dict:
    return landcheck.run(repo.wt, repo.base, caged_pytest=kw.pop("caged", _real_pytest),
                         cage=(True, ""), **kw)


def _not_red_findings(result) -> list[str]:
    return [f for f in result["findings"] if f.startswith("not red on the base")]


# -- (a) a refactor whose mutants are all killed lands on the proof ----------


def test_a_split_whose_mutants_all_die_is_carried_by_the_mutation_proof(repo):
    """Red on main: the same bundle got one "not red on the base" finding per
    pin and nothing recorded which proof was missing."""
    _main_has_rules(repo)
    _split(repo)
    result = _run(repo)
    # The precondition this case is about: every pin IS green on the base.
    assert result["not_red"] and all(n["state"] == "pass" for n in result["not_red"])
    proof = result["mutation_proof"]
    assert proof["stands"] is True, proof
    assert proof["applied"] >= proof["min_mutants"], proof
    assert proof["killed"] == proof["applied"] == proof["on_changed_lines"], proof
    assert proof["survived"] == 0, proof
    assert result["red_on_base"] == "mutation_proof", result.get("red_on_base")
    assert result["added_not_green_on_head"] == [], result["added_not_green_on_head"]
    assert _not_red_findings(result) == [], result["findings"]


# -- (b) one surviving mutant and the proof does not stand -------------------


@pytest.mark.parametrize("security_relevant", [True, False])
def test_one_surviving_mutant_keeps_the_refusal(repo, monkeypatch, security_relevant):
    """The pin no longer checks ``classify(10)``, so ``x > 10 -> x >= 10``
    survives. Blocking (a security-relevant module) or not, the proof needs
    EVERY mutant killed: a survivor is a changed decision no added test sees."""
    if security_relevant:
        monkeypatch.setattr(landcheck, "SECURITY_RELEVANT_MODULES",
                            ("delfin/rules_core.py",))
    _main_has_rules(repo)
    _split(repo, PINS.replace('    assert classify(10) == "big"\n', ""))
    result = _run(repo)
    proof = result["mutation_proof"]
    assert proof["stands"] is False and proof["survived"] >= 1, proof
    assert proof["blocking_survived"] == (proof["survived"] if security_relevant else 0)
    assert result["red_on_base"] == "missing"
    lines = _not_red_findings(result)
    assert lines and all("mutation proof does not stand in" in f and "survived" in f
                         for f in lines), result["findings"]
    assert result["ok"] is False


# -- (c) a feature with no red test is still refused --------------------------


def test_a_feature_whose_tests_are_green_on_the_base_is_still_refused(repo):
    """A new refusal of negative input, tested only with what main already
    answers: its ``<`` and its ``raise`` survive, so the proof cannot carry
    the feature and red-on-base is still required."""
    _main_has_rules(repo)
    repo.change("delfin/rules.py", RULES.replace(
        "def classify(x):\n",
        'def classify(x):\n    if x < 0:\n        raise ValueError("negative")\n'))
    repo.change("tests/test_rules_feature.py",
                "from delfin.rules import classify\n\n\n"
                "def test_small_numbers_are_small():\n"
                "    assert classify(4) == 'small'\n")
    repo.commit("refuse negative input")
    result = _run(repo)
    assert result["mutation_proof"]["stands"] is False, result["mutation_proof"]
    assert result["red_on_base"] == "missing"
    assert _not_red_findings(result), result["findings"]
    assert result["ok"] is False


def test_the_proof_refuses_each_weaker_shape():
    """The judge alone, on result shapes the gate can produce."""
    from delfin.agent.swarm import mutation_proof as mp
    changed = {"delfin/a.py": {1, 2, 3}}
    good = {"added_not_green_on_head": [], "own": [], "mutants_applied": 3,
            "killed": [{"file": "delfin/a.py", "line": n} for n in (1, 2, 3)],
            "survived": []}
    assert mp.judge(good, changed)["stands"] is True
    cases = {
        "head not measured": {k: v for k, v in good.items()
                              if k != "added_not_green_on_head"},
        "red on head": {**good, "added_not_green_on_head": ["tests/t.py::t"]},
        "too few": {**good, "mutants_applied": 2, "killed": good["killed"][:2]},
        "truncated": {**good, "truncated": True},
        "unapplied": {**good, "unapplied": [{"file": "delfin/a.py"}]},
        "elsewhere": {**good, "killed": [*good["killed"][:2],
                                         {"file": "delfin/b.py", "line": 1}]},
    }
    for name, shape in cases.items():
        got = mp.judge(shape, changed)
        assert got["stands"] is False and got["why"], (name, got)


# -- (d) the base control's budget, and a timeout is never green -------------


def test_the_control_budget_is_the_merged_runs_measured_time_with_a_margin():
    # The field case: 3650 s merged, 7072 s left -> 2829 s before (timed out).
    assert landcheck.control_limit(7072, 3650) == pytest.approx(5475)
    # A fast merged run keeps the old floor of 40 % of what is left ...
    assert landcheck.control_limit(10000, 100) == pytest.approx(4000)
    # ... and nothing ever gets more than what is left.
    assert landcheck.control_limit(1000, 900) == pytest.approx(1000)


def _slow_merged(seconds: float, seen: dict, *, base_raises: bool = False):
    def caged(python, tree, tests, *, tag, limit, **kw):
        seen.setdefault(tag, []).append(limit)
        if tag == "merged":
            t0 = time.monotonic()
            time.sleep(seconds)
            got = _real_pytest(python, tree, tests, tag=tag, limit=limit)
            seen["merged_s"] = time.monotonic() - t0
            return got
        if tag == "base" and base_raises:
            raise RuntimeError(f"base: the run did not finish within its {int(limit)} s")
        return _real_pytest(python, tree, tests, tag=tag, limit=limit)
    return caged


def test_the_base_control_gets_at_least_what_the_merged_run_took(repo):
    """Red on main: with 20 s and a 7 s merged run, the base got 40 % of the
    ~12 s left -- under 5 s for the same selection."""
    repo.change("tests/test_new.py", "def test_new():\n    assert True\n")
    repo.change("delfin/mod.py", "def decide(value):\n    return value + 1\n")
    repo.commit()
    seen: dict = {}
    result = _run(repo, caged=_slow_merged(7.0, seen), budget_s=20)
    assert seen.get("base"), seen
    assert seen["base"][0] >= seen["merged_s"], seen
    assert result["control_budget_s"]["limit_s"] >= seen["merged_s"] - 0.1, result


def test_a_base_that_cannot_fit_is_not_started_and_not_green(repo):
    repo.change("delfin/mod.py", "def decide(value):\n    return value + 1\n")
    repo.change("tests/test_new.py", "def test_new():\n    assert True\n")
    repo.commit()
    seen: dict = {}
    result = _run(repo, caged=_slow_merged(5.0, seen), budget_s=8)
    assert "base" not in seen, seen
    assert "NOT started" in (result.get("not_measured") or ""), result
    assert result["ok"] is False
    assert any("NOT measured, not green" in f for f in result["findings"])


def test_a_base_run_that_times_out_is_never_green(repo):
    repo.change("delfin/mod.py", "def decide(value):\n    return value + 1\n")
    repo.change("tests/test_new.py", "def test_new():\n    assert True\n")
    repo.commit()
    seen: dict = {}
    result = _run(repo, caged=_slow_merged(0.0, seen, base_raises=True))
    assert seen.get("base"), seen
    assert "did not finish within" in (result.get("not_measured") or ""), result
    assert result["ok"] is False
    assert any("NOT measured, not green" in f for f in result["findings"])


# -- (e) mutants come from production code; a collection break is handled ----


def test_no_mutant_is_drawn_from_test_code_at_any_depth(repo):
    """A real SQC land-test stopped at mutant 1 with "pytest exited 4": mutants
    of TEST code -- a test's own lines, an import-time parametrize source in a
    test helper -- break collection instead of the code under test. Only the
    production module may yield mutants."""
    repo.change("delfin/prod.py", "def gate(x):\n    if x > 1:\n        return True\n"
                                  "    return False\n")
    # (a) an added test under a NESTED tests/ directory, with decisive lines
    repo.change("pkg/tests/test_deep.py",
                "from delfin.prod import gate\n\n\ndef test_gate():\n"
                "    if gate(2):\n        return\n    raise AssertionError\n")
    # (b) a helper whose module-level tuple feeds a parametrize at import
    repo.change("pkg/tests/support.py", 'CASES = ("one", "two", "three")\n')
    repo.change("pkg/conftest.py", 'LEVELS = ("a", "b")\n')
    repo.change("tests/helpers/cases.py", 'NAMES = ("x", "y")\n')
    repo.commit()
    files = {m["file"] for m in landcheck.mutants(repo.wt, repo.base)}
    assert files == {"delfin/prod.py"}, files
    assert landcheck.product_files(repo.wt, repo.base) == ["delfin/prod.py"]


def _verdict_pytest(python, tree, tests, *, tag, limit, **_):
    """REAL pytest whose exit code is judged as the cage runner judges it
    (``landcheck.report_verdict``): an exit 2/4 is no verdict, as in the field."""
    import subprocess
    report = Path(tree) / f".{tag}-report.xml"
    done = subprocess.run([python, "-m", "pytest", "-q", "-p", "no:cacheprovider",
                           "-p", "no:randomly", f"--junitxml={report}",
                           *[str(t) for t in tests]],
                          cwd=str(tree), capture_output=True, text=True, timeout=600)
    got = landcheck.cases(report) if report.is_file() else {}
    return landcheck.report_verdict(got, done.returncode, tests, tag=tag)


def test_a_production_mutant_that_breaks_collection_is_a_recorded_kill(repo):
    """Dropping the last name of a production tuple makes the added test module
    fail at import. Before, that one mutant ended the whole duty as NOT
    measured; now it is killed -- because the same node ids ran green without
    the mutant -- and the kill says it was by collection."""
    repo.advance_main("delfin/names.py", 'NAMES = ("alpha", "gamma")\n')
    _git("merge", "-q", "--no-edit", "origin/main", cwd=repo.wt)
    repo.change("delfin/names.py", 'NAMES = ("alpha", "beta")\n')
    repo.change("tests/test_names.py",
                "from delfin.names import NAMES\n\nFIRST, SECOND = NAMES\n\n\n"
                "def test_the_second_name_is_beta():\n    assert SECOND == 'beta'\n")
    repo.commit()
    result = _run(repo, caged=_verdict_pytest)
    assert result.get("not_measured") in (None, ""), result.get("not_measured")
    by_collection = [m for m in result["killed"] if m.get("by") == "collection"]
    assert by_collection and by_collection[0]["file"] == "delfin/names.py", result["killed"]
    assert not result.get("mutants_unmeasured"), result.get("mutants_unmeasured")


def test_a_collection_break_is_a_kill_only_after_a_green_head():
    from delfin.agent.swarm import mutation_proof as mp
    exit4 = "mutant: pytest exited 4, which is not a finished run"
    assert mp.collection_kill(exit4, {"added_not_green_on_head": []}) == "killed"
    # the head was not green, or its state was never measured: not measured
    assert mp.collection_kill(exit4, {"added_not_green_on_head": ["t::x"]}) == ""
    assert mp.collection_kill(exit4, {}) == ""
    # a timeout or a missing report is never a kill
    for why in ("mutant: the run did not finish within its 300 s",
                "mutant: the run wrote no JUnit report",
                "mutant: pytest exited 3, which is not a finished run"):
        assert mp.collection_kill(why, {"added_not_green_on_head": []}) == "", why
    # and an unmeasured mutant blocks the proof and is a finding
    shape = {"added_not_green_on_head": [], "own": [], "mutants_applied": 3,
             "killed": [{"file": "delfin/a.py", "line": n} for n in (1, 2, 3)],
             "survived": [], "mutants_unmeasured": [{"file": "delfin/a.py", "line": 4,
                                                     "kind": "drop_raise", "why": "x"}]}
    assert mp.judge(shape, {"delfin/a.py": {1, 2, 3, 4}})["stands"] is False
    assert any("NOT measured" in f for f in landcheck.blocking_findings(
        {**shape, "tests": ["tests/t.py"]}))

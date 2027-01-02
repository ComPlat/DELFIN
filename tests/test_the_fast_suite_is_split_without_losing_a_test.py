"""The fast suite runs as shards, and the required check proves they ran it all.

Input: .github/ci/ci_shards.py (plan, verify), .github/ci/shard_plugin.py
(the pytest side) and the `test-shard` / `test` jobs in ci.yml.
Output: the properties the required check `tests (py3.11)` rests on:

- every collected test file is assigned to exactly one shard, whatever the
  durations file knows, and the plan does not depend on input order;
- the shards' reports pass verification only when together they ran every
  collected test exactly once, for this commit, with exit status 0; every
  other case, a missing report included, fails;
- the plugin selects after ``-m`` deselection and leaves no shard variable
  behind for a test's subprocess;
- the workflow runs the aggregator whatever the shards concluded, fails it
  unless they all succeeded, and verifies the same shard count the matrix
  defines;
- the shard step's command is still the plain fast-suite command, which
  delfin.agent.verify_recipe reads as this project's test command.
"""

from __future__ import annotations

import importlib.util
import json
import os
import shutil
import subprocess
import sys
from pathlib import Path

import pytest
import yaml

from conftest import child_env

ROOT = Path(__file__).resolve().parents[1]
CI_DIR = ROOT / ".github" / "ci"
FAST = 'pytest -q -m "not slow" --timeout=300 --timeout-method=signal'


def _load_ci_shards():
    spec = importlib.util.spec_from_file_location(
        "ci_shards_under_test", CI_DIR / "ci_shards.py")
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


cs = _load_ci_shards()


def _ci_jobs() -> dict:
    return yaml.safe_load(
        (ROOT / ".github" / "workflows" / "ci.yml").read_text(
            encoding="utf-8"))["jobs"]


# --------------------------------------------------------------------------
# the plan
# --------------------------------------------------------------------------

def _repo_test_files() -> list[str]:
    return sorted(p.relative_to(ROOT).as_posix()
                  for p in (ROOT / "tests").rglob("test_*.py"))


@pytest.mark.parametrize("shards", [1, 2, 3, 4, 5, 8])
def test_every_file_lands_in_exactly_one_shard(shards):
    durations = cs.load_durations()
    files = _repo_test_files() + ["tests/test_not_measured_yet.py"]
    plan = cs.plan(files, durations, shards)

    assert set(plan) == set(files)
    assert set(plan.values()) <= set(range(1, shards + 1))
    assert len(set(plan.values())) == min(shards, len(files))


def test_a_file_without_a_measured_duration_is_still_assigned():
    plan = cs.plan(["tests/test_a.py", "tests/test_new.py"],
                   {"tests/test_a.py": 10.0}, 4)
    assert set(plan) == {"tests/test_a.py", "tests/test_new.py"}


def test_the_plan_is_a_function_of_its_inputs_only():
    durations = cs.load_durations()
    files = _repo_test_files()
    a = cs.plan(files, durations, 4)
    b = cs.plan(list(reversed(files)), dict(reversed(durations.items())), 4)
    assert a == b
    assert cs.plan_digest(a) == cs.plan_digest(b)


def test_the_measured_durations_balance_the_shards_the_matrix_runs():
    """A plan that leaves one shard 5 % above the mean wastes what the split
    was for. Asked for the shard count the workflow's matrix runs (six from
    2026-11-29, when four had grown to 20-26 min against a 30-min limit;
    seven since 2026-12-15, when six had grown to 19-26 min and one met a
    runner 1.3x slower than the median)."""
    n = len(_ci_jobs()["test-shard"]["strategy"]["matrix"]["shard"])
    durations = cs.load_durations()
    files = sorted(durations)
    plan = cs.plan(files, durations, n)
    load = [sum(durations[f] for f in files if plan[f] == k)
            for k in range(1, n + 1)]
    assert max(load) <= 1.05 * (sum(load) / n), load


# --------------------------------------------------------------------------
# verification of the shard reports
# --------------------------------------------------------------------------

_UNIVERSE = [f"tests/test_{c}.py::test_{i}" for c in "abcdef" for i in range(3)]


def _reports(root: Path, shards: int = 3, sha: str = "abc") -> Path:
    files = sorted({cs.file_of(n) for n in _UNIVERSE})
    plan = cs.plan(files, {}, shards)
    for k in range(1, shards + 1):
        d = root / f"tests-shard-{k}"
        d.mkdir(parents=True)
        sel = [n for n in _UNIVERSE if plan[cs.file_of(n)] == k]
        (d / "universe.txt").write_text("\n".join(sorted(_UNIVERSE)) + "\n")
        (d / "selected.txt").write_text("".join(n + "\n" for n in sel))
        (d / "ran.txt").write_text("".join(n + "\n" for n in sel))
        (d / "meta.json").write_text(json.dumps({
            "shard": k, "shards": shards, "sha": sha, "exitstatus": 0,
            "plan_digest": cs.plan_digest(plan)}))
    return root


def test_complete_reports_pass(tmp_path):
    problems, summary = cs.verify(_reports(tmp_path / "r"), 3, "abc")
    assert problems == []
    assert any("union of shards: 18" in line for line in summary)


def _meta(d: Path, **change):
    meta = json.loads((d / "meta.json").read_text())
    meta.update(change)
    (d / "meta.json").write_text(json.dumps(meta))


def _drop_line(path: Path, index: int = 0):
    lines = path.read_text().splitlines()
    del lines[index]
    path.write_text("".join(l + "\n" for l in lines))


def _append(path: Path, line: str):
    path.write_text(path.read_text() + line + "\n")


_TAMPER = {
    "a shard's artefact is missing":
        lambda r: shutil.rmtree(r / "tests-shard-2"),
    "every artefact is missing":
        lambda r: [shutil.rmtree(d) for d in list(r.iterdir())],
    "a report lacks its meta.json (the run died)":
        lambda r: (r / "tests-shard-1" / "meta.json").unlink(),
    "a report lacks ran.txt":
        lambda r: (r / "tests-shard-3" / "ran.txt").unlink(),
    "a report lacks universe.txt":
        lambda r: (r / "tests-shard-3" / "universe.txt").unlink(),
    "a report lacks selected.txt":
        lambda r: (r / "tests-shard-3" / "selected.txt").unlink(),
    "a shard index twice, one missing":
        lambda r: _meta(r / "tests-shard-2", shard=1),
    "a shard index outside 1..N":
        lambda r: _meta(r / "tests-shard-2", shard=7),
    "a report from another split":
        lambda r: _meta(r / "tests-shard-1", shards=4),
    "a report from another commit":
        lambda r: _meta(r / "tests-shard-1", sha="def"),
    "a shard whose pytest failed":
        lambda r: _meta(r / "tests-shard-3", exitstatus=1),
    "the shards computed different plans":
        lambda r: _meta(r / "tests-shard-3", plan_digest="0" * 64),
    "an unreadable meta.json":
        lambda r: (r / "tests-shard-1" / "meta.json").write_text("{"),
    "a selected test that never finished":
        lambda r: _drop_line(r / "tests-shard-1" / "ran.txt"),
    "a test that ran twice":
        lambda r: _append(r / "tests-shard-1" / "ran.txt",
                          (r / "tests-shard-1" / "ran.txt")
                          .read_text().splitlines()[0]),
    "a test nobody selected":
        lambda r: _drop_line(r / "tests-shard-2" / "selected.txt")
        or _drop_line(r / "tests-shard-2" / "ran.txt"),
    "a test selected by two shards":
        lambda r: [_append(r / "tests-shard-2" / n,
                           (r / "tests-shard-1" / "selected.txt")
                           .read_text().splitlines()[0])
                   for n in ("selected.txt", "ran.txt")],
    "a shard collected a different suite":
        lambda r: _append(r / "tests-shard-2" / "universe.txt",
                          "tests/test_z.py::test_0"),
    "an extra report directory":
        lambda r: shutil.copytree(r / "tests-shard-1", r / "stray"),
}


@pytest.mark.parametrize("case", sorted(_TAMPER))
def test_an_incomplete_split_fails(tmp_path, case):
    root = _reports(tmp_path / "r")
    _TAMPER[case](root)
    problems, _ = cs.verify(root, 3, "abc")
    assert problems, f"{case}: verify passed"


def test_no_download_at_all_fails(tmp_path):
    problems, _ = cs.verify(tmp_path / "never-created", 4, "abc")
    assert problems


def test_a_test_split_from_its_file_fails(tmp_path):
    """No file may run in two shards, even if no node id repeats."""
    root = _reports(tmp_path / "r")
    one = root / "tests-shard-1"
    moved = one.joinpath("selected.txt").read_text().splitlines()[0]
    _drop_line(one / "selected.txt")
    _drop_line(one / "ran.txt")
    two = root / "tests-shard-2"
    _append(two / "selected.txt", moved)
    _append(two / "ran.txt", moved)
    problems, _ = cs.verify(root, 3, "abc")
    assert any("split between" in p for p in problems), problems


def test_the_command_line_exits_1_on_an_incomplete_split(tmp_path):
    root = _reports(tmp_path / "r")
    ok = subprocess.run([sys.executable, str(CI_DIR / "ci_shards.py"),
                         "verify", str(root), "--shards", "3", "--sha", "abc"],
                        capture_output=True, text=True,
                        env={**os.environ, "GITHUB_STEP_SUMMARY": ""})
    assert ok.returncode == 0, ok.stdout + ok.stderr
    shutil.rmtree(root / "tests-shard-3")
    bad = subprocess.run([sys.executable, str(CI_DIR / "ci_shards.py"),
                          "verify", str(root), "--shards", "3", "--sha", "abc"],
                         capture_output=True, text=True,
                         env={**os.environ, "GITHUB_STEP_SUMMARY": ""})
    assert bad.returncode == 1
    assert "shard 3 has no report" in bad.stdout


# --------------------------------------------------------------------------
# the durations command, and the weight it books an unmeasured file at
# --------------------------------------------------------------------------

def _durations_cli(root, tmp_path: Path):
    """Run `ci_shards.py durations ROOT` as CI runs it, in a child.

    ``child_env(tmp_path)``: the child imports delfin's state paths like any
    ``sys.executable`` child and must resolve its sinks outside the real home.
    """
    env = {**child_env(tmp_path), "GITHUB_STEP_SUMMARY": ""}
    roots = [str(r) for r in root] if isinstance(root, list) else [str(root)]
    return subprocess.run([sys.executable, str(CI_DIR / "ci_shards.py"),
                           "durations", *roots],
                          capture_output=True, text=True, env=env,
                          cwd=str(tmp_path))


def _durations_reports(root: Path, shards: int = 3) -> Path:
    """Reports that pass verify, each carrying a durations.json."""
    files = sorted({cs.file_of(n) for n in _UNIVERSE})
    plan = cs.plan(files, {}, shards)
    for k in range(1, shards + 1):
        d = root / f"tests-shard-{k}"
        d.mkdir(parents=True)
        sel = [n for n in _UNIVERSE if plan[cs.file_of(n)] == k]
        (d / "universe.txt").write_text("\n".join(sorted(_UNIVERSE)) + "\n")
        (d / "selected.txt").write_text("".join(n + "\n" for n in sel))
        (d / "ran.txt").write_text("".join(n + "\n" for n in sel))
        (d / "meta.json").write_text(json.dumps({
            "shard": k, "shards": shards, "sha": "abc", "exitstatus": 0,
            "plan_digest": cs.plan_digest(plan)}))
        (d / "durations.json").write_text(json.dumps(
            {cs.file_of(n): 1.0 for n in sel}))
    return root


def test_a_complete_green_report_set_writes_the_whole_durations_file(
        tmp_path):
    """The control: this passes on the base too, which is the point.

    A rule that refuses everything would pass the two refusal tests below and
    be useless; this pins that a complete, green set still exits 0 and carries
    every file the shards measured.
    """
    run = _durations_cli(_durations_reports(tmp_path / "r"), tmp_path)
    assert run.returncode == 0, run.stdout + run.stderr
    files = json.loads(run.stdout)["files"]
    assert len(files) == len({cs.file_of(n) for n in _UNIVERSE}) == 6


def test_durations_refuses_a_missing_shard_report(tmp_path):
    """A partial download must not be written as a complete durations file.

    Base: `durations` never read a report count or an exit status, so it wrote
    the files of the reports it did get and exited 0 -- a file that silently
    books every missing shard's tests at the unmeasured weight.
    """
    root = _durations_reports(tmp_path / "r")
    shutil.rmtree(root / "tests-shard-2")
    run = _durations_cli(root, tmp_path)
    assert run.returncode == 1, run.stdout + run.stderr
    assert not run.stdout.strip().startswith("{"), (
        "a refused durations run must write no JSON: " + run.stdout[:200])
    assert "shard 2 has no report" in run.stderr


def test_durations_refuses_a_shard_whose_pytest_failed(tmp_path):
    """A shard that exited non-zero measured an unknown part of the suite."""
    root = _durations_reports(tmp_path / "r")
    _meta(root / "tests-shard-3", exitstatus=1)
    run = _durations_cli(root, tmp_path)
    assert run.returncode == 1, run.stdout + run.stderr
    assert not run.stdout.strip().startswith("{"), run.stdout[:200]
    assert "exit status 1" in run.stderr


def _with_seconds(root: Path, seconds: float) -> Path:
    """Every file of the reports under *root* measured at *seconds*."""
    for d in root.iterdir():
        p = d / "durations.json"
        p.write_text(json.dumps({f: seconds for f in json.loads(p.read_text())}))
    return root


def test_several_runs_book_each_file_at_its_median(tmp_path):
    """One ROOT per green run; a file is booked at the median of its runs.

    One run's seconds carry that run's noise -- on main a file measured
    166 s in one run and 578 s in another -- and the plan packs files to the
    second. Three runs at 1, 9 and 2 s book 2 s: the mean (4 s) would let
    the one slow run move the plan, the median does not.
    """
    roots = [_with_seconds(_durations_reports(tmp_path / f"r{i}"), s)
             for i, s in enumerate((1.0, 9.0, 2.0))]
    run = _durations_cli(roots, tmp_path)
    assert run.returncode == 0, run.stdout + run.stderr
    files = json.loads(run.stdout)["files"]
    assert set(files.values()) == {2.0}, files

    # Two runs: the middle of the two. One run: that run, unchanged.
    run = _durations_cli(roots[:2], tmp_path)
    assert set(json.loads(run.stdout)["files"].values()) == {5.0}
    run = _durations_cli(roots[1], tmp_path)
    assert set(json.loads(run.stdout)["files"].values()) == {9.0}


def test_several_runs_are_refused_if_one_is_incomplete(tmp_path):
    """Every run is held to the same verify: one partial download among
    complete ones refuses the whole write."""
    good = _durations_reports(tmp_path / "good")
    bad = _durations_reports(tmp_path / "bad")
    shutil.rmtree(bad / "tests-shard-2")
    run = _durations_cli([good, bad], tmp_path)
    assert run.returncode == 1, run.stdout + run.stderr
    assert not run.stdout.strip().startswith("{"), run.stdout[:200]
    assert "shard 2 has no report" in run.stderr


def test_an_unmeasured_file_is_booked_by_the_stated_rule():
    """The weight is stated and measured, not the median it replaced.

    The median of this repository's durations is 0.07 s while the heaviest
    unmeasured file takes 228 s, so the median books a new heavy file at
    1/3000 of its cost. The stated rule is the nearest-rank p95 of the
    durations known for the files being planned (UNMEASURED_QUANTILE); this
    pins both the constant and the value it produces, so neither the rule nor
    the numbers behind it can drift apart silently.
    """
    assert cs.UNMEASURED_QUANTILE == 0.95
    known = {"tests/test_a.py": 1.0, "tests/test_b.py": 5.0,
             "tests/test_c.py": 100.0}
    files = [*known, "tests/test_new.py"]
    # nearest rank p95 of [1, 5, 100] is 100.0; the median is 5.0
    assert cs.unmeasured_weight(files, known) == 100.0
    assert cs.unmeasured_weight(["tests/test_new.py"], {}) == 1.0


def test_an_unmeasured_file_moves_the_plan_as_a_heavy_file():
    """The booking rule must reach `plan`, not only the helper.

    A file the durations dict does not know is placed by the same greedy
    longest-first pass as a measured one, so it is only placed correctly if it
    is BOOKED at the weight it will really cost. The population below is the
    small-shard case where the two rules cannot agree: 18 light files and one
    200 s file are known (the median books 1.0 s), and a new file that really
    takes 200 s arrives. The nearest-rank p95 of the 19 known durations is
    200.0 s, so the p95 rule gives the two heavy files one shard each; the
    median books the new file at 1.0 s, and one shard ends up 18 s heavier
    than the other.

    The scored value is the spread, not a shard index: a shard assignment is
    an implementation detail, the balanced load is what the split exists for.
    """
    known = {f"tests/test_l{c:02d}.py": 1.0 for c in range(18)}
    known["tests/test_heavy.py"] = 200.0
    files = [*known, "tests/test_new_heavy.py"]
    true = {**known, "tests/test_new_heavy.py": 200.0}   # it really takes 200 s
    plan = cs.plan(files, known, 2)
    load = [0.0, 0.0]
    for f in files:
        load[plan[f] - 1] += true[f]
    assert max(load) == min(load), (
        "the unmeasured heavy file was booked light, so the plan split the "
        f"load {load[0]:.0f}/{load[1]:.0f} s instead of evenly")


def test_the_plan_balances_the_repo_s_files_including_unmeasured_ones():
    """The balance test the suite had could not see an unmeasured file.

    It iterated ``sorted(durations)``, so the 128 test files this tree has and
    the durations file does not were absent from the very plan it scored.
    This one plans over a population in which the heaviest files ARE
    unmeasured -- removed from the durations dict, exactly as a new file is --
    and scores the plan against their real recorded durations. The bound is
    the worst spread over K=1..20 and 50 heavy files hidden.

    Measured on this tree's corpus (3735 files, 6025 s), 6 shards: the base
    median rule reaches 1.328 (K=12); the stated p95 rule 1.178 (K=29). The
    1.20 bound separated them with margin on both sides, which is why it was
    not set at 1.18 -- a bound that only the exact new number satisfies would
    fail on the next CI re-measurement for no defect.

    Since 2026-12-15 the matrix runs seven shards, and the bound is stated in
    what a misplaced heavy file costs whatever the shard count: the seconds
    the worst shard carries above the mean one, as a share of the whole
    suite. A ratio to the mean shard grows with the count for the same
    misplaced seconds (the mean shrinks), so 1.20 at six shards -- 1/30 of
    the suite -- is 1.233 at seven. Measured as that share, on the 2026-12-10
    corpus (3735 files, 6025 s) and on the 2026-12-15 one (3891 files,
    6250 s), for 6 and 7 shards: the p95 rule reaches 2.3 %, 3.1 %, 2.4 % and
    3.3 %; the median rule 5.5 %, 3.8 %, 3.9 % and 3.8 %. 3.5 % separates the
    two rules in all four. It is 1.21x the mean shard at six and 1.245x at
    seven.

    The 2026-12-23 corpus (4066 files, 7513 s: the per-file median of five
    green main runs, see ``ci_shards.py durations``), 7 shards: the p95 rule
    reaches 4.1 % (K=50; 3.4 % over K=1..20), the median rule 5.2 % (K=50;
    4.4 % over K=1..20). 3.5 % no longer separates them at K=50 -- the p95
    rule itself crosses it there -- and 4.5 % does on this corpus, which is
    the one the test scores: the median rule this test exists to keep out
    still fails it. (On the earlier corpora the median rule stayed under
    4.5 %; a re-measurement re-checks the separation, as this one did.)
    """
    durations = cs.load_durations()
    shards = len(_ci_jobs()["test-shard"]["strategy"]["matrix"]["shard"])
    total = sum(durations.values())
    worst, worst_k = 0.0, None
    for k in (*range(1, 21), 50):
        hidden = set(sorted(durations, key=lambda f: -durations[f])[:k])
        files = sorted(durations)
        known = {f: durations[f] for f in files if f not in hidden}
        # cs.plan does the booking itself -- the test does not reimplement the
        # rule, so it measures the rule the planner really applies.
        plan = cs.plan(files, known, shards)
        load = [0.0] * shards
        for f in files:
            load[plan[f] - 1] += durations[f]      # TRUE, not booked
        share = (max(load) - sum(load) / shards) / sum(load)
        if share > worst:
            worst, worst_k = share, k
    assert worst <= 0.045, (f"placing the {worst_k} heaviest files as "
                            f"unmeasured puts {worst:.1%} of the suite on one "
                            f"shard above the mean one ({shards} shards)")
    assert abs(sum(load) - total) < 1e-6, "scored against a different corpus"


# --------------------------------------------------------------------------
# the plugin, driven through pytest itself
# --------------------------------------------------------------------------

_CONFTEST = '''
import pytest
def pytest_configure(config):
    config.addinivalue_line("markers", "slow: heavy")
def pytest_collection_modifyitems(config, items):
    for item in items:
        if "heavy" in item.nodeid:
            item.add_marker(pytest.mark.slow)
'''

_ENV_TEST = '''
import os
def test_the_shard_left_nothing_behind():
    assert "PYTEST_ADDOPTS" not in os.environ
    assert ".github" not in os.environ.get("PYTHONPATH", "")
'''


def _tree(root: Path) -> Path:
    root.mkdir()
    (root / "conftest.py").write_text(_CONFTEST)
    for i in range(6):
        (root / f"test_f{i}.py").write_text(
            "import pytest\n"
            "@pytest.mark.parametrize('x', [1, 2])\n"
            "def test_a(x):\n    pass\n")
    (root / "test_heavy.py").write_text("def test_heavy():\n    pass\n")
    (root / "test_env.py").write_text(_ENV_TEST)
    return root


def _run_shard(tree: Path, k: int, n: int, report: Path, *extra: str):
    env = {**os.environ, "GITHUB_SHA": "abc",
           "PYTHONPATH": str(CI_DIR),
           "PYTEST_ADDOPTS": f"-p shard_plugin --shard={k}/{n} "
                             f"--shard-report={report}"}
    return subprocess.run(
        [sys.executable, "-m", "pytest", "-q", "-p", "no:cacheprovider",
         *extra],
        cwd=tree, env=env, capture_output=True, text=True, timeout=120)


def test_three_shards_run_the_suite_once(tmp_path):
    tree = _tree(tmp_path / "suite")
    reports = tmp_path / "reports"
    for k in (1, 2, 3):
        proc = _run_shard(tree, k, 3, reports / f"tests-shard-{k}",
                          "-m", "not slow")
        assert proc.returncode == 0, proc.stdout + proc.stderr

    problems, _ = cs.verify(reports, 3, "abc")
    assert problems == []
    universe = (reports / "tests-shard-1" / "universe.txt").read_text()
    assert "test_heavy" not in universe, "selection ran before -m"
    assert universe.count("\n") == 13
    durations = json.loads(
        (reports / "tests-shard-1" / "durations.json").read_text())
    assert durations and all(f.startswith("test_") for f in durations)


def test_a_shard_that_saw_another_suite_fails_verification(tmp_path):
    """Shard 3 without -m: it collects the slow test too."""
    tree = _tree(tmp_path / "suite")
    reports = tmp_path / "reports"
    for k in (1, 2):
        _run_shard(tree, k, 3, reports / f"tests-shard-{k}", "-m", "not slow")
    _run_shard(tree, 3, 3, reports / "tests-shard-3")

    problems, _ = cs.verify(reports, 3, "abc")
    assert any("different suite" in p for p in problems), problems


def test_a_failing_test_reaches_the_report(tmp_path):
    tree = _tree(tmp_path / "suite")
    (tree / "test_f0.py").write_text("def test_a():\n    assert False\n")
    reports = tmp_path / "reports"
    for k in (1, 2):
        _run_shard(tree, k, 2, reports / f"tests-shard-{k}", "-m", "not slow")

    problems, _ = cs.verify(reports, 2, "abc")
    assert any("exit status 1" in p for p in problems), problems


def test_without_a_shard_the_plugin_does_nothing(tmp_path):
    tree = _tree(tmp_path / "suite")
    env = {**os.environ, "PYTHONPATH": str(CI_DIR),
           "PYTEST_ADDOPTS": "-p shard_plugin"}
    proc = subprocess.run(
        [sys.executable, "-m", "pytest", "-q", "-p", "no:cacheprovider",
         "-m", "not slow", "--deselect", "test_env.py"],
        cwd=tree, env=env, capture_output=True, text=True, timeout=120)
    assert proc.returncode == 0, proc.stdout + proc.stderr
    assert "12 passed" in proc.stdout, proc.stdout


# --------------------------------------------------------------------------
# the workflow
# --------------------------------------------------------------------------

def test_the_required_check_is_the_aggregator():
    jobs = _ci_jobs()
    named = [k for k, j in jobs.items() if j.get("name") == "tests (py3.11)"]
    assert named == ["test"], named
    agg = jobs["test"]
    # `reuse`: a push to main whose tree a green batch run tested
    # (tests/test_a_push_to_main_reuses_only_a_tested_tree.py).
    assert agg["needs"] in ("test-shard", ["test-shard"], ["test-shard", "reuse"])
    # Without !cancelled() a failed shard would skip the aggregator, and a
    # skipped required check counts as passed.
    assert agg["if"].replace(" ", "") == "${{!cancelled()}}"


def _step(job: dict, name_part: str) -> dict:
    hits = [s for s in job["steps"] if name_part in s.get("name", "")]
    assert len(hits) == 1, [s.get("name") for s in job["steps"]]
    return hits[0]


@pytest.mark.parametrize("result,passes", [
    ("success", True), ("failure", False), ("cancelled", False),
    ("skipped", False), ("", False)])
def test_the_aggregator_fails_unless_every_shard_succeeded(result, passes):
    step = _step(_ci_jobs()["test"], "Every shard succeeded")
    assert step["env"]["SHARDS_RESULT"].replace(" ", "") == \
        "${{needs.test-shard.result}}"
    proc = subprocess.run(["bash", "-e", "-c", step["run"]],
                          env={"PATH": os.environ["PATH"],
                               "SHARDS_RESULT": result},
                          capture_output=True, text=True)
    assert (proc.returncode == 0) is passes


def test_the_aggregator_verifies_the_split_the_matrix_defines():
    jobs = _ci_jobs()
    shard_job = jobs["test-shard"]
    matrix = shard_job["strategy"]["matrix"]
    # strategy.job-total is the shard count only while shard is the sole
    # matrix dimension.
    assert list(matrix) == ["shard"], matrix
    n = len(matrix["shard"])
    assert matrix["shard"] == list(range(1, n + 1))
    assert shard_job["strategy"]["fail-fast"] is False

    verify = _step(jobs["test"], "exactly once")
    assert f"--shards {n} " in verify["run"] + " "
    assert '--sha "$SHA"' in verify["run"]
    assert verify["env"]["SHA"].replace(" ", "") == "${{github.sha}}"
    assert verify["if"].replace(" ", "") == "${{!cancelled()&&needs.reuse.outputs.full!='false'}}"

    upload = _step(shard_job, "Keep the shard's report")
    assert upload["if"].replace(" ", "") == "${{always()}}"
    assert upload["uses"].startswith("actions/upload-artifact@")
    assert upload["with"]["name"] == "tests-shard-${{ matrix.shard }}"
    assert upload["with"]["if-no-files-found"] == "error"
    download = _step(jobs["test"], "Fetch the shard reports")
    assert download["uses"].startswith("actions/download-artifact@")
    assert download["with"]["pattern"] == "tests-shard-*"
    assert download["with"]["path"] in verify["run"]


def test_a_shard_runs_what_the_unsharded_job_ran():
    shard_job = _ci_jobs()["test-shard"]
    run = _step(shard_job, "Run fast test suite")
    assert run["run"].strip() == FAST
    addopts = run["env"]["PYTEST_ADDOPTS"]
    assert "-p shard_plugin" in addopts
    assert "--shard=${{ matrix.shard }}/${{ strategy.job-total }}" in addopts
    assert run["env"]["PYTHONPATH"].endswith("/.github/ci")

    install = _step(shard_job, "Install package + test deps")["run"]
    assert 'pip install -e ".[full,dev]" "numpy<2"' in install
    # Bytecode is written in parallel after the install, before the tests
    # (a caged test cannot write it into a read-only site-packages).
    assert install.index("--no-compile") < install.index("compileall")
    assert "-j 0" in install and 'get_path("purelib")' in install
    checkout = _step(shard_job, "Checkout")
    assert checkout["with"]["fetch-depth"] == 0
    assert "3.11" in str(_step(shard_job, "Set up Python")["with"])
    assert int(shard_job["timeout-minutes"]) <= 60


def test_the_project_test_command_is_still_the_fast_suite():
    """verify_recipe renders the first CI test step to the agent as the
    command to run on changed files."""
    from delfin.agent import verify_recipe

    tests = [s for s in verify_recipe.discover(ROOT).steps if s.kind == "test"]
    assert tests and tests[0].command == FAST, tests[:1]

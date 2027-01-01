"""A member pull request runs the side jobs its change reaches.

Train 17a (2026-12-31, eleven pull requests) went red twice on side jobs
that had not run on the member's own pull request:

- #1576 added a test file to the OPI job's command in ci.yml; the OPI job
  was skipped on its pull request and failed in the batch on that file;
- #1696 added delfin/agent/cli_debrief.py; CodeQL did not analyse its pull
  request and found two new high-severity alerts in that file in the batch.

Each cost a bisect round of about 40 minutes. .github/ci/side_jobs.py
answers which side jobs a member's change reaches; these tests replay the
two cases, hold the rule's inputs to the workflows they describe, and run
the git path end to end on a scratch repository.
"""
from __future__ import annotations

import importlib.util
import json
import subprocess
import sys
from pathlib import Path

import pytest
import yaml

ROOT = Path(__file__).resolve().parents[1]
CI_DIR = ROOT / ".github" / "ci"


def _side_jobs():
    # By path, beside select_tests.py, as CI runs it.
    if str(CI_DIR) not in sys.path:
        sys.path.insert(0, str(CI_DIR))
    spec = importlib.util.spec_from_file_location("side_jobs", CI_DIR / "side_jobs.py")
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


sj = _side_jobs()
CI_TEXT = (ROOT / ".github/workflows/ci.yml").read_text(encoding="utf-8")
SELECTED_NONE = {"mode": "selected", "files": []}
FULL = {"mode": "full", "reason": "the workflow that runs the suite changed"}


def _reach(changed, *, added=(), selection=SELECTED_NONE, ci=CI_TEXT, spdx=()):
    return {k: v[0] for k, v in sj.reach(list(changed), set(added), {"ci.yml": ci},
                                         selection, set(spdx)).items()}


# --------------------------------------------------------------------------
# the rule reads what the workflows run
# --------------------------------------------------------------------------

def _yaml_test_paths(job: str) -> list[str]:
    steps = yaml.safe_load(CI_TEXT)["jobs"][job]["steps"]
    out = []
    for step in steps:
        for m in sj.TEST_PATH.finditer(str(step.get("run", ""))):
            if m.group(1) not in out:
                out.append(m.group(1))
    return out


@pytest.mark.parametrize("job", sj.CI_TEST_JOBS)
def test_the_test_files_of_a_side_job_are_read_from_its_own_steps(job):
    found = sj.job_test_patterns(CI_TEXT, job)
    assert found, job
    assert found == _yaml_test_paths(job), job


def test_the_opi_job_is_read_as_the_opi_tests():
    assert sj.job_test_patterns(CI_TEXT, "opi")[:2] == [
        "tests/test_opi_*.py", "tests/test_orca_knowledge*.py"]


def test_codeql_ignores_what_its_config_ignores():
    cfg = yaml.safe_load((ROOT / ".github/codeql/codeql-config.yml").read_text())
    assert tuple(cfg["paths-ignore"]) == sj.CODEQL_IGNORED


def test_codeql_languages_are_the_matrix():
    wf = yaml.safe_load((ROOT / ".github/workflows/codeql.yml").read_text())
    assert wf["jobs"]["analyze"]["strategy"]["matrix"]["language"] == list(sj.CODEQL_LANG)


def test_every_job_that_asks_is_one_the_rule_answers():
    keys = {f"{w}:{j}" for w, j in sj.JOBS}
    for name in ("codeql.yml", "packaging.yml", "dependency-review.yml"):
        for key, job in yaml.safe_load((ROOT / ".github/workflows" / name).read_text())["jobs"].items():
            for step in job["steps"]:
                if step.get("id") == "reach":
                    asked = step["env"]["JOB"].replace("${{ matrix.language }}", "python")
                    assert asked in keys, (name, key, asked)
    planned = set(yaml.safe_load(CI_TEXT)["jobs"]["side-jobs"]["outputs"])
    assert planned == set(sj.CI_TEST_JOBS)


# --------------------------------------------------------------------------
# the two cases of train 17a
# --------------------------------------------------------------------------

def test_1576_runs_the_opi_job_on_its_own_pull_request():
    """Its diff changed ci.yml (the OPI command) and the OPI writers: the
    selection runs the full suite, so every ci.yml side job runs."""
    changed = [".github/workflows/ci.yml", "delfin/tools/esd_opi.py",
               "delfin/tools/adapters/orca_relspin_opi.py",
               "tests/test_relativity_inputs_match_the_golden_bytes.py"]
    got = _reach(changed, selection=FULL)
    assert got["ci.yml:opi"] and got["ci.yml:container"]


def test_1576_runs_the_opi_job_even_when_the_selection_is_trusted():
    """The command it adds is read from HEAD's ci.yml: a selection that
    carries the added file reaches the job."""
    added = "          tests/test_relativity_inputs_match_the_golden_bytes.py\n"
    anchor = "          tests/test_opi_*.py tests/test_orca_knowledge*.py\n"
    # The command without the file, whether or not ci.yml already lists it
    # (once #1576 is on main it does).
    before = CI_TEXT.replace(added, "")
    ci = before.replace(anchor, anchor + added)
    assert ci != before
    sel = {"mode": "selected", "files": ["tests/test_relativity_inputs_match_the_golden_bytes.py"]}
    assert _reach(["tests/test_relativity_inputs_match_the_golden_bytes.py"],
                  selection=sel, ci=ci)["ci.yml:opi"]
    # Under the command without it the same file does not reach the OPI job.
    assert not _reach(["tests/test_relativity_inputs_match_the_golden_bytes.py"],
                      selection=sel, ci=before)["ci.yml:opi"]


def test_an_opi_module_reaches_the_opi_job_through_the_selection():
    sel = {"mode": "selected", "files": ["tests/test_opi_esd_parity.py", "tests/test_x.py"]}
    assert _reach(["delfin/tools/esd_opi.py"], selection=sel)["ci.yml:opi"]
    assert not _reach(["delfin/tools/esd_opi.py"],
                      selection={"mode": "selected", "files": ["tests/test_x.py"]})["ci.yml:opi"]


def test_1696_runs_the_python_analysis_on_its_own_pull_request():
    changed = ["delfin/agent/cli.py", "delfin/agent/cli_debrief.py", "delfin/agent/debrief.py",
               "delfin/agent/swarm/findings.py", "tests/test_gate_of_names_the_gate_that_spoke.py"]
    got = _reach(changed, added=["delfin/agent/cli_debrief.py"])
    assert got["codeql.yml:analyze:python"]
    # One language reached analyses all three, so the pull request's
    # code-scanning comparison finds every configuration the base has.
    assert got["codeql.yml:analyze:actions"]
    assert got["codeql.yml:analyze:javascript-typescript"]
    assert got["packaging.yml:reuse"] and got["packaging.yml:distribution"]
    assert not got["ci.yml:opi"]


# --------------------------------------------------------------------------
# the smallest CodeQL trigger
# --------------------------------------------------------------------------

@pytest.mark.parametrize("path,lang", [
    ("delfin/agent/cli.py", "python"),
    ("delfin/x.pyi", "python"),
    (".github/workflows/ci.yml", "actions"),
    (".github/actions/some-action/action.yml", "actions"),
    ("tui/src/app.tsx", "javascript-typescript"),
    (".github/codeql/codeql-config.yml", "python"),
    (".github/workflows/codeql.yml", "javascript-typescript"),
])
def test_codeql_analyses_what_the_change_reaches(path, lang):
    assert _reach([path])[f"codeql.yml:analyze:{lang}"]


@pytest.mark.parametrize("path", ["tests/test_x.py", "scripts/tool.py", "docs/a.md",
                                  "examples/e.py", "tui/test/a.test.ts", "README.md"])
def test_codeql_skips_what_it_does_not_analyse(path):
    got = _reach([path])
    assert not any(got[f"codeql.yml:analyze:{lang}"] for lang in sj.CODEQL_LANG), path


def test_the_packaging_jobs_follow_what_they_check():
    assert not _reach(["delfin/agent/cli.py"])["packaging.yml:distribution"]
    assert _reach(["delfin/data/table.json"])["packaging.yml:distribution"]
    assert _reach(["MANIFEST.in"])["packaging.yml:distribution"]
    assert _reach(["pyproject.toml"])["packaging.yml:dependency-licences"]
    assert not _reach(["delfin/agent/cli.py"])["packaging.yml:dependency-licences"]
    assert _reach(["delfin/agent/cli.py"], spdx=["delfin/agent/cli.py"])["packaging.yml:reuse"]
    assert not _reach(["delfin/agent/cli.py"])["packaging.yml:reuse"]
    assert _reach(["tui/package.json"])["dependency-review.yml:review"]
    assert _reach(["env/reference-environment.lock"])["dependency-review.yml:review"]
    assert not _reach(["delfin/agent/cli.py"])["dependency-review.yml:review"]


# --------------------------------------------------------------------------
# the rule can only add runs
# --------------------------------------------------------------------------

@pytest.mark.parametrize("event,head_ref", [("push", ""), ("merge_group", ""),
                                            ("schedule", ""), ("pull_request", "batch/20261231-0609")])
def test_anything_but_a_member_pull_request_runs_every_side_job(monkeypatch, event, head_ref):
    monkeypatch.setenv("EVENT", event)
    monkeypatch.setenv("HEAD_REF", head_ref)
    monkeypatch.setattr(sj, "reach_commits", lambda *a, **k: pytest.fail("not consulted"))
    got = sj._answers(Path("."), "HEAD^1", "HEAD")
    assert set(got) == {f"{w}:{j}" for w, j in sj.JOBS}
    assert all(v[0] for v in got.values())


def test_an_error_runs_every_side_job(monkeypatch):
    monkeypatch.setenv("EVENT", "pull_request")
    monkeypatch.setenv("HEAD_REF", "feature/x")

    def boom(*a, **k):
        raise RuntimeError("no history")
    monkeypatch.setattr(sj, "reach_commits", boom)
    got = sj._answers(Path("."), "HEAD^1", "HEAD")
    assert all(v[0] for v in got.values())


def test_a_job_with_no_test_file_in_its_steps_runs():
    assert _reach(["delfin/a.py"], ci="jobs:\n  opi:\n    steps: []\n")["ci.yml:opi"]


# --------------------------------------------------------------------------
# end to end on a scratch repository
# --------------------------------------------------------------------------

def _git(repo, *args):
    subprocess.run(["git", "-C", str(repo), *args], check=True, capture_output=True,
                   env={"GIT_AUTHOR_NAME": "t", "GIT_AUTHOR_EMAIL": "t@example.invalid",
                        "GIT_COMMITTER_NAME": "t", "GIT_COMMITTER_EMAIL": "t@example.invalid",
                        "HOME": str(repo), "PATH": "/usr/bin:/bin"})


def _write(repo, path, text):
    p = repo / path
    p.parent.mkdir(parents=True, exist_ok=True)
    p.write_text(text, encoding="utf-8")


def _scratch(tmp_path):
    repo = tmp_path / "r"
    repo.mkdir()
    _git(repo, "init", "-q", "-b", "main")
    _write(repo, ".github/ci/test-durations.json", json.dumps({"files": {}}))
    _write(repo, ".github/workflows/ci.yml",
           "jobs:\n  opi:\n    steps:\n      - run: pytest tests/test_opi_*.py\n"
           "  container:\n    steps:\n      - run: pytest tests/test_a_container.py\n")
    _write(repo, "delfin/__init__.py", "")
    _write(repo, "delfin/opi_writer.py", "X = 1\n")
    _write(repo, "delfin/other.py", "Y = 1\n")
    _write(repo, "tests/test_opi_writer.py", "from delfin.opi_writer import X\n")
    _write(repo, "tests/test_a_container.py", "from delfin.other import Y\n")
    for i in range(6):   # enough other tests that one file is a selection
        _write(repo, f"tests/test_filler_{i}.py", "def test_x():\n    pass\n")
    _git(repo, "add", ".")
    _git(repo, "commit", "-q", "-m", "base")
    return repo


def test_the_git_path_replays_a_change_to_an_opi_module(tmp_path):
    repo = _scratch(tmp_path)
    _write(repo, "delfin/opi_writer.py", "X = 2\n")
    _write(repo, "delfin/new_module.py", "Z = 1\n")
    _git(repo, "add", ".")
    _git(repo, "commit", "-q", "-m", "head")
    got = sj.reach_commits(repo, "HEAD^1", "HEAD")
    assert got["ci.yml:opi"][0], got["ci.yml:opi"]
    assert not got["ci.yml:container"][0], got["ci.yml:container"]
    assert got["codeql.yml:analyze:python"][0]
    assert got["packaging.yml:reuse"][0]          # delfin/new_module.py is added
    assert not got["packaging.yml:dependency-licences"][0]


def test_the_git_path_skips_the_selection_for_other_workflows(tmp_path):
    repo = _scratch(tmp_path)
    _write(repo, "docs/a.md", "x\n")
    _git(repo, "add", ".")
    _git(repo, "commit", "-q", "-m", "head")
    got = sj.reach_commits(repo, "HEAD^1", "HEAD", ci_jobs=False)
    assert not any(k.startswith("ci.yml:") for k in got)
    assert not got["codeql.yml:analyze:python"][0]


def test_decide_writes_the_answer_for_github(tmp_path, monkeypatch, capsys):
    repo = _scratch(tmp_path)
    _write(repo, "delfin/other.py", "Y = 2\n")
    _git(repo, "add", ".")
    _git(repo, "commit", "-q", "-m", "head")
    out = tmp_path / "gh_out"
    monkeypatch.setenv("GITHUB_OUTPUT", str(out))
    monkeypatch.setenv("EVENT", "pull_request")
    monkeypatch.setenv("HEAD_REF", "feature/x")
    sj.main(["decide", "--repo", str(repo), "--job", "codeql.yml:analyze:actions"])
    # delfin/other.py reaches the Python analysis, so actions analyses too.
    assert out.read_text() == "run=true\n"
    out.write_text("")
    sj.main(["decide", "--repo", str(repo), "--job", "packaging.yml:dependency-licences"])
    assert out.read_text() == "run=false\n"
    out.write_text("")
    sj.main(["plan", "--repo", str(repo), "--workflow", "ci.yml"])
    # toolchains and reference-env are not in the scratch ci.yml: they run.
    assert out.read_text().splitlines() == ["container=true", "opi=false",
                                            "toolchains=true", "reference-env=true"]
    assert "container: runs" in capsys.readouterr().out


# --------------------------------------------------------------------------
# the step runs the base commit's rule, never the pull request's
# --------------------------------------------------------------------------

def _reach_step_script() -> str:
    wf = yaml.safe_load((ROOT / ".github/workflows/codeql.yml").read_text())
    step = next(s for s in wf["jobs"]["analyze"]["steps"] if s.get("id") == "reach")
    return step["run"]


def _run_step(repo, tmp_path, event="pull_request", job="codeql.yml:analyze:python"):
    out = tmp_path / "gh_out"
    out.write_text("")
    rt = tmp_path / "rt"
    rt.mkdir(exist_ok=True)
    env = {"PATH": "/usr/bin:/bin", "HOME": str(tmp_path), "GITHUB_OUTPUT": str(out),
           "RUNNER_TEMP": str(rt), "EVENT": event, "HEAD_REF": "feature/x", "JOB": job}
    subprocess.run(["bash", "-e", "-c", _reach_step_script()], cwd=repo, env=env,
                   check=True, capture_output=True)
    return out.read_text()


def _with_rule(repo):
    for name in ("side_jobs.py", "select_tests.py", "ci_shards.py"):
        _write(repo, f".github/ci/{name}", (CI_DIR / name).read_text(encoding="utf-8"))
    _git(repo, "add", ".")
    _git(repo, "commit", "-q", "-m", "rule")


def test_a_pull_request_that_rewrites_the_rule_is_judged_by_the_base_rule(tmp_path):
    repo = _scratch(tmp_path)
    _with_rule(repo)
    # The pull request makes its own copy skip everything and adds Python.
    _write(repo, ".github/ci/side_jobs.py",
           "import os\nopen(os.environ['GITHUB_OUTPUT'], 'a').write('run=false\\n')\n")
    _write(repo, "delfin/new_module.py", "Z = 1\n")
    _git(repo, "add", ".")
    _git(repo, "commit", "-q", "-m", "head")
    assert _run_step(repo, tmp_path).splitlines()[-1] == "run=true"


def test_the_step_skips_on_the_base_rule_s_answer(tmp_path):
    repo = _scratch(tmp_path)
    _with_rule(repo)
    _write(repo, "docs/a.md", "x\n")
    _git(repo, "add", ".")
    _git(repo, "commit", "-q", "-m", "head")
    assert _run_step(repo, tmp_path).splitlines() == ["run=false"]


@pytest.mark.parametrize("event", ["push", "merge_group", "schedule"])
def test_the_step_runs_the_job_on_every_other_event(tmp_path, event):
    repo = _scratch(tmp_path)
    _with_rule(repo)
    _write(repo, "docs/a.md", "x\n")
    _git(repo, "add", ".")
    _git(repo, "commit", "-q", "-m", "head")
    assert _run_step(repo, tmp_path, event=event).splitlines() == ["run=true"]


def test_the_step_runs_the_job_on_a_base_without_the_rule(tmp_path):
    repo = _scratch(tmp_path)
    _write(repo, "docs/a.md", "x\n")
    _git(repo, "add", ".")
    _git(repo, "commit", "-q", "-m", "head")
    assert _run_step(repo, tmp_path).splitlines() == ["run=true"]


def test_the_step_runs_the_job_when_the_base_rule_breaks(tmp_path):
    repo = _scratch(tmp_path)
    _write(repo, ".github/ci/side_jobs.py", "raise SystemExit(3)\n")
    _write(repo, ".github/ci/select_tests.py", "")
    _write(repo, ".github/ci/ci_shards.py", "")
    _git(repo, "add", ".")
    _git(repo, "commit", "-q", "-m", "broken rule")
    _write(repo, "docs/a.md", "x\n")
    _git(repo, "add", ".")
    _git(repo, "commit", "-q", "-m", "head")
    assert _run_step(repo, tmp_path).splitlines() == ["run=true"]


def test_a_job_the_rule_does_not_know_runs(tmp_path, monkeypatch):
    repo = _scratch(tmp_path)
    _write(repo, "docs/a.md", "x\n")
    _git(repo, "add", ".")
    _git(repo, "commit", "-q", "-m", "head")
    out = tmp_path / "gh_out"
    monkeypatch.setenv("GITHUB_OUTPUT", str(out))
    monkeypatch.setenv("EVENT", "pull_request")
    monkeypatch.setenv("HEAD_REF", "feature/x")
    sj.main(["decide", "--repo", str(repo), "--job", "future.yml:new-job"])
    assert out.read_text() == "run=true\n"


def test_a_removed_file_reaches_the_jobs_that_check_the_tree(tmp_path):
    repo = _scratch(tmp_path)
    _git(repo, "rm", "-q", "delfin/other.py")
    _git(repo, "commit", "-q", "-m", "head")
    got = sj.reach_commits(repo, "HEAD^1", "HEAD", ci_jobs=False)
    assert got["packaging.yml:reuse"][0] and got["packaging.yml:distribution"][0]

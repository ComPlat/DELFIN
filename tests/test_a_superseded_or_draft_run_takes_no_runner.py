"""A draft and a superseded run take no runner from the shared pool.

The organisation shares 20 concurrent jobs. On 2026-12-22 more than a
hundred runs were queued, and a batch pull request's CI was not created for
50 minutes. Two kinds of run did nothing anybody could merge on:

- the side workflows of a DRAFT pull request (CodeQL, dependency review,
  packaging, the window, the audit, the Windows launcher). ci.yml already
  ran only lint on a draft; the others ran in full;
- a run made obsolete by a newer push: CodeQL, dependency review and the
  Windows launcher had no concurrency group, and on main every commit was a
  group of its own, so every superseded main commit still waited its turn.

What this holds, read from .github/workflows/*.yml:

- every workflow started by `pull_request` also starts on
  `ready_for_review`, and each of its jobs is skipped on a draft by ci.yml's
  own expression (or depends on a job that is), except the ones ci.yml keeps
  on a draft on purpose;
- the workflows that run beside ci.yml on pull requests use ci.yml's group
  expression and cancel flag, and that expression groups as intended: one
  group per pull-request branch (cancelling), one group for pushes to main
  (no cancelling of a running run), one per merge-queue commit, the nightly
  apart from pushes;
- every check the ruleset requires still reports on a push to main, in the
  merge queue and on a ready batch/* pull request; on a ready normal pull
  request only the declared gate-only jobs (GATE_ONLY) skip, and each job's
  condition is evaluated per event against a golden table.
"""
from __future__ import annotations

import importlib.util
from pathlib import Path

import pytest
import yaml

ROOT = Path(__file__).resolve().parents[1]
WORKFLOWS = ROOT / ".github" / "workflows"

DRAFT = "${{ github.event_name != 'pull_request' || !github.event.pull_request.draft }}"
DRAFT_TERM = "(github.event_name != 'pull_request' || !github.event.pull_request.draft)"
TYPES = ["opened", "synchronize", "reopened", "ready_for_review"]

# Jobs that run on a draft on purpose (ci.yml): lint is cheap and the
# aggregate `tests (py3.11)` must FAIL on a draft, so the gate never reads
# passed there; the coverage jobs run only nightly and on dispatch.
ON_A_DRAFT = {("ci.yml", "lint"), ("ci.yml", "test"),
              ("ci.yml", "coverage-shard"), ("ci.yml", "coverage")}

# Workflows that share ci.yml's concurrency expression, by group prefix.
SAME_GROUP = {"ci.yml": "ci-${{ github.workflow }}-", "packaging.yml": "packaging-",
              "codeql.yml": "codeql-", "dependency-review.yml": "dependency-review-",
              "tui.yml": "tui-", "windows-launcher.yml": "windows-launcher-"}


def _load(name: str) -> dict:
    return yaml.safe_load((WORKFLOWS / name).read_text(encoding="utf-8"))


def _on(wf: dict) -> dict:
    on = wf.get(True, wf.get("on")) or {}
    return on if isinstance(on, dict) else {k: None for k in ([on] if isinstance(on, str) else on)}


def _pull_request_workflows() -> list[str]:
    return sorted(p.name for p in WORKFLOWS.glob("*.yml")
                  if "pull_request" in _on(_load(p.name)))


def _module(name: str):
    spec = importlib.util.spec_from_file_location(name, Path(__file__).with_name(name + ".py"))
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def _skipped_on_a_draft(wf: dict, key: str, seen=()) -> bool:
    job = wf["jobs"][key]
    cond = str(job.get("if", ""))
    if cond.strip() == DRAFT or DRAFT_TERM in cond:
        return True
    # A job whose `if:` has no status function runs only when every job it
    # needs succeeded: a skipped dependency skips it.
    needs = job.get("needs") or []
    needs = [needs] if isinstance(needs, str) else needs
    if needs and not any(f in cond for f in ("always()", "cancelled()", "failure()")):
        return any(_skipped_on_a_draft(wf, n, seen + (key,)) for n in needs if n not in seen)
    return False


# --------------------------------------------------------------------------
# drafts
# --------------------------------------------------------------------------

@pytest.mark.parametrize("name", _pull_request_workflows())
def test_marking_a_pull_request_ready_starts_the_run(name):
    trigger = _on(_load(name))["pull_request"] or {}
    assert trigger.get("types") == TYPES, (name, trigger.get("types"))


@pytest.mark.parametrize("name", _pull_request_workflows())
def test_a_draft_starts_no_job_but_the_ones_ci_keeps(name):
    wf = _load(name)
    working = [k for k in wf["jobs"]
               if (name, k) not in ON_A_DRAFT and not _skipped_on_a_draft(wf, k)]
    assert not working, (
        f"{name}: {working} would take a runner on a draft; add\n  if: {DRAFT}")


def test_the_draft_rule_is_the_one_ci_yml_uses():
    shard = _load("ci.yml")["jobs"]["test-shard"]
    # The draft term, beside the push-to-main reuse of a tested tree
    # (tests/test_a_push_to_main_reuses_only_a_tested_tree.py).
    assert shard["if"] == ("${{ !cancelled() && " + DRAFT_TERM
                           + " && needs.reuse.outputs.full != 'false' }}")
    assert _on(_load("ci.yml"))["pull_request"]["types"] == TYPES


def test_a_draft_still_reads_red_on_the_gate():
    """The aggregate runs on a draft and fails on the skipped shards."""
    job = _load("ci.yml")["jobs"]["test"]
    assert "!cancelled()" in job["if"] and DRAFT_TERM not in job["if"]


def test_the_window_tests_do_not_run_because_changes_was_skipped():
    """`window and service` runs when `changes` did not succeed (a failure
    there must not skip a required check). On a draft `changes` is skipped,
    so the draft term must be in the test job's own condition."""
    assert DRAFT_TERM in _load("tui.yml")["jobs"]["test"]["if"]


# --------------------------------------------------------------------------
# superseded runs
# --------------------------------------------------------------------------

def _expr(name: str) -> str:
    group = _load(name)["concurrency"]["group"]
    prefix = SAME_GROUP[name]
    assert group.startswith(prefix), (name, group)
    return group[len(prefix):]


@pytest.mark.parametrize("name", sorted(SAME_GROUP))
def test_every_workflow_beside_ci_groups_as_ci_does(name):
    conc = _load(name)["concurrency"]
    assert _expr(name) == _expr("ci.yml"), name
    assert conc["cancel-in-progress"] == _load("ci.yml")["concurrency"]["cancel-in-progress"]


def test_every_pull_request_workflow_cancels_its_superseded_run():
    for name in _pull_request_workflows():
        conc = _load(name).get("concurrency")
        assert isinstance(conc, dict), f"{name} has no concurrency group"
        assert conc.get("cancel-in-progress") not in (None, False, "false"), name


def _ctx(event: str, ref: str, sha: str = "abc", head_ref: str = "",
         head_repo: str = "ComPlat/DELFIN") -> dict:
    return {
        "github.workflow": "CI", "github.event_name": event, "github.sha": sha,
        "github.ref": ref, "github.ref_name": ref.rsplit("/", 1)[-1] if ref.startswith("refs/heads/") else ref,
        "github.head_ref": head_ref, "github.repository": "ComPlat/DELFIN",
        "github.event.pull_request.head.repo.full_name": head_repo,
    }


def _group(ctx: dict) -> str:
    return _module("test_one_branch_runs_one_ci_at_a_time")._evaluate(
        _load("ci.yml")["concurrency"]["group"], ctx)


def _cancels(ctx: dict) -> bool:
    flag = _load("ci.yml")["concurrency"]["cancel-in-progress"]
    return _module("test_one_branch_runs_one_ci_at_a_time")._evaluate(flag, ctx) == "True"


def test_two_pushes_to_main_share_one_group_that_never_cancels_a_running_run():
    a = _ctx("push", "refs/heads/main", sha="a1")
    b = _ctx("push", "refs/heads/main", sha="b2")
    assert _group(a) == _group(b)
    assert not _cancels(a)


def test_the_nightly_and_a_push_to_main_do_not_replace_each_other():
    assert _group(_ctx("schedule", "refs/heads/main")) != _group(_ctx("push", "refs/heads/main"))


def test_two_pushes_to_a_pull_request_share_a_group_that_cancels():
    a = _ctx("pull_request", "refs/pull/7/merge", sha="a1", head_ref="feature/x")
    b = _ctx("pull_request", "refs/pull/7/merge", sha="b2", head_ref="feature/x")
    assert _group(a) == _group(b)
    assert _cancels(a)


def test_a_branch_called_push_main_does_not_join_mains_group():
    pr = _ctx("pull_request", "refs/pull/9/merge", head_ref="push-main")
    assert _group(pr) != _group(_ctx("push", "refs/heads/main"))


def test_a_queue_run_is_grouped_by_its_commit_and_never_cancelled():
    a = _ctx("merge_group", "refs/heads/gh-readonly-queue/main/pr-1-x", sha="a1")
    b = _ctx("merge_group", "refs/heads/gh-readonly-queue/main/pr-2-y", sha="b2")
    assert _group(a) != _group(b)
    assert not _cancels(a)


# --------------------------------------------------------------------------
# the required checks still report on a ready pull request
# --------------------------------------------------------------------------

def _required() -> dict[str, set[str]]:
    return _module("test_the_gate_can_still_say_it_passed")._REQUIRED_CHECKS


def _job_named(name: str, check: str) -> dict:
    for key, job in _load(name)["jobs"].items():
        names = [job.get("name", key)]
        for var, values in (job.get("strategy", {}).get("matrix", {}) or {}).items():
            token = f"${{{{ matrix.{var} }}}}"
            if isinstance(values, list):
                names = [n.replace(token, str(v)) if token in n else n
                         for n in names for v in values]
        if check in names:
            return job
    raise AssertionError(f"{name} produces no {check!r}")


# Gate-only jobs: on a pull request they run only for a batch/* head (the
# merge train's combination); every other event runs them as before. They
# failed on none of the last 100 pull-request runs each, so a normal ready
# pull request no longer spends a runner on them. Declared here: a job that
# leaves this set, or joins it, is a decision, not a side effect.
#
# Since 2026-12-31 a member pull request also runs each of them its change
# reaches (.github/ci/side_jobs.py; train 17a lost two bisect rounds to side
# jobs that had not run on the member's own pull request). In ci.yml and
# tui.yml the job's condition reads a planner job (REACH_OUTPUT); CodeQL,
# dependency review and the packaging jobs start on every ready pull request
# and decide in their first step (REACH_STEP), so they left this set.
TIER_TERM = "(github.event_name != 'pull_request' || startsWith(github.head_ref, 'batch/'))"
GATE_ONLY = {("ci.yml", "container"), ("ci.yml", "opi"), ("ci.yml", "toolchains"),
             ("ci.yml", "reference-env"), ("tui.yml", "binary")}
# The job a gate-only job reads, and the output that says "reached".
REACH_OUTPUT = {("ci.yml", j): f"needs.side-jobs.outputs.{j}"
                for j in ("container", "opi", "toolchains", "reference-env")}
REACH_OUTPUT[("tui.yml", "binary")] = "needs.changes.outputs.binary"
# Jobs that decide in a step: the job runs on every ready pull request.
REACH_STEP = {("codeql.yml", "analyze"), ("dependency-review.yml", "review"),
              ("packaging.yml", "distribution"), ("packaging.yml", "dependency-licences"),
              ("packaging.yml", "reuse")}
# The planner runs on a ready member pull request only (its own head_ref).
PLANNERS = {("ci.yml", "side-jobs")}

# The events a job's condition is evaluated for. A pull request's ref is
# its merge ref; head_ref is its branch.
EVENTS = {
    "push main": ("push", "refs/heads/main", "", False),
    "merge_group": ("merge_group", "refs/heads/gh-readonly-queue/main/pr-1-abc", "", False),
    "schedule": ("schedule", "refs/heads/main", "", False),
    "workflow_dispatch": ("workflow_dispatch", "refs/heads/main", "", False),
    "ready batch PR": ("pull_request", "refs/pull/7/merge", "batch/20261224-0752", False),
    "ready normal PR": ("pull_request", "refs/pull/8/merge", "feature/x", False),
    "draft PR": ("pull_request", "refs/pull/9/merge", "feature/x", True),
}


def _job_ctx(event: str, reached: bool = False, planner: str = "success",
             answer: str | None = None) -> dict:
    """``reached``: what the planners answer on a member pull request
    (``planner`` their result there; ``answer`` the raw output text, when
    given); everywhere else they are skipped."""
    name, ref, head_ref, draft = EVENTS[event]
    ctx = _ctx(name, ref, head_ref=head_ref)
    member = event == "ready normal PR"
    ctx.update({"github.event.pull_request.draft": draft, "cancelled()": False,
                "needs.changes.result": "success",
                "needs.changes.outputs.covered": "true",
                "needs.test.result": "success",
                # `reuse` runs on a push to main only; elsewhere it is skipped
                # and its output is empty.
                "needs.reuse.outputs.full": "",
                "needs.side-jobs.result": planner if member else "skipped"})
    for out in REACH_OUTPUT.values():
        ctx[out] = ("true" if reached else "false") if member and planner == "success" else ""
        if member and answer is not None:
            ctx[out] = answer
    if not member:
        ctx["needs.changes.outputs.binary"] = "true"
    return ctx


def _runs(name: str, key: str, event: str, **reach) -> bool:
    """The job's own `if:`, evaluated (no `if:` runs)."""
    cond = str(_load(name)["jobs"][key].get("if") or "true")
    if "${{" not in cond:
        cond = "${{ " + cond + " }}"
    ctx = dict(_job_ctx(event, **reach), true=True)
    out = _module("test_one_branch_runs_one_ci_at_a_time")._evaluate(cond, ctx)
    assert out in ("True", "False"), (name, key, event, out)
    return out == "True"


# Golden table of the gate-only jobs: (push main, merge_group, schedule,
# dispatch, ready batch PR, ready normal PR, draft PR).
_GATE_ONLY_ROW = (True, True, True, True, True, False, False)
_GOLDEN = {job: _GATE_ONLY_ROW for job in GATE_ONLY}
_GOLDEN[("tui.yml", "binary")] = (True, False, True, True, True, False, False)
_GOLDEN.update({job: (True, True, True, True, True, True, False) for job in REACH_STEP})


@pytest.mark.parametrize("name,key", sorted(GATE_ONLY | REACH_STEP))
def test_a_gate_only_job_runs_where_a_merge_is_decided(name, key):
    row = tuple(_runs(name, key, e) for e in EVENTS)
    assert row == _GOLDEN[(name, key)], (name, key, dict(zip(EVENTS, row)))


@pytest.mark.parametrize("name,key", sorted(GATE_ONLY))
def test_a_gate_only_job_runs_on_a_member_pull_request_its_change_reaches(name, key):
    """Reached: it runs. A planner that failed: it runs too (its outputs
    are empty), so a broken planner can only add runs. Not reached: it is
    skipped, as before. A draft: skipped whatever the planner says."""
    assert REACH_OUTPUT[(name, key)] in _load(name)["jobs"][key]["if"]
    assert _runs(name, key, "ready normal PR", reached=True)
    assert not _runs(name, key, "ready normal PR", reached=False)
    if name == "ci.yml":
        assert _runs(name, key, "ready normal PR", planner="failure")
        # A planner that succeeded but gave no answer for this job (a job
        # its base copy does not know yet): it runs.
        assert _runs(name, key, "ready normal PR", answer="")
        assert "side-jobs" in (_load(name)["jobs"][key].get("needs") or [])
    assert not _runs(name, key, "draft PR", reached=True)


def test_the_planner_runs_on_a_ready_member_pull_request_only():
    for name, key in PLANNERS:
        row = tuple(_runs(name, key, e) for e in EVENTS)
        assert row == (False, False, False, False, False, True, False), (name, key, row)


def test_the_planner_answers_for_every_job_that_reads_it():
    job = _load("ci.yml")["jobs"]["side-jobs"]
    readers = {k for (w, k) in REACH_OUTPUT if w == "ci.yml"}
    assert set(job["outputs"]) == readers
    script = "\n".join(str(s.get("run", "")) for s in job["steps"])
    assert "side_jobs.py\" plan --workflow ci.yml" in script
    for k in readers:   # the base without a planner: every job runs
        assert f"{k}=true" in script


@pytest.mark.parametrize("name,key", sorted(REACH_STEP))
def test_a_job_that_decides_in_a_step_skips_nothing_but_its_steps(name, key):
    """The first step after the checkout asks side_jobs.py for this job,
    and every later step is conditioned on its answer; the checkout reads
    the merge commit with its base on a pull request."""
    steps = _load(name)["jobs"][key]["steps"]
    assert steps[0]["uses"].startswith("actions/checkout@")
    assert "pull_request" in str(steps[0]["with"]["fetch-depth"])
    reach = steps[1]
    assert reach["id"] == "reach" and "uses" not in reach, (name, key, reach)
    job = reach["env"]["JOB"]
    assert job.startswith(f"{name}:{key}"), (name, key, job)
    # The rule comes from the base commit, never from the checkout.
    assert 'git show HEAD^1:.github/ci/side_jobs.py' in reach["run"], (name, key)
    assert "${{" not in reach["run"], (name, key)
    for step in steps[2:]:
        # Anything but an explicit "false" runs the step.
        assert "steps.reach.outputs.run != 'false'" in str(step.get("if", "")), (name, key, step)


def test_no_workflow_decides_through_an_action_of_the_pull_request():
    """`uses: ./...` runs the pull request's own copy of a local action, so
    a change to that file could skip its own CodeQL; no job takes one."""
    for path in sorted(WORKFLOWS.glob("*.yml")):
        for key, job in (_load(path.name).get("jobs") or {}).items():
            for step in job.get("steps") or []:
                assert not str(step.get("uses", "")).startswith("./"), (path.name, key, step)


@pytest.mark.parametrize("name", _pull_request_workflows())
def test_only_the_declared_jobs_tell_a_batch_from_a_normal_pull_request(name):
    """Everywhere else a normal ready pull request runs what a batch one
    runs, and the tier term is the one text, in the gate-only jobs only."""
    for key, job in _load(name)["jobs"].items():
        cond = str(job.get("if", ""))
        gate_only = (name, key) in GATE_ONLY
        assert (TIER_TERM in cond) == gate_only, (name, key, cond)
        assert cond.count("head_ref") == (1 if gate_only or (name, key) in PLANNERS else 0), \
            (name, key, cond)
        if not gate_only and (name, key) not in PLANNERS:
            assert _runs(name, key, "ready normal PR") == _runs(name, key, "ready batch PR"), \
                (name, key)


def test_the_gate_only_set_names_real_jobs():
    for name, key in GATE_ONLY | REACH_STEP | PLANNERS:
        assert key in _load(name)["jobs"], (name, key)


@pytest.mark.parametrize("name,check", sorted((w, c) for w, cs in _required().items() for c in cs))
def test_a_required_check_reports_on_a_ready_pull_request(name, check):
    """The workflow starts on every pull request (no paths filter); the job
    runs on a push to main, in the merge queue and on a ready batch/* pull
    request, and on a ready normal one unless it is declared gate-only."""
    trigger = _on(_load(name))["pull_request"] or {}
    assert "paths" not in trigger and "branches" not in trigger, (name, trigger)
    job = _job_named(name, check)
    key = next(k for k, j in _load(name)["jobs"].items() if j == job)
    cond = str(job.get("if", ""))
    assert "draft" not in cond or DRAFT_TERM in cond or cond == DRAFT, (name, check, cond)
    for event in ("push main", "merge_group", "ready batch PR"):
        assert _runs(name, key, event), (name, check, event)
    assert _runs(name, key, "ready normal PR") == ((name, key) not in GATE_ONLY), (name, check)
    assert not _runs(name, key, "draft PR") or (name, key) in ON_A_DRAFT, (name, check)
